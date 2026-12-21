"""Process controls and saved IP alignments without editing source data.

Outputs are resumable per library; only analysis-owned temporary files are removed.
Counts retain separate technical libraries, with one assignment per read fragment.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import time

import numpy as np
from scipy import sparse
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
INPUT = json.loads((ROOT / "config/inputs.json").read_text())
POLICY = json.loads((ROOT / "config/processing.json").read_text())
POLICY_HASH = hashlib.sha256(json.dumps(POLICY, sort_keys=True).encode()).hexdigest()
REFERENCE = json.loads((ROOT / "manifests/preparation.json").read_text())["reference"]


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".partial")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def file_signature(path):
    path = Path(path)
    info = path.stat()
    return {"path": str(path), "bytes": info.st_size, "mtime_ns": info.st_mtime_ns}


def fragment_id(query):
    return re.sub(r"/[12]$", "", query.split()[0])


def update_best(best, fragment, target, score):
    old = best.get(fragment)
    if old is None or score > old[0]:
        best[fragment] = (score, target)
    elif score == old[0] and target != old[1]:
        best[fragment] = (score, None)


def count_alignments(paths, valid_ids):
    best, strict = {}, {}
    metrics = Counter()
    unknown = Counter()
    strict_rule = POLICY["counting"]["strict_sensitivity"]
    for path in paths:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as stream:
            for line_no, line in enumerate(stream, 1):
                if not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 12:
                    raise ValueError(f"Expected 12 DIAMOND fields: {path}:{line_no}")
                query, target = fields[:2]
                if not query:
                    raise ValueError(f"Missing query identifier: {path}:{line_no}")
                normalized = target.strip('"')
                metrics["alignment_rows"] += 1
                metrics["target_quotes_normalized"] += normalized != target
                if normalized not in valid_ids:
                    unknown[normalized] += 1
                    continue
                identity, length = float(fields[2]), int(fields[3])
                evalue, bitscore = float(fields[10]), float(fields[11])
                if not (0 <= identity <= 100 and length > 0 and evalue >= 0):
                    raise ValueError(f"Invalid alignment metrics: {path}:{line_no}")
                if evalue > POLICY["diamond"]["evalue"]:
                    metrics["above_default_evalue"] += 1
                    continue
                fragment = fragment_id(query)
                score = (bitscore, -evalue, length, identity)
                update_best(best, fragment, normalized, score)
                if identity >= strict_rule["minimum_identity_percent"] and length >= strict_rule["minimum_aligned_amino_acids"] and evalue <= strict_rule["maximum_evalue"]:
                    update_best(strict, fragment, normalized, score)
    all_counts = Counter(item[1] for item in best.values() if item[1] is not None)
    strict_counts = Counter(item[1] for item in strict.values() if item[1] is not None)
    report = dict(metrics)
    report.update({
        "assigned_fragments_all": sum(all_counts.values()),
        "assigned_fragments_strict": sum(strict_counts.values()),
        "ambiguous_fragments_all": sum(value[1] is None for value in best.values()),
        "ambiguous_fragments_strict": sum(value[1] is None for value in strict.values()),
        "peptides_detected_all": len(all_counts), "peptides_detected_strict": len(strict_counts),
        "unknown_target_rows": sum(unknown.values()),
        "unknown_target_examples": unknown.most_common(10),
    })
    if unknown:
        raise ValueError(f"Alignment targets absent from canonical reference: {unknown.most_common(10)}")
    return all_counts, strict_counts, report


def save_counts(path, all_counts, strict_counts):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".partial")
    with gzip.open(temporary, "wt") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["peptide_id", "count_all", "count_strict"])
        for target in sorted(all_counts.keys() | strict_counts.keys()):
            writer.writerow([target, all_counts[target], strict_counts[target]])
    temporary.replace(path)


def run_command(command, log, journal):
    journal.append({"started": now(), "argv": [str(x) for x in command], "log": str(log)})
    with log.open("w") as stream:
        result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT)
    journal[-1].update({"finished": now(), "returncode": result.returncode})
    if result.returncode:
        raise RuntimeError(f"Command failed ({result.returncode}); see {log}")


def has_fastq_records(path):
    if not path.is_file():
        return False
    with gzip.open(path, "rt") as stream:
        return bool(stream.readline())


def library_paths(kind, library_id):
    safe = library_id.replace("/", "__")
    folder = ROOT / "processing" / kind / safe
    folder.mkdir(parents=True, exist_ok=True)
    return folder, folder / "counts.tsv.gz", folder / "completed.json"


def already_complete(done, signature, counts):
    if not done.is_file() or not counts.is_file():
        return False
    data = json.loads(done.read_text())
    return data.get("input_signature") == signature and data.get("policy_sha256") == POLICY_HASH and data.get("reference_sha256") == REFERENCE["source_sha256"]


def process_ip(row, valid_ids):
    folder, counts, done = library_paths("IP", row["library_id"])
    signature = [file_signature(row["alignment_tsv"])]
    if already_complete(done, signature, counts):
        return json.loads(done.read_text())
    start = time.monotonic()
    all_counts, strict_counts, metrics = count_alignments([Path(row["alignment_tsv"])], valid_ids)
    save_counts(counts, all_counts, strict_counts)
    result = {
        "kind": "IP", "library_id": row["library_id"], "participant_id": row["participant_id"],
        "replicate_label": row["replicate_label"], "batch": "cohort_IP", "finished": now(),
        "input_signature": signature, "policy_sha256": POLICY_HASH, "reference_sha256": REFERENCE["source_sha256"],
        "counts": str(counts), "metrics": metrics, "elapsed_seconds": time.monotonic() - start,
    }
    atomic_json(done, result)
    return result


def process_control(row, valid_ids, status):
    library_id = row["control_id"]
    folder, counts, done = library_paths("input", library_id)
    signature = [file_signature(row["r1"]), file_signature(row["r2"])]
    if already_complete(done, signature, counts):
        print(f"RESUME input {library_id}", flush=True)
        return json.loads(done.read_text())
    start = time.monotonic()
    work = ROOT / "scratch/processing" / library_id.replace("/", "__")
    if work.exists():
        if not work.resolve().is_relative_to((ROOT / "scratch/processing").resolve()):
            raise RuntimeError("Unsafe temporary directory")
        shutil.rmtree(work)
    work.mkdir(parents=True)
    journal = []
    json_qc, html_qc = folder / "fastp.json", folder / "fastp.html"
    paths = {name: work / (name + ".fastq.gz") for name in ["merged", "R1", "R2", "U1", "U2"]}
    fp = POLICY["fastp"]
    command = [
        shutil.which("fastp"), "--in1", row["r1"], "--in2", row["r2"],
        "--out1", str(paths["R1"]), "--out2", str(paths["R2"]),
        "--unpaired1", str(paths["U1"]), "--unpaired2", str(paths["U2"]),
        "--merge", "--merged_out", str(paths["merged"]), "--detect_adapter_for_pe",
        "--length_required", str(fp["minimum_read_length"]),
        "--qualified_quality_phred", str(fp["qualified_phred"]),
        "--unqualified_percent_limit", str(fp["maximum_unqualified_percent"]),
        "--n_base_limit", str(fp["maximum_N_bases"]), "--overlap_len_require", str(fp["minimum_overlap"]),
        "--thread", str(POLICY["threads"]), "--compression", "1", "--json", str(json_qc), "--html", str(html_qc),
    ]
    status.update({"stage": "control_QC", "current_library": library_id, "updated": now()})
    atomic_json(ROOT / "processing/status.json", status)
    print(f"START input {library_id}: QC/merge", flush=True)
    run_command(command, folder / "fastp.log", journal)
    with json_qc.open() as stream:
        qc = json.load(stream)
    status.update({"stage": "control_alignment", "updated": now()})
    atomic_json(ROOT / "processing/status.json", status)
    alignments = []
    combined = work / "surviving_fragments.fastq"
    query_parts = []
    with combined.open("wb") as destination:
        for name, path in paths.items():
            if has_fastq_records(path):
                with gzip.open(path, "rb") as source:
                    shutil.copyfileobj(source, destination)
                query_parts.append(name)
    for name, query in [("fragments", combined)] if combined.stat().st_size else []:
        raw = work / (name + ".diamond.tsv")
        compressed = folder / (name + ".diamond.tsv.gz")
        dp = POLICY["diamond"]
        command = [
            str(ROOT / "bin/diamond"), "blastx", "--query", str(query), "--db", REFERENCE["index"],
            "--out", str(raw), "--outfmt", "6", "--max-target-seqs", str(dp["max_target_seqs"]),
            "--max-hsps", str(dp["max_hsps"]), "--evalue", str(dp["evalue"]),
            "--block-size", str(dp["block_size"]), "--threads", str(POLICY["threads"]), "--tmpdir", str(work),
        ]
        print(f"ALIGN input {library_id}: {name}", flush=True)
        run_command(command, folder / (name + ".diamond.log"), journal)
        temporary = compressed.with_suffix(compressed.suffix + ".partial")
        with raw.open("rb") as source, gzip.open(temporary, "wb", compresslevel=1) as destination:
            shutil.copyfileobj(source, destination)
        temporary.replace(compressed)
        alignments.append(compressed)
        raw.unlink()
    all_counts, strict_counts, metrics = count_alignments(alignments, valid_ids)
    save_counts(counts, all_counts, strict_counts)
    metrics.update({
        "raw_reads": qc["summary"]["before_filtering"]["total_reads"],
        "raw_read_pairs": qc["summary"]["before_filtering"]["total_reads"] // 2,
        "qc_pass_reads": qc["filtering_result"]["passed_filter_reads"],
        "fastp_after_summary_reads": qc["summary"]["after_filtering"]["total_reads"],
        "q30_rate_before": qc["summary"]["before_filtering"].get("q30_rate"),
        "q30_rate_after": qc["summary"]["after_filtering"].get("q30_rate"),
        "merged_reads": qc.get("merged_and_filtered", {}).get("total_reads"),
    })
    if metrics["assigned_fragments_all"] > metrics["raw_read_pairs"] or metrics["assigned_fragments_strict"] > metrics["assigned_fragments_all"]:
        raise ValueError(f"Fragment-count conservation failed: {library_id}")
    result = {
        "kind": "input", "library_id": library_id, "participant_id": "", "replicate_label": "", "batch": row["batch"],
        "input_signature": signature, "policy_sha256": POLICY_HASH, "reference_sha256": REFERENCE["source_sha256"],
        "counts": str(counts), "metrics": metrics, "finished": now(), "elapsed_seconds": time.monotonic() - start,
        "commands": journal, "query_parts": query_parts,
    }
    atomic_json(done, result)
    shutil.rmtree(work)
    print(f"DONE input {library_id}: {metrics['assigned_fragments_all']:,} assigned fragments; {metrics['peptides_detected_all']:,} peptides; {result['elapsed_seconds']:.1f}s", flush=True)
    return result


def export_results(results, peptide_ids, complete):
    out = ROOT / "results/counts"
    out.mkdir(parents=True, exist_ok=True)
    lookup = {target: index for index, target in enumerate(peptide_ids)}
    matrix_rows, matrix_cols, all_values, strict_values = [], [], [], []
    qc_rows, libraries = [], []
    for col, result in enumerate(results):
        with gzip.open(result["counts"], "rt") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                matrix_rows.append(lookup[row["peptide_id"]]); matrix_cols.append(col)
                all_values.append(int(row["count_all"])); strict_values.append(int(row["count_strict"]))
        libraries.append({key: result[key] for key in ["kind", "library_id", "participant_id", "replicate_label", "batch"]})
        qc_rows.append({**libraries[-1], **{k: v for k, v in result["metrics"].items() if k != "unknown_target_examples"}, "elapsed_seconds": result["elapsed_seconds"]})
    shape = (len(peptide_ids), len(results))
    for name, values in [("all", all_values), ("strict", strict_values)]:
        matrix = sparse.coo_matrix((np.asarray(values, dtype=np.int64), (matrix_rows, matrix_cols)), shape=shape).tocsc()
        matrix.eliminate_zeros()
        sparse.save_npz(out / f"peptide_counts_{name}.npz", matrix)
    with (out / "peptides.tsv").open("w") as stream:
        stream.write("peptide_id\n" + "\n".join(peptide_ids) + "\n")
    for name, rows in [("libraries.tsv", libraries), ("library_qc.tsv", qc_rows)]:
        fields = list(dict.fromkeys(key for row in rows for key in row))
        with (out / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t"); writer.writeheader(); writer.writerows(rows)
    atomic_json(out / "matrix_manifest.json", {"created": now(), "complete": complete, "shape": shape, "policy_sha256": POLICY_HASH, "reference_sha256": REFERENCE["source_sha256"], "normalization": "none; integer fragment counts", "orientation": "peptides by libraries"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="append", help="Process only selected control IDs (pilot).")
    parser.add_argument("--ip-only", action="store_true")
    args = parser.parse_args()
    (ROOT / "processing").mkdir(exist_ok=True)
    def interrupt_handler(signum, frame):
        raise KeyboardInterrupt(f"Received signal {signum}")
    signal.signal(signal.SIGTERM, interrupt_handler)
    with (ROOT / "processing/runner.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lock.seek(0); lock.truncate()
        lock.write(str(os.getpid())); lock.flush()
        os.environ["TMPDIR"] = str(ROOT / "scratch")
        peptide_ids = [record.id for record in SeqIO.parse(REFERENCE["working_copy"], "fasta")]
        valid_ids = set(peptide_ids)
        ip_rows = read_table(ROOT / "manifests/ip_libraries.tsv")
        control_rows = read_table(ROOT / "manifests/control_libraries.tsv")
        if args.control:
            requested = set(args.control)
            control_rows = [row for row in control_rows if row["control_id"] in requested]
            if len(control_rows) != len(requested):
                raise ValueError("Requested control not present in manifest")
        status = {"state": "running", "started": now(), "pid": os.getpid(), "policy_sha256": POLICY_HASH, "completed_IP": 0, "completed_controls": 0, "total_IP": len(ip_rows), "total_controls": 0 if args.ip_only else len(control_rows)}
        atomic_json(ROOT / "processing/status.json", status)
        source_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        provenance = ROOT / "processing/provenance" / source_hash
        provenance.mkdir(parents=True, exist_ok=True)
        for source in [Path(__file__), ROOT / "config/inputs.json", ROOT / "config/processing.json", ROOT / "environment/manifest.json", ROOT / "manifests/control_libraries.tsv", ROOT / "manifests/ip_libraries.tsv"]:
            shutil.copyfile(source, provenance / source.name)
        atomic_json(ROOT / "processing/run_manifest.json", {"started": now(), "pid": os.getpid(), "processor_sha256": source_hash, "policy_sha256": POLICY_HASH, "reference_sha256": REFERENCE["source_sha256"], "provenance": str(provenance)})
        results = []
        try:
            for row in ip_rows:
                results.append(process_ip(row, valid_ids)); status["completed_IP"] += 1
                if status["completed_IP"] % 10 == 0:
                    print(f"IP {status['completed_IP']}/{len(ip_rows)} recounted", flush=True)
                    status.update({"stage": "IP_counting", "updated": now()}); atomic_json(ROOT / "processing/status.json", status)
            export_results(results, peptide_ids, False)
            if not args.ip_only:
                for row in control_rows:
                    results.append(process_control(row, valid_ids, status)); status["completed_controls"] += 1
                    status["updated"] = now(); atomic_json(ROOT / "processing/status.json", status)
            complete = not args.ip_only and not args.control and len(control_rows) == 44
            export_results(results, peptide_ids, complete)
            status.update({"state": "complete" if complete else "pilot_complete", "stage": "counts_exported", "current_library": None, "finished": now()})
            atomic_json(ROOT / "processing/status.json", status)
            print(json.dumps(status, indent=2), flush=True)
        except BaseException as error:
            status.update({"state": "interrupted" if isinstance(error, KeyboardInterrupt) else "failed", "updated": now(), "error": repr(error)})
            atomic_json(ROOT / "processing/status.json", status)
            raise
