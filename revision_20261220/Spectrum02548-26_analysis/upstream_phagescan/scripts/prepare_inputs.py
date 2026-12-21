"""Inventory existing inputs, verify the design, and index the peptide reference.

Only the first FASTQ record is read from each control mate. Existing cohort
alignment bodies are not scanned. Outputs stay inside this analysis directory.
"""
import csv
from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config/inputs.json").read_text())


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_table(path, rows):
    if not rows:
        raise ValueError(f"Empty manifest: {path}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def first_fastq(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt") as stream:
        header, sequence, plus, quality = [next(stream).rstrip("\r\n") for _ in range(4)]
    if not header.startswith("@") or not plus.startswith("+") or len(sequence) != len(quality):
        raise ValueError(f"Invalid first FASTQ record: {path}")
    return header, sequence


def inventory_controls():
    root = Path(CONFIG["control_root"])
    rows = []
    for batch, dirname, pattern in [
        ("genomed", "raw data_genomed", "*_1.fq.gz"),
        ("PS3", "raw data_PS3", "*_R1_001.fastq"),
    ]:
        files = sorted((root / dirname).glob(pattern))
        if len(files) != CONFIG["expected"]["control_pairs"][batch]:
            raise ValueError(f"Unexpected control count in {batch}: {len(files)}")
        for r1 in files:
            suffix = "_1.fq.gz" if batch == "genomed" else "_R1_001.fastq"
            raw_id = r1.name.removesuffix(suffix)
            r2 = r1.with_name(raw_id + ("_2.fq.gz" if batch == "genomed" else "_R2_001.fastq"))
            h1, seq1 = first_fastq(r1)
            h2, seq2 = first_fastq(r2)
            if h1.split()[0] != h2.split()[0]:
                raise ValueError(f"Mate identifier mismatch: {raw_id}")
            processed_id, proof = "", "not_linked_to_derived_SAM"
            if batch == "PS3":
                processed_id = raw_id.split("_S")[0] + "_"
                if raw_id == "K_8_S55":
                    processed_id = "K_7_"
                merged = root / "merged/PS3" / (processed_id + ".fasta")
                if merged.exists():
                    with merged.open() as stream:
                        mh = next(stream).strip().removeprefix(">")
                    proof = "first_read_matches_merged" if mh == h1.removeprefix("@") else "filename_link_only"
                    if raw_id in {"K_8_S55", "K_8_S63"} and proof != "first_read_matches_merged":
                        raise ValueError(f"PS3 K7/K8 crosswalk no longer matches: {raw_id}")
                else:
                    proof = "filename_link_only"
            header_parts = h1.split()
            rows.append({
                "control_id": f"{batch}/{raw_id}", "batch": batch,
                "control_type": "unselected_input_library", "raw_library_id": raw_id,
                "processed_library_id": processed_id, "crosswalk_evidence": proof,
                "r1": str(r1), "r2": str(r2),
                "r1_bytes": r1.stat().st_size, "r2_bytes": r2.stat().st_size,
                "run_lane": ":".join(header_parts[0].removeprefix("@").split(":")[:4]),
                "index_from_first_read": header_parts[1].split(":")[-1] if len(header_parts) > 1 else "",
                "first_read_length_r1": len(seq1), "first_read_length_r2": len(seq2),
            })
    if len({row["control_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate control identifiers")
    write_table(ROOT / "manifests/control_libraries.tsv", rows)
    return rows


def inventory_ip():
    root = Path(CONFIG["ip_alignment_root"])
    rows = []
    for path in sorted(root.glob("*_merged/*_diamond_results.tsv")):
        match = re.fullmatch(r"(\d+)(P?)_merged", path.parent.name)
        if not match:
            continue
        participant, suffix = match.groups()
        if path.stat().st_size == 0:
            raise ValueError(f"Empty IP alignment file: {path}")
        rows.append({
            "participant_id": participant, "library_id": participant + suffix,
            "replicate_label": "P" if suffix else "nonP", "alignment_tsv": str(path),
            "bytes": path.stat().st_size,
        })
    grouped = Counter(row["participant_id"] for row in rows)
    if len(rows) != CONFIG["expected"]["ip_libraries"] or len(grouped) != CONFIG["expected"]["participants"]:
        raise ValueError(f"Unexpected IP inventory: {len(rows)} libraries / {len(grouped)} participants")
    for participant in grouped:
        labels = [x["replicate_label"] for x in rows if x["participant_id"] == participant]
        if sorted(labels) != ["P", "nonP"]:
            raise ValueError(f"Incomplete/duplicate technical pair for participant {participant}")
    write_table(ROOT / "manifests/ip_libraries.tsv", rows)
    return rows


def prepare_reference():
    source = Path(CONFIG["source_peptides"])
    source_hash = sha256(source)
    peptides = {}
    for record in SeqIO.parse(source, "fasta"):
        if record.id in peptides:
            raise ValueError(f"Duplicate peptide ID: {record.id}")
        peptides[record.id] = str(record.seq)
    letters = sum(map(len, peptides.values()))
    if len(peptides) != CONFIG["expected"]["peptides"] or letters != CONFIG["expected"]["reference_amino_acids"]:
        raise ValueError(f"Reference changed: {len(peptides)} peptides / {letters} amino acids")
    archive = Path(CONFIG["control_root"]) / CONFIG["design_archive_name"]
    matched = set()
    archive_ids = set()
    with zipfile.ZipFile(archive) as zipped:
        with io.TextIOWrapper(zipped.open(CONFIG["design_archive_member"])) as stream:
            for record in SeqIO.parse(stream, "fasta"):
                if record.id in archive_ids:
                    raise ValueError(f"Duplicate design ID: {record.id}")
                archive_ids.add(record.id)
                if record.id not in peptides:
                    continue
                dna = str(record.seq)
                translated = str(Seq(dna[1:len(dna) - ((len(dna) - 1) % 3)]).translate())
                if translated[9:9 + len(peptides[record.id])] != peptides[record.id]:
                    raise ValueError(f"Design/peptide sequence mismatch: {record.id}")
                matched.add(record.id)
    if matched != set(peptides):
        raise ValueError(f"Design lacks {len(set(peptides) - matched)} project peptides")
    destination = ROOT / "references/phagescan_277014.faa"
    if not destination.exists() or sha256(destination) != source_hash:
        shutil.copyfile(source, destination)
    if sha256(source) != source_hash or sha256(destination) != source_hash:
        raise ValueError("Source/copy reference checksum mismatch")
    log_path = ROOT / "validation/reference_index.log"
    with log_path.open("w") as log:
        subprocess.run([
            str(ROOT / "bin/diamond"), "makedb", "--in", str(destination),
            "--db", str(ROOT / "references/phagescan_277014"), "--threads", "2",
        ], check=True, stdout=log, stderr=subprocess.STDOUT, timeout=180)
    seq_counts = Counter(peptides.values())
    smoke_target = next(key for key, seq in peptides.items() if seq_counts[seq] == 1)
    return {
        "source": str(source), "source_sha256": source_hash,
        "working_copy": str(destination), "peptides": len(peptides), "amino_acids": letters,
        "design_archive": str(archive), "design_archive_sha256": sha256(archive),
        "design_records": len(archive_ids), "exact_id_and_translation_matches": len(matched),
        "index": str(ROOT / "references/phagescan_277014.dmnd"),
        "index_sha256": sha256(ROOT / "references/phagescan_277014.dmnd"),
        "smoke_test_target": smoke_target,
    }


if __name__ == "__main__":
    controls = inventory_controls()
    ip = inventory_ip()
    reference = prepare_reference()
    for field in ["metagenome_counts", "metagenome_tpm", "paired_taxonomy", "peptide_to_cds_alignments"]:
        if not Path(CONFIG[field]).is_file():
            raise FileNotFoundError(CONFIG[field])
    report = {
        "prepared_at_utc": datetime.now(timezone.utc).isoformat(),
        "controls": len(controls), "control_batches": dict(Counter(x["batch"] for x in controls)),
        "ip_libraries": len(ip), "participants": len({x["participant_id"] for x in ip}),
        "reference": reference,
        "real_read_alignment_started": False,
        "limits": [
            "Control sequence runs are distinct from the cohort IP run; batch matching is not established.",
            "Raw-control first-record metadata and pairing were checked; full FASTQ QC has not been performed.",
            "Input-library controls are not beads-only controls or metagenomic extraction blanks.",
        ],
    }
    (ROOT / "manifests/preparation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in {"reference", "limits"}}, indent=2))
    print(f"Reference verified and indexed: {reference['peptides']} peptides")
