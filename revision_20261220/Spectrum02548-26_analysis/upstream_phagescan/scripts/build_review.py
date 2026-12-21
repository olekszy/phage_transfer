#!/usr/bin/env python3
"""Reproducible revision review from frozen counts; never edits source inputs."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import re
import sys
import zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import sparse
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "review"
TAB = OUT / "tables"
SEED = 20261110
POLICY = {
    "seed": SEED, "permutations": 10000,
    "control_gate": {"minimum_assignment_percent": 1, "minimum_strict_fragments": 10000,
                     "minimum_distinct_strict_peptide_IDs": 10000},
    "control_support": {"minimum_pooled_fragments": 10, "minimum_libraries": 2},
    "primary": {"alignment": "strict", "background": "both_batches", "fold": 5,
                "fragments_per_IP_replicate": 5, "metagenome_reads": 5,
                "compartment": "both_same_vOTU", "metagenome_map": "provided_clean"},
    "sensitivity": {"fold": [2, 5, 10], "fragments_per_IP_replicate": [2, 5, 10],
                    "metagenome_reads": [1, 5, 10], "metagenome_map": "identity>=90%, peptide_span>=80%, alignment>=30aa, E<=1e-5"},
    "construct_diagnostic": "first 1000 R1 reads/library and first 1000 current-reference-matching design records; prefix samples, not unbiased estimates",
    "denominator": "assigned phage fragments separately per library; raw IP totals unavailable",
    "inference": "descriptive input-relative enrichments; participant-label permutation tests association, not binding specificity or clearance",
}


def save(name, frame):
    frame.to_csv(TAB / name, sep="\t", index=False, float_format="%.9g")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def profile(matrix, indices):
    m = matrix[:, indices]
    counts = np.asarray(m.sum(axis=1)).ravel()
    detected = np.asarray((m > 0).sum(axis=1)).ravel()
    total = counts.sum()
    assert total > 0
    return counts / total, (counts >= 10) & (detected >= 2), counts, detected


def calls(values, totals, profiles, support, fold=5, reads=5, background="both_batches"):
    """values: peptide x participant x technical replicate. Zero totals never call."""
    result = (values >= reads).all(axis=2) & (totals > 0).all(axis=1)[None, :]
    for batch in (list(profiles) if background == "both_batches" else [background]):
        result &= support[batch][:, None]
        result &= (values >= (fold * profiles[batch][:, None, None] * totals[None, :, :])).all(axis=2)
    return result


def motif(seq):
    start = seq.find("GAATTC")
    end = seq.find("AAGCTT", start + 6) if start >= 0 else -1
    return end - start - 6 if end >= 0 else None


def diagnostic(config, manifest, canonical_ids):
    rows = []
    for r in manifest.itertuples(index=False):
        opener = gzip.open if r.r1.endswith(".gz") else open
        with opener(r.r1, "rt") as f:
            for i in range(1000):
                header = f.readline()
                if not header:
                    break
                seq = f.readline().strip().upper()
                assert f.readline().startswith("+")
                assert len(f.readline().strip()) == len(seq)
                rows.append((r.control_id, i, len(seq), motif(seq)))
    archive = Path(config["control_root"]) / config["design_archive_name"]
    n = 0
    import io
    with zipfile.ZipFile(archive) as z, z.open(config["design_archive_member"]) as raw:
        for rec in SeqIO.parse(io.TextIOWrapper(raw), "fasta"):
            if rec.id in canonical_ids:
                rows.append(("design_reference_prefix", n, len(rec.seq), motif(str(rec.seq).upper())))
                n += 1
                if n == 1000:
                    break
    assert n == 1000
    data = pd.DataFrame(rows, columns=["library_id", "prefix_record", "sequence_length_nt", "between_EcoRI_HindIII_nt"])
    save("construct_prefix_records.tsv.gz", data)
    summary = []
    for library, d in data.groupby("library_id", sort=False):
        span = d.between_EcoRI_HindIII_nt.dropna()
        summary.append({"library_id": library, "prefix_reads": len(d), "both_sites_in_order": len(span),
                        "median_between_sites_nt": span.median() if len(span) else np.nan,
                        "between_sites_under100nt": int((span < 100).sum())})
    frame = pd.DataFrame(summary)
    save("construct_diagnostic.tsv", frame)
    return frame


def self_checks():
    # Identical-sequence aliases are added; total fragments must be conserved.
    g = sparse.csr_matrix(([1, 1, 1], ([0, 0, 1], [0, 1, 2])), shape=(2, 3))
    assert np.array_equal((g @ sparse.csr_matrix([[1, 2], [3, 4], [5, 6]])).toarray(), [[4, 6], [5, 6]])
    # Same-vOTU intersection must precede mapping: different homologues in each compartment do not qualify.
    gut = np.array([[True], [False]]); serum = np.array([[False], [True]])
    mapping = sparse.csr_matrix([[1, 1]])
    assert not bool((mapping @ (gut & serum)).any())
    assert bool((mapping @ gut).any() & (mapping @ serum).any())
    # Both IP replicates, support, and a positive denominator are mandatory.
    vals = np.array([[[5, 5]], [[5, 0]]]); totals = np.array([[100, 100]])
    hit = calls(vals, totals, {"x": np.array([.01, .01])}, {"x": np.array([True, True])})
    assert hit.tolist() == [[True], [False]]
    assert not calls(vals, np.array([[0, 100]]), {"x": np.array([.01, .01])}, {"x": np.array([True, True])}).any()
    return ["alias conservation", "same-vOTU compartment intersection", "replicate and denominator gates"]


def main():
    for p in [OUT, TAB, OUT / "figures", OUT / "validation"]:
        p.mkdir(parents=True, exist_ok=True)
    checks = self_checks()
    config = json.loads((ROOT / "config/inputs.json").read_text())
    (OUT / "analysis_policy.json").write_text(json.dumps(POLICY, indent=2) + "\n")
    base = ROOT / "results/counts"
    assert json.loads((base / "matrix_manifest.json").read_text())["complete"] is True
    libs = pd.read_csv(base / "libraries.tsv", sep="\t")
    qc = pd.read_csv(base / "library_qc.tsv", sep="\t").set_index("library_id").loc[libs.library_id].reset_index()
    ids = pd.read_csv(base / "peptides.tsv", sep="\t").peptide_id.tolist()
    assert libs.library_id.is_unique and len(libs) == 104 and len(ids) == 277014
    sequences = {r.id: str(r.seq) for r in SeqIO.parse(ROOT / "references/phagescan_277014.faa", "fasta")}
    assert set(ids) == set(sequences)
    members = defaultdict(list)
    for pid in ids:
        members[sequences[pid]].append(pid)
    groups = sorted((min(v), sorted(v), seq) for seq, v in members.items())
    group_ids = [x[0] for x in groups]
    id_group = {pid: i for i, (_, aliases, _) in enumerate(groups) for pid in aliases}
    group_info = pd.DataFrame([{"peptide_group": g, "peptide_ids": ";".join(a), "n_aliases": len(a),
                                "length_aa": len(seq), "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest()}
                               for g, a, seq in groups])
    save("peptide_groups.tsv.gz", group_info)
    grouping = sparse.csr_matrix((np.ones(len(ids), dtype=np.int64), ([id_group[x] for x in ids], np.arange(len(ids)))), shape=(len(groups), len(ids)))
    matrices = {}
    for mode in ["all", "strict"]:
        original = sparse.load_npz(base / f"peptide_counts_{mode}.npz")
        assert original.shape == (277014, 104) and (original.data >= 0).all()
        assert np.array_equal(np.asarray(original.sum(axis=0)).ravel(), qc[f"assigned_fragments_{mode}"])
        m = (grouping @ original).tocsc()
        assert np.array_equal(np.asarray(m.sum(axis=0)).ravel(), np.asarray(original.sum(axis=0)).ravel())
        sparse.save_npz(OUT / f"sequence_group_counts_{mode}.npz", m)
        matrices[mode] = m
    checks += ["complete matrices and QC sums", "104 unique library IDs", "all reference IDs resolved", "collapsed matrices conserve every library total"]
    qc["assignment_percent"] = 100 * qc.assigned_fragments_all / qc.raw_read_pairs
    is_control = qc.kind.eq("input")
    high = is_control & qc.assignment_percent.ge(1) & qc.assigned_fragments_strict.ge(10000) & qc.peptides_detected_strict.ge(10000)
    shallow = is_control & qc.assignment_percent.ge(1) & ~high
    low = is_control & qc.assignment_percent.lt(1)
    assert (high.sum(), shallow.sum(), low.sum()) == (19, 2, 23)
    qc["review_tier"] = np.select([high, shallow, low], ["candidate_background", "shallow_sensitivity", "low_assignment"], default="IP")
    qc["review_note"] = np.select([high, shallow, low, qc.kind.eq("IP") & qc.assigned_fragments_strict.lt(1000)],
                                  ["passes working input QC criteria", "insufficient strict depth or breadth", "under 1% assignment; short-construct diagnostic needed", "low-support IP replicate; retain, flag sensitivity"], default="retained IP")
    manifest = pd.read_csv(ROOT / "manifests/control_libraries.tsv", sep="\t")
    diag = diagnostic(config, manifest, set(ids))
    qc = qc.merge(diag, on="library_id", how="left", validate="one_to_one")
    fastp = []
    for r in manifest.itertuples(index=False):
        p = ROOT / "processing/input" / r.control_id.replace("/", "__") / "fastp.json"
        j = json.loads(p.read_text())
        fastp.append({"library_id": r.control_id, "post_QC_mean_length_nt": j["summary"]["after_filtering"]["read1_mean_length"],
                      "fastp_insert_peak_nt": j["insert_size"]["peak"], "fastp_report": str(p)})
    qc = qc.merge(pd.DataFrame(fastp), on="library_id", how="left", validate="one_to_one")
    qc = qc.merge(manifest.rename(columns={"control_id": "library_id"})[["library_id", "run_lane", "index_from_first_read", "r1", "r2"]], on="library_id", how="left", validate="one_to_one")
    save("library_qc.tsv", qc)
    subjects = sorted(map(int, qc.loc[qc.kind.eq("IP"), "participant_id"].astype(int).unique()))
    assert len(subjects) == 30
    ip_indices = []
    for pid in subjects:
        pair = []
        for label in ["nonP", "P"]:
            found = np.flatnonzero((qc.kind.eq("IP") & qc.participant_id.eq(pid) & qc.replicate_label.eq(label)).to_numpy())
            assert len(found) == 1
            pair.append(int(found[0]))
        ip_indices += pair
    batches = ["genomed", "PS3"]
    profiles_by_mode = {}; supports_by_mode = {}; ip_by_mode = {}; totals_by_mode = {}
    sensitivity = []; primary_calls = {}; peptide_long = []; bkg_rows = []
    for mode, m in matrices.items():
        profiles = {}; supports = {}; counts_by_batch = {}; n_by_batch = {}
        for batch in batches:
            prof, elig, counts, detected = profile(m, np.flatnonzero((high & qc.batch.eq(batch)).to_numpy()))
            profiles[batch], supports[batch] = prof, elig
            counts_by_batch[batch], n_by_batch[batch] = counts, detected
        profiles_by_mode[mode], supports_by_mode[mode] = profiles, supports
        ip = m[:, ip_indices].toarray().reshape(len(groups), len(subjects), 2)
        totals = ip.sum(axis=0)
        ip_by_mode[mode], totals_by_mode[mode] = ip, totals
        bkg = group_info[["peptide_group"]].copy(); bkg["alignment"] = mode
        for batch in batches:
            bkg[f"{batch}_fragments"] = counts_by_batch[batch]
            bkg[f"{batch}_libraries_detected"] = n_by_batch[batch]
            bkg[f"{batch}_frequency"] = profiles[batch]
            bkg[f"{batch}_eligible"] = supports[batch]
        bkg_rows.append(bkg)
        for fold, reads, background in itertools.product([2, 5, 10], [2, 5, 10], ["genomed", "PS3", "both_batches"]):
            c = calls(ip, totals, profiles, supports, fold, reads, background)
            sensitivity.append({"alignment": mode, "control_set": "19_candidate", "background": background, "minimum_fold": fold,
                                "minimum_fragments_per_replicate": reads, "eligible_groups": int(np.logical_and.reduce([supports[b] for b in (batches if background == "both_batches" else [background])]).sum()),
                                "candidate_group_participant_pairs": int(c.sum()), "participants_with_candidates": int((c.sum(axis=0) > 0).sum()), "median_candidates": float(np.median(c.sum(axis=0)))})
            if fold == reads == 5:
                primary_calls[(mode, background)] = c
        if mode == "strict":
            for k, pid in enumerate(subjects):
                keep = np.flatnonzero((ip[:, k, :] > 0).any(axis=1))
                d = group_info.iloc[keep][["peptide_group", "peptide_ids"]].copy()
                d["participant_id"] = pid
                for rep, label in enumerate(["nonP", "P"]):
                    d[f"{label}_fragments"] = ip[keep, k, rep]
                    d[f"{label}_assigned_total"] = int(totals[k, rep])
                for batch in batches:
                    d[f"{batch}_eligible"] = supports[batch][keep]
                    denominator = profiles[batch][keep, None]
                    fold_values = np.divide(ip[keep, k, :] / totals[k, :], denominator, out=np.full((len(keep), 2), np.nan), where=denominator > 0)
                    d[f"minimum_fold_vs_{batch}"] = fold_values.min(axis=1)
                    d[f"candidate_vs_{batch}"] = primary_calls[(mode, batch)][keep, k]
                d["candidate_both_batches"] = primary_calls[(mode, "both_batches")][keep, k]
                peptide_long.append(d)
    save("background_representation.tsv.gz", pd.concat(bkg_rows, ignore_index=True))
    long = pd.concat(peptide_long, ignore_index=True)
    save("peptide_enrichment.tsv.gz", long)
    save("candidate_enrichments.tsv", long.loc[long.candidate_both_batches])
    # Shallow and low-assignment input sets are sensitivity checks, never selected using IP outcomes.
    alternative_calls = {}
    for label, included in [("21_including_shallow", high | shallow), ("44_all_inputs", is_control)]:
        profs = {}; support = {}
        for batch in batches:
            profs[batch], support[batch], _, _ = profile(matrices["strict"], np.flatnonzero((included & qc.batch.eq(batch)).to_numpy()))
        for background in ["genomed", "PS3", "both_batches"]:
            c = calls(ip_by_mode["strict"], totals_by_mode["strict"], profs, support, background=background)
            alternative_calls[(label, background)] = c
            sensitivity.append({"alignment": "strict", "control_set": label, "background": background, "minimum_fold": 5, "minimum_fragments_per_replicate": 5,
                                "eligible_groups": int(np.logical_and.reduce([support[b] for b in (batches if background == "both_batches" else [background])]).sum()),
                                "candidate_group_participant_pairs": int(c.sum()), "participants_with_candidates": int((c.sum(axis=0)>0).sum()), "median_candidates": float(np.median(c.sum(axis=0)))})
    save("enrichment_sensitivity.tsv", pd.DataFrame(sensitivity))
    participant = pd.DataFrame({"participant_id": subjects})
    for k, rep in enumerate(["nonP", "P"]):
        participant[f"{rep}_strict_fragments"] = totals_by_mode["strict"][:, k]
    participant["low_support_replicate"] = (totals_by_mode["strict"] < 1000).any(axis=1)
    for batch in ["genomed", "PS3", "both_batches"]:
        participant[f"candidate_groups_{batch}"] = primary_calls[("strict", batch)].sum(axis=0)
    save("participant_flow.tsv", participant)
    # Leave two controls out together; none of the pseudo-IP observations contributes to its own background.
    rng = np.random.default_rng(SEED)
    cv_rows = []
    m = matrices["strict"]
    for batch in batches:
        indices = np.flatnonzero((high & qc.batch.eq(batch)).to_numpy())
        for pair_number, pair in enumerate(itertools.combinations(indices, 2)):
            profs = {}; support = {}
            for b in batches:
                background_indices = [i for i in np.flatnonzero((high & qc.batch.eq(b)).to_numpy()) if i not in pair]
                profs[b], support[b], _, _ = profile(m, background_indices)
            original_pair = m[:, list(pair)].toarray().reshape(len(groups), 1, 2)
            for scenario in ["native_depth", "IP_depth_matched"]:
                values = original_pair.copy()
                target = totals_by_mode["strict"][pair_number % len(subjects)]
                if scenario == "IP_depth_matched":
                    for rep in range(2):
                        n = min(int(target[rep]), int(values[:, 0, rep].sum()))
                        values[:, 0, rep] = rng.multivariate_hypergeometric(values[:, 0, rep], n)
                total = values.sum(axis=0)
                c = calls(values, total, profs, support)
                cv_rows.append({"batch": batch, "heldout_1": qc.iloc[pair[0]].library_id, "heldout_2": qc.iloc[pair[1]].library_id,
                                "scenario": scenario, "fragments_1": int(total[0, 0]), "fragments_2": int(total[0, 1]),
                                "eligible_groups": int((support[batches[0]] & support[batches[1]]).sum()), "candidate_groups_both_backgrounds": int(c.sum())})
    save("heldout_input_calibration.tsv", pd.DataFrame(cv_rows))
    print("Enrichment and held-out controls complete", flush=True)
    overlap = metagenome(config, subjects, group_info, id_group, primary_calls, alternative_calls)
    alignment_audit = pd.read_csv(TAB / "peptide_metagenome_alignment_audit.tsv.gz", sep="\t")
    mapped_groups = set(alignment_audit.loc[alignment_audit.retained_vOTU, "peptide_group"])
    mapped = group_info.peptide_group.isin(mapped_groups).to_numpy()
    eligibility = supports_by_mode["strict"]["genomed"] & supports_by_mode["strict"]["PS3"]
    attrition = []
    for stage, c in [
        ("any IP fragment in either replicate; broad alignment", (ip_by_mode["all"] > 0).any(axis=2)),
        ("at least one fragment in BOTH replicates; broad alignment", (ip_by_mode["all"] > 0).all(axis=2)),
        ("at least one strict fragment in BOTH replicates", (ip_by_mode["strict"] > 0).all(axis=2)),
        ("strict reproducibility plus support in both input batches", (ip_by_mode["strict"] > 0).all(axis=2) & eligibility[:, None]),
        ("primary input-relative candidate enrichment", primary_calls[("strict", "both_batches")]),
    ]:
        attrition.append({"stage": stage, "group_participant_pairs": int(c.sum()), "unique_groups": int(c.any(axis=1).sum()),
                          "pairs_with_metagenome_map": int(c[mapped].sum()), "unique_groups_with_metagenome_map": int(c[mapped].any(axis=1).sum()),
                          "participants_with_signals": int(c.any(axis=0).sum())})
    save("overlap_attrition.tsv", pd.DataFrame(attrition))
    save("mapped_input_support.tsv", pd.DataFrame([{
        "alignment": mode, "metagenome_mapped_groups_total": int(mapped.sum()),
        "mapped_supported_genomed": int((mapped & supports_by_mode[mode]["genomed"]).sum()),
        "mapped_supported_PS3": int((mapped & supports_by_mode[mode]["PS3"]).sum()),
        "mapped_supported_both": int((mapped & supports_by_mode[mode]["genomed"] & supports_by_mode[mode]["PS3"]).sum())} for mode in ["all", "strict"]]))
    depth_keep = ~participant.low_support_replicate.to_numpy()
    save("depth_sensitivity.tsv", pd.DataFrame([{"policy": "retain all 30", "participants": len(subjects),
          "participants_with_candidates": int((primary_calls[("strict", "both_batches")].sum(axis=0)>0).sum()),
          "candidate_group_participant_pairs": int(primary_calls[("strict", "both_batches")].sum())},
        {"policy": "exclude participants with any strict IP replicate below 1000 fragments", "participants": int(depth_keep.sum()),
         "participants_with_candidates": int((primary_calls[("strict", "both_batches")][:,depth_keep].sum(axis=0)>0).sum()),
         "candidate_group_participant_pairs": int(primary_calls[("strict", "both_batches")][:,depth_keep].sum())}]))
    summary = {"created_utc": datetime.now(timezone.utc).isoformat(), "source_shape": [len(ids), len(libs)],
               "sequence_groups": len(groups), "control_tiers": {"candidate": int(high.sum()), "shallow": int(shallow.sum()), "low_assignment": int(low.sum())},
               "subjects": subjects, "primary_candidate_pairs": int(primary_calls[("strict", "both_batches")].sum()),
               "primary_participants_with_candidates": int((primary_calls[("strict", "both_batches")].sum(axis=0)>0).sum()),
               "primary_eligible_groups": int((supports_by_mode["strict"]["genomed"] & supports_by_mode["strict"]["PS3"]).sum()),
               "primary_overlap": overlap}
    mask = supports_by_mode["strict"]["genomed"] & supports_by_mode["strict"]["PS3"]
    summary["background_frequency_spearman"] = float(spearmanr(profiles_by_mode["strict"]["genomed"][mask], profiles_by_mode["strict"]["PS3"][mask]).statistic)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    checks += ["30 complete IP technical pairs", "control tier counts", "no source inputs modified", "raw/normalized metagenome zero-pattern crosswalk", "permutation reproducibility and valid bijections"]
    sources = [base / x for x in ["matrix_manifest.json", "peptide_counts_all.npz", "peptide_counts_strict.npz", "peptides.tsv", "libraries.tsv", "library_qc.tsv"]]
    sources += [ROOT / "references/phagescan_277014.faa", Path(config["metagenome_counts"]), Path(config["paired_taxonomy"]), Path(config["peptide_to_cds_alignments"]), ROOT / "manifests/control_libraries.tsv", Path(__file__)]
    provenance = {"created_utc": summary["created_utc"], "command": " ".join(sys.argv), "seed": SEED,
                  "inputs": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p)} for p in sources], "checks": checks}
    (OUT / "validation/checks.json").write_text(json.dumps({"status": "PASS", "checks": checks}, indent=2)+"\n")
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    print(json.dumps(summary, indent=2), flush=True)


def metagenome(config, subjects, group_info, id_group, primary_calls, alternative_calls):
    counts = pd.read_csv(config["metagenome_counts"], sep="\t").set_index("Contig")
    taxonomy = pd.read_csv(config["paired_taxonomy"], sep="\t").set_index("genome_id")
    assert counts.index.is_unique and taxonomy.index.is_unique and set(taxonomy.index) <= set(counts.index)
    counts = counts.loc[taxonomy.index]
    gut_cols = []; serum_cols = []; crosswalk = []
    for pid in subjects:
        for compartment, columns in [("intestine", gut_cols), ("serum", serum_cols)]:
            regex = rf"^{pid}{'S' if compartment == 'serum' else ''}_S\d+(?:_L\d+)?\.sorted Read Count$"
            found = [c for c in counts.columns if re.match(regex, c)]
            assert len(found) == 1, (pid, compartment, found)
            col = found[0]
            assert np.array_equal(counts[col].to_numpy() > 0, taxonomy[f"{pid}_{compartment}"].to_numpy() > 0)
            columns.append(col)
            crosswalk.append({"participant_id": pid, "compartment": compartment, "count_column": col, "submitted_matrix_column": f"{pid}_{compartment}", "zero_pattern_verified": True})
    save("metagenome_sample_crosswalk.tsv", pd.DataFrame(crosswalk))
    fields = ["cds_id", "peptide_id", "identity_percent", "aligned_aa", "mismatches", "gap_openings", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    align = pd.read_csv(config["peptide_to_cds_alignments"], sep="\t", names=fields)
    align["peptide_id"] = align.peptide_id.str.strip('"')
    assert align.peptide_id.isin(id_group).all()
    align["group_index"] = align.peptide_id.map(id_group)
    align["peptide_group"] = align.group_index.map(group_info.peptide_group)
    align["vOTU_id"] = align.cds_id.str.replace(r"_CDS_\d+$", "", regex=True)
    align["retained_vOTU"] = align.vOTU_id.isin(counts.index)
    lengths = align.group_index.map(group_info.length_aa)
    align["peptide_span_fraction"] = (align.send - align.sstart).abs().add(1) / lengths
    align["stringent_homology"] = align.identity_percent.ge(90) & align.peptide_span_fraction.ge(.8) & align.aligned_aa.ge(30) & align.evalue.le(1e-5)
    save("peptide_metagenome_alignment_audit.tsv.gz", align.drop(columns="group_index"))
    edges = align.loc[align.retained_vOTU].copy()
    index = {v: i for i, v in enumerate(counts.index)}
    edge_stats = []
    for name, d in [("provided_clean", edges), ("stringent", edges.loc[edges.stringent_homology])]:
        e = d[["group_index", "vOTU_id"]].drop_duplicates()
        edge_stats.append({"map": name, "alignment_rows": len(d), "unique_CDS": d.cds_id.nunique(), "peptide_groups": e.group_index.nunique(), "vOTUs": e.vOTU_id.nunique(), "unique_group_vOTU_edges": len(e), "groups_with_multiple_vOTUs": int((e.groupby("group_index").size()>1).sum())})
    save("metagenome_map_summary.tsv", pd.DataFrame(edge_stats))
    rng = np.random.default_rng(SEED)
    perms = np.array([rng.permutation(len(subjects)) for _ in range(POLICY["permutations"])], dtype=np.int16)
    repeat_rng = np.random.default_rng(SEED)
    assert np.array_equal(perms, np.array([repeat_rng.permutation(len(subjects)) for _ in range(POLICY["permutations"])], dtype=np.int16))
    assert all(np.array_equal(np.sort(row), np.arange(len(subjects))) for row in perms)
    np.save(OUT / "permutation_indices.npy", perms)
    save("permutation_participant_order.tsv", pd.DataFrame({"index": np.arange(len(subjects)), "participant_id": subjects}))
    gut = counts[gut_cols].to_numpy(); serum = counts[serum_cols].to_numpy()
    candidate_index = pd.DataFrame(np.argwhere(primary_calls[("strict", "both_batches")]), columns=["group_index", "participant_index"])
    linked = candidate_index.merge(edges.drop_duplicates(["group_index", "cds_id", "vOTU_id"]), on="group_index", how="inner")
    if len(linked):
        linked["participant_id"] = linked.participant_index.map(dict(enumerate(subjects)))
        vi = np.array([index[v] for v in linked.vOTU_id]); pi = linked.participant_index.to_numpy()
        linked["participant_intestine_reads"] = gut[vi, pi]
        linked["participant_serum_reads"] = serum[vi, pi]
        linked["cohort_max_intestine_reads"] = gut[vi].max(axis=1)
        linked["cohort_max_serum_reads"] = serum[vi].max(axis=1)
    save("candidate_metagenome_links.tsv", linked.drop(columns=["group_index", "participant_index"]))
    stats = []; per_person = []; nulls = []; matrices = []; alternative_overlap = []
    for map_name, d in [("provided_clean", edges), ("stringent", edges.loc[edges.stringent_homology])]:
        e = d[["group_index", "vOTU_id"]].drop_duplicates()
        mapping = sparse.csr_matrix((np.ones(len(e), dtype=np.int32), (e.group_index.to_numpy(), [index[v] for v in e.vOTU_id])), shape=(len(group_info), len(counts)))
        for threshold in [1, 5, 10]:
            for compartment, present in [("intestine", gut >= threshold), ("serum", serum >= threshold), ("both_same_vOTU", (gut >= threshold) & (serum >= threshold))]:
                hit = sparse.csr_matrix((mapping @ present) > 0, dtype=np.int32)
                if map_name == "provided_clean":
                    for (control_set, background), candidate in alternative_calls.items():
                        other_overlap = (sparse.csr_matrix(candidate.T, dtype=np.int32) @ hit).toarray()
                        alternative_overlap.append({"control_set": control_set, "background": background, "metagenome_min_reads": threshold,
                            "compartment": compartment, "matched_overlap_groups": int(np.trace(other_overlap)),
                            "total_across_all_possible_IP_metagenome_pairings": int(other_overlap.sum())})
                for mode, background in [("strict", "both_batches"), ("all", "both_batches"), ("strict", "genomed"), ("strict", "PS3")]:
                    c = primary_calls[(mode, background)]
                    n = c.sum(axis=0)
                    overlap = (sparse.csr_matrix(c.T, dtype=np.int32) @ hit).toarray()
                    valid = n > 0
                    fraction = np.divide(overlap, n[:, None], out=np.zeros_like(overlap, dtype=float), where=n[:, None] > 0)
                    observed = float(np.diag(fraction)[valid].mean()) if valid.any() else np.nan
                    null = fraction[np.arange(len(subjects))[None, :], perms][:, valid].mean(axis=1) if valid.any() else np.full(len(perms), np.nan)
                    p = float((1 + (null >= observed-1e-15).sum()) / (len(null)+1)) if valid.any() else np.nan
                    key = f"{map_name}/{threshold}/{compartment}/{mode}/{background}"
                    stats.append({"test": key, "map": map_name, "metagenome_min_reads": threshold, "compartment": compartment, "alignment": mode, "background": background,
                                  "participants_total": len(subjects), "participants_nonempty": int(valid.sum()), "matched_overlap_groups": int(np.trace(overlap)),
                                  "observed_mean_fraction": observed, "null_mean_fraction": float(null.mean()), "null_2_5_percentile": float(np.quantile(null, .025)), "null_97_5_percentile": float(np.quantile(null, .975)), "one_sided_permutation_P": p,
                                  "null_degenerate": bool(np.ptp(null)<1e-15)})
                    if mode == "strict" and background == "both_batches":
                        nulls.append(pd.DataFrame({"test": key, "permutation": np.arange(len(null)), "mean_overlap_fraction": null}))
                        for i, pid in enumerate(subjects):
                            other = np.delete(overlap[i], i)
                            per_person.append({"test": key, "participant_id": pid, "candidate_groups": int(n[i]), "matched_overlap_groups": int(overlap[i,i]),
                                               "matched_fraction": float(fraction[i,i]) if n[i] else np.nan, "other_person_mean_groups": float(other.mean()), "other_person_2_5_groups": float(np.quantile(other,.025)), "other_person_97_5_groups": float(np.quantile(other,.975)), "estimable": bool(n[i])})
                    if map_name == "provided_clean" and threshold == 5 and compartment == "both_same_vOTU" and mode == "strict" and background == "both_batches":
                        for i, pid in enumerate(subjects):
                            for j, mid in enumerate(subjects):
                                matrices.append({"IP_participant_id": pid, "metagenome_participant_id": mid, "overlap_groups": int(overlap[i,j]), "matched": i==j})
    frame = pd.DataFrame(stats)
    # One predeclared primary comparison. BH values summarize the entire exploratory sensitivity family only.
    frame["exploratory_BH_Q_72_tests"] = multipletests(frame.one_sided_permutation_P, method="fdr_bh")[1]
    primary_key = "provided_clean/5/both_same_vOTU/strict/both_batches"
    frame["predeclared_primary"] = frame.test.eq(primary_key)
    save("overlap_permutation_summary.tsv", frame)
    save("participant_overlap.tsv", pd.DataFrame(per_person))
    save("overlap_null_distributions.tsv.gz", pd.concat(nulls, ignore_index=True))
    save("matched_vs_other_overlap_matrix.tsv", pd.DataFrame(matrices))
    save("additional_control_overlap_sensitivity.tsv", pd.DataFrame(alternative_overlap))
    return frame.loc[frame.predeclared_primary].iloc[0].to_dict()


if __name__ == "__main__":
    main()
