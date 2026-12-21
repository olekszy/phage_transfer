#!/usr/bin/env python3
"""Independent set-based overlap checks and artifact integrity validation."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.sparse import load_npz

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "review"
TAB = OUT / "tables"


def read(name):
    return pd.read_csv(TAB / name, sep="\t")


def main():
    checks = []
    provenance = json.loads((OUT / "provenance.json").read_text())
    for record in provenance["inputs"] + provenance.get("supporting_scripts", []):
        assert hashlib.sha256(Path(record["path"]).read_bytes()).hexdigest() == record["sha256"], record["path"]
    checks.append("all recorded input hashes still match")
    groups = read("peptide_groups.tsv.gz")
    aliases = [a for field in groups.peptide_ids for a in field.split(";")]
    assert len(groups) == 277011 and len(aliases) == len(set(aliases)) == 277014
    for mode in ["all", "strict"]:
        a = load_npz(ROOT / f"results/counts/peptide_counts_{mode}.npz")
        g = load_npz(OUT / f"sequence_group_counts_{mode}.npz")
        assert g.shape == (277011,104)
        assert np.array_equal(np.asarray(a.sum(axis=0)), np.asarray(g.sum(axis=0)))
    checks.append("alias uniqueness and exact fragment conservation")
    background = read("background_representation.tsv.gz")
    for _, d in background.groupby("alignment"):
        for batch in ["genomed", "PS3"]:
            assert abs(d[f"{batch}_frequency"].sum()-1) < 1e-7
    c = read("candidate_enrichments.tsv")
    assert len(c) == 461 and c.peptide_group.nunique() == 264 and c.participant_id.nunique() == 29
    assert c.candidate_both_batches.all() and (c[["nonP_fragments","P_fragments"]] >= 5).all().all()
    assert c.genomed_eligible.all() and c.PS3_eligible.all()
    assert (c[["minimum_fold_vs_genomed","minimum_fold_vs_PS3"]] >= 5-1e-8).all().all()
    profile = background[background.alignment.eq("strict")].set_index("peptide_group")
    for batch in ["genomed", "PS3"]:
        freq = profile.loc[c.peptide_group, f"{batch}_frequency"].to_numpy()
        expected = np.minimum(c.nonP_fragments / c.nonP_assigned_total, c.P_fragments / c.P_assigned_total) / freq
        assert np.allclose(expected, c[f"minimum_fold_vs_{batch}"], rtol=1e-7)
    checks.append("candidate gates and independently recalculated fold enrichments")
    config = json.loads((ROOT / "config/inputs.json").read_text())
    raw = pd.read_csv(config["metagenome_counts"], sep="\t").set_index("Contig")
    cross = read("metagenome_sample_crosswalk.tsv")
    links = read("peptide_metagenome_alignment_audit.tsv.gz")
    links = links[links.retained_vOTU][["peptide_group", "vOTU_id"]].drop_duplicates()
    order = read("permutation_participant_order.tsv").participant_id.tolist()
    sets = {}
    for pid in order:
        cols = cross[cross.participant_id.eq(pid)].set_index("compartment").count_column
        positive = set(raw.index[(raw[cols["intestine"]] >= 5) & (raw[cols["serum"]] >= 5)])
        sets[pid] = set(links.loc[links.vOTU_id.isin(positive), "peptide_group"])
    repertoires = {pid: set(c.loc[c.participant_id.eq(pid), "peptide_group"]) for pid in order}
    matrix = np.array([[len(repertoires[ip] & sets[meta]) for meta in order] for ip in order])
    saved = read("matched_vs_other_overlap_matrix.tsv").pivot(index="IP_participant_id",columns="metagenome_participant_id",values="overlap_groups").loc[order,order].to_numpy()
    assert np.array_equal(matrix, saved)
    checks.append("all 900 IP-metagenome overlaps reproduced with independent Python sets")
    n = np.array([len(repertoires[p]) for p in order]); valid = n > 0
    fractions = np.divide(matrix,n[:,None],out=np.zeros(matrix.shape),where=n[:,None]>0)
    permutations = np.load(OUT / "permutation_indices.npy")
    rng = np.random.default_rng(20261110)
    assert np.array_equal(permutations,np.array([rng.permutation(30) for _ in range(10000)]))
    null = np.array([np.mean([fractions[i,p[i]] for i in range(30) if valid[i]]) for p in permutations])
    recorded = read("overlap_null_distributions.tsv.gz")
    recorded = recorded[recorded.test.eq("provided_clean/5/both_same_vOTU/strict/both_batches")]
    assert np.allclose(null,recorded.mean_overlap_fraction)
    primary = read("overlap_permutation_summary.tsv").query("predeclared_primary").iloc[0]
    observed = np.diag(fractions)[valid].mean()
    assert primary.observed_mean_fraction == observed
    assert primary.one_sided_permutation_P == (1+(null>=observed-1e-15).sum())/10001
    checks.append("saved permutation bank, primary statistic, null and P independently reproduced")
    cv = read("heldout_input_calibration.tsv")
    assert cv.groupby("scenario").size().to_dict() == {"IP_depth_matched":93,"native_depth":93}
    assert (cv.heldout_1 != cv.heldout_2).all()
    checks.append("complete held-out pair diagnostic")
    for record in json.loads((OUT / "artifact_manifest.json").read_text()):
        path = OUT / record["path"]
        assert path.stat().st_size == record["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
    checks.append("rendered artifact sizes and hashes")
    report = {"status":"PASS", "checks":checks}
    (OUT / "validation/independent_checks.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
