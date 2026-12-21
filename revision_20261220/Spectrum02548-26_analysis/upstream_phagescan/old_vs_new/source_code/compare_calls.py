#!/usr/bin/env python3
"""Compare archived and revised calls using only the bundled frozen inputs."""
from pathlib import Path
import hashlib
import json
import os
import platform
from datetime import datetime, timezone
from importlib.metadata import version

PACKAGE = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(PACKAGE / ".cache/matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import load_npz

SOURCE = PACKAGE / "source_files"
TABLES = PACKAGE / "tables"
FIGURES = PACKAGE / "figures"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(name, data):
    data.to_csv(TABLES / name, sep="\t", index=False, float_format="%.10g")


def main():
    for path in [TABLES, FIGURES]:
        path.mkdir(exist_ok=True)
    manifest = json.loads((PACKAGE / "source_manifest.json").read_text())
    for rec in manifest["files"]:
        assert sha(PACKAGE / rec["package_path"]) == rec["sha256"]
    workbook = SOURCE / "original/sample_specific_oligo_hits_EXCLUDED.xlsx"
    sheets = pd.read_excel(workbook, sheet_name=["presence_phagescan", "presence_gut", "presence_serum"], index_col=0)
    original = sheets["presence_phagescan"]
    original.columns = original.columns.astype(str)
    null = original.index.isna() | original.index.astype(str).str.strip().isin(["", "nan", "None"])
    artifact_calls = int(original.loc[null].to_numpy().sum())
    artifact_rows = int(null.sum())
    original = original.loc[~null]
    participants = sorted(map(int, original.columns))
    original = original[[str(p) for p in participants]]
    assert len(participants) == 30 and original.index.is_unique
    assert set(np.unique(original.to_numpy())) <= {0, 1}
    groups = pd.read_csv(SOURCE / "counts/peptide_groups.tsv.gz", sep="\t")
    lookup = {alias: i for i, aliases in enumerate(groups.peptide_ids) for alias in aliases.split(";")}
    assert original.index.isin(lookup).all(), "Unresolved old identifiers cannot be manufactured as zeros"
    gidx = np.array([lookup[x] for x in original.index])
    assert len(set(gidx)) == len(gidx), "Aliases in old workbook need explicit union before comparing"
    old_groups = groups.iloc[gidx].peptide_group.to_numpy()
    old_group_set = set(old_groups)
    sample_ids = [str(p) for p in participants]
    original_bool = original.to_numpy() > 0
    metagenome = {}
    for name, sheet in [("gut", "presence_gut"), ("serum", "presence_serum")]:
        d = sheets[sheet]; d.columns = d.columns.astype(str)
        metagenome[name] = d.loc[original.index, sample_ids].to_numpy() > 0
    metagenome["gut_OR_serum"] = metagenome["gut"] | metagenome["serum"]
    metagenome["gut_AND_serum_peptide"] = metagenome["gut"] & metagenome["serum"]
    libraries = pd.read_csv(SOURCE / "counts/libraries.tsv", sep="\t")
    ix = []
    for pid in participants:
        for label in ["nonP", "P"]:
            match = np.flatnonzero((libraries.participant_id.eq(pid) & libraries.replicate_label.eq(label)).to_numpy())
            assert len(match) == 1
            ix.append(int(match[0]))
    arrays = {}; totals = {}; matrices = {}
    for mode in ["all", "strict"]:
        matrices[mode] = load_npz(SOURCE / f"counts/sequence_group_counts_{mode}.npz")
        m = matrices[mode]
        assert m.shape == (277011,104) and (m.data >= 0).all()
        arrays[mode] = m[gidx][:, ix].toarray().reshape(len(original), 30, 2)
        totals[mode] = np.asarray(m[:, ix].sum(axis=0)).reshape(30, 2)
    backgrounds = pd.read_csv(SOURCE / "background/background_representation.tsv.gz", sep="\t")
    profiles = {}; eligible_by_mode = {}; background_by_mode = {}
    for mode in ["all", "strict"]:
        d = backgrounds[backgrounds.alignment.eq(mode)].set_index("peptide_group").loc[old_groups]
        background_by_mode[mode] = d
        profiles[mode] = {b: d[f"{b}_frequency"].to_numpy() for b in ["genomed", "PS3"]}
        eligible_by_mode[mode] = {b: d[f"{b}_eligible"].to_numpy() for b in ["genomed", "PS3"]}

    def call(mode="strict", fold=5, reads=5, batch="both_batches"):
        ok = (arrays[mode] >= reads).all(axis=2)
        for b in (["genomed", "PS3"] if batch == "both_batches" else [batch]):
            ok &= eligible_by_mode[mode][b][:,None]
            ok &= (arrays[mode] >= fold*profiles[mode][b][:,None,None]*totals[mode][None,:,:]).all(axis=2)
        return ok

    a = arrays["all"]; strict = arrays["strict"]
    eligible = eligible_by_mode["strict"]["genomed"] & eligible_by_mode["strict"]["PS3"]
    primary = call()
    fold_values = {}
    for batch in ["genomed", "PS3"]:
        denominator = profiles["strict"][batch][:,None,None]
        fold_values[batch] = np.divide(strict/totals["strict"][None,:,:], denominator,
            out=np.full(strict.shape,np.nan,dtype=float),where=denominator>0)
    passes_fold = np.logical_and.reduce([(fold_values[b]>=5).all(axis=2) for b in ["genomed","PS3"]])
    flags = {
        "any_broad_assignment": (a>0).any(axis=2),
        "both_broad_replicates": (a>0).all(axis=2),
        "both_strict_replicates": (strict>0).all(axis=2),
        "background_genomed_evaluable": np.broadcast_to(eligible_by_mode["strict"]["genomed"][:,None], original_bool.shape),
        "background_PS3_evaluable": np.broadcast_to(eligible_by_mode["strict"]["PS3"][:,None], original_bool.shape),
        "background_both_evaluable": np.broadcast_to(eligible[:,None], original_bool.shape),
        "both_strict_replicates_at_least5": (strict>=5).all(axis=2),
        "both_replicates_at_least5fold_each_background": passes_fold,
        "retained_primary_candidate": primary,
    }
    reason_order = [
        ("any_broad_assignment", "no_broad_assignment"),
        ("both_broad_replicates", "only_one_broad_replicate"),
        ("both_strict_replicates", "insufficient_strict_alignment_support"),
        ("background_both_evaluable", "background_not_evaluable"),
        ("both_strict_replicates_at_least5", "fewer_than5_strict_fragments_in_a_replicate"),
        ("both_replicates_at_least5fold_each_background", "below5fold_in_a_replicate_or_batch"),
    ]
    first_reason = np.select([~flags[k] for k,_ in reason_order], [r for _,r in reason_order], default="retained_primary_candidate")
    status = np.select([~flags["background_both_evaluable"], primary],
                       ["not_evaluable_input_background", "retained_candidate"], default="not_retained_revised_criteria")
    rr, cc = np.nonzero(original_bool)
    full = pd.DataFrame({"peptide_id_original": original.index.to_numpy()[rr], "peptide_group": old_groups[rr],
                         "participant_id": np.array(participants)[cc], "comparison_status": status[rr,cc],
                         "first_failed_rule_in_documented_order": first_reason[rr,cc]})
    for k, value in flags.items():
        full[k] = value[rr,cc]
    for mode in ["all", "strict"]:
        for rep, label in enumerate(["nonP", "P"]):
            full[f"{label}_{mode}_fragments"] = arrays[mode][rr,cc,rep]
    for batch in ["genomed", "PS3"]:
        for rep, label in enumerate(["nonP", "P"]):
            full[f"{label}_fold_vs_{batch}"] = fold_values[batch][rr,cc,rep]
    for key, value in metagenome.items():
        full[f"original_metagenome_{key}"] = value[rr,cc]
    save("original_call_flags.tsv", full)
    reason_counts = full.first_failed_rule_in_documented_order.value_counts()
    ordered = pd.DataFrame([{"first_failed_rule":r,"calls":int(reason_counts.get(r,0))}
                           for r in [r for _,r in reason_order]+["retained_primary_candidate"] if reason_counts.get(r,0)>0])
    save("ordered_filter_attrition.tsv", ordered)
    failure = pd.DataFrame([{"criterion": key, "pass": int((value & original_bool).sum()),
                             "fail": int((~value & original_bool).sum()), "note": "Flags overlap; do not add failures across rows"} for key,value in flags.items()])
    save("overlapping_criterion_flags.tsv", failure)
    artifact = pd.DataFrame([{"artifact": "blank_ID_positive_row", "rows": artifact_rows, "positive_participant_entries": artifact_calls,
                             "treatment": "exclude non-peptide identifier; retain original workbook unchanged"}])
    save("identifier_artifacts.tsv", artifact)
    existing = pd.read_csv(SOURCE / "background/candidate_enrichments.tsv",sep="\t")
    existing_keys = set(zip(existing.peptide_group,existing.participant_id.astype(int)))
    old_keys = set(zip(full.peptide_group, full.participant_id))
    common_primary_keys = {(old_groups[r],participants[c]) for r,c in zip(*np.nonzero(primary))}
    assert common_primary_keys == {k for k in existing_keys if k[0] in old_group_set}
    existing["in_original_workbook_peptide_universe"] = existing.peptide_group.isin(old_group_set)
    existing["original_positive_same_participant"] = [(g,int(p)) in old_keys for g,p in zip(existing.peptide_group,existing.participant_id)]
    existing["old_metagenome_presence_evaluable"] = existing.in_original_workbook_peptide_universe
    save("revised_candidates_original_status.tsv", existing)
    common_old = original_bool & eligible[:,None]
    transitions = {"positive_both": int((common_old & primary).sum()), "old_positive_revised_not_retained": int((common_old & ~primary).sum()),
                   "old_not_positive_revised_candidate": int((~original_bool & primary).sum()),
                   "not_positive_either": int((~original_bool & ~primary & eligible[:,None]).sum())}
    save("common_universe_transition.tsv",pd.DataFrame([{"state":k,"peptide_participant_entries":v} for k,v in transitions.items()]))
    participant_rows = []
    overlap_rows = []
    for j,pid in enumerate(participants):
        participant_rows.append({"participant_id":pid,"original_positive_calls":int(original_bool[:,j].sum()),
            "original_not_background_evaluable":int((original_bool[:,j] & ~eligible).sum()),
            "original_evaluable_not_retained":int((original_bool[:,j] & eligible & ~primary[:,j]).sum()),
            "original_retained_candidates":int((original_bool[:,j] & primary[:,j]).sum()),
            "revised_candidates_all_peptides":int(existing.participant_id.eq(pid).sum()),
            "revised_candidates_original_universe":int(primary[:,j].sum())})
        for endpoint, presence in metagenome.items():
            overlap_rows.append({"participant_id":pid, "endpoint":endpoint,
                "original_overlap_all_original_peptides":int((original_bool[:,j] & presence[:,j]).sum()),
                "original_overlap_common_evaluable_universe":int((common_old[:,j] & presence[:,j]).sum()),
                "revised_overlap_common_evaluable_universe":int((primary[:,j] & presence[:,j]).sum()),
                "note":"Original workbook metagenome calls held fixed. Peptide-level gut_AND_serum does not require the same vOTU."})
    participant_frame=pd.DataFrame(participant_rows);save("participant_comparison.tsv",participant_frame)
    save("fixed_endpoint_overlap_comparison.tsv",pd.DataFrame(overlap_rows))
    original_matches = full.loc[full.original_metagenome_gut_OR_serum].copy()
    save("original_overlap_calls_trace.tsv",original_matches)
    sensitivity=[]; sensitivity_links=[]
    grids={}
    for mode in ["all","strict"]:
        for batch in ["genomed","PS3","both_batches"]:
            scope=np.logical_and.reduce([eligible_by_mode[mode][b] for b in (["genomed","PS3"] if batch=="both_batches" else [batch])])
            for fold in [2,5,10]:
                for reads in [2,5,10]:
                    c=call(mode,fold,reads,batch)
                    grids[(mode,batch,fold,reads)]=c
                    for ri,ci in zip(*np.nonzero(c & metagenome["gut_OR_serum"])):
                        sensitivity_links.append({"alignment":mode,"background":batch,"minimum_fold":fold,"minimum_fragments_each_replicate":reads,
                            "peptide_group":old_groups[ri],"participant_id":participants[ci],"original_IP_positive":bool(original_bool[ri,ci]),
                            "original_gut_present":bool(metagenome["gut"][ri,ci]),"original_serum_present":bool(metagenome["serum"][ri,ci])})
                    sensitivity.append({"alignment":mode,"background":batch,"minimum_fold":fold,"minimum_fragments_each_replicate":reads,
                        "common_testable_peptide_groups":int(scope.sum()),"original_positives_in_common_scope":int((original_bool & scope[:,None]).sum()),
                        "revised_candidates_original_peptide_universe":int(c.sum()),"original_positives_retained":int((c & original_bool).sum()),
                        "original_evaluable_not_retained":int((original_bool & scope[:,None] & ~c).sum()),
                        "revised_gut_OR_serum_overlap_using_original_metagenome_calls":int((c & metagenome["gut_OR_serum"]).sum())})
    save("definition_sensitivity.tsv",pd.DataFrame(sensitivity))
    save("sensitivity_overlap_calls.tsv",pd.DataFrame(sensitivity_links))
    upstream=pd.read_csv(SOURCE/"original/sum_table.csv")
    save("baseline_source_diagnostic.tsv",pd.DataFrame([
        {"source":"Workbook presence_phagescan, valid IDs", "peptide_rows":len(original),"positive_entries":int(original_bool.sum()),"role":"submitted individual-level baseline"},
        {"source":"sum_table.csv", "peptide_rows":len(upstream),"positive_entries":int((upstream.iloc[:,1:]>0).to_numpy().sum()),"role":"upstream intermediate, not the submitted workbook baseline"}]))
    assert sum(transitions.values()) == int(eligible.sum())*30
    assert (participant_frame.original_positive_calls == participant_frame.iloc[:,2:5].sum(axis=1)).all()
    assert flags["any_broad_assignment"][original_bool].all()
    retained_forward=np.logical_and.reduce([v for k,v in flags.items() if k!="retained_primary_candidate"])
    retained_reverse=np.logical_and.reduce(list(reversed([v for k,v in flags.items() if k!="retained_primary_candidate"])))
    assert np.array_equal(retained_forward,primary) and np.array_equal(retained_forward,retained_reverse)
    for mode in ["all","strict"]:
        for batch in ["genomed","PS3","both_batches"]:
            for reads in [2,5,10]:
                assert not (grids[(mode,batch,5,reads)] & ~grids[(mode,batch,2,reads)]).any()
                assert not (grids[(mode,batch,10,reads)] & ~grids[(mode,batch,5,reads)]).any()
            for fold in [2,5,10]:
                assert not (grids[(mode,batch,fold,5)] & ~grids[(mode,batch,fold,2)]).any()
                assert not (grids[(mode,batch,fold,10)] & ~grids[(mode,batch,fold,5)]).any()
    assert len(full)==4540 and len(original)==2488 and int(eligible.sum())==101
    assert (int(common_old.sum()),int(primary.sum()),len(common_primary_keys & old_keys))==(729,10,9)
    assert len(existing)==461 and original_matches.participant_id.nunique()==3
    for rec in manifest["files"]:
        assert sha(PACKAGE / rec["package_path"]) == rec["sha256"]
    validation={"status":"PASS","checks":["all 16 frozen input hashes unchanged", "all original nonblank peptide IDs resolved",
        "4540 original calls accounted for", "every original call has a current broad assignment", "per-participant outcomes reconcile",
        "common-universe 3030-cell contingency reconciles", "new calls reproduced from counts and match saved candidate table",
        "three original overlapping participants traced with endpoint fixed", "retention invariant to filter order",
        "fold/read grids monotonic", "source hashes unchanged after analysis"]}
    (PACKAGE/"validation.json").write_text(json.dumps(validation,indent=2)+"\n")
    summary={"created_utc":datetime.now(timezone.utc).isoformat(),"participants":30,"original_workbook_valid_peptide_groups":len(original),
        "original_positive_calls":len(full),"blank_ID_artifact_entries":artifact_calls,"background_unevaluable_original_calls":int((original_bool & ~eligible[:,None]).sum()),
        "common_testable_peptide_groups":int(eligible.sum()),"common_original_positive_calls":int(common_old.sum()),
        "common_revised_candidate_calls":int(primary.sum()),"original_calls_retained":len(common_primary_keys & old_keys),
        "revised_candidates_total":len(existing),"revised_candidates_outside_original_peptide_universe":int((~existing.in_original_workbook_peptide_universe).sum()),
        "original_overlap_call_entries":len(original_matches),"original_overlapping_participants":int(original_matches.participant_id.nunique()),
        "original_overlap_calls_background_evaluable":int(original_matches.background_both_evaluable.sum()),
        "original_overlap_calls_retained":int(original_matches.retained_primary_candidate.sum()),
        "largest_fixed_endpoint_overlap_in_sensitivity_grid":max(r["revised_gut_OR_serum_overlap_using_original_metagenome_calls"] for r in sensitivity),"transition":transitions}
    (PACKAGE/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    plot(participant_frame,transitions)
    write_report(summary,ordered,original_matches)
    (PACKAGE/"analysis_manifest.json").write_text(json.dumps({"script_sha256":sha(Path(__file__)),"python":platform.python_version(),
        "packages":{p:version(p) for p in ["numpy","pandas","scipy","matplotlib","openpyxl"]},
        "unit":"peptide sequence group by participant", "primary_rule":"strict alignment; >=5 fragments and >=5fold enrichment in EACH IP replicate against EACH input batch; >=10 input fragments across >=2 libraries per batch",
        "source_manifest_sha256":sha(PACKAGE/"source_manifest.json")},indent=2)+"\n")
    files=[]
    for path in sorted(PACKAGE.rglob("*")):
        if path.is_file() and ".cache" not in path.parts and path.name not in ["SHA256SUMS","run.log"]:
            files.append(f"{sha(path)}  {path.relative_to(PACKAGE)}")
    (PACKAGE/"SHA256SUMS").write_text("\n".join(files)+"\n")
    print(json.dumps(summary,indent=2))
    print("Validation: PASS")


def plot(data,transitions):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(1,2,figsize=(10,4.8),gridspec_kw={"width_ratios":[2,1]},constrained_layout=True)
    x=np.arange(len(data));bottom=np.zeros(len(data))
    for column,label,color in [("original_not_background_evaluable","Not evaluable: input background","#999999"),
        ("original_evaluable_not_retained","Evaluable; not retained","#E69F00"),("original_retained_candidates","Retained candidate","#0072B2")]:
        axes[0].bar(x,data[column],bottom=bottom,color=color,label=label,width=.8)
        bottom+=data[column].to_numpy()
    axes[0].set(xticks=x,xticklabels=data.participant_id.astype(str),ylabel="Original positive peptide-participant entries",title="A  Status of every original positive")
    axes[0].tick_params(axis="x",labelrotation=90,labelsize=7);axes[0].legend(fontsize=7,loc="upper left",bbox_to_anchor=(0,1.01))
    axes[0].set_ylim(0,max(bottom)*1.25)
    axes[1].axis("off");axes[1].set_title("B  Common evaluable universe")
    table=axes[1].table(cellText=[[str(transitions['positive_both']),str(transitions['old_positive_revised_not_retained'])],
        [str(transitions['old_not_positive_revised_candidate']),str(transitions['not_positive_either'])]],
        colLabels=["Revised\ncandidate","Revised\nnot retained"],rowLabels=["Original\npositive","Original\nnot positive"],cellLoc="center",bbox=[.21,.37,.79,.42])
    table.auto_set_font_size(False);table.set_fontsize(10)
    axes[1].text(.1,.2,"101 peptide groups x 30 participants\n729 original positives; 10 revised candidates\n9 calls shared",transform=axes[1].transAxes,fontsize=9)
    fig.suptitle("Original and revised calls: distinguish testability from filter failure",fontsize=12)
    fig.savefig(FIGURES/"original_vs_revised.png",dpi=300,bbox_inches="tight")
    fig.savefig(FIGURES/"original_vs_revised.pdf",bbox_inches="tight")
    plt.close(fig)


def write_report(s,ordered,original_matches):
    labels={"no_broad_assignment":"No current broad assignment", "only_one_broad_replicate":"Broad assignment in only one technical replicate",
        "insufficient_strict_alignment_support":"Insufficient support under strict alignment",
        "background_not_evaluable":"Input background not evaluable", "fewer_than5_strict_fragments_in_a_replicate":"Fewer than five strict fragments in a replicate",
        "below5fold_in_a_replicate_or_batch":"Below five-fold enrichment in a replicate or batch", "retained_primary_candidate":"Retained primary candidate"}
    reason_table="\n".join(f"| {labels[r.first_failed_rule]} | {r.calls:,} |" for r in ordered.itertuples(index=False))
    trace_rows="\n".join(f"| {r.participant_id} | {r.peptide_group} | {'yes' if r.background_both_evaluable else 'no'} | {labels[r.first_failed_rule_in_documented_order]} |" for r in original_matches.itertuples(index=False))
    report=f"""# Original versus revised PhageScan calls

The reduction in epitope counts **does not estimate a false-positive rate**. The analyses differ in peptide coverage, replicate requirements, alignment filters and background normalization. All **4,540 valid original peptide-participant positives** have at least one fragment in the current broad count matrix. Failure to pass the new screen is therefore not equivalent to disappearance of the original sequencing evidence.

## Direct comparison

| Quantity | Verified result |
|---|---:|
| Participants held fixed | 30 |
| Valid peptide groups in original workbook | 2,488 |
| Original positive peptide-participant entries | 4,540 |
| Original calls not evaluable against both primary input backgrounds | 3,811 (83.9%) |
| Common evaluable peptide groups | 101 |
| Original positives within that common universe | 729 |
| Revised candidates within that common universe | 10 |
| Calls positive under both definitions | 9 |
| Revised candidates across the full reference | 461 |
| Revised candidates outside the original workbook's peptide universe | 451 |

The common universe contains 101 x 30 = 3,030 peptide-participant entries. Its transition table is **9 positive under both definitions, 720 original-positive/revised-not-retained, one original-not-positive/revised-candidate, and 2,300 not positive under either definition**. "Not positive" here is an assay/pipeline status, not demonstrated biological absence.

The old reference universe and the full revised reference are different. The 461 revised candidates are not a subset of the original positives: only nine coincide with an original positive for the same participant; 451 use peptide groups absent from the original workbook, and one is a new participant-level call for a peptide represented in that workbook. Comparing the unmatched totals as a percentage loss would combine several different changes.

## Why original calls do not pass the revised screen

Every original positive has separate, overlapping flags in [original_call_flags.tsv](tables/original_call_flags.tsv). These distinguish replicate support, strict alignment, background testability, read support and enrichment. Background is not evaluable for 3,811 original calls under the primary two-batch support rule; these are **not classified as negative**.

The following is an **ordered, mutually exclusive** breakdown. A call appears at its first failed rule. Consequently the 111 first failing at background availability below are only part of the 3,811 calls lacking evaluable background overall; many also fail an earlier rule.

| First failed rule in documented order | Original calls |
|---|---:|
{reason_table}

Most calls first fail the both-replicate requirement. This can reflect low or uneven depth, sampling variability or inconsistent signal; it does not by itself establish a false positive. Strict alignment, five-fragment and five-fold thresholds are working analysis criteria, not validated truth labels. Only seven original calls pass all preceding gates but fall below the proposed enrichment cutoff; that also does not prove those seven are false.

One blank-ID row in the source workbook contributes **30 non-peptide positive entries**. Those are excluded as an identifier artifact and tabulated separately. The workbook copy is unchanged.

## Trace the original individual-overlap result

The original **gut OR serum** peptide-presence endpoint is held fixed while the IP definition changes. It is not replaced by the newer requirement for the same vOTU in both compartments. The latter is a separate analysis.

The original overlap involves **{s['original_overlapping_participants']} participants and {s['original_overlap_call_entries']} peptide-participant entries**. Of these entries, **{s['original_overlap_calls_background_evaluable']}** are evaluable against both primary backgrounds and **{s['original_overlap_calls_retained']}** pass the revised screen.

| Internal participant code | Peptide group | Background evaluable | First failed rule |
|---|---|---|---|
{trace_rows}

See [the complete original-overlap trace](tables/original_overlap_calls_trace.tsv) and [fixed-endpoint overlap comparison](tables/fixed_endpoint_overlap_comparison.tsv). Original workbook compartment calls are retained solely to isolate the effect of changing the IP definition. They are not independent validation of the original metagenome detection or normalization. Peptides outside the old workbook are not assigned fabricated zero compartment measurements.

## Sensitivity and interpretation

[definition_sensitivity.tsv](tables/definition_sensitivity.tsv) applies 2/5/10-fold and 2/5/10-fragment thresholds, both alignment definitions and single/two-batch backgrounds. Each row reports its own common testable universe. Changing the order in which filters are described leaves the retained set unchanged; the failure flags make simultaneous limitations visible.

Some looser **single-Genomed-background** settings recover up to **{s['largest_fixed_endpoint_overlap_in_sensitivity_grid']} gut-or-serum overlap entries** using the original compartment endpoint. These are different calls from the six original overlaps, all of which fail the both-replicate requirement. Both-background settings yield zero overlap throughout this grid. The [sensitivity overlap call list](tables/sensitivity_overlap_calls.tsv) records the peptide and participant for every such entry. These additional settings were not subjected to a matched-pair permutation test here; the counts alone cannot establish person-specific recognition. The zero-overlap result should not be generalized to every possible analysis definition.

Suggested revision wording:

> The revised analysis used a harmonized peptide-participant comparison and explicit replicate, alignment, read-support and input-background criteria. Original calls lacking adequate input-library measurements were considered not evaluable; other calls failing the revised screen were described as not retained under those criteria. The difference in counts was not interpreted as an estimate of the original false-positive rate.

The 19 primary backgrounds are unselected libraries from two batches, not matched beads-only IP controls. Their matching to the cohort's experimental batches and their independence are unestablished. These comparisons do not determine antibody-binding specificity, an antibody-binding false-discovery rate or IgG-mediated clearance. The source `sum_table.csv` is an upstream intermediate with a different positive-entry count; it is not substituted for the archived workbook baseline.

## Files and reproducibility

- [Participant comparison figure](figures/original_vs_revised.pdf) and [PNG](figures/original_vs_revised.png).
- [Per-participant counts](tables/participant_comparison.tsv), [common-universe transition](tables/common_universe_transition.tsv) and [all revised candidates against the old universe](tables/revised_candidates_original_status.tsv).
- [Source files](source_files/), with exact original paths and SHA-256 checksums in [source_manifest.json](source_manifest.json).
- [Standalone analysis script](source_code/compare_calls.py), [software and policy manifest](analysis_manifest.json), [validation](validation.json) and [SHA256SUMS](SHA256SUMS).

The bundled sources are frozen existing workbooks, derived integer count matrices, their indices/background tables, the peptide reference, previous provenance, and selected historical code excerpts. Original sequencing reads are not included. The notebook excerpts omit outputs and unrelated material and are provenance records, not a runnable replacement for the historical pipeline. All original source files remain unchanged.

To regenerate from the project workspace:

```bash
phagescan_reanalysis_20261109/.venv/bin/python phagescan_reanalysis_20261109/review/old_vs_new/source_code/compare_calls.py
```

After moving the package, use Python with NumPy, pandas, SciPy, matplotlib and openpyxl; exact versions are in `analysis_manifest.json` and the previous environment lock is bundled. The script reads only bundled source files, writes comparison outputs locally, and performs no remapping, downloading or cluster submission.
"""
    (PACKAGE/"report.md").write_text(report)
    (PACKAGE/"README.md").write_text("# Original versus revised PhageScan calls\n\nStart with [report.md](report.md). It links the comparison tables, figure, source copies and reproducible analysis script. Source files are listed with original paths and SHA-256 hashes in [source_manifest.json](source_manifest.json).\n\nThe unit is a peptide sequence group in one participant. An unevaluable background is not a negative measurement, and failure to pass the revised criteria is not a validated false-positive label.\n")
    (PACKAGE/"figure_legend.md").write_text("# Original-versus-revised comparison figure\n\nPanel A accounts for every original positive after excluding a blank-ID artifact. Gray denotes insufficient background support under the primary input criteria, orange denotes evaluable original calls not retained by the revised screen, and blue denotes retained candidates. The statuses are mutually exclusive, whereas individual failure flags can overlap. Panel B restricts both definitions to the same 101 background-evaluable peptide groups and 30 participants. The revised screen requires >=5 strict fragments and >=5-fold enrichment in each IP replicate against each input batch. These criteria are descriptive; the figure does not estimate antibody-binding false-positive rates.\n")


if __name__ == "__main__":
    main()
