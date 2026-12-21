#!/usr/bin/env python3
"""Render figures and write a review report from build_review.py outputs."""
from pathlib import Path
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".cache/matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

OUT = ROOT / "review"
TAB = OUT / "tables"
FIG = OUT / "figures"


def read(name):
    return pd.read_csv(TAB / name, sep="\t")


def main():
    s = json.loads((OUT / "summary.json").read_text())
    q = read("library_qc.tsv"); control = q[q.kind.eq("input")].copy()
    flow = read("participant_flow.tsv"); sens = read("enrichment_sensitivity.tsv")
    attr = read("overlap_attrition.tsv"); support = read("mapped_input_support.tsv")
    tests = read("overlap_permutation_summary.tsv"); cv = read("heldout_input_calibration.tsv")
    candidates = read("candidate_enrichments.tsv")
    b = read("background_representation.tsv.gz"); b = b[b.alignment.eq("strict")]
    colors = {"candidate_background": "#0072B2", "shallow_sensitivity": "#E69F00", "low_assignment": "#CC6677"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 300})
    pdf = PdfPages(OUT / "review_figures.pdf")
    legends = []

    def export(fig, name, legend):
        fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
        fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)
        legends.append(f"## {name}\n\n{legend}\n")

    fig, axes = plt.subplots(2, 2, figsize=(9, 7), constrained_layout=True)
    for tier, d in control.groupby("review_tier"):
        for batch, dd in d.groupby("batch"):
            marker = "o" if batch == "genomed" else "^"
            axes[0, 0].scatter(dd.raw_read_pairs, dd.assignment_percent, s=35, c=colors[tier], marker=marker, alpha=.85)
            axes[0, 1].scatter(dd.assigned_fragments_strict, dd.peptides_detected_strict, s=35, c=colors[tier], marker=marker, alpha=.85)
            axes[1, 0].scatter(dd.assignment_percent, dd.post_QC_mean_length_nt, s=35, c=colors[tier], marker=marker, alpha=.85)
            axes[1, 1].scatter(dd.assignment_percent, dd.median_between_sites_nt, s=35, c=colors[tier], marker=marker, alpha=.85)
    axes[0, 0].set(xscale="log", yscale="log", xlabel="Raw read pairs", ylabel="Assigned fragments / raw pairs (%)", title="A  Assignment yield")
    axes[0, 0].axhline(1, color=".5", ls="--", lw=.8)
    axes[0, 1].set(xscale="log", yscale="log", xlabel="Strict assigned fragments", ylabel="Detected peptide IDs", title="B  Depth and peptide coverage")
    axes[0, 1].axhline(10000, color=".5", ls="--", lw=.8); axes[0, 1].axvline(10000, color=".5", ls="--", lw=.8)
    axes[1, 0].set(xscale="log", xlabel="Assignment yield (%)", ylabel="Mean retained length (nt)", title="C  Post-QC sequence length")
    axes[1, 1].set(xscale="log", xlabel="Assignment yield (%)", ylabel="Median nucleotides between sites", title="D  Raw R1 prefix: EcoRI to HindIII")
    axes[1, 1].axhline(180, color=".3", ls="--", lw=.8)
    axes[1, 1].text(.03, .94, "Design prefix median: 180 nt", transform=axes[1,1].transAxes, va="top", fontsize=8)
    handles = [Line2D([], [], marker="o", ls="", color=v, label=f"{k.replace('_', ' ')} (n={int((control.review_tier==k).sum())})") for k,v in colors.items()]
    handles += [Line2D([], [], marker=m, ls="", color=".3", label=k) for k,m in [("Genomed", "o"), ("PS3", "^")]]
    fig.legend(handles=handles, loc="outside lower center", ncols=3, fontsize=8)
    fig.suptitle("Input-library QC: control suitability differs across the 44 libraries", fontsize=12)
    export(fig, "Figure_S1_control_QC", "All 44 input libraries. Working QC criteria are >=1% fragment assignment, >=10,000 strict fragments and >=10,000 detected peptide IDs; these are analysis criteria, not validated assay cutoffs. Strict assignments require identity >=90%, alignment >=30 aa and E<=1e-5. Shapes identify sequencing batches. Panel D uses the first 1,000 raw R1 reads/library and the first 1,000 current-reference-matching design records. Both restriction sites must occur in order. Prefix sampling and internal restriction sites limit construct-length interpretation. Assignment yield is not antibody specificity.")

    fig, axes = plt.subplots(2, 2, figsize=(9, 7), constrained_layout=True)
    eligible = b.genomed_eligible & b.PS3_eligible
    axes[0,0].scatter(b.loc[eligible,"genomed_frequency"]*1e6, b.loc[eligible,"PS3_frequency"]*1e6, s=3, alpha=.25, rasterized=True, color="#0072B2")
    axes[0,0].plot([1,1e4], [1,1e4], color=".5", lw=.8)
    axes[0,0].set(xscale="log", yscale="log", xlabel="Genomed frequency per million assignments", ylabel="PS3 frequency per million assignments", title=f"A  Input batches; Spearman rho={s['background_frequency_spearman']:.3f}")
    for flag, d in flow.groupby("low_support_replicate"):
        axes[0,1].scatter(d.nonP_strict_fragments, d.P_strict_fragments, c="#CC6677" if flag else "#0072B2", s=25)
    axes[0,1].plot([50,1e5],[50,1e5], color=".5", lw=.8)
    for r in flow[flow.low_support_replicate].itertuples():
        axes[0,1].annotate(str(r.participant_id), (r.nonP_strict_fragments,r.P_strict_fragments), xytext=(3,3), textcoords="offset points", fontsize=8)
    axes[0,1].set(xscale="log", yscale="log", xlabel="nonP strict fragments", ylabel="P strict fragments", title="B  Technical replicate depth")
    x = np.arange(len(flow))
    for offset, batch, color in [(-.24,"genomed","#0072B2"), (0,"PS3","#009E73"), (.24,"both_batches","#CC6677")]:
        axes[1,0].bar(x+offset, flow[f"candidate_groups_{batch}"], width=.24, color=color, label=batch.replace("_", " "))
    axes[1,0].set(xticks=x, xticklabels=flow.participant_id.astype(str), ylabel="Candidate sequence groups", title="C  >=5 fragments and >=5-fold in both IPs")
    axes[1,0].tick_params(axis="x", labelrotation=90, labelsize=6); axes[1,0].legend(fontsize=7)
    cal = cv[cv.scenario.eq("IP_depth_matched")].candidate_groups_both_backgrounds
    observed = flow.candidate_groups_both_batches
    rng = np.random.default_rng(20261110)
    axes[1,1].scatter(rng.normal(0,.035,len(cal)), cal, s=9, alpha=.4, label=f"Held-out input pairs (n={len(cal)})", color=".4")
    axes[1,1].scatter(1+rng.normal(0,.035,len(observed)), observed, s=16, alpha=.8, label="IP pairs (n=30)", color="#CC6677")
    axes[1,1].set(xticks=[0,1], xticklabels=["Input pseudo-IP", "Participant IP"], ylabel="Candidate sequence groups", title="D  Background-only diagnostic")
    axes[1,1].text(.03,.95,"Not an antibody-binding FDR estimate",transform=axes[1,1].transAxes,va="top",fontsize=8)
    export(fig, "Figure_S2_background_and_replicates", "Profiles are pooled separately within the 13 Genomed and six PS3 candidate backgrounds. Panel A includes only peptide groups supported by >=10 fragments across >=2 controls in each batch. IP normalization uses assigned phage fragments because total IP sequencing depths are unavailable. Both technical replicates must pass each candidate criterion. Panel D leaves each control pair out of its own batch background, evaluates against both batches, and downsamples without replacement to observed IP depths (capped at available fragments). The 93 overlapping held-out pairs are not independent experiments, matched assay blanks or a binding FDR calibration.")

    fig, axes = plt.subplots(1, 2, figsize=(8, 4), constrained_layout=True)
    for ax, mode in zip(axes, ["strict", "all"]):
        d = sens[sens.control_set.eq("19_candidate") & sens.alignment.eq(mode) & sens.background.eq("both_batches")]
        matrix = d.pivot(index="minimum_fragments_per_replicate", columns="minimum_fold", values="candidate_group_participant_pairs").sort_index()
        im = ax.imshow(matrix, cmap="Blues", vmin=0)
        for i in range(3):
            for j in range(3):
                ax.text(j,i,str(matrix.iloc[i,j]),ha="center",va="center", color="white" if matrix.iloc[i,j]>matrix.to_numpy().max()*.65 else "black")
        ax.set(xticks=range(3), xticklabels=matrix.columns, yticks=range(3), yticklabels=matrix.index,
               xlabel="Minimum fold enrichment", ylabel="Minimum fragments in EACH IP", title=f"{mode.capitalize()} alignment")
        fig.colorbar(im, ax=ax, shrink=.65, label="Candidate group-participant pairs")
    export(fig, "Figure_S3_enrichment_sensitivity", "Descriptive candidate counts across the preselected read-support and fold-enrichment grid, requiring support in both input batches. The strict definition requires identity >=90%, alignment >=30 aa and E<=1e-5; the broad definition retains E<=0.001. Neither grid defines antibody-binding significance. Shallow/all-input and single-batch sensitivities are supplied in enrichment_sensitivity.tsv.")

    fig, axes = plt.subplots(1, 3, figsize=(10, 4), constrained_layout=True)
    stages = attr.iloc[[0,1,2,3,4]]
    y = np.arange(len(stages))
    axes[0].barh(y-.15, stages.unique_groups, height=.3, color="#0072B2", label="All peptide groups")
    axes[0].barh(y+.15, stages.unique_groups_with_metagenome_map, height=.3, color="#CC6677", label="Metagenome-linked")
    for position, total, mapped in zip(y, stages.unique_groups, stages.unique_groups_with_metagenome_map):
        axes[0].text(total*1.12, position-.15, f"{total:,}", va="center", fontsize=6)
        axes[0].text(mapped*1.12, position+.15, f"{mapped:,}", va="center", fontsize=6)
    axes[0].set(yticks=y, yticklabels=["Any IP", "Both IPs", "Both strict", "+ input support", "+ enrichment"], xscale="log", xlabel="Unique peptide groups", title="A  Analysis attrition")
    axes[0].invert_yaxis(); axes[0].legend(fontsize=7,loc="lower right")
    axes[0].set_xlim(.7, 1e6)
    mapped_total = int(support.loc[support.alignment.eq("strict"), "metagenome_mapped_groups_total"].iloc[0])
    mapped_supported = int(support.loc[support.alignment.eq("strict"), "mapped_supported_both"].iloc[0])
    axes[1].bar([0,1], [mapped_total,mapped_supported], color=["#0072B2","#CC6677"])
    axes[1].set(xticks=[0,1], xticklabels=["Located in\nmetagenome map", "Supported in\nboth input batches"], ylabel="Peptide sequence groups", title="B  Effective mapping coverage")
    for i,v in enumerate([mapped_total,mapped_supported]): axes[1].text(i,v+25,str(v),ha="center")
    axes[2].axis("off")
    axes[2].text(0, .98, "C  Matched-overlap result", fontsize=11, va="top")
    axes[2].text(0, .83, f"{len(candidates):,} candidate group-person pairs\n{candidates.peptide_group.nunique():,} unique candidate groups\n1 candidate group links to metagenomes\n\n0 matched serum or same-vOTU overlaps\n0 overlaps in all 10,000 primary shuffles\n\nPermutation null is degenerate.\nThe pairing hypothesis is uninformative\nunder this screen.\n\nThis does not establish absence of\nperson-specific antibodies.", va="top", linespacing=1.5, fontsize=9)
    fig.suptitle("Figure 6D review alternative: report the effective assay coverage",fontsize=12)
    export(fig, "Figure_6D_review_coverage_and_overlap", "Review alternative to the submitted abundance-ratio association. Panel A reports unique sequence groups, not independent antibody specificities. Panel B measures support of metagenome-linked peptides in the available input backgrounds. The primary analysis requires >=5 mapped metagenome reads in both compartments for the same vOTU, and input-relative candidate enrichment in both IP replicates and against both input batches. All primary participant pairings, matched and shuffled, have zero shared-vOTU overlap. The nominal permutation P=1 is uninformative with this degenerate null; this panel cannot support clearance or absence of individual recognition. Low-support participants remain in the flow table; empty candidate repertoires have undefined overlap fractions.")
    pdf.close()
    (OUT / "figure_legends.md").write_text("# Figure legends\n\n" + "\n".join(legends))
    decisions = pd.DataFrame([
        ["Peptide positivity versus enrichment", "QUALIFY", "Report reproducible input-relative enrichment using both IP replicates; provide all thresholds and counts.", "candidate_enrichments.tsv; peptide_enrichment.tsv.gz", "Pure input controls do not measure nonspecific IP binding or establish antibody-binding FDR."],
        ["Low control assignment yield", "REVISE", "Describe assignment yield, depth, batch and raw insert diagnostics separately from antibody specificity.", "library_qc.tsv; construct_diagnostic.tsv", "Short or altered constructs are compatible with the data; the exact cause and preprint-wide impact remain unresolved."],
        ["Choice and pooling of controls", "REVISE", "Use 19 candidate backgrounds in separate batches; retain shallow and all-input sensitivities.", "enrichment_sensitivity.tsv", "Control-to-cohort experimental batch matching and independence are unestablished."],
        ["Within-person peptide overlap", "REPORT LIMIT", "Report assay attrition, missing background support and an uninformative primary pairing test.", "overlap_attrition.tsv; mapped_input_support.tsv; overlap_permutation_summary.tsv", "Zero overlap with a degenerate null cannot establish absence of person-specific recognition."],
        ["Figure 6D / IgG-mediated clearance", "REMOVE CAUSAL CLAIM", "Replace the submitted ratio association with coverage/overlap reporting or move it to an exploratory supplement.", "Figure_6D_review_coverage_and_overlap.pdf; overlap_permutation_summary.tsv", "The earlier model excluded serum zeros and used summed logCPM; this analysis does not establish clearance."],
        ["30 of 37 participants", "CLARIFY", "Show 30 paired IP participants and seven with no located IP data; flag low-support 134P/150P.", "participant_flow.tsv; depth_sensitivity.tsv", "Laboratory reasons for missing IP participants remain undocumented; missing samples are not measured zeros."],
        ["277051 designed versus 277014 analyzed", "CLARIFY LIMIT", "State the exact analyzed reference (277014 IDs, 277011 unique sequences) and archive match.", "peptide_groups.tsv.gz; provenance.json", "Current sequences match the supplied design; the historical reason for the 37-record difference is not established."],
        ["Direction and absolute human transport", "QUALIFY", "Describe co-detection and relative associations.", "Original revision audit; current overlap tables", "Input-library controls cannot address metagenomic contamination, absolute load, transport direction or intact virions."],
        ["CpG-TLR mechanism", "QUALIFY", "Present as a hypothesis requiring functional experiments.", "Original revision audit", "No functional TLR experiment is supplied by this reanalysis."],
    ], columns=["reviewer_concern", "recommendation", "proposed_response", "evidence", "limitation"])
    decisions.to_csv(TAB / "reviewer_decisions.tsv", sep="\t", index=False)
    cal_depth = cv[cv.scenario.eq("IP_depth_matched")]
    n_metacandidate = int(candidates.peptide_group.isin(read("peptide_metagenome_alignment_audit.tsv.gz").peptide_group).sum())
    min_other_p = tests.loc[~tests.predeclared_primary,"one_sided_permutation_P"].min()
    missing_ids = "20, 51, 65, 66, 68, 70 and 72"
    report = f"""# Spectrum02548-26: PhageScan reanalysis for review

The completed reanalysis supports **input-relative enrichment reporting**, but the available backgrounds and metagenome map provide too little shared coverage to test the proposed person-specific mucosa-serum peptide signal. The primary matched-overlap null is degenerate; it supplies no evidence for or against individual antibody recognition or IgG-mediated clearance.

This report updates the PhageScan findings in the earlier revision audit using the final supplied input-control package. It is the current analysis version.

## Verified results

| Item | Result | Evidence |
|---|---|---|
| Completed counts | 44 input libraries + 60 IP libraries, 30 participants; 277,014 peptide IDs x 104 libraries | [Original count manifest](../results/counts/matrix_manifest.json) |
| Identical sequences | Three pairs of IDs collapse to **277,011 unique sequences**, conserving every library total | [Sequence groups](tables/peptide_groups.tsv.gz) |
| Input QC | **19 candidate backgrounds** (13 Genomed, six PS3); two shallow; 23 with <1% assignment | [Library QC](tables/library_qc.tsv) |
| Background-supported peptides | **{s['primary_eligible_groups']:,}** groups supported in both batches; their pooled-frequency Spearman rho is **{s['background_frequency_spearman']:.3f}** | [Representation](tables/background_representation.tsv.gz) |
| Primary candidate enrichment | **{s['primary_candidate_pairs']} group-participant pairs; {candidates.peptide_group.nunique()} groups; {s['primary_participants_with_candidates']}/30 participants** | [Candidate table](tables/candidate_enrichments.tsv) |
| Held-out inputs | All {len(cal_depth)} depth-matched input pseudo-IP pairs have zero candidate enrichments; native-depth results also zero | [Calibration diagnostic](tables/heldout_input_calibration.tsv) |
| Effective metagenome coverage | **{mapped_supported}/{mapped_total}** metagenome-linked peptide groups have support in both input batches | [Mapping support](tables/mapped_input_support.tsv) |
| Candidate-to-metagenome links | **{n_metacandidate}** of the {len(candidates)} candidate group-participant pairs has a located metagenome link | [Candidate links](tables/candidate_metagenome_links.tsv) |
| Primary paired overlap | **0** matched same-vOTU mucosa-serum overlaps; all 10,000 shuffled assignments also zero | [Permutation results](tables/overlap_permutation_summary.tsv) |

## What the controls tell us

Assignment yield is not antibody specificity. Prefix inspection of 1,000 raw R1 reads per control identifies short EcoRI-HindIII intervals, especially in the low-yield group. The design prefix has a median interval of 180 nt. Short intervals are also frequent in the higher-yield group, so the data suggest heterogeneous/altered insert structures without establishing their origin. Internal sites and prefix sampling limit this diagnostic. No conclusion about the validity of the entire preprint follows from these assignment rates.

The primary background criteria were fixed before examining matched overlap: >=1% assignment, >=10,000 strict fragments and >=10,000 detected peptide IDs. These are working QC criteria. Genomed and PS3 remain separate. K14/K26 enter a shallow-input sensitivity; all 44 enter another sensitivity. These choices are documented rather than optimized for a biological result.

## Enrichment and overlap interpretation

Primary candidates require >=5 strict fragments and >=5-fold input-relative frequency in **each** technical IP replicate, against **each** input batch. Testable groups require >=10 input fragments across >=2 candidate libraries in each batch. No pseudocount converts unrepresented input peptides into positive enrichments. The [sensitivity grid](tables/enrichment_sensitivity.tsv) includes 2/5/10-fold and 2/5/10-fragment thresholds, single-batch backgrounds, broad alignments, and additional input sets.

These are descriptive candidate enrichments, **not peptide-level antibody-binding discoveries**. Held-out input pairs check library-background stability, but they overlap, their independence is unestablished, and they are not beads-only IP controls. An antibody-binding false-discovery rate cannot be inferred from them.

The canonical map retains all 4,137 cleaned alignment rows, representing 1,904 peptide groups and 326 retained vOTUs; 1,079 groups have more than one vOTU link. These are homology links, not unique organism assignments. The stricter mapping sensitivity requires >=90% identity and >=80% peptide span. Pairing permutations preserve whole mucosa-serum bundles and use >=5 reads in each compartment for the **same vOTU**; >=1 and >=10 are sensitivities.

The primary overlap is zero for every possible pairing, making P=1 **uninformative**. No serum or shared-compartment matched overlap is recovered in the 72 mapping/read-support/alignment/background comparisons. The few intestinal matches do not exceed shuffled expectation (smallest exploratory P={min_other_p:.3g}; all BH-adjusted Q=1). Including the two shallow controls or all 44 inputs also gives zero matched serum/shared-compartment overlap in the [additional control sensitivities](tables/additional_control_overlap_sensitivity.tsv). This is limited coverage and sensitivity, not a demonstration of biological absence. [Attrition](tables/overlap_attrition.tsv) shows where metagenome-linked signals are lost.

All 30 participants remain in the flow table; 134P (905 strict fragments) and 150P (81) are flagged. The 150 repertoire has no primary candidates, so its overlap fraction is undefined. [Depth sensitivity](tables/depth_sensitivity.tsv) retains 457 candidate pairs across 28 participants after excluding participants with a replicate below 1,000 strict fragments; the primary shared-overlap result remains zero. The seven participants with no located IP libraries ({missing_ids}) are not encoded as zeros. Historical reasons for their absence and for 277,051 becoming 277,014 remain undocumented.

## Recommended revision

1. Add the input QC, technical-replicate and enrichment-sensitivity figures, and the peptide-level tables. Describe the measured signal as reproducible input-relative enrichment.
2. Replace the submitted Figure 6D abundance-ratio/clearance interpretation with an explicit coverage limitation. The [review alternative](figures/Figure_6D_review_coverage_and_overlap.pdf) visualizes that limitation; it is not a positive association figure. The earlier ratios of summed logCPM and exclusion of serum zeros should not be retained as evidence of clearance.
3. Qualify human transport direction, absolute depletion and CpG-TLR claims. These controls do not address shotgun extraction/WGA contamination, absolute phage load or functional immune mechanisms. No further collaborator materials are assumed.

See the [reviewer decision table](tables/reviewer_decisions.tsv), [figure bundle](review_figures.pdf), [figure legends](figure_legends.md), and [methods](methods.md). Source files were read only; analysis outputs reside in this review directory.

## Reproduce

From `/Users/szymczaka/translokacja`:

```bash
phagescan_reanalysis_20261109/.venv/bin/python phagescan_reanalysis_20261109/scripts/build_review.py
phagescan_reanalysis_20261109/.venv/bin/python phagescan_reanalysis_20261109/scripts/render_review.py
phagescan_reanalysis_20261109/.venv/bin/python phagescan_reanalysis_20261109/scripts/validate_review.py
```

The [policy](analysis_policy.json), [input hashes](provenance.json), saved permutation indices and [independent validation](validation/independent_checks.json) define the analysis version. These commands do not download data, submit cluster jobs or remap the full cohort.
"""
    (OUT / "review.md").write_text(report)
    methods = """# Analysis methods and limits

## Inputs and count units

The only source matrices are the completed 277,014-by-104 integer fragment counts in `../results/counts/`. The original preprocessing manifest documents DIAMOND 2.1.10.164 and fastp settings. One fragment contributes to at most one observed target. Only observed equal-scoring target ties could be excluded; maximum-target-one historical alignments cannot establish uniqueness among every homologue. Identical full amino-acid sequences are collapsed using the lexicographically smallest peptide ID and all aliases are retained. Counts and per-library denominators are conserved. No old protein/host workbook supplies positivity calls.

Strict assignments require >=90% identity, >=30 amino acids and E<=1e-5. The broader existing E<=0.001 matrix is a sensitivity. IP fractions use assigned phage fragments because original raw IP reads and total read counts are unavailable. Thus control and IP preprocessing equivalence is not established, and these are compositional frequencies rather than absolute antibody quantities.

## Input representation and candidate enrichment

Input QC uses the pre-collapse distinct-ID counts for its working thresholds. A pooled background frequency is calculated separately in each batch as the sum of peptide-group counts divided by all strict (or broad) assignments among included libraries. This weights libraries by assigned depth within batch; batches are never pooled together. Support requires >=10 summed fragments and detection in >=2 libraries. A zero/unsupported input group is untestable for that batch; no pseudocount or infinite enrichment is used. The primary screen requires this support in both batches, >=5 fragments in both IPs, and both replicate frequencies >=5 times each batch background frequency. Reported fold estimates use the smaller of the two replicate fold enrichments. The complete two-mode x three-fold x three-read x three-background grid is descriptive. Additional shallow/all-input sensitivities use the primary thresholds only.

Leave-two-out calibration removes both pseudo-IP libraries from their own background batch. All pairs within each batch are examined (78 Genomed and 15 PS3). The other batch remains intact. Native counts and counts downsampled without replacement to successive observed nonP/P IP depths are examined; target depths are capped at available fragments. Pair order and seed 20261110 are fixed. Pairs overlap and are not independent replicates. They measure robustness to input-library variation, not nonspecific immunoprecipitation or an antibody-binding FDR.

## Construct diagnostics

Only the first 1,000 raw R1 records per library are read. The reported interval is the number of nucleotides after the first EcoRI GAATTC site and before the next HindIII AAGCTT site. Reads lacking the sites in order have missing intervals. The first 1,000 matching current-reference records in the supplied design archive provide a comparator. Internal restriction sites, truncated read coverage and nonrandom prefix sampling preclude estimating complete-library deletion rates. fastp post-QC length and Q30 are separate library-wide outputs.

## Metagenome links and pairing null

Use the final cleaned CDS-to-peptide alignment table, preserve many-to-many relationships, and strip only terminal `_CDS_<digits>` to obtain parent vOTU IDs. All 4,137 supplied rows are retained in the primary homology map; unique peptide-group/vOTU edges are counted once. The stringent sensitivity requires >=90% identity, >=80% peptide span, >=30 aa and E<=1e-5. The map can associate homologues and does not establish uniquely identified phage epitopes. Canonical peptides absent from this map remain in enrichment results and are marked as lacking a located metagenomic link.

The 4,929 retained representative vOTUs define the metagenome universe. Raw read-count sample columns are matched to internal participants/compartments and their positive/zero patterns are checked against the submitted matrix for all 60 relevant libraries. Mucosa-serum sharing requires the SAME parent vOTU to have >=5 reads in each compartment before mapping it to a peptide group. Detection in one homologue in mucosa and a different homologue in serum does not satisfy this rule. >=1 and >=10 counts are sensitivity thresholds; no genome-breadth threshold is claimed.

For each IP participant and each metagenome participant, count the intersection of candidate peptide groups and metagenome-linked peptide groups. The statistic is the mean matched overlap fraction, with each nonempty IP repertoire weighted equally. The denominator is all candidate groups for that IP, including groups without a located metagenome link. Empty repertoires have undefined fractions, are retained in the flow table, and do not enter this mean. All 30 metagenome bundles remain exchangeable under the null. Ten thousand uniform participant permutations use seed 20261110; the same permutation bank is used for all comparisons. The one-sided P is (1 + number of permuted statistics >= observed)/(10000 + 1). The primary comparison was specified before inspecting overlap. BH correction of the 72 comparison family is exploratory and is not peptide-binding FDR control. All primary pairings have zero overlap, so the primary null is degenerate and cannot assess the proposed association. Batch exchangeability cannot be verified, and pairing permutation cannot exclude systematic carryover.

## Scientific interpretation

Unselected library controls establish representation and provide an input-relative enrichment baseline. They do not replace beads-only IP controls, metagenomic extraction blanks, spike-ins or independent quantitative assays. No absolute mucosa-to-serum load, transport direction, intact-virion transfer, IgG-mediated clearance or functional CpG-TLR mechanism is established. Missing data, absent reference support, alignment nondetection and observed zero candidate enrichments are distinct states in the outputs.
"""
    (OUT / "methods.md").write_text(methods)
    provenance_path = OUT / "provenance.json"
    provenance = json.loads(provenance_path.read_text())
    provenance["supporting_scripts"] = [{"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        for path in [Path(__file__), ROOT / "scripts/validate_review.py"]]
    provenance_path.write_text(json.dumps(provenance, indent=2)+"\n")
    artifacts = []
    for path in sorted(OUT.rglob("*")):
        if path.is_file() and path.name not in ["artifact_manifest.json", "build.log"]:
            artifacts.append({"path": str(path.relative_to(OUT)), "bytes": path.stat().st_size,
                              "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    (OUT / "artifact_manifest.json").write_text(json.dumps(artifacts, indent=2)+"\n")
    print(f"Review written: {OUT / 'review.md'}; {len(legends)} figures; {len(artifacts)} artifacts")


if __name__ == "__main__":
    main()
