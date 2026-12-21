# Phage transfer: Spectrum02548-26 revision

Current code for the December 2026 resubmission of "Phageome transfer from gut to circulation and its interaction with human immunity".

This branch contains the current workflow. Superseded root scripts and alternative figure pipelines have been removed; Git history retains earlier versions.

## Reproduce the approved figures

Use Python 3.12 and the versions in requirements.txt. Arial is required for exact matching to the approved layout. The recorded rendering environment is macOS with Matplotlib 3.10.0 and PyMuPDF 1.26.7.

1. Download Spectrum02548-26_reproduction_inputs.zip from the tagged release.
2. Install the dependencies in a separate environment.
3. Run from this repository:

    python -B reproduce.py --input-archive /path/to/Spectrum02548-26_reproduction_inputs.zip --output-dir /path/to/new_run --task check
    python -B reproduce.py --input-archive /path/to/Spectrum02548-26_reproduction_inputs.zip --output-dir /path/to/another_new_run --figures 3 7

Omit --figures to export the supported current figure set. Each command requires a new output directory. The wrapper verifies input hashes and copies code and inputs there, so it does not modify the repository or supplied workbooks. It does not download reads, map sequences or fit statistical models.

## Code and input organization

- revision_20261220/figure_revision/source_code/ contains the supported current plotting entrypoint and its implementation helpers.
- revision_20261220/data_validation_revision/source_code/ contains the corrected CDS, sequence/network and IgG-sensitivity calculations.
- revision_20261220/Spectrum02548-26_analysis/source_code/ contains detection, normalization and paired-depth sensitivity calculations.
- revision_20261220/Spectrum02548-26_analysis/approved_figures/figure6/source_code/ contains the primary category-adjusted IgG model preparation and independent validation.
- revision_20261220/Spectrum02548-26_analysis/upstream_phagescan/ contains peptide-processing methodology and the original-versus-revised call comparison used in Table S5. The comparison concerns call definitions, not a false-positive rate.

Large inputs are release attachments rather than Git objects. The input archive stores each distinct file once by SHA-256; reproduce.py reconstructs its documented relative path. It includes frozen count matrices, sequence references, peptide maps, analysis tables, necessary retained artwork, and the six supplementary workbooks.

The plotting entrypoint uses the frozen numerical results. Optional analysis scripts can recalculate specific tables in the materialized work directory; they are not executed by the figure commands above. Raw-read processing scripts require the original raw-input configuration and sequencing files. Raw FASTQs and BAMs are not part of this release. Study-associated public sequencing data remain under NCBI BioProject PRJNA874475.

## Figure and table map

| Item | Current source |
| --- | --- |
| Figures 1 and 2 | main_figures.py, retained artwork and label placement |
| Figure 3 | approved_figures_20261220.py, four reported means |
| Figure 4 | Retained approved artwork |
| Figure 5 | production_figures.py; prepare_figure5.py and validate_figure5.py for data |
| Figure 6 | production_figures.py; prepare_adjusted_data.py for primary models |
| Figure 7 | approved_figures_20261220.py; prepare_figure7.py for sequence/network results |
| Figure 8 | Retained approved artwork |
| Figures S1, S6, S7, S11–S13 | supplementary_figures.py |
| Figure S2 | production_figures.py, retained supporting-repeat plot |
| Figures S3–S5 and S8–S10 | Retained approved plots |
| Tables S1–S2 | prepare_detection_tables.py and trimmed_rarefaction.py |
| Table S3 | prepare_detection_tables.py and prepare_figure5.py |
| Table S4 | PhageScan review, prepare_adjusted_data.py and prepare_figure6_sensitivity.py |
| Table S5 | upstream_phagescan/old_vs_new/source_code/compare_calls.py |
| Table S6 | prepare_figure7.py and frozen complete pairwise results |

Retained artwork is copied or relabelled rather than reconstructed from unavailable drawing or animal-level source data. Figure 3 uses means of 2.4e8, 2.4e7, 870 and 270 with the documented compartment units and a blood-only detection limit of 20 PFU/mL. Figure 7C plots all 105,768 frozen tests with the unchanged thresholds; no pair meets all criteria.

## Journal supplementary material

The journal upload comprises one supplementary PDF and six separate Excel workbooks (Tables S1–S6). Code and reproduction inputs are supplied through this release instead of multiple supplementary ZIPs. Manuscripts, cover letters, response documents and document-production scripts are not included in this repository.
