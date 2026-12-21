# Spectrum02548-26 reproduction

Current figure and analysis reproduction code. Earlier scripts are replaced.

Download [Spectrum02548-26_reproduction_inputs.zip](https://github.com/olekszy/phage_transfer/releases/download/spectrum02548-26-resubmission-20261220/Spectrum02548-26_reproduction_inputs.zip) from the [versioned release](https://github.com/olekszy/phage_transfer/releases/tag/spectrum02548-26-resubmission-20261220). Use Python 3.12 and requirements.txt. Arial is required to match the figure typography.

Figure reproduction:

    python -B reproduce.py --input-archive /path/to/Spectrum02548-26_reproduction_inputs.zip --output-dir /path/to/new_figures --task figures

Analysis reproduction:

    python -B reproduce.py --input-archive /path/to/Spectrum02548-26_reproduction_inputs.zip --output-dir /path/to/new_analyses --task analyses

Use --figures 3 7 for selected figures. Use --analysis-steps to select phagescan, detection, depth, annotations, igg, igg_sensitivity, sequence or call_comparison. Each run requires a new output directory. Use --task check to verify and materialize inputs without recalculating results.

The figure workflow uses the frozen results and retained artwork. The analysis workflow starts from processed count matrices, sequence references and alignment tables. It does not map reads or assemble sequences. Depth sensitivity and permutation analyses can take longer than figure export.

Tables S1–S6 are supplied separately as Excel workbooks with the manuscript. Study-associated sequencing data are under NCBI BioProject PRJNA874475.

| Results | Analysis entry point | Figure entry point |
|---|---|---|
| Detection and depth, Tables S1–S2 | prepare_detection_tables.py; trimmed_rarefaction.py | supplementary_figures.py |
| Functional annotations, Table S3 | prepare_figure5.py | production_figures.py (Figure 5) |
| PhageScan, Table S4 | phagescan_analysis.py; prepare_adjusted_data.py; prepare_figure6_sensitivity.py | production_figures.py (Figure 6); supplementary_figures.py |
| Call comparison, Table S5 | compare_calls.py | supplementary_figures.py and retained artwork |
| Sequence features and pair tests, Table S6 | prepare_figure7.py | approved_figures_20261220.py (Figure 7) |
| Mouse means and supporting repeat | Frozen source values | approved_figures_20261220.py (Figure 3); production_figures.py (S2) |

All figure functions are dispatched by figure_revision/source_code/build_figures.py. Figures 4 and 8 and supplementary figures without an editable renderer are copied from the retained artwork.
