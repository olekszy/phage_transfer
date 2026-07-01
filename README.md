# phage_transfer

Scripts for the manuscript "Phageome transfer from gut to circulation and its regulation by human immunity".

This repository is intentionally limited to reproducibility scripts. Manuscript submission files, cover letters, response documents, figures, generated outputs, supplementary tables, raw data, and intermediate analysis exports are not stored here.

## Contents

- `Panel_1_code.R` - builds the taxonomy/host panel.
- `Panel2_code.py` - builds the protein-level translocation panel.
- `Panel3_code.py` - builds the PhageScan/immunogenicity panel.
- `panel4_code.py` - builds the network/statistics panel.
- `wilcoxon_code.py` - computes paired Wilcoxon tests and FDR-corrected summary tables.
- `make_onefile_supp_report.py` - creates the supplementary sequencing-depth QC report from local TSV/TXT outputs.
- `figure_revision_scripts/Figure4_Panel_1x3_v6.R` - isolated Figure 4 font/layout revision script.
- `figure_revision_scripts/Figure5_vertical_panel_generator_from_notebook_cell191.py` - isolated Figure 5 font/layout revision script.

## Data

The scripts expect local analysis inputs produced by the project workflow. Those inputs are not committed to this repository. Before running a script on a different machine, update the input and output paths defined near the top of each script.

## Output Policy

Generated figures, PDFs, tables, spreadsheets, and manuscript packages should be written to local working directories and kept out of this repository.
