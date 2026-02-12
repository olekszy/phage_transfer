## Repository for "Phageome transfer from gut to circulation and its regulation by human immunity" manuscript

### Figure / analysis code
- `Panel_1_code.R` — R script used to generate **Figure Panel 1** (main plotting + exports).
- `Panel2_code.py` — Python script to generate **Figure Panel 2 (A–C)** (publication-style multi-panel figure).
- `Panel3_code.py` — Python script to generate **Figure Panel 3** (publication-quality multipanel figure).
- `panel4_code.py` — Python script to generate **Figure Panel 4 (A–D)** (network/statistics + panel exports).
- `wilcoxon_code.py` — Computes paired **Wilcoxon tests + FDR correction** for translocated vs non-translocated comparisons and outputs summary tables.
- `make_onefile_supp_report.py` — Helper script to bundle/merge supplementary outputs into a single consolidated report/package.

### Manuscript supplement tables
- `Supplementary table 1.tsv` — Supplementary Table 1 (supporting dataset used in downstream analyses/figures).
- `Supplementary table 2.csv` — Supplementary Table 2 (supporting dataset used in downstream analyses/figures).
- `Supplementary Table 3_revised_effectsizes...` — Supplementary Table 3 (revised effect sizes / statistics summary).
- `Supplementary_Table_4_WGA_bias_length_...` — Supplementary Table 4 (WGA bias vs sequence-length analysis outputs).
- `Supplementary_Table_5_pairing_permutatio...` — Supplementary Table 5 (pairing/permutation control analysis outputs).
- `Supplementary_Table_6_phagescan_sensiti...` — Supplementary Table 6 (PhageScan sensitivity / QC summary).
- `supp_table_sequencing_depth_post_host_...` — Sequencing depth / host-filtering summary table used for QC/covariates.

### PhageScan blocking assay exports
- `phagescan_blocking_genus.xlsx` — Blocking assay results aggregated at **genus** level.
- `phagescan_blocking_phage_host.xlsx` — Blocking assay results aggregated by **phage–host** grouping.
- `phagescan_blocking_protein_group.xlsx` — Blocking assay results aggregated by **protein group**.

### Phylogeny
- `vOTU_reps.fasttree.nwk` — **FastTree** Newick tree of representative vOTUs (used for phylogenetic context/visualization).

### Documentation
- `README.md` — Project overview and usage notes.
