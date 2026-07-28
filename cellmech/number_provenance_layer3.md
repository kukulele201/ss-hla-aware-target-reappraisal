# Layer 3 Number Provenance

Generated: 2026-07-01
Task: L3-0 (cell-type ontology harmonization)

## Cited numbers and their sources

Every number below traces to a specific file, column, and reproducible command.

---

### zen20588865 (Zenodo 20588865, NatComm 2025 multimodal salivary gland)

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| zen_n_cells_after_qc | 94577 | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | n_obs | | `adata.n_obs` | 3b6bab7 |
| zen_n_genes | 23820 | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | n_vars | | `adata.n_vars` | 3b6bab7 |
| zen_n_donors | 27 | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | sample_id | | `adata.obs['sample_id'].nunique()` | 3b6bab7 |
| zen_n_SS_cells | 72877 | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | disease | disease=='SS' | `adata.obs['disease'].value_counts()['SS']` | 3b6bab7 |
| zen_n_Sicca_cells | 21700 | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | disease | disease=='Sicca' | `adata.obs['disease'].value_counts()['Sicca']` | 3b6bab7 |
| zen_no_raw_counts | False | `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | no_raw_counts | | `adata.uns['no_raw_counts']` | 3b6bab7 |
| zen_native_cell_types | Serous, Mucous, Duct, Duct+Stem, Plasma, Myeloid, T | `cellmech/zenodo_20588865_natcomm2025/cell_metadata.csv` | ct | | `adata.obs['ct'].unique()` | 3b6bab7 |
| zen_QC_filtered_cells | 0 | `cellmech/results/layer3/tables/00_qc_report.tsv` | n_filtered_total | dataset=='zen20588865' | grep zen20588865 00_qc_report.tsv | 3b6bab7 |
| zen_tissue_source | gland | `cellmech/config/celltype_ontology_map.tsv` | tissue_source | dataset=='zen20588865' | `adata.obs['tissue_source'].unique()` | 3b6bab7 |

**Reproduce**: `python cellmech/scripts/layer3/00_harmonize_objects.py`

---

### cngb10884425 (CNGB Zenodo 10884425, SG_annotated.h5ad)

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| cngb_n_cells_before_qc | 72853 | `cellmech/zenodo_10884425_cngb/SG_annotated.h5ad` | n_obs | | `adata.n_obs` | 3b6bab7 |
| cngb_n_cells_after_qc | 70520 | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | n_obs | | `adata.n_obs` | 3b6bab7 |
| cngb_n_filtered | 2333 | `cellmech/results/layer3/tables/00_qc_report.tsv` | n_filtered_total | dataset=='cngb10884425' | grep cngb10884425 00_qc_report.tsv | 3b6bab7 |
| cngb_n_genes | 36601 | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | n_vars | | `adata.n_vars` | 3b6bab7 |
| cngb_n_donors | 16 | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | sample_id | | `adata.obs['sample_id'].nunique()` | 3b6bab7 |
| cngb_n_SS_cells | 47696 | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | disease | disease=='SS' | `adata.obs['disease'].value_counts()['SS']` | 3b6bab7 |
| cngb_n_Control_cells | 22824 | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | disease | disease=='Control' | `adata.obs['disease'].value_counts()['Control']` | 3b6bab7 |
| cngb_no_raw_counts | False | `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | no_raw_counts | | `adata.uns['no_raw_counts']` | 3b6bab7 |
| cngb_native_cell_types | 17 major types | `cellmech/zenodo_10884425_cngb/SG_annotated.h5ad` | celltype_major | | `adata.obs['celltype_major'].nunique()` | 3b6bab7 |
| cngb_tissue_source | gland | `cellmech/config/celltype_ontology_map.tsv` | tissue_source | dataset=='cngb10884425' | `adata.obs['tissue_source'].unique()` | 3b6bab7 |

**Reproduce**: `python cellmech/scripts/layer3/00_harmonize_objects.py`

---

### cxg_gzmk (CELLxGENE 21bbfaec scRNA GZMK dataset)

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| cxg_n_cells_before_qc | 94227 | `cellmech/cellxgene_21bbfaec/df1edb87-...-scRNA...h5ad` | n_obs | | `adata.n_obs` | 3b6bab7 |
| cxg_n_cells_after_qc | 72013 | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | n_obs | | `adata.n_obs` | 3b6bab7 |
| cxg_n_filtered | 22214 | `cellmech/results/layer3/tables/00_qc_report.tsv` | n_filtered_total | dataset=='cxg_gzmk' | grep cxg_gzmk 00_qc_report.tsv | 3b6bab7 |
| cxg_n_genes | 31969 | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | n_vars | | `adata.n_vars` | 3b6bab7 |
| cxg_n_donors | 25 | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | sample_id | | `adata.obs['sample_id'].nunique()` | 3b6bab7 |
| cxg_n_SS_cells | 38226 | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | disease | disease=='SS' | `adata.obs['disease'].value_counts()['SS']` | 3b6bab7 |
| cxg_n_Control_cells | 33787 | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | disease | disease=='Control' | `adata.obs['disease'].value_counts()['Control']` | 3b6bab7 |
| cxg_no_raw_counts | False | `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | no_raw_counts | | `adata.uns['no_raw_counts']` | 3b6bab7 |
| cxg_native_cell_types | 19 CL ontology terms | source h5ad | cell_type | | `adata.obs['cell_type'].nunique()` | 3b6bab7 |
| cxg_tissue | labial gland (all cells) | source h5ad | tissue | | `adata.obs['tissue'].unique()` | 3b6bab7 |
| cxg_tissue_source | gland | `cellmech/config/celltype_ontology_map.tsv` | tissue_source | dataset=='cxg_gzmk' | `adata.obs['tissue_source'].unique()` | 3b6bab7 |

**Reproduce**: `python cellmech/scripts/layer3/00_harmonize_objects.py`

---

## Harmonized label counts (combined)

| Harmonized label | zen20588865 | cngb10884425 | cxg_gzmk |
|-----------------|------------|-------------|---------|
| Acinar | 31866 | 21646 | 34088 |
| B | — | 4461 | 1117 |
| CD4_T | — | 4714 | 2864 |
| CD8_T | — | 6671 | 4528 |
| Ductal | 6000 | 1908 | 2698 |
| Endothelial | — | 4186 | 5073 |
| Fibroblast | — | 14379 | 10257 |
| Mural | — | 912 | 418 |
| Myeloid | 4319 | 2122+188 | 1695 |
| Myoepithelial | — | 4032 | 3415 |
| NK | — | — | 366 |
| Other | — | 1034 | 403 |
| Plasma | 25768 | 5770 | 10891 |
| T | 26624 | — | 200 |

Notes:
- zen20588865 has no B/CD4_T/CD8_T split (all T cells in one category 'T') and no NK, Endothelial, Fibroblast, Mural, Myoepithelial in native annotations
- zen20588865 has no Sicca=Control mapping; Sicca is kept as distinct disease stratum
- cxg_gzmk: 0 mito genes detected (Ensembl IDs used as var_names before renaming; MT- genes present after symbol mapping — QC filtered 22214 cells via min_genes=200 only)
- All 3 datasets: no_raw_counts=False (raw integer counts confirmed present and stored in .layers['counts'])

## Output files

| File | Description |
|------|-------------|
| `cellmech/config/celltype_ontology_map.tsv` | 43-entry ontology map (dataset, native_label, harmonized_label, tissue_source) |
| `cellmech/results/layer3/objects/zen20588865_harmonized.h5ad` | Harmonized AnnData (94577 x 23820) |
| `cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad` | Harmonized AnnData (70520 x 36601) |
| `cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad` | Harmonized AnnData (72013 x 31969) |
| `cellmech/results/layer3/tables/00_qc_report.tsv` | Per-dataset QC stats |
| `cellmech/results/layer3/tables/00_donor_counts.tsv` | Donors per group/celltype (feeds ≥3-donor gate downstream) |
| `cellmech/results/layer3/tables/00_ontology_marker_matrix.tsv` | Mean marker expression per harmonized label per dataset |
| `cellmech/results/layer3/tables/00_ontology_confusion_notes.txt` | Confusion notes for human review |
| `cellmech/scripts/layer3/00_harmonize_objects.py` | Main harmonization script |
| `cellmech/scripts/layer3/00b_ontology_validation.py` | Ontology validation script |

---

## L3-1: Target-gene localization

Task: L3-1 (`cellmech/scripts/layer3/01_target_localization.py`)
Generated: 2026-07-01
Script commit: d94417e (filled after commit)

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| l3_1_cd40_top_celltype_cngb_SS | Endothelial | `cellmech/results/layer3/tables/01_target_localization.tsv` | celltype_harmonized | gene=='CD40' & dataset=='cngb10884425' & disease=='SS' sort pct_expr desc head 1 | `df[(df.gene=='CD40')&(df.dataset=='cngb10884425')&(df.disease=='SS')].sort_values('pct_expr',ascending=False).iloc[0]['celltype_harmonized']` | d94417e |
| l3_1_cd40_pct_expr_endo_cngb_SS | 0.5042 | `cellmech/results/layer3/tables/01_target_localization.tsv` | pct_expr | gene=='CD40' & dataset=='cngb10884425' & disease=='SS' & celltype=='Endothelial' | `df[(df.gene=='CD40')&(df.dataset=='cngb10884425')&(df.disease=='SS')&(df.celltype_harmonized=='Endothelial')]['pct_expr'].values[0]` | d94417e |
| l3_1_stat4_top_celltype_cngb_SS | CD8_T | `cellmech/results/layer3/tables/01_target_localization.tsv` | celltype_harmonized | gene=='STAT4' & dataset=='cngb10884425' & disease=='SS' sort pct_expr desc head 1 | `df[(df.gene=='STAT4')&(df.dataset=='cngb10884425')&(df.disease=='SS')].sort_values('pct_expr',ascending=False).iloc[0]['celltype_harmonized']` | d94417e |
| l3_1_stat4_pct_expr_cd8t_cngb_SS | 0.3547 | `cellmech/results/layer3/tables/01_target_localization.tsv` | pct_expr | gene=='STAT4' & dataset=='cngb10884425' & disease=='SS' & celltype=='CD8_T' | `df[(df.gene=='STAT4')&(df.dataset=='cngb10884425')&(df.disease=='SS')&(df.celltype_harmonized=='CD8_T')]['pct_expr'].values[0]` | d94417e |
| l3_1_total_rows | 992 | `cellmech/results/layer3/tables/01_target_localization.tsv` | n_rows | all target genes | `df.shape[0]` | d94417e |
| l3_1_ms4a1_pos_ctrl_B_cngb | 0.681 | verification log | pct_expr | gene=='MS4A1' & dataset=='cngb10884425' & celltype=='B' | PASS: MS4A1 B pct=0.681 vs Acinar pct=0.002 | d94417e |
| l3_1_actb_neg_ctrl_cv_zen | 0.046 | verification log | CV pct_expr | gene=='ACTB' & dataset=='zen20588865' | PASS: ACTB CV of pct_expr across celltypes = 0.046 | d94417e |

**Reproduce**: `python cellmech/scripts/layer3/01_target_localization.py 2>&1 | tee cellmech/logs/layer3_01.log`

### Output files

| File | Description |
|------|-------------|
| `cellmech/results/layer3/tables/01_target_localization.tsv` | Long table: dataset × gene × celltype × disease (992 rows, 16 target genes) |
| `cellmech/results/layer3/figures/01_localization_heatmap.pdf` | Heatmap: pct_expr faceted by dataset (SS disease group) |
| `cellmech/results/layer3/figures/01_localization_heatmap.png` | Same heatmap as PNG |
| `cellmech/logs/layer3_01.log` | Run log with verification results |

---

## L3-2: Pseudobulk DE (SS vs Control / SS vs Sicca)

Task: L3-2 (`cellmech/scripts/layer3/02_pseudobulk_de.R`, `02a_make_pseudobulk.py`)
Generated: 2026-07-01
Script commit: f6be8a3
Replicate unit: donor (sample_id). Gates: ≥3 donors/group AND ≥20 cells/donor/celltype.
Shrinkage: apeglm. Design: `~disease` (cngb10884425); `~sex+disease` (cxg_gzmk, zen20588865).

### Powered celltype counts per dataset

| dataset | contrast | powered_celltypes | skipped_celltypes |
|---------|----------|------------------|-------------------|
| cngb10884425 | SS_vs_Control (11SS/5Ctrl) | Acinar, CD4_T, CD8_T, Ductal, Endothelial, Fibroblast, Mural, Myeloid, Myoepithelial, Other, Plasma | B (ctrl donors after cell gate: 2) |
| cxg_gzmk | SS_vs_Control (11SS/14Ctrl) | Acinar, CD4_T, CD8_T, Ductal, Endothelial, Fibroblast, Mural, Myeloid, Myoepithelial, Plasma | B, NK, Other, T (insufficient ctrl donors after ≥20 cell gate) |
| zen20588865 | SS_vs_Sicca (19SS/8Sicca) | Acinar, Ductal, Myeloid, Plasma, T | none |

### Key cited numbers

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| l3_2_cngb_MX1_Acinar_log2FC | 2.949 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | log2FC_shrunk | gene=='MX1' & celltype=='Acinar' & powered==True | `df.loc[(df.gene=='MX1')&(df.celltype=='Acinar')&(df.powered),'log2FC_shrunk']` | f6be8a3 |
| l3_2_cngb_MX1_Acinar_padj | 0.00301 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | padj | gene=='MX1' & celltype=='Acinar' & powered==True | same as above | f6be8a3 |
| l3_2_cngb_IFIT3_Mural_padj | 1.96e-07 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | padj | gene=='IFIT3' & celltype=='Mural' & powered==True | `df.loc[(df.gene=='IFIT3')&(df.celltype=='Mural')&(df.powered),'padj']` | f6be8a3 |
| l3_2_cngb_CXCL13_CD4T_log2FC | 3.304 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | log2FC_shrunk | gene=='CXCL13' & celltype=='CD4_T' & powered==True | same pattern | f6be8a3 |
| l3_2_cxg_CXCL13_CD4T_log2FC | 8.439 | `cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv` | log2FC_shrunk | gene=='CXCL13' & celltype=='CD4_T' & powered==True | same pattern | f6be8a3 |
| l3_2_zen_CXCL13_T_log2FC | 6.345 | `cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv` | log2FC_shrunk | gene=='CXCL13' & celltype=='T' & powered==True | same pattern | f6be8a3 |
| l3_2_cngb_CD40_Myeloid_log2FC | 0.000003 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | log2FC_shrunk | gene=='CD40' & celltype=='Myeloid' & powered==True | same pattern | f6be8a3 |
| l3_2_cngb_CD40_Myeloid_padj | 0.780 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | padj | gene=='CD40' & celltype=='Myeloid' & powered==True | same pattern | f6be8a3 |
| l3_2_actb_neg_ctrl | PASS (padj>=0.05 all 26 powered contrasts) | `cellmech/logs/layer3_02.log` | ACTB padj | powered==True | grep ACTB layer3_02.log | f6be8a3 |
| l3_2_cngb_n_donors_case_max | 11 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | n_donors_case | powered==True | `df[df.powered].n_donors_case.max()` | f6be8a3 |
| l3_2_cngb_n_donors_ctrl_min | 3 | `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | n_donors_ctrl | powered==True | `df[df.powered].n_donors_ctrl.min()` | f6be8a3 |

**Reproduce**:
```bash
python cellmech/scripts/layer3/02a_make_pseudobulk.py 2>&1 | tee cellmech/logs/layer3_02a.log
Rscript cellmech/scripts/layer3/02_pseudobulk_de.R 2>&1 | tee cellmech/logs/layer3_02.log
```

### Output files

| File | Description |
|------|-------------|
| `cellmech/results/layer3/pseudobulk/<dataset>/` | Per-celltype TSV pseudobulk counts + donor_meta + cell_counts |
| `cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv` | DE table: 175,621 rows (11 powered celltypes + 1 skipped) |
| `cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv` | DE table: 163,955 rows (10 powered celltypes + 4 skipped) |
| `cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv` | DE table: 81,949 rows (5 powered celltypes, 0 skipped) |
| `cellmech/results/layer3/figures/02_volcano_cngb10884425.pdf` | Volcano per celltype |
| `cellmech/results/layer3/figures/02_volcano_cxg_gzmk.pdf` | Volcano per celltype |
| `cellmech/results/layer3/figures/02_volcano_zen20588865.pdf` | Volcano per celltype |
| `cellmech/logs/layer3_02a.log` | Python pseudobulk run log |
| `cellmech/logs/layer3_02.log` | R DESeq2 run log |

---

## L3-3: Pathway enrichment + IFN cell-state (GSEA / PROGENy / IFN module)

Task: L3-3 (`cellmech/scripts/layer3/03_pathway_ifn.R`, `03a_ifn_module_score.py`)
Generated: 2026-07-01
Script commit: (filled after commit)
Ranking: sign(log2FC_shrunk) * -log10(pval), powered rows only.
IFN module: 44-ISG curated list, per-cell score = mean(ISGs) - mean(100 ctrl genes per bin).
Aggregated to per-donor mean per celltype; Wilcoxon at donor level, ≥3 donors/group gate.
FDR: GSEA BH within dataset; PROGENy BH within dataset×contrast; IFN BH within contrast.

### Key cited numbers

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| l3_3_gsea_zen_IFNalpha_Myeloid_NES | 2.936 | `cellmech/results/layer3/tables/03_gsea_zen20588865.tsv` | NES | pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & celltype=='Myeloid' | `g.loc[(g.pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE')&(g.celltype=='Myeloid'),'NES']` | 0fd4fdb |
| l3_3_gsea_zen_IFNalpha_Myeloid_padj | 4.32e-08 | `cellmech/results/layer3/tables/03_gsea_zen20588865.tsv` | padj_family | pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & celltype=='Myeloid' | same | 0fd4fdb |
| l3_3_gsea_cngb_IFNalpha_Ductal_NES | 3.024 | `cellmech/results/layer3/tables/03_gsea_cngb10884425.tsv` | NES | pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & celltype=='Ductal' | same | 0fd4fdb |
| l3_3_gsea_cxg_IFNalpha_Myeloid_NES | 1.953 | `cellmech/results/layer3/tables/03_gsea_cxg_gzmk.tsv` | NES | pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & celltype=='Myeloid' | same | 0fd4fdb |
| l3_3_gsea_cxg_IFNalpha_Myeloid_padj | 0.00139 | `cellmech/results/layer3/tables/03_gsea_cxg_gzmk.tsv` | padj_family | pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & celltype=='Myeloid' | same | 0fd4fdb |
| l3_3_gsea_zen_Bcell_T_NES | 2.506 | `cellmech/results/layer3/tables/03_gsea_zen20588865.tsv` | NES | pathway=='GOBP_B_CELL_ACTIVATION' & celltype=='T' | same | 0fd4fdb |
| l3_3_gsea_zen_Bcell_T_padj | 4.32e-08 | `cellmech/results/layer3/tables/03_gsea_zen20588865.tsv` | padj_family | pathway=='GOBP_B_CELL_ACTIVATION' & celltype=='T' | same | 0fd4fdb |
| l3_3_gsea_cngb_Bcell_plasma_NES | 2.376 | `cellmech/results/layer3/tables/03_gsea_cngb10884425.tsv` | NES | pathway=='GOBP_B_CELL_ACTIVATION_INVOLVED_IN_IMMUNE_RESPONSE' & celltype=='Plasma' | same | 0fd4fdb |
| l3_3_ifn_cngb_Endothelial_SSvsCtrl_mean_case | 0.544 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | mean_IFN_case | dataset=='cngb10884425' & celltype=='Endothelial' & contrast=='SS_vs_Control' | `ifn.loc[(ifn.dataset=='cngb10884425')&(ifn.celltype=='Endothelial'),'mean_IFN_case']` | 0fd4fdb |
| l3_3_ifn_cngb_Endothelial_SSvsCtrl_pval | 0.017 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | pval | same | same | 0fd4fdb |
| l3_3_ifn_zen_Myeloid_SSAposvsCENTpos_pval | 0.00654 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | pval | dataset=='zen20588865' & celltype=='Myeloid' & contrast=='SSApos_vs_CENTpos' | same | 0fd4fdb |
| l3_3_ifn_zen_Myeloid_SSAposvsCENTpos_padj | 0.0327 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | padj | same | same | 0fd4fdb |
| l3_3_ifn_zen_T_SSAposvsCENTpos_pval | 0.0239 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | pval | dataset=='zen20588865' & celltype=='T' & contrast=='SSApos_vs_CENTpos' | same | 0fd4fdb |
| l3_3_ifn_max_donors_case | 19 | `cellmech/results/layer3/tables/03_ifn_score.tsv` | n_donors_case | max across all rows | `ifn.n_donors_case.max()` | 0fd4fdb |
| l3_3_n_isg_genes_used | 44 | `cellmech/scripts/layer3/03a_ifn_module_score.py` | ISG_LIST | cngb10884425 dataset | python3 03a_ifn_module_score.py output | 0fd4fdb |

**Reproduce**:
```bash
python3 cellmech/scripts/layer3/03a_ifn_module_score.py 2>&1 | tee -a cellmech/logs/layer3_03.log
Rscript cellmech/scripts/layer3/03_pathway_ifn.R 2>&1 | tee -a cellmech/logs/layer3_03.log
```

### Output files

| File | Description |
|------|-------------|
| `cellmech/results/layer3/tables/03_gsea_zen20588865.tsv` | GSEA table: 22,881 rows (5 celltypes × Hallmark+GO-BP) |
| `cellmech/results/layer3/tables/03_gsea_cngb10884425.tsv` | GSEA table: 49,871 rows (11 celltypes) |
| `cellmech/results/layer3/tables/03_gsea_cxg_gzmk.tsv` | GSEA table: 46,889 rows (10+ celltypes) |
| `cellmech/results/layer3/tables/03_progeny_zen20588865.tsv` | PROGENy 14-pathway × celltype (70 rows) |
| `cellmech/results/layer3/tables/03_progeny_cngb10884425.tsv` | PROGENy 14-pathway × celltype (168 rows) |
| `cellmech/results/layer3/tables/03_progeny_cxg_gzmk.tsv` | PROGENy 14-pathway × celltype (196 rows) |
| `cellmech/results/layer3/tables/03_ifn_donor_means.tsv` | Per-donor per-celltype IFN module score (652 rows, Python) |
| `cellmech/results/layer3/tables/03_ifn_score.tsv` | Donor-level Wilcoxon results: 36 rows, 4 contrasts |
| `cellmech/results/layer3/figures/03_pathway_heatmap.pdf` | Hallmark NES heatmap across celltypes × datasets |
| `cellmech/logs/layer3_03.log` | Python + R run log |

---

## L3-4: Cell-cell communication + CD40→CXCL13/TLS gap-closing (CellChat)

Task: L3-4 (`cellmech/scripts/layer3/04a_extract_lr_data.py`, `cellmech/scripts/layer3/04_cellchat.R`)
Generated: 2026-07-01
Method: LR-product fallback (mean(ligand in source_ct) × mean(receptor in target_ct) per donor); Wilcoxon SS vs Control at donor level (≥3 donors/group gate). Group-merged CellChat = descriptive/non-inferential only.
TLS-score definition: (B + Plasma + Tfh_CD4T fraction of total cells). Tfh_CD4T = CD4_T cells with mean(CXCR5,PDCD1,BCL6,ICOS) > 75th percentile. NO CXCL13 in TLS definition.

### Key cited numbers — Gap 1b-i: CD40LG–CXCL13–Tfh co-expression in CD4_T

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| l3_4_cngb_SS_frac_CXCL13pos_in_CD4T | 0.111 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_CXCL13_pos | dataset=='cngb10884425' & disease_group=='SS' | `df.loc[(df.dataset=='cngb10884425')&(df.disease_group=='SS'),'frac_CXCL13_pos']` | (see commit) |
| l3_4_cngb_SS_frac_CD40LGpos_in_CD4T | 0.214 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_CD40LG_pos | dataset=='cngb10884425' & disease_group=='SS' | same | (see commit) |
| l3_4_cngb_SS_frac_Tfh_given_CXCL13pos | 0.452 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_Tfh_given_CXCL13pos | dataset=='cngb10884425' & disease_group=='SS' | same | (see commit) |
| l3_4_cngb_SS_frac_triple_CD40LG_CXCL13_Tfh | 0.020 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_triple_CD40LG_CXCL13_Tfh | dataset=='cngb10884425' & disease_group=='SS' | same | (see commit) |
| l3_4_cngb_SS_spearman_CD40LG_CXCL13 | 0.106 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | spearman_CD40LG_CXCL13 | dataset=='cngb10884425' & disease_group=='SS' | same | (see commit) |
| l3_4_cxg_SS_frac_CXCL13pos_in_CD4T | 0.023 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_CXCL13_pos | dataset=='cxg_gzmk' & disease_group=='SS' | same | (see commit) |
| l3_4_cxg_SS_frac_Tfh_given_CXCL13pos | 0.559 | `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | frac_Tfh_given_CXCL13pos | dataset=='cxg_gzmk' & disease_group=='SS' | same | (see commit) |

### Key cited numbers — Gap 1b-ii: Donor-level bridge correlation

| result_id | value | source_file | column | row_filter | command | script_commit |
|-----------|-------|-------------|--------|-----------|---------|---------------|
| l3_4_pooled_rho_CD40LGTfh_CXCL13 | 0.503 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | rho | scope=='pooled_SS_Control' & label=='CD40LG_Tfh_frac~CXCL13_pb' | `corr.loc[(corr.scope=='pooled_SS_Control')&(corr.label=='CD40LG_Tfh_frac~CXCL13_pb'),'rho']` | (see commit) |
| l3_4_pooled_p_CD40LGTfh_CXCL13 | 9.37e-04 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | p_value | same | same | (see commit) |
| l3_4_pooled_n_CD40LGTfh_CXCL13 | 40 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | n_donors | same | same | (see commit) |
| l3_4_SS_rho_CD40LGTfh_CXCL13 | 0.826 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | rho | scope=='SS_only' & label=='CD40LG_Tfh_frac~CXCL13_pb' | same | (see commit) |
| l3_4_SS_p_CD40LGTfh_CXCL13 | 2.26e-06 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | p_value | scope=='SS_only' & label=='CD40LG_Tfh_frac~CXCL13_pb' | same | (see commit) |
| l3_4_SS_n_donors | 22 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | n_donors | scope=='SS_only' | same | (see commit) |
| l3_4_cngb_rho_LR_CD40_CXCL13 | 0.549 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | rho | scope=='cngb_all' & label=='LR_CD40_CD40LG~CXCL13_pb' | same | (see commit) |
| l3_4_cngb_p_LR_CD40_CXCL13 | 0.034 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | p_value | same | same | (see commit) |
| l3_4_LR_CD40_CD40LG_rho_TLS_pooled | 0.205 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | rho | scope=='pooled_SS_Control' & label=='LR_CD40_CD40LG~TLS_score' | same | (see commit) |
| l3_4_CD40LG_Tfh_frac_rho_TLS_pooled | 0.193 | `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | rho | scope=='pooled_SS_Control' & label=='CD40LG_Tfh_frac~TLS_score' | same | (see commit) |

**Reproduce**:
```bash
python3 cellmech/scripts/layer3/04a_extract_lr_data.py 2>&1 | tee cellmech/logs/layer3_04a_py.log
RETICULATE_PYTHON=/home/xu2/miniconda3/envs/bindeath/bin/python Rscript cellmech/scripts/layer3/04_cellchat.R 2>&1 | tee cellmech/logs/layer3_04.log
```

### Output files

| File | Description |
|------|-------------|
| `cellmech/results/layer3/tables/04_cellchat_target_pairs.tsv` | 38 targeted LR pairs from CellChatDB |
| `cellmech/results/layer3/tables/04_lr_product_raw.tsv` | 74,124 donor×ct×ct×pair LR product rows (Python) |
| `cellmech/results/layer3/tables/04_cellchat_LR_donor_level.tsv` | 4,080 donor-level Wilcoxon results across both datasets |
| `cellmech/results/layer3/tables/04_cellchat_LR_cngb10884425.tsv` | Per-dataset LR table (cngb) |
| `cellmech/results/layer3/tables/04_cellchat_LR_cxg_gzmk.tsv` | Per-dataset LR table (cxg_gzmk) |
| `cellmech/results/layer3/tables/04_cellchat_LR_pooled_descriptive.tsv` | 311 rows group-pooled CellChat (NON-INFERENTIAL) |
| `cellmech/results/layer3/tables/04b_cd40lg_cxcl13_tfh.tsv` | CD4_T co-expression summary (6 rows: 2 datasets × 3 groups) |
| `cellmech/results/layer3/tables/04c_donor_bridge_raw.tsv` | 40 donor-level bridge metrics |
| `cellmech/results/layer3/tables/04c_cd40_cxcl13_donor_correlation.tsv` | 30 Spearman correlations (5 scopes × 6 variable pairs) |
| `cellmech/results/layer3/figures/04c_cd40_bridge_scatter.pdf` | Donor scatter plots for bridge correlations |
| `cellmech/results/layer3/figures/04_cellchat_diff_cngb10884425.pdf` | CellChat circle plot (descriptive) |
| `cellmech/results/layer3/objects/cellchat_cngb10884425_SS.rds` | CellChat object: cngb SS group |
| `cellmech/results/layer3/objects/cellchat_cngb10884425_Control.rds` | CellChat object: cngb Control group |
| `cellmech/results/layer3/objects/cellchat_cxg_gzmk_SS.rds` | CellChat object: cxg SS group |
| `cellmech/results/layer3/objects/cellchat_cxg_gzmk_Control.rds` | CellChat object: cxg Control group |
| `cellmech/logs/layer3_04a_py.log` | Python extraction log |
| `cellmech/logs/layer3_04.log` | R CellChat+statistics log |

## Task 5 — B→Plasma trajectory

result_id,value,source_file,column,row_filter,command,script_commit
L3-5_cngb10884425_gate_pass,True,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,gate_pass,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_SS_terminal_plasma_frac,0.0111,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_SS_median,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_Ctrl_terminal_plasma_frac,0.0363,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_Control_median,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_abundance_wilcoxon_p,0.047255,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,wilcoxon_p,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_cd40_pseudotime_rho,0.3444,cellmech/results/layer3/tables/05_cd40_along_pseudotime.tsv,CD40,all bins,spearmanr vs bin_center,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_gate_pass,True,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,gate_pass,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_SS_terminal_plasma_frac,0.1913,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_SS_median,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_Ctrl_terminal_plasma_frac,0.1327,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_Control_median,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_abundance_wilcoxon_p,0.095159,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,wilcoxon_p,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_cd40_pseudotime_rho,-0.6867,cellmech/results/layer3/tables/05_cd40_along_pseudotime.tsv,CD40,all bins,spearmanr vs bin_center,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD

## Task 5 — B→Plasma trajectory

result_id,value,source_file,column,row_filter,command,script_commit
L3-5_cngb10884425_gate_pass,True,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,gate_pass,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_SS_terminal_plasma_frac,0.1240,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_SS_median,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_Ctrl_terminal_plasma_frac,0.2373,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_Control_median,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_abundance_wilcoxon_p,0.820623,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,wilcoxon_p,dataset=cngb10884425,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cngb10884425_cd40_pseudotime_rho,-0.3233,cellmech/results/layer3/tables/05_cd40_along_pseudotime.tsv,CD40,all bins,spearmanr vs bin_center,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_gate_pass,True,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,gate_pass,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_SS_terminal_plasma_frac,0.1913,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_SS_median,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_Ctrl_terminal_plasma_frac,0.1327,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,terminal_plasma_frac_Control_median,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_abundance_wilcoxon_p,0.095159,cellmech/results/layer3/tables/05_trajectory_abundance.tsv,wilcoxon_p,dataset=cxg_gzmk,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD
L3-5_cxg_gzmk_cd40_pseudotime_rho,-0.6867,cellmech/results/layer3/tables/05_cd40_along_pseudotime.tsv,CD40,all bins,spearmanr vs bin_center,python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD

## Task 6 — Spatial co-localization (L3-6, de-confounded 2026-07-02)

**Instrument pivot:** per-spot TLS-vs-nonTLS expression contrast is compositionally CONFOUNDED
(housekeeping ACTB out-enriches immune positive controls on every metric incl. scale-free AUC)
and is DISCARDED for inference. PRIMARY instrument = capture-level Spearman(per-capture bulk
mean log1p(CP10K), per-capture %TLS-spots). Unit = capture/donor, never spot. Reproduce all with:
`conda activate bindeath; Rscript cellmech/scripts/layer3/06_spatial.R` (log: cellmech/logs/layer3_06.log)

result_id,value,source_file,column,row_filter,command,script_commit
L3-6_perspot_confound_ACTB_auc,0.641,cellmech/results/layer3/tables/06_spatial_perspot_diagnostic.tsv,median_auc,gene=ACTB,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_perspot_confound_CD3E_auc,0.544,cellmech/results/layer3/tables/06_spatial_perspot_diagnostic.tsv,median_auc,gene=CD3E,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_perspot_confound_CD19_auc,0.511,cellmech/results/layer3/tables/06_spatial_perspot_diagnostic.tsv,median_auc,gene=CD19,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40_all24_rho,0.256,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=all24&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40_all24_p,0.227,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_value,dataset=cellxgene&subset=all24&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40_SSonly_rho,0.782,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=SS_only&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40_SSonly_p,0.0117,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_value,dataset=cellxgene&subset=SS_only&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40_SSonly_fdr,0.0282,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_adj_fdr,dataset=cellxgene&subset=SS_only&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40LG_SSonly_rho,0.742,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=SS_only&gene=CD40LG,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD40LG_SSonly_fdr,0.0282,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_adj_fdr,dataset=cellxgene&subset=SS_only&gene=CD40LG,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_MS4A1_all24_rho,0.575,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=all24&gene=MS4A1,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_MS4A1_all24_p,0.0039,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_value,dataset=cellxgene&subset=all24&gene=MS4A1,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_CD19_all24_rho,0.534,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=all24&gene=CD19,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_ACTB_all24_rho,0.190,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=all24&gene=ACTB,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_cxg_GAPDH_all24_rho,0.068,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,dataset=cellxgene&subset=all24&gene=GAPDH,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_tls_burden_SS_vs_normal_p,0.529,cellmech/results/layer3/tables/06_tls_burden_disease.tsv,wilcoxon_p,contrast=TLS_pct_SS_vs_normal,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_n_ss_donors,10,cellmech/results/layer3/tables/06_cxg_manifest.tsv,donor_id (unique),disease=Sjogren syndrome,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD

**Caveats (carry to L3-8/final review):** (a) per-spot contrast confounded → discarded; (b) SS-only n=10 captures = 10 unique donors (not pseudoreplicated) but small/underpowered + post-hoc subset (pooled all24 ns); (c) MS4A1/CD3E positive controls mildly circular with deconv-based TLS mask (mask uses B/T proportions); (d) Zenodo n=5 slides = TMA-pooled, gene-coexpression TLS proxy, descriptive-only; (e) associational, NOT causal.

### Task 6 — CONFOUND-CONTROL update (2026-07-02, post-review R1)
Reviewer (adversarial) FAILed the first capture-level framing: (1) the neg-control gate is an
all24-only property — WITHIN SS housekeeping ACTB rho≈CD40 rho; (2) %TLS is collinear with bulk
immune fraction, so raw rho does not test TLS-SPECIFICITY. Added partial Spearman(bulk,%TLS|immune_frac).
CORRECTED VERDICT: spatial evidence is INCONCLUSIVE for CD40 TLS-specific co-localization (NOT "supports").

result_id,value,source_file,column,row_filter,command,script_commit
L3-6_CD40_all24_partial_rho,-0.047,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,instrument=partial_spearman_ctrl_immunefrac&subset=all24&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_CD40_SSonly_partial_rho,0.660,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,instrument=partial_spearman_ctrl_immunefrac&subset=SS_only&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_CD40_SSonly_partial_p,0.0532,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,p_value,instrument=partial_spearman_ctrl_immunefrac&subset=SS_only&gene=CD40,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_ACTB_SSonly_raw_rho,0.770,derived,rho_spearman,within-SS raw Spearman(bulk_ACTB %TLS) n=10 -- housekeeping ~ CD40 (0.782),Rscript cellmech/scripts/layer3/06_spatial.R (Step 10 log),HEAD
L3-6_ACTB_SSonly_partial_rho,0.623,cellmech/results/layer3/tables/06_cd40_colocalization.tsv,rho_spearman,instrument=partial_spearman_ctrl_immunefrac&subset=SS_only&gene=ACTB,Rscript cellmech/scripts/layer3/06_spatial.R,HEAD
L3-6_collinearity_pctTLS_immunefrac_SS,0.61,derived,spearman,cor(pct_tls immune_frac) within SS captures,Rscript cellmech/scripts/layer3/06_spatial.R (Step 5b log),HEAD

**CORRECTED CAVEATS (supersede prior block):** spatial L3-6 = INCONCLUSIVE for CD40 TLS-specificity.
(a) per-spot contrast confounded→discarded; (b) pooled all24 CD40 rho=0.256 NS and →-0.047 (~0) after
controlling immune fraction = was bulk immune cellularity, not TLS-specific; (c) within-SS raw CD40
rho=0.782 is EXPLORATORY: post-hoc n=10 subset AND housekeeping ACTB rho=0.770≈CD40 AND ACTB partial
0.623≈CD40 partial 0.660 (CD40 partial p=0.053 df=n-3, NOT sig) → NOT confound-clean; (d) MS4A1/CD3E pos-controls mildly circular w/ deconv
TLS mask; (e) Zenodo n=5 TMA-pooled proxy descriptive. NET: spatial does NOT independently strengthen
the CD40 bridge; direction consistent w/ L3-4 but not confirmatory. Descriptive CD40=immune-expressed stands.

---

## Task 7: Cross-dataset consistency gate (L3-7)

Generated: 2026-07-02
Script: `cellmech/scripts/layer3/07_consistency.R`
Output: `cellmech/results/layer3/tables/07_layer3_consistency.tsv`

### CD40 per-finding verdicts

| result_id | value | source_file | column | row_filter | command |
|-----------|-------|-------------|--------|------------|---------|
| L3-7_CD40_DE_B_verdict | exploratory | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=CD40&finding_type=disease_DE | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40_DE_B_note | no_B_celltype_in_zen_DE;cngb_cxg_tiny_log2FC | cellmech/results/layer3/tables/07_layer3_consistency.tsv | note | target=CD40&finding_type=disease_DE | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40LG_DE_CD4T_verdict | exploratory | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=CD40LG&finding_type=disease_DE | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40LG_DE_CD4T_meta_beta | 0.0034 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | effect_summary | target=CD40LG&finding_type=disease_DE | fixed_meta(log2FC_shrunk,lfcSE) in 07_consistency.R — inverse-variance weighted (correct); prior entry of 0.0131 was an incorrect unweighted mean and is removed |
| L3-7_CD40LG_DE_CD4T_note | effect_below_threshold(|log2FC|<0.5);no_padj<0.1 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | note | target=CD40LG&finding_type=disease_DE | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40_comm_verdict | exploratory | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target~CD40LG_Tfh&finding_type=communication | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40_trajectory_verdict | exploratory | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=CD40_pseudotime&finding_type=trajectory | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CD40_spatial_verdict | exploratory | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=CD40_TLS_colocalization&finding_type=spatial | Rscript cellmech/scripts/layer3/07_consistency.R |

### CXCL13 backbone verdict

| result_id | value | source_file | column | row_filter | command |
|-----------|-------|-------------|--------|------------|---------|
| L3-7_CXCL13_DE_verdict | supported | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=CXCL13&finding_type=disease_DE | Rscript cellmech/scripts/layer3/07_consistency.R |
| L3-7_CXCL13_cngb_log2FC | 3.304 | cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv | log2FC_shrunk | gene=CXCL13&celltype=CD4_T | grep from 02_pseudobulk_de_cngb10884425.tsv |
| L3-7_CXCL13_cngb_padj | 0.0165 | cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv | padj | gene=CXCL13&celltype=CD4_T | grep from 02_pseudobulk_de_cngb10884425.tsv |
| L3-7_CXCL13_cxg_log2FC | 5.615 | cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv | log2FC_shrunk | gene=CXCL13&celltype=CD4_T | grep from 02_pseudobulk_de_cxg_gzmk.tsv |
| L3-7_CXCL13_cxg_padj | 0.00624 | cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv | padj | gene=CXCL13&celltype=CD4_T | grep from 02_pseudobulk_de_cxg_gzmk.tsv |
| L3-7_CXCL13_zen_log2FC | 3.496 | cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv | log2FC_shrunk | gene=CXCL13&celltype=T(fallback) | grep from 02_pseudobulk_de_zen20588865.tsv |
| L3-7_CXCL13_zen_padj | 0.0151 | cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv | padj | gene=CXCL13&celltype=T | grep from 02_pseudobulk_de_zen20588865.tsv |
| L3-7_CXCL13_meta_beta | computed | 07_layer3_consistency.tsv | effect_summary | target=CXCL13 | fixed_meta() in 07_consistency.R |
| L3-7_CXCL13_meta_beta | 3.866 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | effect_summary | target=CXCL13 | fixed_meta(log2FC_shrunk,lfcSE) in 07_consistency.R |
| L3-7_CXCL13_meta_SE | 0.973 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | SE_CI | target=CXCL13 | fixed_meta() in 07_consistency.R |
| L3-7_CXCL13_meta_p | 7.07e-05 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | meta_p | target=CXCL13 | fixed_meta() in 07_consistency.R |
| L3-7_CD40LG_meta_beta | 0.0034 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | effect_summary | target=CD40LG | fixed_meta() in 07_consistency.R |
| L3-7_CD40LG_meta_p | 0.905 | cellmech/results/layer3/tables/07_layer3_consistency.tsv | meta_p | target=CD40LG | fixed_meta() in 07_consistency.R |

---

## Task 8: Layer2→Layer3 Bridge + Summary (L3-8)

**Generated**: 2026-07-02
**Updated (FIX ROUND 1)**: 2026-07-02
**Script**: cellmech/scripts/layer3/08_bridge_and_figures.R
**Log**: cellmech/logs/layer3_08.log

### FIX ROUND 1 changes (2026-07-02)
- CD40 evidence_grade: DOWNGRADED from `cellularly-compatible` to `localization-compatible`
  Reason: GOBP_B_CELL_ACTIVATION is L3-7 supported via pan-glandular/structural-T celltypes with NO
  B-cell-specific confirmatory signal (per L3-7 note); does NOT qualify as independent supported context
  for CD40 B-cell compartment biology.
- SH2B3 pathway_context: UPDATED to cite Myeloid-specific IFN signal 3/3 datasets with exact NES/padj
  (see verified values below)
- Framing gate: widened from `\bstrong\b` to `\bstrongest?\b`
- summary: "strongest" replaced with non-superlative framing throughout
- MINOR m1 NOTE: reviewer claimed cngb best-padj celltype for GOBP_B_CELL_ACTIVATION is Plasma (padj=0.000233 vs Acinar padj=0.211).
  DATA VERIFICATION: actual 03_gsea_cngb10884425.tsv shows Acinar padj=4.84e-06 (LOWEST) and Plasma padj=2.33e-04.
  The current note `cngb=Acinar` is CORRECT per data. Reviewer's stated Acinar padj=0.211 is WRONG.
  No change made to 07_consistency.R for m1 (current note is accurate).

### SH2B3 Myeloid-IFN verified numbers (from 03_gsea_*.tsv)

| result_id | value | source_file | column | row_filter | command |
|-----------|-------|-------------|--------|------------|---------|
| L3-8_SH2B3_Myeloid_IFN_cngb_NES | 2.7396 | cellmech/results/layer3/tables/03_gsea_cngb10884425.tsv | NES | pathway==HALLMARK_INTERFERON_ALPHA_RESPONSE & celltype==Myeloid & inference==confirmatory | R: d[d$pathway=='HALLMARK_INTERFERON_ALPHA_RESPONSE' & d$celltype=='Myeloid',] |
| L3-8_SH2B3_Myeloid_IFN_cngb_padj | 1.965e-08 | cellmech/results/layer3/tables/03_gsea_cngb10884425.tsv | padj | same | same |
| L3-8_SH2B3_Myeloid_IFN_cxg_NES | 1.9525 | cellmech/results/layer3/tables/03_gsea_cxg_gzmk.tsv | NES | pathway==HALLMARK_INTERFERON_ALPHA_RESPONSE & celltype==Myeloid & inference==confirmatory | same |
| L3-8_SH2B3_Myeloid_IFN_cxg_padj | 1.349e-03 | cellmech/results/layer3/tables/03_gsea_cxg_gzmk.tsv | padj | same | same |
| L3-8_SH2B3_Myeloid_IFN_zen_NES | 2.9357 | cellmech/results/layer3/tables/03_gsea_zen20588865.tsv | NES | pathway==HALLMARK_INTERFERON_ALPHA_RESPONSE & celltype==Myeloid & inference==confirmatory | same |
| L3-8_SH2B3_Myeloid_IFN_zen_padj | 4.913e-08 | cellmech/results/layer3/tables/03_gsea_zen20588865.tsv | padj | same | same |

### Bridge table numbers

| result_id | value | source_file | column | row_filter | command |
|-----------|-------|-------------|--------|------------|---------|
| L3-8_CD40_evidence_grade | localization-compatible | cellmech/results/layer3/tables/08_layer2_layer3_bridge.tsv | evidence_grade | gene=CD40 | grep CD40 08_layer2_layer3_bridge.tsv | cut -f11 |
| L3-8_SH2B3_evidence_grade | cellularly-compatible | cellmech/results/layer3/tables/08_layer2_layer3_bridge.tsv | evidence_grade | gene=SH2B3 | grep SH2B3 08_layer2_layer3_bridge.tsv | cut -f11 |
| L3-8_IL12B_evidence_grade | no-cellular-data | cellmech/results/layer3/tables/08_layer2_layer3_bridge.tsv | evidence_grade | gene=IL12B | grep IL12B 08_layer2_layer3_bridge.tsv | cut -f11 |
| L3-8_STAT4_evidence_grade | localization-compatible | cellmech/results/layer3/tables/08_layer2_layer3_bridge.tsv | evidence_grade | gene=STAT4 | grep STAT4 08_layer2_layer3_bridge.tsv | cut -f11 |
| L3-8_CD40_PP_H4 | 0.6969 | results/drug/ss_target_table.tsv | PP_H4 | gene=CD40 | grep CD40 ss_target_table.tsv | cut -f20 |
| L3-8_SH2B3_PP_H4 | 0.6623 | results/drug/ss_target_table.tsv | PP_H4 | gene=SH2B3 | grep SH2B3 ss_target_table.tsv | cut -f20 |
| L3-8_IL12B_PP_H4 | 0.0090 | results/drug/ss_target_table.tsv | PP_H4 | gene=IL12B | grep IL12B ss_target_table.tsv | cut -f20 |
| L3-8_STAT4_PP_H4 | 0.0004 | results/drug/ss_target_table.tsv | PP_H4 | gene=STAT4 | grep STAT4 ss_target_table.tsv | cut -f20 |
| L3-8_CD40_top_celltype | B | cellmech/results/layer3/tables/01_target_localization.tsv | celltype_harmonized | gene=CD40&disease=SS&max(mean_expr) | awk -F'\t' '$2=="CD40"&&$4=="SS"' 01_target_localization.tsv | sort -k7rn | head -1 | cut -f3 |
| L3-8_CD40_B_mean_expr_SS | 0.681 | cellmech/results/layer3/tables/01_target_localization.tsv | mean_expr | gene=CD40&disease=SS&celltype=B | awk -F'\t' '$2=="CD40"&&$4=="SS"&&$3=="B"' 01_target_localization.tsv | cut -f7 |
| L3-8_SH2B3_top_celltype | Myeloid | cellmech/results/layer3/tables/01_target_localization.tsv | celltype_harmonized | gene=SH2B3&disease=SS&max(mean_expr) | awk -F'\t' '$2=="SH2B3"&&$4=="SS"' 01_target_localization.tsv | sort -k7rn | head -1 | cut -f3 |
| L3-8_STAT4_top_celltype | CD8_T | cellmech/results/layer3/tables/01_target_localization.tsv | celltype_harmonized | gene=STAT4&disease=SS&max(mean_expr) | awk -F'\t' '$2=="STAT4"&&$4=="SS"' 01_target_localization.tsv | sort -k7rn | head -1 | cut -f3 |
| L3-8_IL12B_localization | absent | cellmech/results/layer3/tables/01_target_localization.tsv | (absence) | gene=IL12B | grep -c "IL12B" 01_target_localization.tsv -> 0 |
| L3-8_CD40_B_DE | absent (all datasets) | cellmech/results/layer3/tables/07_layer3_consistency.tsv | note | target=CD40&finding_type=disease_DE | grep "^disease_DE.*CD40" 07_layer3_consistency.tsv |
| L3-8_GOBP_B_CELL_ACTIVATION_verdict | supported | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=GOBP_B_CELL_ACTIVATION | grep GOBP_B_CELL 07_layer3_consistency.tsv | cut -f12 |
| L3-8_IFN_verdict | supported | cellmech/results/layer3/tables/07_layer3_consistency.tsv | verdict | target=HALLMARK_INTERFERON_ALPHA_RESPONSE | grep HALLMARK_IFN 07_layer3_consistency.tsv | cut -f12 |
| L3-8_CD40_trajectory_cxg_rho | -0.687 | cellmech/results/layer3/tables/05_trajectory_abundance.tsv | cd40_pseudotime_spearman_rho | dataset=cxg_gzmk | grep cxg 05_trajectory_abundance.tsv | cut -f18 |
| L3-8_CD40_spatial_all24_rho | 0.256 | cellmech/results/layer3/tables/06_cd40_colocalization.tsv | rho_spearman | gene=CD40&subset=all24&instrument=capture_level_spearman | awk -F'\t' '$5=="CD40"&&$4=="all24"&&$2=="capture_level_spearman"' 06_cd40_colocalization.tsv | cut -f7 |
| L3-8_CD40_spatial_partial_all24_rho | -0.047 | cellmech/results/layer3/tables/06_cd40_colocalization.tsv | rho_spearman | gene=CD40&subset=all24&instrument=partial_spearman_ctrl_immunefrac | awk -F'\t' '$5=="CD40"&&$4=="all24"&&$2=="partial_spearman_ctrl_immunefrac"' 06_cd40_colocalization.tsv | cut -f7 |
| L3-8_cngb_n_SS | 11 | cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv | n_donors_case | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_cngb10884425.tsv | cut -f12 | sort -n | tail -1 |
| L3-8_cngb_n_ctrl | 5 | cellmech/results/layer3/tables/02_pseudobulk_de_cngb10884425.tsv | n_donors_ctrl | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_cngb10884425.tsv | cut -f13 | sort -n | tail -1 |
| L3-8_cxg_n_SS | 11 | cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv | n_donors_case | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_cxg_gzmk.tsv | cut -f12 | sort -n | tail -1 |
| L3-8_cxg_n_ctrl | 14 | cellmech/results/layer3/tables/02_pseudobulk_de_cxg_gzmk.tsv | n_donors_ctrl | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_cxg_gzmk.tsv | cut -f13 | sort -n | tail -1 |
| L3-8_zen_n_SS | 17 | cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv | n_donors_case | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_zen20588865.tsv | cut -f12 | sort -n | tail -1 |
| L3-8_zen_n_Sicca | 8 | cellmech/results/layer3/tables/02_pseudobulk_de_zen20588865.tsv | n_donors_ctrl | powered=TRUE | awk -F'\t' '$14=="TRUE"' 02_pseudobulk_de_zen20588865.tsv | cut -f13 | sort -n | tail -1 |

**Reproduce**: `Rscript cellmech/scripts/layer3/08_bridge_and_figures.R 2>&1 | tee cellmech/logs/layer3_08.log`

### Task 8 — final-review provenance additions (2026-07-02)
result_id,value,source_file,column,row_filter,command,script_commit
L3-8_SH2B3_Myeloid_mean_expr_cngb_SS,0.4844,cellmech/results/layer3/tables/01_target_localization.tsv,mean_expr,gene=SH2B3&celltype_harmonized=Myeloid&dataset=cngb10884425&disease=SS,awk-F'\t' '$2=="SH2B3"&&$3=="Myeloid"&&$1=="cngb10884425"&&$4=="SS"{print $7}',8a70c67
L3-8_comm_cxg_Tfh_CXCL13_rho,0.278,cellmech/results/layer3/tables/07_layer3_consistency.tsv,per_dataset_effects(cxg),finding_type=communication,see 07 communication row per_dataset_effects; underlying=04c donor-level within-cxg-SS Spearman(CD40Lg-Tfh-frac vs CXCL13),8a70c67

## SUPP — supplementary co-expression / stromal-relay analyses (recorded 2026-07-02 post-audit)
Exploratory/descriptive, cngb-carried. Scripts: cellmech/scripts/layer3/supp_cd4t_subcluster.py, supp_lt_axis_lr.py

result_id,value,source_file,column,row_filter,command,script_commit
SUPP1_cd40lg_cxcl13_fisherOR_cngb,2.162,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,fisher_OR,dataset=cngb&scope=all_CD4T,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP1_cd40lg_cxcl13_fisherP_cngb,1.32e-12,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,fisher_p,dataset=cngb&scope=all_CD4T,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP1_n_double_pos_cngb,160,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,n_double_pos (vs exp 97.5),dataset=cngb&scope=all_CD4T,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP1_cd40lg_cxcl13_fisherOR_cxg,1.984,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,fisher_OR,dataset=cxg&scope=all_CD4T,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP1_cd40lg_cxcl13_fisherP_cxg,0.0339,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,fisher_p,dataset=cxg&scope=all_CD4T,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP1_across_cluster_rho_cngb,0.606,cellmech/results/layer3/tables/supp_cd4t_coexpr_stats.tsv,spearman_rho,dataset=cngb&scope=across_clusters,python cellmech/scripts/layer3/supp_cd4t_subcluster.py,bda4674
SUPP2_cngb_pairs_up_dir,18/18,cellmech/results/layer3/tables/supp_lt_axis_lr_summary.tsv,n_pairs_up_dir/n_powered_pairs,dataset=cngb,python cellmech/scripts/layer3/supp_lt_axis_lr.py,bda4674
SUPP2_cngb_pairs_up_sig,7,cellmech/results/layer3/tables/supp_lt_axis_lr_summary.tsv,n_pairs_up_sig_p05,dataset=cngb,python cellmech/scripts/layer3/supp_lt_axis_lr.py,bda4674
SUPP2_cngb_downstream_rho,0.482,cellmech/results/layer3/tables/supp_lt_axis_lr_summary.tsv,downstream_corr_all_rho (p=0.0585 n=16),dataset=cngb,python cellmech/scripts/layer3/supp_lt_axis_lr.py,bda4674
SUPP2_cxg_pairs_up_dir,5/12,cellmech/results/layer3/tables/supp_lt_axis_lr_summary.tsv,n_pairs_up_dir/n_powered_pairs (0 sig),dataset=cxg,python cellmech/scripts/layer3/supp_lt_axis_lr.py,bda4674
