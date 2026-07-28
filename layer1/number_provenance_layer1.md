# Layer 1 number provenance

result_id	value	source_file	column	row_filter	command	script
L1-0_GSE173808_samples	114	layer1/results/tables/00_preprocess_qc.tsv	samples	cohort==GSE173808	Rscript layer1/scripts/00_preprocess.R	00_preprocess.R 
L1-0_GSE173808_unique_donors	59	layer1/results/tables/00_preprocess_qc.tsv	unique_donors	cohort==GSE173808	Rscript layer1/scripts/00_preprocess.R	00_preprocess.R 
L1-0_GSE173808_immune_fraction_p	3.298e-08	layer1/results/tables/00_preprocess_qc.tsv	immune_fraction_wilcox_p	cohort==GSE173808	Rscript layer1/scripts/00_preprocess.R	00_preprocess.R 
L1-0_GSE40611_samples	49	layer1/results/tables/00_preprocess_qc.tsv	samples	cohort==GSE40611	Rscript layer1/scripts/00_preprocess.R	00_preprocess.R 
L1-1_primary_soft_power	2	layer1/results/tables/01_wgcna_primary_qc.tsv	soft_power	cohort==GSE173808&tissue==labial	Rscript layer1/scripts/01_wgcna_primary.R	01_wgcna_primary.R 
L1-1_primary_n_modules	10	layer1/results/tables/01_wgcna_primary_qc.tsv	n_modules	cohort==GSE173808&tissue==labial	Rscript layer1/scripts/01_wgcna_primary.R	01_wgcna_primary.R 
L1-1_primary_grey_fraction	0.2344	layer1/results/tables/01_wgcna_primary_qc.tsv	grey_fraction	cohort==GSE173808&tissue==labial	Rscript layer1/scripts/01_wgcna_primary.R	01_wgcna_primary.R 
L1-2_ifn_module	turquoise	layer1/results/tables/02_positive_controls_primary.tsv	module	control==IFN	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-2_ifn_module_padj_SS	5.022e-05	layer1/results/tables/02_module_trait_primary.tsv	padj_SS	module==turquoise	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-2_tls_module	turquoise	layer1/results/tables/02_positive_controls_primary.tsv	module	control==TLS_GC	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-3_CD40_module	grey	layer1/results/tables/03_cd40_module_primary.tsv	module	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_kME	-0.5456	layer1/results/tables/03_cd40_module_primary.tsv	kME_own	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_raw_cor_SS	0.3529	layer1/results/tables/03_cd40_module_primary.tsv	cd40_raw_cor_SS	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_verdict_primary	co-expression-silent	layer1/results/tables/03_cd40_module_primary.tsv	verdict	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-4_common_genes	5510	layer1/results/tables/04_module_preservation.tsv	common_genes	script-derived	Rscript layer1/scripts/04_preservation.R	04_preservation.R 
L1-4_GSE40611_soft_power	6	layer1/results/tables/04_softpower_GSE40611.tsv	Power	chosen first R2>=0.8	Rscript layer1/scripts/04_preservation.R	04_preservation.R 
L1-4_CD40_primary_module_Zsummary	4.896	layer1/results/tables/04_cd40_replication.tsv	primary_module_Zsummary	gene==CD40	Rscript layer1/scripts/04_preservation.R	04_preservation.R 
L1-5_pseudobulk_samples	41	layer1/results/tables/05_cd40_pseudobulk_module.tsv	n_samples	gene==CD40	Rscript layer1/scripts/05_wgcna_pseudobulk.R	05_wgcna_pseudobulk.R 
L1-5_CD40_pseudobulk_module	turquoise	layer1/results/tables/05_cd40_pseudobulk_module.tsv	module	gene==CD40	Rscript layer1/scripts/05_wgcna_pseudobulk.R	05_wgcna_pseudobulk.R 
L1-2_ifn_module	turquoise	layer1/results/tables/02_positive_controls_primary.tsv	module	control==IFN	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-2_ifn_module_padj_SS	5.022e-05	layer1/results/tables/02_module_trait_primary.tsv	padj_SS	module==turquoise	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-2_tls_module	turquoise	layer1/results/tables/02_positive_controls_primary.tsv	module	control==TLS_GC	Rscript layer1/scripts/02_module_trait.R	02_module_trait.R 
L1-3_CD40_module	grey	layer1/results/tables/03_cd40_module_primary.tsv	module	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_kME	-0.5456	layer1/results/tables/03_cd40_module_primary.tsv	kME_own	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_raw_cor_SS	0.3529	layer1/results/tables/03_cd40_module_primary.tsv	cd40_raw_cor_SS	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-3_CD40_verdict_primary	co-expression-silent	layer1/results/tables/03_cd40_module_primary.tsv	verdict	gene==CD40	Rscript layer1/scripts/03_cd40_hub.R	03_cd40_hub.R 
L1-6_overall_CD40_coexpression_status	co-expression-silent	layer1/results/tables/06_cd40_coexpression_verdict.tsv	coexpression_status	gene==CD40	Rscript layer1/scripts/06_summary.R	06_summary.R 
L1-6_primary_CD40_partial_all_lineage_p	0.858	layer1/results/tables/03_cd40_module_primary.tsv	partial_all_lineage_p	gene==CD40	Rscript layer1/scripts/06_summary.R	06_summary.R 
L1-6_overall_CD40_coexpression_status	co-expression-silent	layer1/results/tables/06_cd40_coexpression_verdict.tsv	coexpression_status	gene==CD40	Rscript layer1/scripts/06_summary.R	06_summary.R 
L1-6_primary_CD40_partial_all_lineage_p	0.858	layer1/results/tables/03_cd40_module_primary.tsv	partial_all_lineage_p	gene==CD40	Rscript layer1/scripts/06_summary.R	06_summary.R 
