# Number provenance

Every cited number → file path + column + one-line reproduce command.

## FinnGen R12 M13_SJOGREN case/control N (Task 1 — 2026-06-30)

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| n_cases | 3309 | https://r12.finngen.fi/api/pheno/M13_SJOGREN | `num_cases` | `curl -s https://r12.finngen.fi/api/pheno/M13_SJOGREN \| python3 -c "import json,sys; d=json.load(sys.stdin); print(d['num_cases'])"` |
| n_controls | 484260 | https://r12.finngen.fi/api/pheno/M13_SJOGREN | `num_controls` | `curl -s https://r12.finngen.fi/api/pheno/M13_SJOGREN \| python3 -c "import json,sys; d=json.load(sys.stdin); print(d['num_controls'])"` |

Cross-validated: same API returns 137839/310260 for K11_GINGIVITIS_PERIODONTAL, matching periodontistMR/config.yaml verified values exactly.
Written to config.yaml: `finngen_ss.primary.n_cases` / `finngen_ss.primary.n_controls`.

## FinnGen R12 M13_SJOGREN harmonized output (Task 2 — 2026-06-30)

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| row_count | 21326860 | `data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz` | all rows | `zcat data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz \| tail -n +2 \| wc -l` |
| Neff | 13146 | computed from n_cases=3309, n_controls=484260 | `N` column | `echo "round(4/(1/3309+1/484260))" \| R --no-save -q` |
| bad_se | 0 | `data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz` | `se` column | `zcat data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz \| awk -F'\t' 'NR>1 && ($8<=0||$8=="NA"){c++} END{print c+0}'` |
| CD40_region_rows | 372 | tabix chr20:46100000-46150000 | — | `tabix data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz chr20:46100000-46150000 \| wc -l` |
| MHC_region_rows | 519 | tabix chr6:32000000-32100000 | — | `tabix data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz chr6:32000000-32100000 \| wc -l` |

## Task 3 — Proteome-wide cis-pQTL MR (2026-07-01)

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| exposure_instruments | 7709 | `data/synapse/ukb-e5-0.001.csv` | all rows excl. header | `wc -l data/synapse/ukb-e5-0.001.csv` |
| exposure_proteins | 2108 | `data/synapse/ukb-e5-0.001.csv` | `UniProt` unique | `python3 -c "import pandas as pd; e=pd.read_csv('data/synapse/ukb-e5-0.001.csv'); print(e.UniProt.nunique())"` |
| harmonized_ivs | 6980 | `results/mr/ss_pqtl_mr.tsv` | sum(n_iv) | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print(m.n_iv.sum())"` |
| proteins_tested | 2056 | `results/mr/ss_pqtl_mr.tsv` | row count | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print(len(m))"` |
| bonferroni_thr | 2.43e-05 | computed | 0.05/2056 | `python3 -c "print(0.05/2056)"` |
| n_bonf_hits | 18 | `results/mr/ss_pqtl_mr.tsv` | sig==BONF | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print((m.sig=='BONF').sum())"` |
| CD40_pval | 0.005474 | `results/mr/ss_pqtl_mr.tsv` | Gene==CD40, pval | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print(m.loc[m.Gene=='CD40','pval'].values)"` |
| IL12B_pval | 0.005264 | `results/mr/ss_pqtl_mr.tsv` | Gene==IL12B, pval | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print(m.loc[m.Gene=='IL12B','pval'].values)"` |
| SH2B3_pval | 0.000771 | `results/mr/ss_pqtl_mr.tsv` | Gene==SH2B3, pval | `python3 -c "import pandas as pd; m=pd.read_csv('results/mr/ss_pqtl_mr.tsv',sep='\t'); print(m.loc[m.Gene=='SH2B3','pval'].values)"` |

## Task 7 — eQTL-MR + coloc of IFN hubs (2026-07-01)

### Full cis-region cache row counts (Step 1b)

| Gene | Rows | Source | Reproduce |
|------|------|--------|-----------|
| TYK2 | 6995 | `data/processed/eqtlgen_full_cis_hg38/TYK2_cis_hg38.tsv.gz` | `zcat data/processed/eqtlgen_full_cis_hg38/TYK2_cis_hg38.tsv.gz \| tail -n +2 \| wc -l` |
| STAT4 | 5520 | `data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz` | `zcat data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz \| tail -n +2 \| wc -l` |
| IRF5 | 6674 | `data/processed/eqtlgen_full_cis_hg38/IRF5_cis_hg38.tsv.gz` | `zcat data/processed/eqtlgen_full_cis_hg38/IRF5_cis_hg38.tsv.gz \| tail -n +2 \| wc -l` |
| STAT1 | 5603 | `data/processed/eqtlgen_full_cis_hg38/STAT1_cis_hg38.tsv.gz` | `zcat data/processed/eqtlgen_full_cis_hg38/STAT1_cis_hg38.tsv.gz \| tail -n +2 \| wc -l` |
| SPI1 | 4569 | `data/processed/eqtlgen_full_cis_hg38/SPI1_cis_hg38.tsv.gz` | `zcat data/processed/eqtlgen_full_cis_hg38/SPI1_cis_hg38.tsv.gz \| tail -n +2 \| wc -l` |

### MR results (Step 2)

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| STAT4_n_iv | 1 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `n_iv` | `awk -F'\t' '$1=="STAT4"{print $2}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| STAT4_b | -2.162 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `b` | `awk -F'\t' '$1=="STAT4"{print $4}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| STAT4_p | 2.007e-04 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `p` | `awk -F'\t' '$1=="STAT4"{print $6}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| STAT4_OR | 0.115 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `OR` | `awk -F'\t' '$1=="STAT4"{print $7}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| IRF5_n_iv | 9 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `n_iv` | `awk -F'\t' '$1=="IRF5"{print $2}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| IRF5_b | -0.1185 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `b` | `awk -F'\t' '$1=="IRF5"{print $4}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| IRF5_p | 0.055 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `p` | `awk -F'\t' '$1=="IRF5"{print $6}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| STAT1_n_iv | 2 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `n_iv` | `awk -F'\t' '$1=="STAT1"{print $2}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| TYK2_n_iv | 3 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `n_iv` | `awk -F'\t' '$1=="TYK2"{print $2}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| SPI1_n_iv | 2 | `results/eqtl_mr/ss_ifn_hubs.tsv` | `n_iv` | `awk -F'\t' '$1=="SPI1"{print $2}' results/eqtl_mr/ss_ifn_hubs.tsv` |
| bonferroni_alpha_hub | 0.01 | computed | 0.05/5 hubs | `echo "0.05/5" \| bc -l` |
| n_bonf_sig_hubs | 1 | `results/eqtl_mr/ss_ifn_hubs.tsv` | sig_hub==BONF_hub | `awk -F'\t' 'NR>1 && $9=="BONF_hub"{c++} END{print c+0}' results/eqtl_mr/ss_ifn_hubs.tsv` |

### Coloc results (Step 3)

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| TYK2_PP_H4 | 0.084 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="TYK2"{print $7}' results/coloc/ss_ifn_hubs_coloc.tsv` |
| STAT4_PP_H4 | 0.000 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="STAT4"{print $7}' results/coloc/ss_ifn_hubs_coloc.tsv` |
| IRF5_PP_H4 | 0.000 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="IRF5"{print $7}' results/coloc/ss_ifn_hubs_coloc.tsv` |
| STAT1_PP_H4 | 0.000 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="STAT1"{print $7}' results/coloc/ss_ifn_hubs_coloc.tsv` |
| SPI1_PP_H4 | 0.033 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="SPI1"{print $7}' results/coloc/ss_ifn_hubs_coloc.tsv` |
| n_pass_coloc | 0 | `results/coloc/ss_ifn_hubs_coloc.tsv` | `pass==TRUE` | `awk -F'\t' 'NR>1 && $8=="TRUE"{c++} END{print c+0}' results/coloc/ss_ifn_hubs_coloc.tsv` |

## Stage 2.2b — MHC-aware SuSiE fine-mapping + coloc (Task 6 — 2026-07-01)

Script: `scripts/03_coloc/09_susie_mhc_generic.R`  
Driver: `scripts/03_coloc/run_susie_mhc.sh` / `run_susie_remaining.sh`  
Summary output: `results/coloc/ss_mhc_susie_summary.tsv`  
Per-gene coloc pairs: `results/tables/susie_mhc_<GENE>.tsv`  
Per-gene RDS: `data/processed/susie_mhc_<GENE>/<GENE>_susie.rds`

### Fixed parameters

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| SS_s | 0.006787317241252 | `results/audit/ss_outcome_meta.tsv` | `s` | `awk -F'\t' 'NR==2{print $2}' results/audit/ss_outcome_meta.tsv` |
| SS_N | 487569 | `results/audit/ss_outcome_meta.tsv` | `n_total` | `awk -F'\t' 'NR==2{print $1}' results/audit/ss_outcome_meta.tsv` |
| MHC_proteins_tested | 18 | `config.yaml` | `targets.mhc_proteins` | `python3 -c "import yaml; c=yaml.safe_load(open('config.yaml')); print(len(c['targets']['mhc_proteins']))"` |
| SuSiE_window_primary | ±500kb | hardcoded | — | see line WIN_PRIMARY in script |
| SuSiE_L_primary | 10 | hardcoded | — | see line L_PRIMARY in script |
| coloc_p12 | 5e-6 | hardcoded | — | `grep "p12" scripts/03_coloc/09_susie_mhc_generic.R \| head -1` |
| cs_agreement_threshold | PP.H4 >= 0.8 | hardcoded | — | `grep "0.8" scripts/03_coloc/09_susie_mhc_generic.R` |

### Per-gene results (from ss_mhc_susie_summary.tsv)

Reproduce any row: `SS_ROOT=/mnt/data3t/ss综合征 GENE_SYM=<GENE> GENE_CHR=6 GENE_TSS_HG38=<TSS> PQTL_DIR=<path> Rscript scripts/03_coloc/09_susie_mhc_generic.R`  
View full table: `column -t results/coloc/ss_mhc_susie_summary.tsv`

| Gene | n_snp | n_cs_pqtl | n_cs_gwas | best_PP_H4 | cs_agreement | cs_unstable | Source row |
|------|-------|-----------|-----------|------------|--------------|-------------|------------|
| FKBPL | 5640 | 6 | 4 | 1 | TRUE | TRUE | `awk -F'\t' '$1=="FKBPL"' results/coloc/ss_mhc_susie_summary.tsv` |
| MICA | 9525 | 10 | 9 | 0 | FALSE | FALSE | `awk -F'\t' '$1=="MICA"' results/coloc/ss_mhc_susie_summary.tsv` |
| HLA-E | 4655 | 10 | 3 | 1 | TRUE | FALSE | `awk -F'\t' '$1=="HLA-E"' results/coloc/ss_mhc_susie_summary.tsv` |
| AGER | 6637 | 8 | 4 | 0 | FALSE | TRUE | `awk -F'\t' '$1=="AGER"' results/coloc/ss_mhc_susie_summary.tsv` |
| (remaining 14 genes) | — | — | — | — | — | — | `awk -F'\t' 'NR>1' results/coloc/ss_mhc_susie_summary.tsv` |

## Stage 2.2a — pQTL coloc non-MHC candidates (Task 5 — 2026-07-01)

Discovery files: `data/pqtl/ukb_ppp_full/<GENE_DIR>/discovery_chr<N>_*.gz`  
Coloc script: `scripts/03_coloc/06_pqtl_coloc_ss.R`  
Combined output: `results/coloc/ss_pqtl_coloc.tsv`  
Outcome N/s: read from `results/audit/ss_outcome_meta.tsv` (Ncase=3309, Ntotal=487569, s=0.006787)  
Reproduce any row: `SS_ROOT=/mnt/data3t/ss综合征 GENE_SYM=<GENE> GENE_CHR=<CHR> GENE_TSS_HG38=<TSS> PQTL_DIR=data/pqtl/ukb_ppp_full/<DIR> WIN_BP=1000000 Rscript scripts/03_coloc/06_pqtl_coloc_ss.R`

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| CD40_n_snp | 6853 | `results/coloc/ss_pqtl_coloc.tsv` | `n_snp` | `awk -F'\t' '$1=="CD40"{print $4}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_PP_H3 | 0.107 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H3` | `awk -F'\t' '$1=="CD40"{print $8}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_PP_H4 | 0.697 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="CD40"{print $9}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_pass | FALSE | `results/coloc/ss_pqtl_coloc.tsv` | `pass` | `awk -F'\t' '$1=="CD40"{print $10}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_dir_consistent | TRUE | `results/coloc/ss_pqtl_coloc.tsv` | `dir_consistent` | `awk -F'\t' '$1=="CD40"{print $13}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_discovery_file | `data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation/discovery_chr20_CD40:P25942:OID20724:v1:Inflammation.gz` | disk | path | `ls data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation/discovery_chr20_*.gz` |
| IL12B_n_snp | 6655 | `results/coloc/ss_pqtl_coloc.tsv` | `n_snp` | `awk -F'\t' '$1=="IL12B"{print $4}' results/coloc/ss_pqtl_coloc.tsv` |
| IL12B_PP_H3 | 0.501 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H3` | `awk -F'\t' '$1=="IL12B"{print $8}' results/coloc/ss_pqtl_coloc.tsv` |
| IL12B_PP_H4 | 0.009 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="IL12B"{print $9}' results/coloc/ss_pqtl_coloc.tsv` |
| IL12B_pass | FALSE | `results/coloc/ss_pqtl_coloc.tsv` | `pass` | `awk -F'\t' '$1=="IL12B"{print $10}' results/coloc/ss_pqtl_coloc.tsv` |
| IL12B_dir_consistent | TRUE | `results/coloc/ss_pqtl_coloc.tsv` | `dir_consistent` | `awk -F'\t' '$1=="IL12B"{print $13}' results/coloc/ss_pqtl_coloc.tsv` |
| SH2B3_n_snp | 3571 | `results/coloc/ss_pqtl_coloc.tsv` | `n_snp` | `awk -F'\t' '$1=="SH2B3"{print $4}' results/coloc/ss_pqtl_coloc.tsv` |
| SH2B3_PP_H3 | 0.179 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H3` | `awk -F'\t' '$1=="SH2B3"{print $8}' results/coloc/ss_pqtl_coloc.tsv` |
| SH2B3_PP_H4 | 0.662 | `results/coloc/ss_pqtl_coloc.tsv` | `PP_H4` | `awk -F'\t' '$1=="SH2B3"{print $9}' results/coloc/ss_pqtl_coloc.tsv` |
| SH2B3_pass | FALSE | `results/coloc/ss_pqtl_coloc.tsv` | `pass` | `awk -F'\t' '$1=="SH2B3"{print $10}' results/coloc/ss_pqtl_coloc.tsv` |
| SH2B3_dir_consistent | TRUE | `results/coloc/ss_pqtl_coloc.tsv` | `dir_consistent` | `awk -F'\t' '$1=="SH2B3"{print $13}' results/coloc/ss_pqtl_coloc.tsv` |

## Task 8 — Tissue concordance + SMR/HEIDI (2026-07-01)

### GTEx/eQTLGen direction concordance: `results/validation/ss_gtex_concordance.tsv`

Column names verified before use. Full schema:
`gene source tissue tissue_lead_snp tissue_slope tissue_slope_sign tissue_pval ss_mr_dir concordant note`

Data sources:
- UKB-PPP discovery files: `data/pqtl/ukb_ppp_full/<GENE>_*/discovery_chr<N>_*.gz`
  Cols: `CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA`
  (verified: `zcat data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation/discovery_chr20_*.gz | head -1`)
- eQTLGen significant: `data/processed/eqtlgen_signif_grch38.tsv.gz`
  Cols: `SNP chr pos effect_allele other_allele eaf beta se pval Zscore N Gene gene_symbol GeneChr GenePos FDR BonferroniP`
  (verified: `zcat data/processed/eqtlgen_signif_grch38.tsv.gz | head -1`)
- STAT4 full-cis cache: `data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz`
  Cols: `SNP chr pos effect_allele other_allele eaf MAF beta_e se_e varbeta_e Zscore Pvalue NrSamples gene_symbol Gene FDR BonferroniP`
  (verified: `zcat data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz | head -1`)
- GTEx egenes: `data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.egenes.txt.gz`
  Cols (first 5): `gene_id gene_name gene_chr gene_start gene_end ...`
  (verified: `zcat data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.egenes.txt.gz | head -1 | cut -f1-5`)
- GTEx signif pairs: `data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.signif_variant_gene_pairs.txt.gz`
  Cols: `variant_id gene_id tss_distance ma_samples ma_count maf pval_nominal slope slope_se pval_nominal_threshold min_pval_nominal pval_beta`
  (verified: `zcat data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.signif_variant_gene_pairs.txt.gz | head -1`)

Reproduce script: `SS_ROOT=/mnt/data3t/ss综合征 Rscript scripts/03_coloc/04_gtex_tissue_concordance_ss.R`

**Concordance semantics (M1):** `concordant = sign(tissue eQTL/pQTL slope, aligned to exposure effect allele) == sign(exposure instrument lead beta)` at the MATCHED lead SNP (same chr+pos). This measures tissue-vs-instrument allele-direction agreement only — NOT agreement with the SS MR outcome direction. `ss_mr_dir` (direction of MR effect on SS risk) is a separate reported column. Allele alignment: if eQTLGen/GTEx effect_allele == exposure other_allele, beta sign is flipped before comparison; if alleles cannot be reconciled → NA. concordant=NA when: (a) no significant eQTL in tissue, (b) tissue/blood index SNP position differs from exposure lead (different_index_snp), or (c) the check would be a self-comparison tautology (STAT4 blood).

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| CD40_salivary_concordance | NA | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="CD40" && $3=="GTEx_Minor_Salivary_Gland"{print $9}' results/validation/ss_gtex_concordance.tsv` |
| CD40_salivary_note | no_significant_eqtl_in_tissue (no_signif_eqtl) | `results/validation/ss_gtex_concordance.tsv` | `note` | `awk -F'\t' '$1=="CD40" && $3=="GTEx_Minor_Salivary_Gland"{print $10}' results/validation/ss_gtex_concordance.tsv` |
| CD40_blood_lead_snp | rs4810485 | `results/validation/ss_gtex_concordance.tsv` | `tissue_lead_snp` | `awk -F'\t' '$1=="CD40" && $3=="eQTLGen_Blood"{print $4}' results/validation/ss_gtex_concordance.tsv` |
| CD40_blood_slope | 0.2879 (allele-flipped: eQTLGen raw beta=-0.2879 at pos 46119308, effect_allele=T aligned to pQTL effect_allele=G) | `results/validation/ss_gtex_concordance.tsv` | `tissue_slope` | `awk -F'\t' '$1=="CD40" && $3=="eQTLGen_Blood"{print $5}' results/validation/ss_gtex_concordance.tsv` |
| CD40_blood_pval | 2.72e-222 | `results/validation/ss_gtex_concordance.tsv` | `tissue_pval` | `awk -F'\t' '$1=="CD40" && $3=="eQTLGen_Blood"{print $7}' results/validation/ss_gtex_concordance.tsv` |
| CD40_blood_concordant | TRUE (matched_lead allele-flipped; pQTL beta=+0.424 G-allele, eQTLGen aligned beta=+0.288 G-allele; same sign) | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="CD40" && $3=="eQTLGen_Blood"{print $9}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_salivary_snp | chr12_111672025_G_C_b38 | `results/validation/ss_gtex_concordance.tsv` | `tissue_lead_snp` | `awk -F'\t' '$1=="SH2B3" && $3=="GTEx_Minor_Salivary_Gland"{print $4}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_salivary_concordance | NA | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="SH2B3" && $3=="GTEx_Minor_Salivary_Gland"{print $9}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_salivary_note | salivary eQTL exists but lead SNP differs from pQTL lead; concordance NA (different index SNP) | `results/validation/ss_gtex_concordance.tsv` | `note` | `awk -F'\t' '$1=="SH2B3" && $3=="GTEx_Minor_Salivary_Gland"{print $10}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_blood_lead_snp | rs587914 (eQTLGen signif lead; exposure lead pos=111473764 absent from eQTLGen signif) | `results/validation/ss_gtex_concordance.tsv` | `tissue_lead_snp` | `awk -F'\t' '$1=="SH2B3" && $3=="eQTLGen_Blood"{print $4}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_blood_slope | -0.2276 (eQTLGen signif lead, NOT at exposure lead pos; reported for info only) | `results/validation/ss_gtex_concordance.tsv` | `tissue_slope` | `awk -F'\t' '$1=="SH2B3" && $3=="eQTLGen_Blood"{print $5}' results/validation/ss_gtex_concordance.tsv` |
| SH2B3_blood_concordant | NA (different_index_snp_no_position_match; exposure lead pos=111473764 not in eQTLGen signif) | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="SH2B3" && $3=="eQTLGen_Blood"{print $9}' results/validation/ss_gtex_concordance.tsv` |
| STAT4_salivary_concordance | NA | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="STAT4" && $3=="GTEx_Minor_Salivary_Gland"{print $9}' results/validation/ss_gtex_concordance.tsv` |
| STAT4_blood_lead_snp | rs16833249 | `results/validation/ss_gtex_concordance.tsv` | `tissue_lead_snp` | `awk -F'\t' '$1=="STAT4" && $3=="eQTLGen_Blood"{print $4}' results/validation/ss_gtex_concordance.tsv` |
| STAT4_blood_slope | -0.0554 | `results/validation/ss_gtex_concordance.tsv` | `tissue_slope` | `awk -F'\t' '$1=="STAT4" && $3=="eQTLGen_Blood"{print $5}' results/validation/ss_gtex_concordance.tsv` |
| STAT4_blood_concordant | NA (cis lead IS the eQTLGen blood data source; not a separate check — tautology) | `results/validation/ss_gtex_concordance.tsv` | `concordant` | `awk -F'\t' '$1=="STAT4" && $3=="eQTLGen_Blood"{print $9}' results/validation/ss_gtex_concordance.tsv` |

### SMR/HEIDI results: `results/validation/ss_smr_heidi.tsv`

Column names verified from actual SMR 1.3.1 output:
`.smr file cols: probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 Freq b_GWAS se_GWAS p_GWAS b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI`
(verified: `head -1 data/processed/besd/CD40_smr.smr`)

Output TSV cols: `gene kind b_SMR se_SMR p_SMR p_HEIDI n_snp_heidi heidi_linkage smr_status`

BESD built from: `data/processed/besd/<GENE>_besd.{besd,esi,epi}`
SS GWAS .ma files: `data/processed/besd/<GENE>_finngen.ma`
LD reference: `data/reference/1000G_EUR_hg38/EUR.{bed,bim,fam}`

Reproduce: `bash scripts/03_coloc/03_smr_heidi_ss.sh 2>&1 | tee logs/smr_heidi.log`

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| CD40_b_SMR | -0.217891 | `results/validation/ss_smr_heidi.tsv` | `b_SMR` | `awk -F'\t' '$1=="CD40"{print $3}' results/validation/ss_smr_heidi.tsv` |
| CD40_se_SMR | 0.0649409 | `results/validation/ss_smr_heidi.tsv` | `se_SMR` | `awk -F'\t' '$1=="CD40"{print $4}' results/validation/ss_smr_heidi.tsv` |
| CD40_p_SMR | 7.93e-04 | `results/validation/ss_smr_heidi.tsv` | `p_SMR` | `awk -F'\t' '$1=="CD40"{print $5}' results/validation/ss_smr_heidi.tsv` |
| CD40_p_HEIDI | 0.686 | `results/validation/ss_smr_heidi.tsv` | `p_HEIDI` | `awk -F'\t' '$1=="CD40"{print $6}' results/validation/ss_smr_heidi.tsv` |
| CD40_nsnp_heidi | 20 | `results/validation/ss_smr_heidi.tsv` | `n_snp_heidi` | `awk -F'\t' '$1=="CD40"{print $7}' results/validation/ss_smr_heidi.tsv` |
| CD40_heidi_linkage | FALSE | `results/validation/ss_smr_heidi.tsv` | `heidi_linkage` | `awk -F'\t' '$1=="CD40"{print $8}' results/validation/ss_smr_heidi.tsv` |
| SH2B3_b_SMR | 1.31246 | `results/validation/ss_smr_heidi.tsv` | `b_SMR` | `awk -F'\t' '$1=="SH2B3"{print $3}' results/validation/ss_smr_heidi.tsv` |
| SH2B3_p_SMR | 1.71e-03 | `results/validation/ss_smr_heidi.tsv` | `p_SMR` | `awk -F'\t' '$1=="SH2B3"{print $5}' results/validation/ss_smr_heidi.tsv` |
| SH2B3_p_HEIDI | 0.552 | `results/validation/ss_smr_heidi.tsv` | `p_HEIDI` | `awk -F'\t' '$1=="SH2B3"{print $6}' results/validation/ss_smr_heidi.tsv` |
| SH2B3_nsnp_heidi | 19 | `results/validation/ss_smr_heidi.tsv` | `n_snp_heidi` | `awk -F'\t' '$1=="SH2B3"{print $7}' results/validation/ss_smr_heidi.tsv` |
| SH2B3_heidi_linkage | FALSE | `results/validation/ss_smr_heidi.tsv` | `heidi_linkage` | `awk -F'\t' '$1=="SH2B3"{print $8}' results/validation/ss_smr_heidi.tsv` |
| STAT4_b_SMR | -2.16216 | `results/validation/ss_smr_heidi.tsv` | `b_SMR` | `awk -F'\t' '$1=="STAT4"{print $3}' results/validation/ss_smr_heidi.tsv` |
| STAT4_p_SMR | 2.01e-04 | `results/validation/ss_smr_heidi.tsv` | `p_SMR` | `awk -F'\t' '$1=="STAT4"{print $5}' results/validation/ss_smr_heidi.tsv` |
| STAT4_p_HEIDI | 0.00116 | `results/validation/ss_smr_heidi.tsv` | `p_HEIDI` | `awk -F'\t' '$1=="STAT4"{print $6}' results/validation/ss_smr_heidi.tsv` |
| STAT4_nsnp_heidi | 20 | `results/validation/ss_smr_heidi.tsv` | `n_snp_heidi` | `awk -F'\t' '$1=="STAT4"{print $7}' results/validation/ss_smr_heidi.tsv` |
| STAT4_heidi_linkage | TRUE (p_HEIDI=0.00116 < 0.05) | `results/validation/ss_smr_heidi.tsv` | `heidi_linkage` | `awk -F'\t' '$1=="STAT4"{print $8}' results/validation/ss_smr_heidi.tsv` |

**STAT4 heidi_linkage=TRUE interpretation**: p_HEIDI=0.00116 < 0.05 triggers the "likely-linkage" flag per pipeline spec (§3.5). This means the GWAS and eQTL signals may share the same causal variant through linkage rather than a shared causal mechanism. Since STAT4 did not colocalize (PP.H4≈0, single IV), and now HEIDI suggests linkage, the SMR signal does NOT independently support STAT4. This is reported honestly and does not downgrade CD40/SH2B3.

## Task 9 — Tiered SS target table + promotion gate (Stage 2.5, 2026-07-01)

Script: `scripts/02_mr/17_assemble_target_table.R`  
Drug annotation: `scripts/02_mr/06_drug_annotation_ss.R`  
pheWAS safety: `scripts/04_validation/04_pheWAS_safety_ss.py`  
Output: `results/drug/ss_target_table.tsv` (26 rows × 50 cols)

### Universe definition (26 genes)

18 Bonferroni MHC pQTL + 3 non-MHC pQTL (CD40/IL12B/SH2B3, nom sig) + 5 eQTL IFN hubs (TYK2/STAT4/IRF5/STAT1/SPI1).  
Assembled by joining all upstream results tables on `gene` key.

### Tier counts

| Tier | n | Gene list |
|------|---|-----------|
| 1 (FinnGen-anchored/confirmed) | 0 | — (no non-MHC target achieves class-sig + dense-coloc + dir-consistent + HEIDI-ok) |
| 2 (suggestive) | 4 | CD40, IL12B, SH2B3, STAT4 |
| 3 (excluded) | 22 | 18 MHC + IRF5, STAT1, TYK2, SPI1 |

Reproduce: `SS_ROOT=/mnt/data3t/ss综合征 Rscript scripts/02_mr/17_assemble_target_table.R`  
Verify: `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(table(d$tier), "\n")'`

### MHC exclusion (locked decision)

18 Bonferroni MHC proteins: all Tier 3 / excluded, regardless of SuSiE cs_agreement.  
- 15 with cs_agreement!=TRUE → mhc_note="HLA-linkage (no SuSiE signal-pair coloc)"  
- 3 cs_agreement==TRUE (HLA-E, BTN2A1, BTN3A2) → mhc_note="MHC-region signal-pair not separable from HLA-haplotype; flagged for HLA-conditional follow-up"  
- LOCKED USER DECISION: documented in PROGRESS.md + .superpowers/sdd/progress.md

| Number | Value | Source | Field | Reproduce |
|--------|-------|--------|-------|-----------|
| n_mhc_excluded | 18 | `results/drug/ss_target_table.tsv` | `mhc_flag==TRUE` | `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(sum(d$mhc_flag))'` |
| n_cs_passers_excluded | 3 (HLA-E, BTN2A1, BTN3A2) | `results/drug/ss_target_table.tsv` | `mhc_flag==TRUE & cs_agreement==TRUE & tier==3` | `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(d$gene[d$mhc_flag & !is.na(d$cs_agreement) & d$cs_agreement])'` |
| n_tier1 | 0 | `results/drug/ss_target_table.tsv` | `tier==1` | `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(sum(d$tier==1))'` |
| n_tier2 | 4 | `results/drug/ss_target_table.tsv` | `tier==2` | `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(sum(d$tier==2))'` |
| tier2_genes | CD40,IL12B,SH2B3,STAT4 | `results/drug/ss_target_table.tsv` | `tier==2, gene col` | `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); cat(paste(sort(d$gene[d$tier==2]),collapse=","))'` |

### Tier-2 gate evidence

| Gene | Source | n_iv | pval | sig | class_sig | PP_H4 | coloc_supported | dir_consistent | heidi_p | heidi_linkage | Gate path |
|------|--------|------|------|-----|-----------|-------|-----------------|----------------|---------|---------------|-----------|
| CD40 | pQTL | 4 | 0.0055 | nom | FALSE | 0.697 | FALSE (PP_H4<0.8) | TRUE | 0.686 | FALSE | Rule C: pval<0.05 |
| IL12B | pQTL | 14 | 0.0053 | nom | FALSE | 0.009 | FALSE | TRUE | NA | NA | Rule C: pval<0.05 |
| SH2B3 | pQTL | 1 | 0.00077 | nom | FALSE | 0.662 | FALSE (PP_H4<0.8) | TRUE | 0.552 | FALSE | Rule C: pval<0.05 |
| STAT4 | eQTL | 1 | 0.00020 | BONF_hub | TRUE | 0.0004 | FALSE | TRUE | 0.00116 | TRUE | Rule C: class_sig & n_iv<2 |

Reproduce tier-2 details: `Rscript -e 'd<-read.delim("results/drug/ss_target_table.tsv"); print(d[d$tier==2, c("gene","source","n_iv","pval","PP_H4","class_sig","coloc_supported","heidi_p","heidi_linkage")])'`

### Drug tractability (OT 26.03)

| Gene | OT tier | Modalities | Key clinical agent | Source |
|------|---------|------------|--------------------|--------|
| CD40 | 1 | AB, OC | iscalimab (anti-CD40, Phase II SS NCT02733029) | `results/drug/ss_drug_annotation.tsv` |
| IL12B | 1 | AB | ustekinumab (anti-p40 IL-12/23, Phase II SS NCT02531009) | `results/drug/ss_drug_annotation.tsv` |
| TYK2 | 1 | SM | deucravacitinib (selective TYK2 inhibitor, FDA-approved psoriasis) | `results/drug/ss_drug_annotation.tsv` |
| SH2B3 | 3 | AB | no direct agent (LNK adaptor); JAK2 inhibitors functionally downstream | `results/drug/ss_drug_annotation.tsv` |
| SPI1 | 2 | SM | no approved agent; preclinical TF inhibitors | `results/drug/ss_drug_annotation.tsv` |
| STAT1/STAT4 | NA | — | no OT entry; JAK-STAT axis drugs (baricitinib/tofacitinib) upstream | `results/drug/ss_drug_annotation.tsv` |
| IRF5 | NA | — | no approved direct inhibitor; research-stage compounds | `results/drug/ss_drug_annotation.tsv` |

Reproduce: `column -t results/drug/ss_drug_annotation.tsv`

### pheWAS safety

API: OpenTargets GraphQL (api_ok=TRUE for all 8 targets). 400 disease rows, 12 non-cancer safety flag rows (score>0.3).  
Notable: IL12B top non-cancer = Crohn disease (0.743); SH2B3 = essential hypertension (0.536), sarcoidosis (0.468); TYK2 = sarcoidosis (0.531), hidradenitis suppurativa (0.367); IRF5 = ulcerative colitis (0.482).  
Files: `results/drug/ss_phewas_safety.tsv`, `results/drug/ss_phewas_safety_flags.tsv`  
Reproduce: `python scripts/04_validation/04_pheWAS_safety_ss.py`

## Task 10 — Replication track (2026-07-01)

### Resources checked

| Resource | PMID | GWAS Catalog accession | fullPvalueSet | Verdict |
|----------|------|------------------------|---------------|---------|
| Khatri 2022 Nat Commun (trans-ancestry SS GWAS) | 35523764 | NOT IN CATALOG | N/A | Full sumstats unavailable — not deposited in GWAS Catalog |
| Lessard 2013 Nat Genet | 24097067 | GCST004878, GCST004879, GCST005532 | FALSE | Top-loci only; full genome-wide sumstats not deposited |
| Taylor 2017 Nat Commun (EUR SS GWAS) | 28076899 | GCST004061, GCST012796 | TRUE | Full sumstats available (65MB, GRCh37); used for locus-level lookup |

API checked: `https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByPublicationIdPubmedId?pubmedId=35523764`  
FTP verified: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004061/`

### Availability verdict

**Full-sumstats coloc/MR replication: NOT POSSIBLE**
- Khatri 2022 (primary target): NOT deposited in GWAS Catalog (0 entries for PMID 35523764)
- Lessard 2013 (secondary target): fullPvalueSet=FALSE in GWAS Catalog; only top-loci associations available
- Taylor 2017 (ancillary): full sumstats available but 585 European cases — insufficient power for coloc

### Per-gene locus-level lookup results (Taylor 2017 GCST004061, GRCh37)

Downloaded: `data/gwas/replication/GCST004061_buildGRCh37.csv` (1,444,853 SNPs)  
Reproduce download: `scripts/01_data_prep/14_fetch_replication_gwas.sh`  
Reproduce lookup: `conda run -n bindeath Rscript scripts/02_mr/18_replicate_ss_targets.R`

| Gene | locus_chr:pos | min_p_in_1Mb | n_gwsig | locus_overlap | Lessard2013_top_locus |
|------|--------------|-------------|---------|---------------|----------------------|
| CD40 | chr20:44,747,947 | 4.28e-04 | 0 | FALSE | — |
| IL12B | chr5:158,738,000 | 6.05e-04 | 0 | FALSE | — |
| SH2B3 | chr12:111,875,000 | 1.19e-02 | 0 | FALSE | — |
| STAT4 | chr2:191,955,312 | 8.78e-10 | 1 | TRUE | rs10553577 (p=7e-15, GCST004878) |

Taylor 2017 STAT4 lead: chr2:191,943,742 (GRCh37), OR=1.403, SE=0.0552, p=8.78e-10  
Lessard 2013 STAT4: rs10553577 chr2:191,090,464, p=7e-15 (from GCST004878 top-loci)

### STAT4 direction consistency note

Discovery MR (FinnGen R12): STAT4 eQTL instrument rs16833249 (beta_eQTL=-0.0554, C allele lowers expression), MR b=-2.162 (higher expression → lower SS risk).  
Taylor 2017 STAT4 locus: OR=1.403 for risk allele (increases SS risk). Directionally consistent with MR IF the risk allele is the expression-lowering allele — but this cannot be confirmed without full eQTL harmonization.  
**Conclusion**: Locus overlap confirmed in two independent SS GWAS; direction plausibly consistent; coloc/MR formally not possible. `replicated=FALSE` per strict protocol.

Output file: `results/validation/ss_replication.tsv`  
Reproduce all numbers: `awk -F'\t' 'NR>1{print $1, $12, $15}' results/validation/ss_replication.tsv`

## Task 11 — Layer-2 summary + provenance closeout (2026-07-01)

Summary: `results/ss_layer2_summary.md`. All headline numbers audited to reproduce from source (verified 2026-07-01).

| Number | Value | Source | Column | Reproduce |
|--------|-------|--------|--------|-----------|
| Tier1_count | 0 | `results/drug/ss_target_table.tsv` | tier==1 | `python3 -c "import pandas as pd;d=pd.read_csv('results/drug/ss_target_table.tsv',sep='\t');print((d.tier==1).sum())"` |
| Tier2_genes | CD40,IL12B,SH2B3,STAT4 | `results/drug/ss_target_table.tsv` | gene where tier==2 | `python3 -c "import pandas as pd;d=pd.read_csv('results/drug/ss_target_table.tsv',sep='\t');print(sorted(d.loc[d.tier==2,'gene']))"` |
| MHC_excluded | 18 of 18 | `results/drug/ss_target_table.tsv` | mhc_flag & tier==3 | `python3 -c "import pandas as pd;d=pd.read_csv('results/drug/ss_target_table.tsv',sep='\t');print(((d.mhc_flag==True)&(d.tier==3)).sum())"` |
| CD40_pQTL_OR | 0.8159 | `results/mr/ss_pqtl_mr.tsv` | OR (col 8) | `awk -F'\t' '$2=="CD40"{print $8}' results/mr/ss_pqtl_mr.tsv` |
| CD40_PP_H4 | 0.6969 | `results/coloc/ss_pqtl_coloc.tsv` | PP_H4 (col 9) | `awk -F'\t' '$1=="CD40"{print $9}' results/coloc/ss_pqtl_coloc.tsv` |
| CD40_pSMR_p | 7.93e-4 | `results/validation/ss_smr_heidi.tsv` | p_SMR (col 5) | `awk -F'\t' '$1=="CD40"{print $5}' results/validation/ss_smr_heidi.tsv` |
| CD40_HEIDI_p | 0.6864 | `results/validation/ss_smr_heidi.tsv` | p_HEIDI (col 6) | `awk -F'\t' '$1=="CD40"{print $6}' results/validation/ss_smr_heidi.tsv` |
| STAT4_HEIDI_p | 1.16e-3 | `results/validation/ss_smr_heidi.tsv` | p_HEIDI (col 6) | `awk -F'\t' '$1=="STAT4"{print $6}' results/validation/ss_smr_heidi.tsv` |
| IL12B_PP_H4 | 0.0090 | `results/coloc/ss_pqtl_coloc.tsv` | PP_H4 (col 9) | `awk -F'\t' '$1=="IL12B"{print $9}' results/coloc/ss_pqtl_coloc.tsv` |
| replication_verdict | all replicated=FALSE (locus-level only) | `results/validation/ss_replication.tsv` | replicated | `awk -F'\t' 'NR>1{print $1,$2}' results/validation/ss_replication.tsv` |

**Audit result:** every number cited in `ss_layer2_summary.md` maps to a file+column+command entry across Task 1–11 sections. No orphan numbers. Data-discipline check passed (all coloc/MR/SMR values traced to their generating source files; no scratched or hand-entered figures).

## CD40 independent replication — POCKET / revision-hold (2026-07-08, NOT in submitted manuscript)

Independent-cohort + cross-platform re-test of the CD40 finding. Full write-up + paste-ready text:
`results/wetlab/cd40_crossplatform_replication_POCKET.md`.

| Number | Value | Source | Reproduce |
|--------|-------|--------|-----------|
| CD40 Zhao(Olink) OR | 0.831 | Zhao 2023 SCALLOP-INF GCST90274772, N≈14,736 → FinnGen R12 SS | `Rscript scripts/wetlab/03_cd40_zhao_olink_replication_mr.R` |
| CD40 Zhao(Olink) P | 1.25e-3 | ″ (IVW, 3 IV: rs117191103,rs73128569,rs1883832) | ″ |
| CD40 Zhao(Olink) coloc PP.H4 | 0.735 | ″ (PP.H3=0.105) | ″ |
| CD40 deCODE(SomaScan) cis instruments | 0 (min cis p≈4e-4; rs1883832/rs4810485 P≈0.11) | Gudjonsson 2022 GCST90090256, N≈5,364 | `Rscript scripts/wetlab/03b_cd40_decode_somascan_null.R` |

Committed cis data: `results/wetlab/cd40_zhao_olink_cis.tsv.gz`, `results/wetlab/cd40_decode_somascan_cis.tsv.gz`.
Interpretation: Olink signal reproduces in an independent non-UKB cohort (OR 0.83 vs 0.816; PP.H4 0.735 vs 0.697,
same inverse direction); SomaScan cannot instrument CD40 (no cis signal) → reinforces analyte-form caveat.

## Figure-displayed statistics computed in the plotting scripts (2026-07-08)

Numbers rendered directly inside a figure panel (not read from a pre-existing results table)
are computed in `manuscript/figures/scripts/*.py` from the plotted source data and are reproduced by
re-running that script. Only the Fig 4d test statistic is newly surfaced this way; all other figure
numbers trace to the tables above.

| Number | Value | Source | Reproduce |
|--------|-------|--------|-----------|
| Fig 4d IFN score Control vs SS (two-sided Mann–Whitney P) | 0.0087 (≈0.009) | `cellmech/results/layer3/tables/03_ifn_donor_means.tsv` (dataset cngb10884425; per-donor IFN_score_mean, Control n=5 vs SS n=11) | `python manuscript/figures/scripts/f4_full.py` (scipy `mannwhitneyu`, two-sided) |
