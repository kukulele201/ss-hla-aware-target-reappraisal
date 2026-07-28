# HLA-aware genetic reappraisal of drug targets in Sjögren's syndrome — Analysis Code

Analysis code and per-value provenance tables underlying the *Clinical and Experimental Rheumatology* **Brief Paper**:

> **Human leukocyte antigen-aware genetic reappraisal of drug targets in Sjögren's syndrome: no confirmed causal target and a reproducible lymphoid-organization program.**
> Wang C, An W, Lin M, Wang Y, Yang G.

## What this repository contains

A tiered, HLA-aware genetics-to-cell pipeline:

- **Genetic layer** — cis-pQTL/cis-eQTL Mendelian randomization (IVW) and colocalization (`coloc.abf`); MHC-aware SuSiE fine-mapping and signal-pair colocalization; SMR/HEIDI; the tier-promotion gate.
- **CD40 resolution** — variant-level fine-mapping (per-SNP posteriors, 95%/99% credible sets, VEP annotation) and cross-platform pQTL replication (SCALLOP-INF Olink, deCODE SomaScan).
- **Bulk layer** — composition-adjusted WGCNA on labial salivary-gland samples; composition-adjusted partial correlation.
- **Single-cell / spatial layer** — donor-level pseudobulk differential expression and the cross-dataset consistency gate.
- **Provenance** — `number_provenance*.md` maps every cited number to a source file, column, and one-line reproduction command.

## Data availability (not redistributed here)

All inputs are publicly available under their original terms and are **not** included in this repository:

| Resource | Accession / source |
|---|---|
| SS GWAS | FinnGen R12 `M13_SJOGREN` |
| Plasma proteomics (pQTL) | UK Biobank Pharma Proteomics Project (UKB-PPP); SCALLOP-INF; deCODE SomaScan |
| eQTL | eQTLGen; GTEx v8 |
| Bulk salivary-gland transcriptomes | GEO GSE173808, GSE40611 |
| Single-cell / spatial | Zenodo 10884425; CELLxGENE GZMK collection; Zenodo 20588865 |

## Environment

Analyses used R 4.3.3 and Python 3.13. Key packages: coloc, susieR, TwoSampleMR, SMR, WGCNA (R); scanpy, DESeq2/pydeseq2 tooling, CellChat, Palantir (single-cell). See per-script headers for versions.

## Citation

If you use this code, please cite the associated article and this archive (see `CITATION.cff`).

## License

MIT (see `LICENSE`).
