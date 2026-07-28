#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR
D=results/scdrs_perio; M=data/gwas/meta_mvp_ukbb/K11_PARODON_OPER_meta_out.tsv.gz
echo "[1] build meta pval (SNP=chr+SNP, P=all_inv_var_meta_p, N=all_meta_N) $(date)"
zcat $M | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; print "SNP\tP\tN"; next}
  {p=$(h["all_inv_var_meta_p"]); n=$(h["all_meta_N"]); s=$(h["SNP"]);
   if(p!="NA" && p+0>0 && p+0<=1 && n!="NA") print "chr"s"\t"p"\t"n}' > $D/meta_perio.pval
echo "rows: $(wc -l < $D/meta_perio.pval)"
echo "bim 匹配数: $(awk 'NR==FNR{a[$2]=1;next} FNR>1 && ($1 in a){c++} END{print c}' data/reference/1000G_EUR_hg38/EUR.bim $D/meta_perio.pval)"
echo "N 范围: $(awk 'NR>1{print $3}' $D/meta_perio.pval | sort -n | awk 'NR==1{min=$1} {max=$1} END{print min" - "max}')"
echo "[2] MAGMA gene analysis (per-SNP N via ncol) $(date)"
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR \
  --pval $D/meta_perio.pval use=SNP,P ncol=N \
  --gene-annot $D/perio.genes.annot --out $D/meta_perio
echo "[done] $(date)"; echo "过显著基因(<2.7e-6)数: $(awk 'NR>1 && $9<2.7e-6' $D/meta_perio.genes.out|wc -l)"
awk 'NR>1' $D/meta_perio.genes.out | sort -k9,9g | head -10
