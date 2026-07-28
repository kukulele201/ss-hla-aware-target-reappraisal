#!/usr/bin/env Rscript
# deCODE (Gudjonsson 2022, SomaScan, GCST90090256, N=5364) CD40 cis-pQTL
#  -> FinnGen R12 M13_SJOGREN  MR + coloc.  Cross-platform (Olink UKB-PPP -> SomaScan) check.
# Mirrors the manuscript UKB CD40 method: cis +/-1Mb, p<5e-8, clump r2<0.001/10Mb, F>=10,
# palindrome aligned by EAF, IVW; coloc.abf default priors.
suppressPackageStartupMessages({library(data.table); library(coloc)})

# Full sumstats (re-download if needed; cis-filtered copy is committed):
#   https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90090001-GCST90091000/GCST90090256/harmonised/35078996-GCST90090256-EFO_0010586.h.tsv.gz
#   cis filter: awk '$3==20 && $4>=45000000 && $4<=47200000' -> cols rsid,chr,pos,EA,OA,hm_beta,se,eaf,p
ROOT  <- "/mnt/data3t/ss综合征"
SP    <- tempdir()                                                          # scratch for plink temp outputs
CIS   <- file.path(ROOT, "results/wetlab/cd40_decode_somascan_cis.tsv.gz")  # committed cis-filtered deCODE SomaScan CD40 (no cis signal)
PLINK <- file.path(ROOT, "data/reference/plink2/plink2")
BFILE <- file.path(ROOT, "data/reference/1000G_EUR_hg38/EUR")
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
FG    <- file.path(ROOT, "data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz")

GENE_LO <- 46118278 - 1e6; GENE_HI <- 46129863 + 1e6   # CD40 hg38 +/-1Mb
N_DEC   <- 5364
FG_CASES<- 3309; FG_CTRLS <- 484260; FG_S <- FG_CASES/(FG_CASES+FG_CTRLS)

## ---- deCODE cis ----
d <- fread(CIS, header=FALSE,
           col.names=c("rsid","chr","pos","ea","oa","beta","se","eaf","p"))
d <- d[!is.na(beta)&!is.na(se)&se>0&!is.na(eaf)&rsid!=""&rsid!="NA"]
d <- d[pos>=GENE_LO & pos<=GENE_HI]
d <- d[!duplicated(rsid)]
cat(sprintf("deCODE cis variants (rsid, +/-1Mb): %d ; min p=%.2e\n", nrow(d), min(d$p)))

## ---- instruments: p<5e-8, MAF>0.01, clump ----
iv <- d[p<5e-8 & eaf>0.01 & eaf<0.99]
cat(sprintf("p<5e-8 & MAF>1%%: %d\n", nrow(iv)))
assoc <- file.path(SP,"cd40_dec_assoc.txt"); fwrite(iv[,.(SNP=rsid,P=p)], assoc, sep="\t")
system2(PLINK, c("--bfile",BFILE,"--clump",assoc,"--clump-p1","5e-8",
                 "--clump-r2","0.001","--clump-kb","10000",
                 "--clump-id-field","SNP","--clump-p-field","P",
                 "--out",file.path(SP,"cd40_dec_clump")), stdout=TRUE, stderr=TRUE)
cf <- file.path(SP,"cd40_dec_clump.clumps")
if(!file.exists(cf)) cf <- file.path(SP,"cd40_dec_clump.clumped")
stopifnot(file.exists(cf))
cl <- fread(cf)
idcol <- if("ID"%in%names(cl)) "ID" else "SNP"
keep <- cl[[idcol]]
iv <- iv[rsid %in% keep]
iv[, F := (beta/se)^2]; iv <- iv[F>=10]
cat(sprintf("clumped instruments (F>=10): %d  [%s]\n", nrow(iv), paste(iv$rsid,collapse=", ")))

## ---- FinnGen cis (tabix) ----
reg <- sprintf("chr20:%d-%d", GENE_LO, GENE_HI)
fg  <- fread(text=paste(system2(TABIX,c(FG,reg),stdout=TRUE),collapse="\n"),
             header=FALSE,
             col.names=c("SNP","chr","pos","ea","oa","eaf","beta","se","p","N"))
fg <- fg[!duplicated(SNP)]

## ---- harmonise instruments ----
h <- merge(iv[,.(rsid,ea_e=toupper(ea),oa_e=toupper(oa),eaf_e=eaf,b_e=beta,se_e=se,p_e=p)],
           fg[,.(rsid=SNP,ea_o=toupper(ea),oa_o=toupper(oa),eaf_o=eaf,b_o=beta,se_o=se)],
           by="rsid")
comp <- function(a){c(A="T",T="A",C="G",G="C")[a]}
h[, palin := (ea_e==comp(oa_e))]
# align: same alleles -> ok; swapped -> flip outcome; palindromic -> use EAF concordance
h[, flip := NA]
h[ea_e==ea_o & oa_e==oa_o, flip := FALSE]
h[ea_e==oa_o & oa_e==ea_o, flip := TRUE]
# palindromic ambiguous strand: decide by EAF concordance
h[palin==TRUE, flip := abs(eaf_e-eaf_o) > abs(eaf_e-(1-eaf_o))]
h <- h[!is.na(flip)]
h[flip==TRUE, `:=`(b_o=-b_o, eaf_o=1-eaf_o)]
# drop palindromes still ambiguous (MAF 0.42-0.58)
h <- h[!(palin==TRUE & eaf_e>0.42 & eaf_e<0.58)]
cat(sprintf("harmonised instruments used: %d\n", nrow(h)))

## ---- IVW (mirror UKB script) ----
if(nrow(h)>=1){
  if(nrow(h)==1){
    b_mr <- h$b_o/h$b_e
    se_mr<- sqrt(h$se_o^2/h$b_e^2 + (h$b_o^2*h$se_e^2)/h$b_e^4); meth<-"Wald"
  } else {
    w <- 1/(h$se_o^2)
    b_mr <- sum((h$b_o/h$b_e)*w*h$b_e^2)/sum(w*h$b_e^2)
    se_mr<- sqrt(1/sum(w*h$b_e^2)); meth<-"IVW"
  }
  p_mr <- 2*pnorm(-abs(b_mr/se_mr))
  cat("\n================ deCODE(SomaScan) CD40 -> SS  MR ================\n")
  cat(sprintf("method=%s  n_iv=%d\n", meth, nrow(h)))
  cat(sprintf("beta=%.4f  se=%.4f  P=%.3e\n", b_mr, se_mr, p_mr))
  cat(sprintf("OR=%.3f (95%% CI %.3f-%.3f)\n", exp(b_mr), exp(b_mr-1.96*se_mr), exp(b_mr+1.96*se_mr)))
  cat(sprintf("direction: %s CD40 -> %s SS risk\n",
              ifelse(b_mr<0,"higher","higher"), ifelse(b_mr<0,"LOWER","HIGHER")))
}

## ---- coloc.abf over cis region ----
cm <- merge(d[,.(rsid,beta_e=beta,se_e=se,eaf_e=eaf)],
            fg[,.(rsid=SNP,beta_o=beta,se_o=se,eaf_o=eaf,N_o=N)], by="rsid")
cm <- cm[eaf_e>0&eaf_e<1&se_e>0&se_o>0]
cm[, maf := pmin(eaf_e,1-eaf_e)]
cm <- cm[maf>0.005]
D1 <- list(beta=cm$beta_e, varbeta=cm$se_e^2, snp=cm$rsid, MAF=cm$maf, N=N_DEC, type="quant")
D2 <- list(beta=cm$beta_o, varbeta=cm$se_o^2, snp=cm$rsid, MAF=cm$maf,
           N=round(mean(cm$N_o)), s=FG_S, type="cc")
res <- coloc.abf(D1,D2)
pp <- res$summary
cat("\n================ deCODE CD40 x SS  coloc.abf ================\n")
cat(sprintf("nsnps=%d  PP.H4=%.3f  PP.H3=%.3f  PP.H4/H3=%.1f\n",
            pp["nsnps"], pp["PP.H4.abf"], pp["PP.H3.abf"], pp["PP.H4.abf"]/pp["PP.H3.abf"]))
cat("\n---- benchmark (UKB-PPP Olink, manuscript) ----\n")
cat("UKB CD40: OR=0.816  beta=-0.203  P=5.5e-3  (4 IV);  coloc PP.H4=0.697  PP.H3=0.107\n")
