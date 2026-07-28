#!/usr/bin/env Rscript
# Zhao 2023 SCALLOP-INF Olink CD40 cis-pQTL (GCST90274772, N~14,736, independent of UKB-PPP)
#  -> FinnGen R12 M13_SJOGREN  MR + coloc.  Independent-cohort replication of the UKB-PPP CD40 finding.
# Mirrors manuscript CD40 method: cis +/-1Mb, p<5e-8, clump r2<0.001/10Mb, F>=10, palindrome by EAF, IVW; coloc.abf.
suppressPackageStartupMessages({library(data.table); library(coloc)})

# Full sumstats (re-download if needed; cis-filtered copy is committed):
#   https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90274001-GCST90275000/GCST90274772/harmonised/GCST90274772.h.tsv.gz
#   cis filter: awk '$1==20 && $2>=45000000 && $2<=47200000' -> cols rsid,chr,pos,EA,OA,beta,se,eaf,p,n
ROOT  <- "/mnt/data3t/ss综合征"
SP    <- tempdir()                                                       # scratch for plink temp outputs
CIS   <- file.path(ROOT, "results/wetlab/cd40_zhao_olink_cis.tsv.gz")    # committed cis-filtered Zhao Olink CD40
PLINK <- file.path(ROOT, "data/reference/plink2/plink2")
BFILE <- file.path(ROOT, "data/reference/1000G_EUR_hg38/EUR")
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
FG    <- file.path(ROOT, "data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz")

GENE_LO <- 46118278 - 1e6; GENE_HI <- 46129863 + 1e6
FG_CASES<- 3309; FG_CTRLS <- 484260; FG_S <- FG_CASES/(FG_CASES+FG_CTRLS)

d <- fread(CIS, header=FALSE,
           col.names=c("rsid","chr","pos","ea","oa","beta","se","eaf","p","n"))
d <- d[!is.na(beta)&!is.na(se)&se>0&!is.na(eaf)&rsid!=""&rsid!="NA"]
d <- d[pos>=GENE_LO & pos<=GENE_HI][!duplicated(rsid)]
cat(sprintf("Zhao Olink CD40 cis variants (+/-1Mb): %d ; min p=%.2e ; N(median)=%d\n",
            nrow(d), min(d$p), as.integer(median(d$n,na.rm=TRUE))))

iv <- d[p<5e-8 & eaf>0.01 & eaf<0.99]
cat(sprintf("p<5e-8 & MAF>1%%: %d\n", nrow(iv)))
# map instruments to 1000G bim IDs (bim ID scheme = chr:pos:allele:allele) by pos+sorted-alleles
bimf <- file.path(SP,"eur_chr20_cis.bim")
system(sprintf("awk '$1==20 && $4>=%d && $4<=%d' %s.bim > %s", GENE_LO, GENE_HI, BFILE, bimf))
bim <- fread(bimf, header=FALSE, col.names=c("c","id","cm","pos","a1","a2"))
bim[, key := paste(pos, pmin(toupper(a1),toupper(a2)), pmax(toupper(a1),toupper(a2)), sep="_")]
iv[, key := paste(pos, pmin(toupper(ea),toupper(oa)), pmax(toupper(ea),toupper(oa)), sep="_")]
iv <- merge(iv, unique(bim[,.(key,bimid=id)]), by="key")
cat(sprintf("instruments matched to LD ref: %d\n", nrow(iv)))
assoc <- file.path(SP,"cd40_zhao_assoc.txt"); fwrite(iv[,.(SNP=bimid,P=p)], assoc, sep="\t")
system2(PLINK, c("--bfile",BFILE,"--clump",assoc,"--clump-p1","5e-8",
                 "--clump-r2","0.001","--clump-kb","10000",
                 "--clump-id-field","SNP","--clump-p-field","P",
                 "--out",file.path(SP,"cd40_zhao_clump")), stdout=TRUE, stderr=TRUE)
cf <- file.path(SP,"cd40_zhao_clump.clumps")
if(!file.exists(cf)) cf <- file.path(SP,"cd40_zhao_clump.clumped")
cl <- fread(cf); idcol <- if("ID"%in%names(cl)) "ID" else "SNP"
iv <- iv[bimid %in% cl[[idcol]]]
iv[, F := (beta/se)^2]; iv <- iv[F>=10]
cat(sprintf("clumped instruments (F>=10): %d  [%s]\n", nrow(iv), paste(iv$rsid,collapse=", ")))

reg <- sprintf("chr20:%d-%d", GENE_LO, GENE_HI)
fg  <- fread(text=paste(system2(TABIX,c(FG,reg),stdout=TRUE),collapse="\n"), header=FALSE,
             col.names=c("SNP","chr","pos","ea","oa","eaf","beta","se","p","N"))[!duplicated(SNP)]

h <- merge(iv[,.(rsid,ea_e=toupper(ea),oa_e=toupper(oa),eaf_e=eaf,b_e=beta,se_e=se)],
           fg[,.(rsid=SNP,ea_o=toupper(ea),oa_o=toupper(oa),eaf_o=eaf,b_o=beta,se_o=se)], by="rsid")
comp <- function(a){c(A="T",T="A",C="G",G="C")[a]}
h[, palin := (ea_e==comp(oa_e))]
h[, flip := NA]
h[ea_e==ea_o & oa_e==oa_o, flip := FALSE]
h[ea_e==oa_o & oa_e==ea_o, flip := TRUE]
h[palin==TRUE, flip := abs(eaf_e-eaf_o) > abs(eaf_e-(1-eaf_o))]
h <- h[!is.na(flip)]
h[flip==TRUE, `:=`(b_o=-b_o, eaf_o=1-eaf_o)]
h <- h[!(palin==TRUE & eaf_e>0.42 & eaf_e<0.58)]
cat(sprintf("harmonised instruments used: %d\n", nrow(h)))

if(nrow(h)==1){
  b_mr <- h$b_o/h$b_e; se_mr<- sqrt(h$se_o^2/h$b_e^2+(h$b_o^2*h$se_e^2)/h$b_e^4); meth<-"Wald"
} else {
  w <- 1/(h$se_o^2); b_mr <- sum((h$b_o/h$b_e)*w*h$b_e^2)/sum(w*h$b_e^2); se_mr<- sqrt(1/sum(w*h$b_e^2)); meth<-"IVW"
}
p_mr <- 2*pnorm(-abs(b_mr/se_mr))
cat("\n============ Zhao(Olink) CD40 -> SS  MR ============\n")
cat(sprintf("method=%s  n_iv=%d\nbeta=%.4f  se=%.4f  P=%.3e\nOR=%.3f (95%% CI %.3f-%.3f)\n",
            meth, nrow(h), b_mr, se_mr, p_mr, exp(b_mr), exp(b_mr-1.96*se_mr), exp(b_mr+1.96*se_mr)))
cat(sprintf("direction: higher CD40 -> %s SS risk\n", ifelse(b_mr<0,"LOWER","HIGHER")))

cm <- merge(d[,.(rsid,beta_e=beta,se_e=se,eaf_e=eaf,n_e=n)],
            fg[,.(rsid=SNP,beta_o=beta,se_o=se,N_o=N)], by="rsid")
cm <- cm[eaf_e>0&eaf_e<1&se_e>0&se_o>0]; cm[, maf := pmin(eaf_e,1-eaf_e)]; cm <- cm[maf>0.005]
D1 <- list(beta=cm$beta_e, varbeta=cm$se_e^2, snp=cm$rsid, MAF=cm$maf, N=as.integer(median(cm$n_e)), type="quant")
D2 <- list(beta=cm$beta_o, varbeta=cm$se_o^2, snp=cm$rsid, MAF=cm$maf, N=round(mean(cm$N_o)), s=FG_S, type="cc")
res <- coloc.abf(D1,D2); pp <- res$summary
cat("\n============ Zhao CD40 x SS  coloc.abf ============\n")
cat(sprintf("nsnps=%d  PP.H4=%.3f  PP.H3=%.3f  PP.H4/H3=%.1f\n",
            pp["nsnps"], pp["PP.H4.abf"], pp["PP.H3.abf"], pp["PP.H4.abf"]/pp["PP.H3.abf"]))
cat("\n---- benchmark (UKB-PPP Olink, manuscript) ----\n")
cat("UKB CD40: OR=0.816  beta=-0.203  P=5.5e-3  (4 IV);  coloc PP.H4=0.697  PP.H3=0.107\n")
