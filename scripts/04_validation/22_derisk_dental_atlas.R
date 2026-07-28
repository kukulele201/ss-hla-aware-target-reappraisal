## De-risk REPLICATION on independent dental atlas (NEWpdl v3, 82,123 cells)
## READ-ONLY use of /home/xu2/NEWpdl_scrna_project ; all outputs -> periodontistMR
## Same test as Byrd: tau cell-type specificity of Alayash 16 anchors vs matched-expression null,
## with FLOOR negative control (det>=1%). Decisive question: do anchors localise above background
## in a cleaner, dental-focused atlas?
suppressMessages({library(Seurat); library(Matrix)})
set.seed(42)
F <- "/home/xu2/NEWpdl_scrna_project/output/annotation/dental_atlas_annotated_v3.rds"
ANCH <- c("FGF2","AZGP1","BTC","PTK2B","RAB3D","NCR3","SERPIND1","CTRB2","PCYOX1",
          "PILRA","MAPRE1","ECHS1","RBKS","NUDCD3","PTPRJ","PRPSAP1")
FLOOR <- 0.01

o <- readRDS(F)
DefaultAssay(o) <- "RNA"
o <- NormalizeData(o, verbose=FALSE)              # LogNormalize for comparability w/ Byrd
ct <- as.character(o@meta.data[["consensus_broad"]])
keepcell <- !is.na(ct)
D <- GetAssayData(o, assay="RNA", layer="data")[, keepcell, drop=FALSE]
ct <- ct[keepcell]
uct <- sort(unique(ct))
cat(sprintf("cells used: %d  genes: %d  cell types(broad): %d\n", ncol(D), nrow(D), length(uct)), flush=TRUE)

# per-celltype mean (lognorm) via indicator matrix
ind <- sparse.model.matrix(~0+factor(ct, levels=uct))
colnames(ind) <- uct
sizes <- colSums(ind)
ct_sum <- D %*% ind
ct_mean <- as.matrix(sweep(ct_sum, 2, sizes, "/"))   # genes x celltypes
glob_mean <- Matrix::rowMeans(D)
det_rate  <- Matrix::rowMeans(D>0)

tau <- apply(ct_mean, 1, function(v){ m<-max(v); if(m<=0) NA else sum(1-v/m)/(length(v)-1)})
genes <- rownames(D); names(tau)<-genes; names(glob_mean)<-genes; names(det_rate)<-genes

present <- ANCH[ANCH %in% genes]
cat("anchors present:", length(present), "/16 ->", paste(present,collapse=","), "\n", flush=TRUE)

# per-anchor table
top_ct <- sapply(present, function(g) uct[which.max(ct_mean[g,])])
df <- data.frame(gene=present, tau=tau[present], top_cell_type=top_ct,
                 global_mean=glob_mean[present], det_rate=det_rate[present])
write.table(df, "results/tables/derisk_dental_16anchor_tau.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== per-anchor tau / top cell type (broad) ===\n"); print(df, row.names=FALSE)

# also fine-grained top type
ctf <- as.character(o@meta.data[["consensus_fine"]])[keepcell]
uctf <- sort(unique(ctf[!is.na(ctf)]))
indf <- sparse.model.matrix(~0+factor(ctf, levels=uctf)); colnames(indf)<-uctf
ctf_mean <- as.matrix(sweep(D %*% indf, 2, colSums(indf), "/"))
df$top_fine <- sapply(present, function(g) uctf[which.max(ctf_mean[g,])])
write.table(df, "results/tables/derisk_dental_16anchor_tau.tsv", sep="\t", quote=FALSE, row.names=FALSE)

run_perm <- function(anchset, floor){
  pool <- which(det_rate>=floor)
  gmq <- quantile(glob_mean[pool], probs=seq(0,1,0.1))[2:10]
  drq <- quantile(det_rate[pool],  probs=seq(0,1,0.1))[2:10]
  binof <- function(g) paste(findInterval(glob_mean[g],gmq), findInterval(det_rate[g],drq), sep="_")
  pool_bin <- sapply(pool, function(i) paste(findInterval(glob_mean[i],gmq),findInterval(det_rate[i],drq),sep="_"))
  bin2idx <- split(pool, pool_bin)
  a_in <- anchset[det_rate[anchset]>=floor]
  abins <- sapply(a_in, binof)
  obs <- mean(tau[a_in], na.rm=TRUE)
  N <- 10000; nul <- numeric(N)
  for (n in 1:N){
    picks <- sapply(abins, function(b){ p<-bin2idx[[b]]; if(is.null(p)) p<-pool; p[sample.int(length(p),1)]})
    nul[n] <- mean(tau[picks], na.rm=TRUE)
  }
  list(kept=a_in, dropped=setdiff(anchset,a_in), obs=obs, null_mean=mean(nul), null_sd=sd(nul),
       p=(sum(nul>=obs)+1)/(N+1))
}

cat("\n=== (1) ALL present anchors, no floor ===\n")
r0 <- run_perm(present, 0)
cat(sprintf("n=%d  obs mean tau=%.4f  null=%.4f+/-%.4f  empirical p=%.4g\n",
            length(r0$kept), r0$obs, r0$null_mean, r0$null_sd, r0$p))

cat("\n=== (2) FLOOR negative control (det>=1%) ===\n")
r1 <- run_perm(present, FLOOR)
cat(sprintf("kept %d, dropped near-zero: %s\n", length(r1$kept), paste(r1$dropped,collapse=",")))
cat(sprintf("obs mean tau=%.4f  null=%.4f+/-%.4f  empirical p=%.4g  -> %s\n",
            r1$obs, r1$null_mean, r1$null_sd, r1$p,
            ifelse(r1$p<0.05,"REAL cell-type specificity","NOT robust")))

out <- data.frame(
  test=c("dental_all_anchors","dental_floor_det1pct"),
  n_anchors=c(length(r0$kept), length(r1$kept)),
  dropped=c("", paste(r1$dropped,collapse=";")),
  observed_mean_tau=c(r0$obs, r1$obs),
  null_mean=c(r0$null_mean, r1$null_mean), null_sd=c(r0$null_sd, r1$null_sd),
  empirical_p=c(r0$p, r1$p))
write.table(out, "results/tables/derisk_dental_permutation.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat("\nDONE\n")
