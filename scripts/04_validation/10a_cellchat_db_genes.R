#!/usr/bin/env Rscript
# 10a_cellchat_db_genes.R  — extract CellChatDB.human's L-R gene universe.
# Also extracts pathway → interaction_name table for filtering later.
# Output:
#   data/processed/scrna/cellchatdb_genes.txt
#   data/processed/scrna/cellchatdb_interactions.tsv
suppressPackageStartupMessages({ library(CellChat); library(data.table) })
setwd(Sys.getenv("PERIO_ROOT","/mnt/data3t/periodontistMR"))

db <- CellChatDB.human
ix <- as.data.table(db$interaction)
cx <- db$complex

# Expand complex names (e.g. FGFR2_complex → subunits) into atomic gene symbols.
expand_token <- function(tok) {
  if (!nzchar(tok) || is.na(tok)) return(character(0))
  if (tok %in% rownames(cx)) {
    as.character(na.omit(unlist(cx[tok, , drop = FALSE])))
  } else tok
}
extract_genes <- function(row) {
  flat <- unlist(strsplit(paste(row$ligand, row$receptor, row$agonist,
                                row$antagonist, row$co_A_receptor,
                                row$co_I_receptor, sep = "_"), "_"))
  flat <- flat[nzchar(flat) & flat != "NA"]
  unique(unlist(lapply(flat, expand_token)))
}

ix[, gene_list := lapply(seq_len(.N),
                         function(i) extract_genes(ix[i]))]
all_genes <- sort(unique(unlist(ix$gene_list)))
cat(sprintf("CellChatDB.human: %d interactions, %d unique ligand+receptor genes\n",
            nrow(ix), length(all_genes)))

# FGF2- and CXCL8-specific lookup
fgf2_ix  <- ix[grepl("\\bFGF2\\b",  ligand) | grepl("\\bFGF2\\b",  receptor)]
cxcl8_ix <- ix[grepl("\\bCXCL8\\b", ligand) | grepl("\\bCXCL8\\b", receptor)]
cat(sprintf("  FGF2-containing pairs:  %d\n", nrow(fgf2_ix)))
cat(sprintf("  CXCL8-containing pairs: %d\n", nrow(cxcl8_ix)))
cat("  FGF2 pathways:  ",  paste(unique(fgf2_ix$pathway_name),  collapse=", "), "\n")
cat("  CXCL8 pathways: ", paste(unique(cxcl8_ix$pathway_name), collapse=", "), "\n")

out_dir <- "data/processed/scrna"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(all_genes, file.path(out_dir, "cellchatdb_genes.txt"))
ix[, gene_list := NULL]                      # not saveable as TSV
fwrite(ix, file.path(out_dir, "cellchatdb_interactions.tsv"), sep = "\t")
cat(sprintf("Wrote %d genes to %s\n",
            length(all_genes), file.path(out_dir, "cellchatdb_genes.txt")))
