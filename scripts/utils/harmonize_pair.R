# scripts/utils/harmonize_pair.R
# harmonize_pair(exp, out, maf_lo=0.42, maf_hi=0.58)
# Both inputs are data.tables keyed by chr (numeric or "chrN") + pos, each with:
#   effect_allele, other_allele, beta, eaf  (exposure also se; outcome se,pval).
# Returns merged dt with outcome beta ALIGNED to the exposure effect allele, plus a
# `harm_action` ∈ {aligned, flipped, aligned_pal, flipped_pal, dropped_palindrome_ambig, dropped_unresolvable}.
# Non-palindromic SNPs: aligned by allele label (incl. strand complement). Palindromic SNPs (A/T, C/G):
# strand cannot be read from labels, so orientation is resolved by COMPARING exposure & outcome allele
# frequency (uses BOTH AFs); dropped if either AF is ambiguous (MAF in [maf_lo,maf_hi]) or AFs disagree.
suppressPackageStartupMessages(library(data.table))
.comp <- c(A="T",T="A",C="G",G="C")
harmonize_pair <- function(exp, out, maf_lo=0.42, maf_hi=0.58, af_tol=0.20) {
  norm <- function(d){ d<-copy(d); d[,chr:=sub("^chr","",as.character(chr))]
    d[,`:=`(effect_allele=toupper(effect_allele),other_allele=toupper(other_allele),
            key=paste0(chr,":",pos))]; d }
  e<-norm(exp); o<-norm(out); m<-merge(e,o,by="key",suffixes=c("_e","_o"))
  if(!nrow(m)) return(m)
  m[,palindromic := (effect_allele_e==.comp[other_allele_e])]   # A/T or C/G
  m[,maf_e:=pmin(eaf_e,1-eaf_e)][,maf_o:=pmin(eaf_o,1-eaf_o)]
  m[,harm_action:="dropped_unresolvable"]
  ## --- non-palindromic: resolve by allele label (label flip => negate beta_o) ---
  np <- m[,!palindromic]
  same    <- np & m[,effect_allele_e==effect_allele_o          & other_allele_e==other_allele_o]
  flip    <- np & m[,effect_allele_e==other_allele_o           & other_allele_e==effect_allele_o]
  sc_same <- np & m[,effect_allele_e==.comp[effect_allele_o]   & other_allele_e==.comp[other_allele_o]]
  sc_flip <- np & m[,effect_allele_e==.comp[other_allele_o]    & other_allele_e==.comp[effect_allele_o]]
  m[same|sc_same, harm_action:="aligned"]
  m[flip|sc_flip, `:=`(beta_o=-beta_o, eaf_o=1-eaf_o, harm_action="flipped")]
  ## --- palindromic: resolve strand by allele frequency (needs BOTH AFs) ---
  # ambiguous if either MAF near 0.5, or AF missing -> drop
  pal_amb <- m[,palindromic & (is.na(eaf_e)|is.na(eaf_o)|(maf_e>=maf_lo&maf_e<=maf_hi)|(maf_o>=maf_lo&maf_o<=maf_hi))]
  m[pal_amb, harm_action:="dropped_palindrome_ambig"]
  pal_ok <- m[,palindromic & !pal_amb]
  # assume same strand: effect alleles share label. If labels are opposite (e.g. A vs T),
  # the effect allele is the other dataset's other_allele -> conceptual flip. Combine label match
  # with AF concordance: after putting outcome onto exposure's effect allele, AFs must agree (|Δ|<tol).
  lbl_flip <- pal_ok & m[,effect_allele_e!=effect_allele_o]      # opposite label on palindrome
  m[pal_ok & !lbl_flip, harm_action:="aligned_pal"]
  m[pal_ok &  lbl_flip, `:=`(beta_o=-beta_o, eaf_o=1-eaf_o, harm_action="flipped_pal")]
  # AF concordance check AFTER alignment: discordant => strand error => drop
  bad_af <- m[,grepl("_pal$",harm_action) & abs(eaf_e-eaf_o)>af_tol]
  m[bad_af, harm_action:="dropped_palindrome_ambig"]
  m[!grepl("^dropped", harm_action)]
}
