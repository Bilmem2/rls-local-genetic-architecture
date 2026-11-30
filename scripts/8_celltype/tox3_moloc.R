#!/usr/bin/env Rscript
# Three-trait colocalization at TOX3: RLS (Akcimen 2026, EUR), PD (Nalls 2019, no 23andMe) and the
# oligodendrocyte TOX3 eQTL (SingleBrain mmQTL, fixed-effect meta-analysis), with moloc (Giambartolomei 2018).
# Same inputs as the pairwise tests in celltype_eqtl_coloc.R: +-500 kb around rs3104769 (hg38), rsID-matched,
# GWAS MAF > 0.01. The pairwise coloc.abf results are recomputed on the three-way variant set as a check.
suppressMessages({ library(coloc); library(moloc) }); options(scipen = 999)
ROOT <- "/path/to/analysis"; CACHE <- file.path(ROOT, "results/coloc_sens_cache")
SB <- file.path(ROOT, "data/celltype/singlebrain/regions/OD_regions.tsv.gz")
OUT <- "/path/to/analysis/results/celltype/tox3_moloc.txt"
P38 <- 52593319; W <- 5e5; GENE <- "ENSG00000103460"
NC <- c(rls = 36993, pd = 33674); NN <- c(rls = 36993 + 639182, pd = 33674 + 449056)   # Supplementary Table S1

readc <- function(tr) {
  d <- read.table(file.path(CACHE, paste0(tr, ".tsv")), header = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character", fill = TRUE, quote = "", comment.char = "")
  names(d) <- c("tag", "id", "ea", "oa", "b", "se", "eaf", "pos")
  d <- d[d$tag == "tox3_pd" & grepl("^rs", d$id), ]
  for (k in c("b", "se", "eaf", "pos")) d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
  d <- d[abs(d$pos - P38) <= W & is.finite(d$b) & is.finite(d$se) & d$se > 0, ]
  d$maf <- pmin(d$eaf, 1 - d$eaf); d <- d[is.na(d$maf) | d$maf > 0.01, ]
  d[!duplicated(d$id), ] }
R <- readc("rls_akcimen"); P <- readc("pd_nalls")
E <- read.delim(gzfile(SB), stringsAsFactors = FALSE)
E <- E[sub("\\..*$", "", E$feature) == GENE & abs(E$pos - P38) <= W & is.finite(E$fixed_beta) &
       is.finite(E$fixed_sd) & E$fixed_sd > 0, ]
E <- E[!duplicated(E$variant_id), ]

cm <- Reduce(intersect, list(R$id, P$id, E$variant_id))
R <- R[match(cm, R$id), ]; P <- P[match(cm, P$id), ]; E <- E[match(cm, E$variant_id), ]
# align both GWAS to the eQTL effect allele (Allele column); drop variants whose alleles do not match
al <- function(G) { same <- toupper(G$ea) == toupper(E$Allele); flip <- toupper(G$oa) == toupper(E$Allele)
  G$b <- ifelse(same, G$b, ifelse(flip, -G$b, NA)); G }
R <- al(R); P <- al(P)
ok <- is.finite(R$b) & is.finite(P$b); R <- R[ok, ]; P <- P[ok, ]; E <- E[ok, ]; cm <- cm[ok]
maf <- ifelse(is.finite(R$maf), R$maf, P$maf)
cat("variants in all three:", length(cm), "\n")

# pairwise coloc.abf on the same three-way variant set (check against the reported 0.93 / 0.979 / 0.933)
cc <- function(G, k) list(beta = G$b, varbeta = G$se^2, snp = cm, type = "cc", s = NC[[k]] / NN[[k]])
eq <- list(beta = E$fixed_beta, varbeta = E$fixed_sd^2, snp = cm, type = "quant", sdY = 1)
pw <- function(a, b, p12) { invisible(capture.output(r <- suppressMessages(suppressWarnings(coloc.abf(a, b, p12 = p12)))))
  r$summary[c("PP.H3.abf", "PP.H4.abf")] }
sink(OUT)
cat("TOX3 three-trait colocalization (moloc", as.character(packageVersion("moloc")), ")\n")
cat("a = RLS (Akcimen 2026 EUR), b = PD (Nalls 2019, no 23andMe), c = oligodendrocyte TOX3 eQTL (SingleBrain)\n")
cat("window +-500 kb around rs3104769 (hg38), variants in all three:", length(cm), "\n\n")
cat("Pairwise coloc.abf on the same variants (PP.H3, PP.H4):\n")
for (p12 in c(1e-6, 1e-5, 5e-5)) {
  x <- rbind(RLSxPD = pw(cc(R, "rls"), cc(P, "pd"), p12), RLSxeQTL = pw(cc(R, "rls"), eq, p12), PDxeQTL = pw(cc(P, "pd"), eq, p12))
  cat(sprintf("  p12 = %g\n", p12)); print(round(x, 3)) }

mk <- function(G, k) data.frame(SNP = cm, BETA = G$b, SE = G$se, MAF = maf, N = NN[[k]], Ncases = NC[[k]])
L3 <- list(mk(R, "rls"), mk(P, "pd"), data.frame(SNP = cm, BETA = E$fixed_beta, SE = E$fixed_sd, MAF = maf, sdY = 1))
for (pr in list(c(1e-4, 1e-5, 1e-6), c(1e-4, 1e-5, 1e-7), c(1e-4, 1e-6, 1e-7))) {
  m <- suppressMessages(moloc_test(L3, prior_var = "default", priors = pr))
  t <- m$priors_lkl_ppa; t <- t[order(-t$PPA), ]
  cat(sprintf("\nmoloc priors (one / two / three traits) = %s\n", paste(format(pr), collapse = " / ")))
  cat(sprintf("  PPA(abc, one variant shared by all three) = %.3f\n", t["abc", "PPA"]))
  cat("  top configurations:\n"); print(round(t[1:5, "PPA", drop = FALSE], 3))
  b <- m$best_snp; if ("abc" %in% rownames(b)) { cat("  best SNP for abc: "); print(b["abc", ]) }
}
sink()
cat(readLines(OUT), sep = "\n")
