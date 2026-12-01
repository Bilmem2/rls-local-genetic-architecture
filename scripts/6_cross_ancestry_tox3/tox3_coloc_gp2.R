#!/usr/bin/env Rscript
# TOX3: colocalization of RLS (Akcimen 2026, EUR) with PD from the Global Parkinson's Genetics Program European
# meta-analysis (Leonard 2025, release 9), over +-500 kb around rs3104769 (hg38), across the p12 grid of the prior
# sensitivity analysis. The Nalls 2019 (no 23andMe) row is a check: it reproduces the main TOX3 result.
# The GP2 summary statistics carry no rsIDs, so variants are matched on hg38 position and allele pair.
suppressMessages(library(coloc))
ROOT <- "/path/to/analysis"; CACHE <- file.path(ROOT, "results/coloc_sens_cache")
GP2_ZIP <- file.path(ROOT, "data/gwas/pd/GP2_euro_ancestry_meta_analysis_2024.zip")
GP2_IN <- "GP2_euro_ancestry_meta_analysis_2024/GP2_ALL_EUR_ALL_DATASET_HG38_12162024.txt.gz"
OUT <- file.path(ROOT, "results/tox3_coloc_gp2.txt")
P38 <- 52593319; W <- 5e5; PRI <- c(1e-6, 2e-6, 5e-6, 1e-5, 5e-5)
# case fractions (Supplementary Table S1; GP2 cases exclude the proxy cases)
S <- c(rls = 36993 / (36993 + 639182), nalls = 33674 / (33674 + 449056), gp2 = 63555 / (63555 + 1746386))

key <- function(pos, a, b) paste(pos, pmin(toupper(a), toupper(b)), pmax(toupper(a), toupper(b)))
cached <- function(tr) {
  d <- read.table(file.path(CACHE, paste0(tr, ".tsv")), header = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character", fill = TRUE, quote = "", comment.char = "")
  names(d) <- c("tag", "id", "ea", "oa", "b", "se", "eaf", "pos")
  d$pos <- as.numeric(d$pos); d$b <- as.numeric(d$b); d$se <- as.numeric(d$se)
  d <- d[d$tag == "tox3_pd" & abs(d$pos - P38) <= W & grepl("^rs", d$id) & is.finite(d$b) & is.finite(d$se) & d$se > 0, ]
  d$k <- key(d$pos, d$ea, d$oa); d[!duplicated(d$k), ] }
rls <- cached("rls_akcimen"); nalls <- cached("pd_nalls")

cmd <- sprintf("unzip -p '%s' '%s' | zcat | awk -F'\\t' '($1==16 || $1==\"chr16\") && $2>=%d && $2<=%d'",
               GP2_ZIP, GP2_IN, P38 - W, P38 + W)
g <- read.delim(pipe(cmd), header = FALSE, stringsAsFactors = FALSE)[, 1:10]   # fixed-effect columns
names(g) <- c("chr", "pos", "id", "ea", "oa", "eaf", "nds", "p", "b", "se")
g <- g[is.finite(g$b) & is.finite(g$se) & g$se > 0, ]; g$k <- key(g$pos, g$ea, g$oa); g <- g[!duplicated(g$k), ]

res <- sprintf("GP2 at rs3104769 (chr16:%d): %s", P38,
               paste(g[g$pos == P38, c("ea", "oa")], collapse = "/"))
res <- c(res, sprintf("  beta %.4f  SE %.4f  P %s", g$b[g$pos == P38], g$se[g$pos == P38], format(g$p[g$pos == P38], digits = 4, scientific = TRUE)))
run <- function(A, B, sA, sB, lab) {
  cm <- intersect(A$k, B$k); A <- A[match(cm, A$k), ]; B <- B[match(cm, B$k), ]
  pp <- sapply(PRI, function(p12) {
    invisible(capture.output(r <- suppressWarnings(coloc.abf(
      list(beta = A$b, varbeta = A$se^2, snp = cm, type = "cc", s = sA),
      list(beta = B$b, varbeta = B$se^2, snp = cm, type = "cc", s = sB), p12 = p12))))
    r$summary["PP.H4.abf"] })
  sprintf("%-32s nSNP %4d  PP.H4 at p12 = %s", lab, length(cm), paste(sprintf("%g: %.3f", PRI, pp), collapse = "  ")) }
res <- c(res, run(rls, nalls, S[["rls"]], S[["nalls"]], "RLS x PD (Nalls, no 23andMe)"),
         run(rls, g, S[["rls"]], S[["gp2"]], "RLS x PD (GP2 EUR meta-analysis)"))
writeLines(res); writeLines(res, OUT)
