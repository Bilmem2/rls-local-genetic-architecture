#!/usr/bin/env Rscript
# 95% credible set of the shared causal variant (coloc.abf SNP.PP.H4, default prior p12 = 1e-5) for each of the
# eight pairs, over +-500 kb around the lead variant; positions in hg38 (from the RLS or PD file).
# Readers and pair definitions are those of coloc_sensitivity.R; inputs are its +-1 Mb extracts.
suppressMessages(library(coloc)); options(scipen = 999)
ROOT <- "/path/to/analysis"; G <- file.path(ROOT, "data/gwas")
CACHE <- file.path(ROOT, "results/coloc_sens_cache")
OUT <- "/path/to/analysis/results/celltype/shared_variant_credible_sets.tsv"
F <- list(
 rls_akcimen = list(f="rls/akcimen2026_EUR_RLS.txt", rd="cat", b=38, cc=2, pc=3, ic=10, ec=4, oc=5, c4=6, c5=7, fc=0, fl="beta", ty="cc", s=0.0547, N=676175),
 pd_nalls    = list(f="pd/nalls2019_PD_eur.h.tsv.gz", rd="zcat", b=38, cc=1, pc=2, ic=9, ec=3, oc=4, c4=5, c5=6, fc=7, fl="beta", ty="cc", s=0.0697, N=482730),
 insomnia    = list(f="sleep/insomnia_watanabe/Watanabe_2022/insomnia_ukb2b_EUR_sumstats_20190311_with_chrX_mac_100.txt.gz", rd="zcat", b=19, cc=2, pc=3, ic=15, ec=4, oc=13, c4=7, c5=8, fc=20, fl="or", ty="cc", s=0.283, N=386988),
 mdd         = list(f="daner_pgc_mdd_no23andMe-noUKBB_eur_hg19_v3.49.24.11.neff.gz", rd="zcat", b=19, cc=1, pc=3, ic=2, ec=4, oc=5, c4=9, c5=10, fc=7, fl="or", ty="cc", s=0.218, N=1639572),
 rbd         = list(f="sleep/rbd_krohn/GCST90204200_buildGRCh37.tsv", rd="cat", b=19, cc=1, pc=2, ic=3, ec=4, oc=5, c4=6, c5=7, fc=8, fl="beta", ty="cc", s=0.112, N=9447),
 chronotype  = list(f="sleep/chronotype_jones/chronotype_raw_BOLT.output_HRC.only_plus.metrics_maf0.001_hwep1em12_info0.3.txt.gz", rd="zcat", b=19, cc=2, pc=3, ic=1, ec=4, oc=5, c4=8, c5=9, fc=6, fl="beta", ty="quant", N=449734),
 daytime_sleepiness = list(f="sleep/daytime_saxena/Saxena.fullUKBB.DaytimeSleepiness.sumstats.txt", rd="cat", b=19, cc=2, pc=3, ic=1, ec=4, oc=5, c4=8, c5=9, fc=6, fl="beta", ty="quant", N=452071),
 sleepdur_eur_short = list(f="sleep/sleepdur_gelernter/eur_meta_short_dbgap.txt.gz", rd="zcat", b=19, cc=2, pc=3, ic=1, ec=4, oc=5, c4=8, c5=9, fc=6, fl="beta_p", ty="cc", s=0.27, N=445966),
 osa         = list(f="sleep/osa/GCST90693193.tsv", rd="cat", b=38, cc=1, pc=2, ic=0, ec=3, oc=4, c4=5, c5=6, fc=7, fl="beta", ty="cc", s=0.15, N=980757))

PAIRS <- data.frame(
 id   = c("meis1_insomnia", "meis1_chronotype", "meis1_short_sleep", "skor2_daytime_sleepiness", "sema6d_mdd", "tox3_pd", "ccdc148_pkp4_osa", "gba1_rbd"),
 t1   = c("rls_akcimen","rls_akcimen","rls_akcimen","rls_akcimen","rls_akcimen","rls_akcimen","rls_akcimen","pd_nalls"),
 t2   = c("insomnia","chronotype","sleepdur_eur_short","daytime_sleepiness","mdd","pd_nalls","osa","rbd"),
 chr  = c(2, 2, 2, 18, 15, 16, 2, 1),
 lead = c("rs113851554","rs113851554","rs113851554","rs9965170","rs586226","rs3104769","rs77571593","rs35749011"),
 p19  = c(66750564, 66750564, 66750564, 44788274, 48018198, 52627231, 159300402, 155135036),
 p38  = c(66523432, 66523432, 66523432, 47261903, 47726001, 52593319, 158443890, 155162560), stringsAsFactors = FALSE)
WMAX <- 1e6; WINS <- c(1e5, 2.5e5, 5e5, 1e6); PRI <- c(strict = 1e-6, default = 1e-5, lenient = 5e-5)

## ---- readers (as in coloc_screen_full.R) ----
extract <- function(key, regs) {
  out <- file.path(CACHE, paste0(key, ".tsv")); if (file.exists(out)) return(out); cfg <- F[[key]]
  rf <- tempfile(); write.table(regs, rf, quote = FALSE, row.names = FALSE, col.names = FALSE)
  awk <- sprintf("awk -v cc=%d -v pc=%d -v ic=%d -v ec=%d -v oc=%d -v c4=%d -v c5=%d -v fc=%d 'NR==FNR{n[$2]++; T[$2,n[$2]]=$1; L[$2,n[$2]]=$3; H[$2,n[$2]]=$4; next} {c=$cc; if(!(c in n)) next; p=$pc+0; for(i=1;i<=n[c];i++) if(p>=L[c,i]&&p<=H[c,i]) print T[c,i], (ic>0?$ic:c\":\"p), $ec, $oc, $c4, $c5, (fc>0?$fc:\"NA\"), p}' %s -",
                 cfg$cc, cfg$pc, cfg$ic, cfg$ec, cfg$oc, cfg$c4, cfg$c5, cfg$fc, rf)
  system(sprintf("%s %s 2>/dev/null | %s > %s", cfg$rd, shQuote(file.path(G, cfg$f)), awk, shQuote(out))); out }
readc <- function(path) { nm <- c("tag", "id", "ea", "oa", "c4", "c5", "eaf", "pos")
  if (file.size(path) == 0) { d <- as.data.frame(setNames(replicate(8, character(0), simplify = FALSE), nm)); d$pos <- numeric(0); return(d) }
  d <- read.table(path, header = FALSE, stringsAsFactors = FALSE, colClasses = "character", fill = TRUE, quote = "", comment.char = "")
  names(d) <- nm; d$pos <- as.numeric(d$pos); d }
prep <- function(d, cfg) {
  suppressWarnings({ d$c4 <- as.numeric(d$c4); d$c5 <- as.numeric(d$c5); d$eaf <- as.numeric(d$eaf) })
  qn <- function(p) qnorm(1 - pmin(pmax(p, 1e-300), 0.9999999) / 2)
  if (cfg$fl == "beta") { b <- d$c4; se <- d$c5 } else if (cfg$fl == "or") { b <- log(d$c4); se <- d$c5 } else { b <- d$c4; se <- abs(d$c4) / qn(d$c5) }
  d$b <- as.numeric(b); d$vb <- as.numeric(se^2); d$maf <- as.numeric(pmin(d$eaf, 1 - d$eaf))
  d[is.finite(d$b) & is.finite(d$vb) & d$vb > 0, ] }
clean <- function(d, cfg) { d <- d[grepl("^rs", d$id), ]; d <- d[!duplicated(d$id), ]; prep(d, cfg) }
mkD <- function(d, cfg) { x <- list(beta = d$b, varbeta = d$vb, snp = d$id, MAF = d$maf)
  if (cfg$ty == "quant") { x$type <- "quant"; x$N <- cfg$N } else { x$type <- "cc"; x$s <- cfg$s }; x }

getpair <- function(P, R, mafilter = TRUE) {   # both traits within window R, matched by rsID (OSA: hg38 position + alleles)
  # mafilter: the trait-MAF > 0.01 filter of the coloc.abf screen; the SuSiE step filters on 1000 Genomes MAF instead
  c1 <- F[[P$t1]]; c2 <- F[[P$t2]]
  w <- function(d, cfg) { ctr <- if (cfg$b == 38) P$p38 else P$p19; d[d$pos >= ctr - R & d$pos <= ctr + R, ] }
  a <- clean(w(subset(readc(file.path(CACHE, paste0(P$t1, ".tsv"))), tag == P$id), c1), c1)
  b <- w(subset(readc(file.path(CACHE, paste0(P$t2, ".tsv"))), tag == P$id), c2)
  if (P$t2 == "osa") { k <- function(x) paste(x$pos, pmin(toupper(x$ea), toupper(x$oa)), pmax(toupper(x$ea), toupper(x$oa)))
    a$pk <- k(a); b$pk <- k(b); b <- b[!duplicated(b$pk), ]; b$id <- a$id[match(b$pk, a$pk)]; b <- b[!is.na(b$id), ] }
  b <- clean(b, c2)
  cm <- intersect(a$id, b$id); A <- a[match(cm, a$id), ]; B <- b[match(cm, b$id), ]
  if (mafilter) { maf <- B$maf; maf[!is.finite(maf)] <- A$maf[!is.finite(maf)]; ok <- is.finite(maf) & maf > 0.01
    A <- A[ok, ]; B <- B[ok, ]; A$maf <- maf[ok]; B$maf <- maf[ok] }
  list(A = A, B = B, c1 = c1, c2 = c2) }


res <- list()
for (i in seq_len(nrow(PAIRS))) { P <- PAIRS[i, ]; X <- getpair(P, 5e5)
  r <- suppressWarnings(coloc.abf(mkD(X$A, X$c1), mkD(X$B, X$c2), p12 = 1e-5))
  pp <- r$results[, c("snp", "SNP.PP.H4")]; pp <- pp[order(-pp$SNP.PP.H4), ]; pp$cum <- cumsum(pp$SNP.PP.H4) / sum(pp$SNP.PP.H4)
  k <- which(pp$cum >= 0.95)[1]; cs <- pp[seq_len(k), ]
  cs$pos38 <- X$A$pos[match(cs$snp, X$A$id)]
  cat(sprintf("%-26s PP.H4 %.3f | credible set %d variants | top %s (%.2f)
", P$id, r$summary["PP.H4.abf"], nrow(cs), cs$snp[1], cs$SNP.PP.H4[1] / sum(pp$SNP.PP.H4)))
  res[[i]] <- data.frame(pair = P$id, chr = P$chr, snp = cs$snp, pos38 = cs$pos38, pp_shared = round(cs$SNP.PP.H4 / sum(pp$SNP.PP.H4), 5)) }
write.table(do.call(rbind, res), OUT, sep = "	", quote = FALSE, row.names = FALSE)
cat("=== CREDSETS_DONE ===
")
