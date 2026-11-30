#!/usr/bin/env Rscript
# Brain cell-type eQTL colocalization of the shared signals.
# eQTL data: SingleBrain mmQTL meta-analysis (Zenodo 14908182; 983 donors; 7 major cell types; hg38).
# Pre-specified rule: for each locus, every gene whose lead eQTL (top_assoc, qval < 0.05) lies within
# +-500 kb of the GWAS lead in a cell type; coloc.abf between each trait of the pair and that gene's eQTL
# over +-500 kb around the GWAS lead; p12 = 1e-6, 1e-5, 5e-5. eQTL effects are the fixed-effect meta-analysis
# beta and SE; expression was scaled and quantile normalised, so sdY = 1.
# GWAS inputs: the +-1 Mb extracts written by coloc_sensitivity.R (results/coloc_sens_cache).
suppressMessages(library(coloc)); options(scipen = 999)
ROOT <- "/path/to/analysis"; G <- file.path(ROOT, "data/gwas")
SB <- file.path(ROOT, "data/celltype/singlebrain"); CACHE <- file.path(ROOT, "results/coloc_sens_cache")
OUT <- "/path/to/analysis/results/celltype"
W <- 5e5; CTS <- c("OD", "OPC", "Ast", "MG", "Ext", "IN", "End")
ARG <- commandArgs(TRUE); if (length(ARG)) CTS <- strsplit(ARG[1], ",")[[1]]; SUF <- if (length(ARG)) paste0("_", paste(CTS, collapse = "_")) else ""

F <- list(
 rls_akcimen = list(b=38, fl="beta", ty="cc", s=0.0547),
 pd_nalls    = list(b=38, fl="beta", ty="cc", s=0.0697),
 insomnia    = list(b=19, fl="or", ty="cc", s=0.283),
 mdd         = list(b=19, fl="or", ty="cc", s=0.218),
 rbd         = list(b=19, fl="beta", ty="cc", s=0.112),
 chronotype  = list(b=19, fl="beta", ty="quant", N=449734),
 daytime_sleepiness = list(b=19, fl="beta", ty="quant", N=452071),
 sleepdur_eur_short = list(b=19, fl="beta_p", ty="cc", s=0.27),
 osa         = list(b=38, fl="beta", ty="cc", s=0.15))
# locus, cache tag of each trait, lead positions (hg19 / hg38)
L <- list(
 list(locus="MEIS1", chr=2, lead="rs113851554", p19=66750564, p38=66523432,
      tr=c(rls_akcimen="meis1_insomnia", insomnia="meis1_insomnia", chronotype="meis1_chronotype", sleepdur_eur_short="meis1_short_sleep")),
 list(locus="CCDC148/PKP4", chr=2, lead="rs77571593", p19=159300402, p38=158443890, tr=c(rls_akcimen="ccdc148_pkp4_osa", osa="ccdc148_pkp4_osa")),
 list(locus="SEMA6D", chr=15, lead="rs586226", p19=48018198, p38=47726001, tr=c(rls_akcimen="sema6d_mdd", mdd="sema6d_mdd")),
 list(locus="TOX3", chr=16, lead="rs3104769", p19=52627231, p38=52593319, tr=c(rls_akcimen="tox3_pd", pd_nalls="tox3_pd")),
 list(locus="SKOR2", chr=18, lead="rs9965170", p19=44788274, p38=47261903, tr=c(rls_akcimen="skor2_daytime_sleepiness", daytime_sleepiness="skor2_daytime_sleepiness")),
 list(locus="GBA1", chr=1, lead="rs35749011", p19=155135036, p38=155162560, tr=c(pd_nalls="gba1_rbd", rbd="gba1_rbd")))

readc <- function(path) { nm <- c("tag", "id", "ea", "oa", "c4", "c5", "eaf", "pos")
  d <- read.table(path, header = FALSE, stringsAsFactors = FALSE, colClasses = "character", fill = TRUE, quote = "", comment.char = "")
  names(d) <- nm; d$pos <- as.numeric(d$pos); d }
prep <- function(d, cfg) {
  suppressWarnings({ d$c4 <- as.numeric(d$c4); d$c5 <- as.numeric(d$c5); d$eaf <- as.numeric(d$eaf) })
  qn <- function(p) qnorm(1 - pmin(pmax(p, 1e-300), 0.9999999) / 2)
  if (cfg$fl == "beta") { b <- d$c4; se <- d$c5 } else if (cfg$fl == "or") { b <- log(d$c4); se <- d$c5 } else { b <- d$c4; se <- abs(d$c4) / qn(d$c5) }
  d$b <- as.numeric(b); d$vb <- as.numeric(se^2); d$maf <- as.numeric(pmin(d$eaf, 1 - d$eaf))
  d[is.finite(d$b) & is.finite(d$vb) & d$vb > 0, ] }
akey <- function(pos, a, b) paste(pos, pmin(toupper(a), toupper(b)), pmax(toupper(a), toupper(b)))
gwas <- function(tr, tg, lc) {   # trait within +-W of the lead in its own build; key = rsID (OSA: hg38 position + alleles)
  cfg <- F[[tr]]; ctr <- if (cfg$b == 38) lc$p38 else lc$p19
  d <- readc(file.path(CACHE, paste0(tr, ".tsv"))); d <- d[d$tag == tg & d$pos >= ctr - W & d$pos <= ctr + W, ]
  if (tr == "osa") d$key <- akey(d$pos, d$ea, d$oa) else { d <- d[grepl("^rs", d$id), ]; d$key <- d$id }
  d <- d[!duplicated(d$key), ]; d <- prep(d, cfg)
  if (cfg$ty == "quant") d <- d[is.finite(d$maf), ]
  d[is.na(d$maf) | d$maf > 0.01, ] }

# eGenes per locus and cell type from the top-association files
TOP <- do.call(rbind, lapply(CTS, function(ct) { x <- read.delim(gzfile(file.path(SB, paste0(ct, "_eqtl_top_assoc.tsv.gz"))), stringsAsFactors = FALSE)
  x <- x[x$qval < 0.05, c("feature", "variant_id", "chr", "pos", "qval")]; x$ct <- ct; x }))
res <- list(); dirs <- list()
for (ct in CTS) {
  E <- read.delim(gzfile(file.path(SB, "regions", paste0(ct, "_regions.tsv.gz"))), stringsAsFactors = FALSE)
  E <- E[is.finite(E$fixed_beta) & is.finite(E$fixed_sd) & E$fixed_sd > 0, ]
  for (lc in L) {
    ch <- paste0("chr", lc$chr)
    genes <- unique(TOP$feature[TOP$ct == ct & TOP$chr == ch & abs(TOP$pos - lc$p38) <= W])
    for (g in genes) {
      e <- E[E$feature == g & E$chr == ch & abs(E$pos - lc$p38) <= W, ]
      for (tr in names(lc$tr)) {
        d <- gwas(tr, lc$tr[[tr]], lc)
        e$key <- if (tr == "osa") akey(e$pos, e$ref, e$alt) else e$variant_id
        ee <- e[!duplicated(e$key), ]
        cm <- intersect(d$key, ee$key); if (length(cm) < 50) next
        A <- d[match(cm, d$key), ]; B <- ee[match(cm, ee$key), ]; cfg <- F[[tr]]
        d1 <- list(beta = A$b, varbeta = A$vb, snp = cm)
        if (cfg$ty == "quant") { d1$type <- "quant"; d1$N <- cfg$N; d1$MAF <- A$maf } else { d1$type <- "cc"; d1$s <- cfg$s }
        d2 <- list(beta = B$fixed_beta, varbeta = B$fixed_sd^2, snp = cm, type = "quant", sdY = 1)
        row <- data.frame(locus = lc$locus, trait = tr, celltype = ct, gene_id = sub("\\..*$", "", g), nSNP = length(cm))
        for (p12 in c(1e-6, 1e-5, 5e-5)) { r <- suppressWarnings(coloc.abf(d1, d2, p12 = p12)); s <- r$summary
          tg <- if (p12 == 1e-5) "" else if (p12 == 1e-6) "_strict" else "_lenient"
          row[[paste0("PP3", tg)]] <- round(as.numeric(s["PP.H3.abf"]), 3); row[[paste0("PP4", tg)]] <- round(as.numeric(s["PP.H4.abf"]), 3)
          if (p12 == 1e-5) row$coloc_lead <- r$results$snp[which.max(r$results$SNP.PP.H4)] }
        row$eqtl_min_p <- signif(min(B$Fixed_P), 3); row$eqtl_top <- B$key[which.min(B$Fixed_P)]
        res[[length(res) + 1]] <- row
        # direction at the GWAS lead (same allele), where present in both
        if (lc$lead %in% cm && tr != "osa") { a <- A[A$key == lc$lead, ]; b <- B[B$key == lc$lead, ]
          sg <- if (toupper(b$Allele) == toupper(a$ea)) 1 else if (toupper(b$Allele) == toupper(a$oa)) -1 else NA
          dirs[[length(dirs) + 1]] <- data.frame(locus = lc$locus, trait = tr, celltype = ct, gene_id = sub("\\..*$", "", g), lead = lc$lead,
            gwas_effect_allele = a$ea, gwas_beta = signif(a$b, 3), eqtl_beta_same_allele = signif(sg * b$fixed_beta, 3), eqtl_p = signif(b$Fixed_P, 3)) }
      } } }
  cat(ct, "done\n") }
R <- do.call(rbind, res); D <- do.call(rbind, dirs)
write.table(R, file.path(OUT, paste0("celltype_eqtl_coloc", SUF, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(D, file.path(OUT, paste0("celltype_eqtl_direction_at_lead", SUF, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n%d tests (%d gene x cell type x trait); PP.H4 > 0.8: %d\n", nrow(R), nrow(R), sum(R$PP4 > 0.8)))
print(R[R$PP4 > 0.5, ], row.names = FALSE)
cat("=== CELLTYPE_EQTL_COLOC_DONE ===\n")
