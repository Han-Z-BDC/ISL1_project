# Step 12 (after 12_trajectory_binding.sb): ISL1 signal at enhancer vs TSS sites of the D15 trajectory-cluster targets
# (user, 2026-12-01: "test per cluster enhancer vs TSS peak signal"; then "no need to separate out different stage,
# can we just test the enhancer signal vs TSS signal across gene clusters").
# Unit = target gene (C1-C10, ISL1 site at any stage); its site = the strongest ISL1 site (peak score) of the kind
#   that makes it a target (TSS site within +/- 1 kb for TSS-bound genes, ABC-element site for enhancer-only genes),
#   as the heatmap, centred on the site's strongest MACS3 summit (isl1_summits.R; user, 2026-12-01). Signal = mean over
#   D15 / D18 / D22 of the per-day mean ISL1 signal (background-normalised CPM)
#   over +/- 500 bp (target_signal.tsv "mean"); y = log2(signal + 0.05).
# Tests:
#   1 per cluster: Wilcoxon rank-sum, enhancer vs TSS; effect = log2 ratio of the medians (+ 0.05); BH over the 10
#     clusters (row "all" = all targets, not adjusted)
#   2 across clusters: lm(y ~ element * cluster); global F test of the element x cluster interaction (does the enhancer
#     - TSS difference differ among the clusters) and, per cluster, lm(y ~ element * this cluster vs the other nine):
#     interaction = this cluster's enhancer - TSS difference minus the others'; BH over the 10 clusters
#   sensitivity (enhancer-only genes pick their strongest site from more candidate sites): (a) log2 number of candidate
#     sites as a covariate in the lm; (b) every candidate site of the gene's kind, each at its strongest summit
#     (target_all_sites_matrix.gz), nlme
#     lme(y ~ element, random = ~ 1 | gene) per cluster (lme4 not installed)
# usage: Rscript 12_element_signal.R prep <out dir> <links.tsv> <CUT&RUN macs3 dir> -> target_all_sites.bed, target_all_sites.tsv
#        Rscript 12_element_signal.R test <out dir>                 -> element_tests.tsv (test 1), element_vs_rest.tsv
#                                                                       (test 2), isl1_element_signal.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "isl1_summits.R"))
a <- commandArgs(TRUE); mode <- a[1]; od <- a[2]
DAYS <- c("D15", "D18", "D22"); CL <- sprintf("C%d", 1:10); PC <- 0.05
FLANK <- 3000; BIN <- 50; CORE <- 500

if (mode == "prep") {
  g <- fread(file.path(od, "genes.tsv"))[group %in% CL & bound_any == TRUE]
  ln <- fread(a[3], select = c("site", "chr", "start", "end", "days", "score", "gene_id", "source"))[gene_id %in% g$gene_id]
  ln[g, `:=`(gene = i.gene, group = i.group, tss_any = i.tss_any), on = "gene_id"]
  ln <- ln[fifelse(tss_any, grepl("TSS", source), source == "ABC")]
  stopifnot(uniqueN(ln$gene_id) == nrow(g))
  ln[, element := fifelse(tss_any, "TSS", "enhancer")]
  fwrite(ln[, .(gene, group, element, site, chr, start, end, score)], file.path(od, "target_all_sites.tsv"), sep = "\t")
  u <- strongest_summit(unique(ln[, .(chr, start, end, site, days)])[order(chr, start)], a[4])
  fwrite(u[, .(chr, start = summit, end = summit + 1L, name = site, score = 0, strand = ".")],
         file.path(od, "target_all_sites.bed"),
         sep = "\t", col.names = FALSE)
  cat("target_all_sites:", nrow(ln), "gene-site pairs,", nrow(u), "sites; sites per gene by element:\n")
  print(ln[, .N, by = .(gene, element)][, .(genes = .N, median = as.numeric(median(N)), mean = round(mean(N), 2), max = max(N)),
                                         by = element])
}

if (mode == "test") {
  ts <- fread(file.path(od, "target_signal.tsv"))
  al <- fread(file.path(od, "target_all_sites.tsv"))
  ts[al[, .(n_sites = .N), by = gene], n_sites := i.n_sites, on = "gene"]
  stopifnot(!anyNA(ts$n_sites), nrow(ts) == uniqueN(al$gene))
  ts[, `:=`(y = log2(mean + PC), group = factor(group, levels = CL), element = factor(element, levels = c("TSS", "enhancer")))]

  # every candidate site: mean over the three days of the signal over +/- CORE bp
  m <- fread(cmd = sprintf("zcat %s | tail -n +2", file.path(od, "target_all_sites_matrix.gz")), header = FALSE)
  nb <- 2 * FLANK / BIN; stopifnot(ncol(m) == 6 + 3 * nb)
  v <- as.matrix(m[, 7:ncol(m)]); v[is.na(v)] <- 0
  core <- which(abs(seq(-FLANK + BIN / 2, FLANK - BIN / 2, by = BIN)) <= CORE)
  ss <- data.table(site = m$V4, s = rowMeans(sapply(seq_along(DAYS), function(i) rowMeans(v[, (i - 1) * nb + core, drop = FALSE]))))
  sl <- merge(al[, .(gene, group, element, site)], ss, by = "site"); stopifnot(nrow(sl) == nrow(al))
  sl[, `:=`(y = log2(s + PC), element = factor(element, levels = c("TSS", "enhancer")))]

  # 1 enhancer vs TSS per cluster
  t1 <- rbindlist(lapply(c(CL, "all"), function(k) {
    x <- if (k == "all") ts else ts[group == k]; e <- x$element == "enhancer"
    f <- summary(lm(y ~ element + log2(n_sites), data = x))$coefficients
    xs <- if (k == "all") sl else sl[group == k]
    fm <- tryCatch(nlme::lme(y ~ element, random = ~ 1 | gene, data = xs, control = nlme::lmeControl(opt = "optim")),
                   error = function(err) NULL)
    tt <- if (is.null(fm)) c(NA_real_, NA_real_) else summary(fm)$tTable["elementenhancer", c(1, 5)]
    data.table(cluster = k, n_TSS = sum(!e), n_enh = sum(e), median_TSS = median(x$mean[!e]),
               median_enh = median(x$mean[e]), log2_ratio = log2((median(x$mean[e]) + PC) / (median(x$mean[!e]) + PC)),
               p = suppressWarnings(wilcox.test(x$y[e], x$y[!e], exact = FALSE)$p.value),
               est_nsites = f["elementenhancer", 1], p_nsites = f["elementenhancer", 4],
               n_sites_TSS = xs[element == "TSS", .N], n_sites_enh = xs[element == "enhancer", .N],
               est_allsites = tt[[1]], p_allsites = tt[[2]])
  }))
  for (q in c("p", "p_nsites", "p_allsites")) t1[cluster != "all", (sub("^p", "padj", q)) := p.adjust(get(q), "BH")]
  fwrite(t1, file.path(od, "element_tests.tsv"), sep = "\t")

  # 2 across clusters: global element x cluster interaction, and each cluster vs the other nine
  gl <- function(cov) {
    f1 <- lm(as.formula(paste("y ~ element * group", cov)), data = ts)
    f0 <- lm(as.formula(paste("y ~ element + group", cov)), data = ts)
    an <- anova(f0, f1); c(F = an$F[2], df = an$Df[2], p = an$`Pr(>F)`[2])
  }
  g0 <- gl(""); g1 <- gl("+ log2(n_sites)")
  vr <- rbindlist(lapply(CL, function(k) {
    x <- copy(ts)[, this := group == k]
    cf <- summary(lm(y ~ element * this, data = x))$coefficients
    cn <- summary(lm(y ~ element * this + log2(n_sites), data = x))$coefficients
    data.table(cluster = k, diff_this = cf["elementenhancer", 1] + cf["elementenhancer:thisTRUE", 1],
               diff_others = cf["elementenhancer", 1], interaction = cf["elementenhancer:thisTRUE", 1],
               p = cf["elementenhancer:thisTRUE", 4], interaction_nsites = cn["elementenhancer:thisTRUE", 1],
               p_nsites = cn["elementenhancer:thisTRUE", 4])
  }))
  vr[, `:=`(padj = p.adjust(p, "BH"), padj_nsites = p.adjust(p_nsites, "BH"))]
  vr <- rbind(vr, data.table(cluster = "global (F test)", interaction = g0[["F"]], p = g0[["p"]],
                             interaction_nsites = g1[["F"]], p_nsites = g1[["p"]]), fill = TRUE)
  fwrite(vr, file.path(od, "element_vs_rest.tsv"), sep = "\t")
  pr <- function(x) print(x[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
  cat("\n== 1 enhancer vs TSS per cluster ==\n"); pr(t1)
  cat("\n== 2 cluster vs the other nine; global element x cluster F test (df", g0[["df"]], ") ==\n"); pr(vr)

  # figure: TSS vs enhancer boxes per cluster; stars = test 1; +/- under the boxes = test 2 (vs the other clusters)
  sig <- function(q) fifelse(is.na(q), "", fifelse(q < 0.001, "***", fifelse(q < 0.01, "**", fifelse(q < 0.05, "*", ""))))
  ECOL <- c(TSS = "#08306b", enhancer = "#9ecae1")
  YL <- quantile(ts$y, c(0.01, 0.99))
  s1 <- t1[cluster != "all", .(group = factor(cluster, levels = CL), lab = sig(padj), y = YL[2] + 0.2)]
  s2 <- vr[cluster %in% CL & padj < 0.05, .(group = factor(cluster, levels = CL), lab = fifelse(interaction > 0, "+", "-"),
                                            y = YL[1] - 0.25)]
  p <- ggplot(ts, aes(group, y, fill = element)) +
    geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.25, position = position_dodge(0.8)) +
    geom_text(data = s1, aes(group, y, label = lab), size = 7 / .pt, inherit.aes = FALSE) +
    geom_text(data = s2, aes(group, y, label = lab), size = 8 / .pt, fontface = "bold", colour = "#2171b5",
              inherit.aes = FALSE) +
    coord_cartesian(ylim = c(YL[1] - 0.35, YL[2] + 0.35)) +
    scale_fill_manual(values = ECOL, labels = c(TSS = "TSS-bound", enhancer = "enhancer only"), name = NULL) +
    labs(x = NULL, y = "ISL1 signal +/- 500 bp\n(log2, CPM + 0.05)",
         title = "ISL1 signal at TSS vs enhancer sites of the cluster targets",
         subtitle = sprintf(paste0("strongest ISL1 site per target gene, centred on its strongest summit; mean of D15 / D18 / D22.\n* BH FDR < 0.05, ",
                                   "** < 0.01, *** < 0.001 (Wilcoxon, enhancer vs TSS). Enhancer - TSS difference among ",
                                   "clusters:\nF test p = %s; %s"), signif(g0[["p"]], 2),
                            if (nrow(s2) == 0) "no single cluster differs from the other nine at FDR < 0.05 (lm interaction)" else
                              "+ / - (blue): larger / smaller than in the other nine (lm interaction, FDR < 0.05)")) +
    theme_classic(base_size = 7) +
    theme(legend.position = "top", legend.key.size = unit(0.3, "cm"), plot.title = element_text(face = "bold", size = 8),
          plot.subtitle = element_text(size = 6), plot.title.position = "plot", axis.text.x = element_text(colour = "black"))
  ggsave(file.path(od, "isl1_element_signal.pdf"), p, width = 5, height = 2.8, useDingbats = FALSE)
  cat("wrote", file.path(od, "isl1_element_signal.pdf"), "\n")
}
