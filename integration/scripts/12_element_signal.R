# Step 12 (after 12_trajectory_binding.sb): ISL1 signal at enhancer vs TSS sites of the D15 trajectory-cluster
# targets, per cluster and over time (user, 2026-12-01: "test per cluster enhancer vs TSS peak signal and whether this
# signal changes over time ... C4 are stronger enhancer bound, and the enhancer binding did not change as dramatic as
# TSS binding across time").
# Unit = target gene (C1-C10, ISL1 site at any stage); its site = the strongest ISL1 site (peak score) of the kind
#   that makes it a target (TSS site within +/- 1 kb for TSS-bound genes, ABC-element site for enhancer-only genes),
#   as the heatmap (target_signal.tsv: mean per-day ISL1 signal, background-normalised CPM, over +/- 500 bp).
#   y = log2(signal + 0.05); change = y(D18) - y(D15), y(D22) - y(D15) (removes the global day-to-day difference).
# Tests (BH within each family):
#   level    per cluster and day: Wilcoxon rank-sum, enhancer vs TSS; effect = log2 ratio of the medians (+ 0.05)
#   change   per cluster and contrast: Wilcoxon rank-sum, enhancer vs TSS on the change; effect = difference of medians
#   within   per cluster, element and contrast: Wilcoxon signed-rank on the change; effect = median change
#   vs_rest  per cluster and outcome (y per day, change D22 vs D15): lm(outcome ~ element * this cluster vs the other
#            nine); interaction = is this cluster's enhancer - TSS difference larger than in the others
#   sens_nsites  per cluster and outcome: lm(outcome ~ element + log2 number of candidate sites); element effect
#   sens_allsites per cluster and outcome: every candidate site of the gene's kind (target_all_sites_matrix.gz), nlme
#            lme(outcome ~ element, random = ~ 1 | gene) (lme4 not installed); element effect
# usage: Rscript 12_element_signal.R prep <out dir> <links.tsv>    -> target_all_sites.bed, target_all_sites.tsv
#        Rscript 12_element_signal.R test <out dir>                 -> element_tests.tsv, element_vs_rest.tsv,
#                                                                       isl1_element_signal.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE); mode <- a[1]; od <- a[2]
DAYS <- c("D15", "D18", "D22"); CL <- sprintf("C%d", 1:10); PC <- 0.05
FLANK <- 3000; BIN <- 50; CORE <- 500

if (mode == "prep") {
  g <- fread(file.path(od, "genes.tsv"))[group %in% CL & bound_any == TRUE]
  ln <- fread(a[3], select = c("site", "chr", "start", "end", "score", "gene_id", "source"))[gene_id %in% g$gene_id]
  ln[g, `:=`(gene = i.gene, group = i.group, tss_any = i.tss_any), on = "gene_id"]
  ln <- ln[fifelse(tss_any, grepl("TSS", source), source == "ABC")]
  stopifnot(uniqueN(ln$gene_id) == nrow(g))
  ln[, element := fifelse(tss_any, "TSS", "enhancer")]
  fwrite(ln[, .(gene, group, element, site, chr, start, end, score)], file.path(od, "target_all_sites.tsv"), sep = "\t")
  u <- unique(ln[, .(chr, start, end, site)])[order(chr, start)]
  fwrite(u[, .(chr, start, end, name = site, score = 0, strand = ".")], file.path(od, "target_all_sites.bed"),
         sep = "\t", col.names = FALSE)
  cat("target_all_sites:", nrow(ln), "gene-site pairs,", nrow(u), "sites; sites per gene by element:\n")
  print(ln[, .N, by = .(gene, element)][, .(genes = .N, median = as.numeric(median(N)), mean = round(mean(N), 2), max = max(N)),
                                         by = element])
}

if (mode == "test") {
  ts <- fread(file.path(od, "target_signal.tsv"))
  al <- fread(file.path(od, "target_all_sites.tsv"))
  ts[al[, .(n_sites = .N), by = gene], n_sites := i.n_sites, on = "gene"]
  stopifnot(!anyNA(ts$n_sites))
  for (d in DAYS) ts[, (paste0("y_", d)) := log2(get(d) + PC)]
  ts[, `:=`(ch_D18 = y_D18 - y_D15, ch_D22 = y_D22 - y_D15)]
  ts[, `:=`(group = factor(group, levels = CL), element = factor(element, levels = c("TSS", "enhancer")))]
  print(ts[, .N, by = .(group, element)][order(group, element)])

  # site-level signal (every candidate site), per site and day over +/- CORE bp
  m <- fread(cmd = sprintf("zcat %s | tail -n +2", file.path(od, "target_all_sites_matrix.gz")), header = FALSE)
  nb <- 2 * FLANK / BIN; stopifnot(ncol(m) == 6 + 3 * nb)
  v <- as.matrix(m[, 7:ncol(m)]); v[is.na(v)] <- 0
  core <- which(abs(seq(-FLANK + BIN / 2, FLANK - BIN / 2, by = BIN)) <= CORE)
  ss <- data.table(site = m$V4, sapply(seq_along(DAYS), function(i) rowMeans(v[, (i - 1) * nb + core, drop = FALSE])))
  setnames(ss, c("site", DAYS))
  sl <- merge(al[, .(gene, group, element, site)], ss, by = "site")
  stopifnot(nrow(sl) == nrow(al))
  for (d in DAYS) sl[, (paste0("y_", d)) := log2(get(d) + PC)]
  sl[, `:=`(ch_D18 = y_D18 - y_D15, ch_D22 = y_D22 - y_D15)]
  sl[, element := factor(element, levels = c("TSS", "enhancer"))]

  OUT <- c(y_D15 = "signal D15", y_D18 = "signal D18", y_D22 = "signal D22", ch_D18 = "change D18 vs D15",
           ch_D22 = "change D22 vs D15")
  wx <- function(x, y, ...) suppressWarnings(wilcox.test(x, y, exact = FALSE, ...)$p.value)
  res <- list()
  for (k in c(CL, "all")) {
    x <- if (k == "all") ts else ts[group == k]
    e <- x$element == "enhancer"
    for (o in names(OUT)) {
      lvl <- startsWith(o, "y_")
      est <- if (lvl) log2((median(x[[sub("y_", "", o)]][e]) + PC) / (median(x[[sub("y_", "", o)]][!e]) + PC)) else
        median(x[[o]][e]) - median(x[[o]][!e])
      res[[length(res) + 1]] <- data.table(family = if (lvl) "level" else "change", cluster = k, outcome = OUT[[o]],
        element = "enhancer vs TSS", n_TSS = sum(!e), n_enh = sum(e), estimate = est, p = wx(x[[o]][e], x[[o]][!e]))
      if (!lvl) for (el in c("TSS", "enhancer")) {
        z <- x[element == el][[o]]
        res[[length(res) + 1]] <- data.table(family = "within", cluster = k, outcome = OUT[[o]], element = el,
          n_TSS = sum(!e), n_enh = sum(e), estimate = median(z), p = suppressWarnings(wilcox.test(z, exact = FALSE)$p.value))
      }
      # sensitivity: number of candidate sites as covariate; every candidate site with a gene random effect
      f <- lm(as.formula(sprintf("%s ~ element + log2(n_sites)", o)), data = x)
      res[[length(res) + 1]] <- data.table(family = "sens_nsites", cluster = k, outcome = OUT[[o]],
        element = "enhancer vs TSS", n_TSS = sum(!e), n_enh = sum(e), estimate = coef(f)[["elementenhancer"]],
        p = summary(f)$coefficients["elementenhancer", 4])
      xs <- if (k == "all") sl else sl[group == k]
      fm <- tryCatch(nlme::lme(as.formula(sprintf("%s ~ element", o)), random = ~ 1 | gene, data = xs,
                               control = nlme::lmeControl(opt = "optim")), error = function(err) NULL)
      tt <- if (is.null(fm)) c(NA, NA) else summary(fm)$tTable["elementenhancer", c(1, 5)]
      res[[length(res) + 1]] <- data.table(family = "sens_allsites", cluster = k, outcome = OUT[[o]],
        element = "enhancer vs TSS", n_TSS = xs[element == "TSS", uniqueN(gene)], n_enh = xs[element == "enhancer",
        uniqueN(gene)], estimate = tt[[1]], p = tt[[2]])
    }
  }
  res <- rbindlist(res)
  # BH within each family and outcome type (level: 10 clusters x 3 days; change: 10 x 2; within: 10 x 2 x 2;
  # sensitivity as their main families); "all" rows are reported, not adjusted
  res[cluster != "all", padj := p.adjust(p, "BH"), by = .(family, lvl = grepl("^signal", outcome))]
  fwrite(res, file.path(od, "element_tests.tsv"), sep = "\t")

  # each cluster vs the other nine: is its enhancer - TSS difference different?
  vr <- rbindlist(lapply(CL, function(k) rbindlist(lapply(names(OUT), function(o) {
    x <- copy(ts)[, this := group == k]
    f <- lm(as.formula(sprintf("%s ~ element * this", o)), data = x)
    cf <- summary(f)$coefficients
    data.table(cluster = k, outcome = OUT[[o]], diff_this = cf["elementenhancer", 1] + cf["elementenhancer:thisTRUE", 1],
               diff_others = cf["elementenhancer", 1], interaction = cf["elementenhancer:thisTRUE", 1],
               p = cf["elementenhancer:thisTRUE", 4])
  }))))
  vr[, padj := p.adjust(p, "BH"), by = outcome]
  fwrite(vr, file.path(od, "element_vs_rest.tsv"), sep = "\t")

  sig <- function(q) fifelse(is.na(q), "", fifelse(q < 0.001, "***", fifelse(q < 0.01, "**", fifelse(q < 0.05, "*", ""))))
  pr <- function(x) print(x[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
  cat("\n== level (enhancer vs TSS, log2 ratio of medians) ==\n")
  pr(dcast(res[family == "level"], cluster ~ outcome, value.var = c("estimate", "padj")))
  cat("\n== change (enhancer - TSS, median change) ==\n")
  pr(dcast(res[family == "change"], cluster ~ outcome, value.var = c("estimate", "padj")))
  cat("\n== within (median change per element) ==\n")
  pr(dcast(res[family == "within"], cluster ~ outcome + element, value.var = c("estimate", "padj")))
  cat("\n== sensitivity ==\n")
  pr(dcast(res[family %in% c("sens_nsites", "sens_allsites")], cluster ~ family + outcome,
           value.var = "padj")[match(c(CL, "all"), cluster)])
  cat("\n== cluster vs the other nine (interaction) ==\n")
  pr(dcast(vr, cluster ~ outcome, value.var = c("interaction", "padj")))

  # figure: per cluster, signal per day by element (box, medians connected) and change D22 vs D15
  ECOL <- c(TSS = "#08306b", enhancer = "#9ecae1")
  lg <- melt(ts[, c("gene", "group", "element", paste0("y_", DAYS)), with = FALSE], id.vars = c("gene", "group", "element"),
             variable.name = "day", value.name = "y")
  lg[, day := factor(sub("y_", "", day), levels = DAYS)]
  md <- lg[, .(y = median(y)), by = .(group, element, day)]
  st1 <- res[family == "level" & cluster != "all", .(group = factor(cluster, levels = CL),
             day = factor(sub("signal ", "", outcome), levels = DAYS), lab = sig(padj))]
  YL <- quantile(lg$y, c(0.01, 0.99))
  st1[, y := YL[2] + 0.15]
  p1 <- ggplot(lg, aes(day, y, fill = element)) +
    geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.25, position = position_dodge(0.8)) +
    geom_line(data = md, aes(day, y, group = element, colour = element), position = position_dodge(0.8),
              linewidth = 0.4, inherit.aes = FALSE) +
    geom_text(data = st1, aes(day, y, label = lab), size = 6 / .pt, inherit.aes = FALSE) +
    facet_wrap(~group, nrow = 1) + coord_cartesian(ylim = c(YL[1], YL[2] + 0.3)) +
    scale_fill_manual(values = ECOL, labels = c(TSS = "TSS site", enhancer = "enhancer only (ABC site)"), name = NULL) +
    scale_colour_manual(values = c(TSS = "grey20", enhancer = "#2171b5"), guide = "none") +
    labs(x = NULL, y = "ISL1 signal +/- 500 bp\n(log2, CPM + 0.05)")
  ch <- ts[, .(group, element, ch = ch_D22)]
  st2 <- res[family == "change" & cluster != "all" & outcome == "change D22 vs D15",
             .(group = factor(cluster, levels = CL), lab = sig(padj))]
  CL2 <- quantile(ch$ch, c(0.01, 0.99)); st2[, y := CL2[2] + 0.15]
  p2 <- ggplot(ch, aes(element, ch, fill = element)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.25) +
    geom_text(data = st2, aes(1.5, y, label = lab), size = 6 / .pt, inherit.aes = FALSE) +
    facet_wrap(~group, nrow = 1) + coord_cartesian(ylim = c(CL2[1], CL2[2] + 0.3)) +
    scale_fill_manual(values = ECOL, guide = "none") + scale_x_discrete(labels = NULL) +
    labs(x = NULL, y = "change D22 vs D15\n(log2)")
  th <- theme_classic(base_size = 7) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), axis.ticks.x = element_blank(),
          legend.position = "top", legend.key.size = unit(0.3, "cm"), panel.spacing = unit(0.15, "cm"))
  p <- (p1 + th) / (p2 + th + theme(axis.ticks.x = element_blank())) + plot_layout(heights = c(1.4, 1)) +
    plot_annotation(title = "ISL1 signal at TSS vs enhancer sites of the trajectory-cluster targets",
      subtitle = paste0("one site per target gene (strongest ISL1 site, as the heatmap); boxes: TSS-bound vs ",
                        "enhancer-only targets; lines: medians.\n* BH FDR < 0.05, ** < 0.01, *** < 0.001 (Wilcoxon ",
                        "rank-sum, enhancer vs TSS; top: per day, bottom: change D22 vs D15)"),
      theme = theme(plot.title = element_text(face = "bold", size = 8), plot.subtitle = element_text(size = 6.5)))
  ggsave(file.path(od, "isl1_element_signal.pdf"), p, width = 7.5, height = 4, useDingbats = FALSE)
  cat("wrote", file.path(od, "isl1_element_signal.pdf"), "\n")
}
