# Step 14: cluster-specific motif enrichment of the ISL1 promoter and enhancer peaks of the D15 trajectory clusters, in
# one model per motif and cluster (user, 2026-12-01: "I also want to see gene cluster specific motif enrichment";
# "can we see enhancer and TSS specific effect?"; plan accepted as recommended).
# Windows: the 3,420 step 13 sites (200 bp, strongest summit), each with its cluster memberships and, per cluster,
#   its type (promoter: within +/- 1 kb of a TSS of a target; enhancer: ABC link only; step 13 rule).
# Motifs (14a): HOMER vertebrate known motifs (472) counted per window with HOMER's own thresholds (annotatePeaks.pl
#   -m -nmotifs); present = count >= 1; motifs present in >= 3% of the windows kept.
# Covariates: GC fraction and CpG ratio (annotatePeaks -CpG), genomic class (step 13 annotatePeaks: within 1 kb of a
#   TSS, intron, intergenic, exon incl. UTR / non-coding, TTS), ISL1 signal = log2(mean of the D15 / D18 / D22 ISL1
#   bigWigs over the window + 0.05).
# Model per motif and cluster k (windows of cluster k vs the windows of the other clusters that are not in k; a
#   window's type is its type in k, else promoter if it is a promoter peak in any other cluster):
#   glm(present ~ type + type:in_k + GC + CpG + class + signal, binomial): promoter effect = in_k within promoter
#   peaks, enhancer effect = in_k within enhancer peaks (odds ratios, Wald 95% CI and p); interaction = likelihood
#   ratio test against present ~ type + in_k + covariates (does the cluster effect differ between promoter and
#   enhancer peaks). Sensitivity: the same promoter / enhancer effects from a Poisson model of the motif count.
#   Cells with < 3 windows with or without the motif in k (per type) are flagged sparse (logistf not installed).
# Type effect per motif (all windows once, type as above): glm(present ~ type + GC + CpG + signal, binomial) -> odds
#   ratio enhancer vs promoter (class left out: nearly all promoter peaks are in the promoter class).
# FDR: BH within each family (promoter effects, enhancer effects, interactions) over motifs x 10 clusters, and over
#   motifs for the type effect.
# usage: Rscript 14_cluster_motif_model.R <step 13 dir> <out dir>
#   -> windows.tsv, motif_effects.tsv, motif_type_effect.tsv, cluster_motif_effects.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE); d13 <- a[1]; od <- a[2]
CL <- sprintf("C%d", 1:10); MIN_PREV <- 0.03; PC <- 0.05; SPARSE <- 3
REF <- "^(Isl1|Lhx2|Lhx3|LHX9|Nkx6.1|Pax6|NeuroD1|FOXA1|Foxa2|Rfx2|RFX|Sp1|KLF5|NFY|LEF1|Tcf7|Ptf1a|Ascl1|Pdx1|MafA)\\("

# windows: sites, per-cluster type, class
st <- fread(file.path(d13, "sets.tsv"))
cls <- fread(file.path(d13, "windows.annotatePeaks.txt"), sep = "\t", quote = "", select = c(1, 8, 10),
             colClasses = list(character = c(1, 8, 10)))
setnames(cls, c("site", "ann", "dist"))
cls[, d := abs(suppressWarnings(as.numeric(dist)))][is.na(d), d := 1e9][, cat := sub(" \\(.*", "", ann)]
cls[, class := fifelse(d <= 1000, "promoter", fifelse(cat %in% c("intron", "Intergenic", "exon", "TTS"), cat,
               fifelse(cat %in% c("3' UTR", "5' UTR", "non-coding"), "exon", "other")))]
w <- unique(st[, .(site, chr, wstart, wend)])
w[cls, class := i.class, on = "site"]
w[st[, .(type_any = fifelse(any(type == "promoter"), "promoter", "enhancer")), by = site], type_any := i.type_any, on = "site"]
# motif counts, GC, CpG
mc <- fread(file.path(od, "motif_counts.annotatePeaks.txt"), sep = "\t", quote = "", header = TRUE)
setnames(mc, 1, "site")
mcols <- grep("Distance From Peak", names(mc), value = TRUE)
mnames <- sub(" Distance From Peak.*", "", mcols)
setnames(mc, c("CpG%", "GC%"), c("cpg", "gc"))
w[mc, `:=`(cpg = i.cpg, gc = i.gc), on = "site"]
Cn <- as.matrix(mc[, ..mcols]); colnames(Cn) <- mnames; rownames(Cn) <- mc$site
Cn <- Cn[w$site, , drop = FALSE]; M <- Cn > 0
# ISL1 signal
sg <- fread(file.path(od, "signal.tab")); setnames(sg, c("chr", "wstart", "wend", "D15", "D18", "D22"))
w[sg, signal := log2((i.D15 + i.D18 + i.D22) / 3 + PC), on = c("chr", "wstart", "wend")]
stopifnot(!anyNA(w[, .(class, type_any, cpg, gc, signal)]), nrow(M) == nrow(w))
w[, class := factor(class, levels = c("promoter", "intron", "Intergenic", "exon", "TTS", "other"))]
w[, class := droplevels(class)]
prev <- colMeans(M); keep <- names(prev)[prev >= MIN_PREV]
cat("windows:", nrow(w), "| motifs:", ncol(M), "| present in >=", MIN_PREV * 100, "% of windows:", length(keep), "\n")
print(table(w$class, w$type_any))
fwrite(cbind(w, as.data.table(M[, keep] * 1L)), file.path(od, "windows.tsv"), sep = "\t")

# per motif and cluster
res <- list()
for (k in CL) {
  ink <- st[cluster == k, .(site, type)]
  dk <- copy(w)[, in_k := site %in% ink$site]
  dk[ink, type := i.type, on = "site"][is.na(type), type := type_any]
  dk[, type := factor(type, levels = c("promoter", "enhancer"))]
  for (m in keep) {
    dk[, `:=`(y = M[site, m], yc = Cn[site, m])]
    f1 <- suppressWarnings(glm(y ~ type + type:in_k + gc + cpg + class + signal, family = binomial, data = dk))
    f0 <- suppressWarnings(glm(y ~ type + in_k + gc + cpg + class + signal, family = binomial, data = dk))
    fc <- suppressWarnings(glm(yc ~ type + type:in_k + gc + cpg + class + signal, family = poisson, data = dk))
    cf <- summary(f1)$coefficients; cc <- summary(fc)$coefficients
    p_int <- anova(f0, f1, test = "LRT")$`Pr(>Chi)`[2]
    for (ty in c("promoter", "enhancer")) {
      tn <- sprintf("type%s:in_kTRUE", ty)
      sub_ <- dk[type == ty & in_k == TRUE]
      res[[length(res) + 1]] <- data.table(motif = m, cluster = k, type = ty, n_k = nrow(sub_), with_k = sum(sub_$y),
        pct_k = 100 * mean(sub_$y), pct_rest = 100 * dk[type == ty & in_k == FALSE, mean(y)],
        log2OR = cf[tn, 1] / log(2), lo = (cf[tn, 1] - 1.96 * cf[tn, 2]) / log(2), hi = (cf[tn, 1] + 1.96 * cf[tn, 2]) / log(2),
        p = cf[tn, 4], p_count = cc[tn, 4], p_int = p_int,
        sparse = sum(sub_$y) < SPARSE | sum(!sub_$y) < SPARSE)
    }
  }
  cat(k, "done\n")
}
res <- rbindlist(res)
res[, padj := p.adjust(p, "BH"), by = type]
res[, padj_count := p.adjust(p_count, "BH"), by = type]
ints <- unique(res[, .(motif, cluster, p_int)])[, padj_int := p.adjust(p_int, "BH")]
res[ints, padj_int := i.padj_int, on = c("motif", "cluster")]
setorderv(res, c("cluster", "type", "p", "motif"))
fwrite(res, file.path(od, "motif_effects.tsv"), sep = "\t")

# type effect per motif (enhancer vs promoter)
te <- rbindlist(lapply(keep, function(m) {
  dd <- copy(w)[, `:=`(y = M[site, m], type = factor(type_any, levels = c("promoter", "enhancer")))]
  cf <- summary(suppressWarnings(glm(y ~ type + gc + cpg + signal, family = binomial, data = dd)))$coefficients
  data.table(motif = m, pct_enh = 100 * dd[type == "enhancer", mean(y)], pct_prom = 100 * dd[type == "promoter", mean(y)],
             log2OR = cf["typeenhancer", 1] / log(2), p = cf["typeenhancer", 4])
}))
te[, padj := p.adjust(p, "BH")]; setorderv(te, c("p", "motif"))
fwrite(te, file.path(od, "motif_type_effect.tsv"), sep = "\t")

pr <- function(x) print(x[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
cat("\n== cluster effects at FDR < 0.05 (not sparse) ==\n")
pr(res[padj < 0.05 & !sparse, .(cluster, type, motif = sub("/.*", "", motif), pct_k, pct_rest, log2OR, padj, padj_count)])
cat("\n== interactions at FDR < 0.05 ==\n")
pr(unique(res[padj_int < 0.05, .(cluster, motif = sub("/.*", "", motif), padj_int)]))
cat("\n== type effect (enhancer vs promoter), top 20 by p ==\n")
pr(te[1:20, .(motif = sub("/.*", "", motif), pct_enh, pct_prom, log2OR, padj)])
cat("motifs with FDR < 0.05 type effect: enhancer-enriched", te[padj < 0.05 & log2OR > 0, .N], "| promoter-enriched",
    te[padj < 0.05 & log2OR < 0, .N], "\n")

# figure: motifs with an FDR < 0.05 (non-sparse) cluster effect, plus reference motifs
sig <- res[padj < 0.05 & !sparse, unique(motif)]
ref <- keep[grepl(REF, keep)]
mo <- unique(c(sig, ref))
cat("figure rows:", length(mo), "(", length(sig), "with a cluster effect,", length(setdiff(ref, sig)), "reference )\n")
h <- res[motif %in% mo]
CAP <- 2
h[, fillv := pmax(pmin(log2OR, CAP), -CAP)]
h[sparse == TRUE, fillv := NA]
h[, star := fifelse(sparse, "", fifelse(padj < 0.001, "***", fifelse(padj < 0.01, "**", fifelse(padj < 0.05, "*", ""))))]
mm <- dcast(h, motif ~ cluster + type, value.var = "log2OR"); mmat <- as.matrix(mm[, -1]); mmat[is.na(mmat)] <- 0
ord <- if (nrow(mmat) > 2) mm$motif[hclust(dist(mmat), "average")$order] else mm$motif
labs <- setNames(make.unique(sub("/.*", "", ord)), ord)
h[, `:=`(row = factor(labs[motif], levels = rev(labs[ord])), cluster = factor(cluster, levels = CL),
         type = factor(type, levels = c("promoter", "enhancer")))]
p1 <- ggplot(h, aes(type, row, fill = fillv)) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = star), size = 5 / .pt, vjust = 0.75) +
  geom_point(data = h[padj_int < 0.05], shape = 1, size = 2.2, stroke = 0.35) +
  facet_grid(. ~ cluster) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-CAP, CAP), na.value = "grey85",
                       name = "log2 OR\nvs other\nclusters") +
  scale_x_discrete(labels = c(promoter = "P", enhancer = "E")) + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 6), panel.spacing = unit(0.08, "cm"),
        axis.text.y = element_blank(), legend.key.height = unit(0.35, "cm"), legend.key.width = unit(0.2, "cm"))
tt <- te[motif %in% mo][, `:=`(row = factor(labs[motif], levels = rev(labs[ord])), fillv = pmax(pmin(log2OR, CAP), -CAP),
                               star = fifelse(padj < 0.001, "***", fifelse(padj < 0.01, "**", fifelse(padj < 0.05, "*", ""))),
                               col = "E vs P")]
p0 <- ggplot(tt, aes(col, row, fill = fillv)) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = star), size = 5 / .pt, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-CAP, CAP), guide = "none") +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 6) + theme(panel.grid = element_blank(), axis.text.x = element_text(size = 5.5))
p <- (p0 + p1 + plot_layout(widths = c(1, 20), guides = "collect")) +
  plot_annotation(title = "Cluster-specific motif enrichment at ISL1 promoter (P) and enhancer (E) peaks",
    subtitle = paste0("HOMER vertebrate known motifs; logistic regression per motif and cluster vs the other clusters' ",
                      "peaks of the same type,\nadjusted for GC, CpG, genomic class and ISL1 signal. * BH FDR < 0.05, ",
                      "** < 0.01, *** < 0.001; ring = promoter vs enhancer\neffect differs (interaction FDR < 0.05); grey = ",
                      "sparse. Left: enhancer vs promoter peaks overall (log2 OR). Rows: ",
                      if (length(sig)) "motifs with an\nFDR < 0.05 cluster effect plus reference motifs." else
                        "reference motifs\n(no motif x cluster effect at FDR < 0.05).")),
    theme = theme(plot.title = element_text(face = "bold", size = 7), plot.subtitle = element_text(size = 5.5)))
ggsave(file.path(od, "cluster_motif_effects.pdf"), p, width = 2.6 + 20 * 0.17, height = 1.4 + 0.09 * length(mo),
       useDingbats = FALSE, limitsize = FALSE, bg = "white")
cat("wrote", file.path(od, "cluster_motif_effects.pdf"), "\n")
