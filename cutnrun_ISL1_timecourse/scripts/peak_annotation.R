# Step 14: one genomic class per peak and the stacked bar plot (see 14_peak_annotation.sb).
# Inputs: <homer annotation dir>/{D15,D18,D22,genome_random}.annotatePeaks.txt (step 10c),
#   <out dir>/{set}.repeats.tsv (window centre in RepeatMasker; peak, name, family, class).
# Output in <out dir>: peaks.tsv (set, peak, HOMER annotation, repeat name / family / class, class),
#   summary.tsv (set, class, n, pct), peak_annotation.pdf (horizontal stacked bars, D15 / D18 / D22: peak counts | % of peaks; the random genome
#   windows are in summary.tsv only).
#   Rscript peak_annotation.R <homer annotation dir> <out dir>
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE); A <- a[1]; O <- a[2]
SETS <- c(D15 = "D15", D18 = "D18", D22 = "D22", genome_random = "Random\ngenome")
CLS <- c("Promoter-TSS", "TTS", "Exon", "Repeat", "Intron", "Intergenic")
COL <- setNames(c("#08306b", "#4292c6", "#9ecae1", "#d6604d", "#fdae6b", "grey75"), CLS)

p <- rbindlist(lapply(names(SETS), function(s) {
  h <- fread(file.path(A, paste0(s, ".annotatePeaks.txt")), sep = "\t", quote = "", select = c(1, 8))
  setnames(h, c("peak", "homer"))
  r <- fread(file.path(O, paste0(s, ".repeats.tsv")), header = FALSE, col.names = c("peak", "rep_name", "rep_family", "rep_class"))
  stopifnot(!anyDuplicated(h$peak), all(r$peak %in% h$peak))
  h <- merge(h, r, by = "peak", all.x = TRUE)
  b <- sub(" \\(.*", "", h$homer)
  h[, class := fcase(b == "promoter-TSS", "Promoter-TSS", b == "TTS", "TTS",
                     b %in% c("exon", "5' UTR", "3' UTR", "non-coding"), "Exon",
                     !is.na(rep_class), "Repeat", b == "intron", "Intron", b == "Intergenic", "Intergenic",
                     default = NA_character_)]
  if (anyNA(h$class)) stop("unclassified HOMER annotation in ", s, ": ", paste(unique(b[is.na(h$class)]), collapse = ", "))
  cbind(set = s, h)
}))
fwrite(p[, .(set, peak, homer, rep_name, rep_family, rep_class, class)], file.path(O, "peaks.tsv"), sep = "\t")

s <- p[, .N, by = .(set, class)][CJ(set = names(SETS), class = CLS), on = .(set, class)]
s[is.na(N), N := 0L]; s[, pct := 100 * N / sum(N), by = set]
setorder(s[, `:=`(o1 = match(set, names(SETS)), o2 = match(class, CLS))], o1, o2)
fwrite(s[, .(set, class, n = N, pct = round(pct, 2))], file.path(O, "summary.tsv"), sep = "\t")
print(dcast(s, class ~ set, value.var = "N")[match(CLS, class)])

s[, class := factor(class, levels = rev(CLS))]
d <- s[set != "genome_random"]; d[, setl := factor(set, levels = rev(c("D15", "D18", "D22")))]
th <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), legend.key.size = unit(0.25, "cm"), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0))
g1 <- ggplot(d, aes(N, setl, fill = class)) + geom_col(width = 0.7, colour = NA) +
  scale_fill_manual(values = COL, breaks = CLS, name = NULL) +
  scale_x_continuous(expand = expansion(c(0, 0.03)), labels = scales::comma) +
  labs(x = "Consensus peaks", y = NULL) + th
g2 <- ggplot(d, aes(pct, setl, fill = class)) + geom_col(width = 0.7, colour = NA) +
  scale_fill_manual(values = COL, breaks = CLS, name = NULL) +
  scale_x_continuous(expand = expansion(c(0, 0)), limits = c(0, 100.01), breaks = seq(0, 100, 25)) +
  labs(x = "% of peaks", y = NULL) + th + theme(axis.text.y = element_blank(), plot.margin = margin(5.5, 9, 5.5, 5.5))
f <- file.path(O, "peak_annotation.pdf")
cairo_pdf(f, width = 4.2, height = 1.35, family = "Arial")
grid::grid.newpage()
lay <- grid::grid.layout(2, 2, widths = grid::unit(c(2.2, 2.0), "in"), heights = grid::unit(c(1.15, 0.2), "in"))
grid::pushViewport(grid::viewport(layout = lay))
print(g1 + theme(legend.position = "none"), vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(g2 + theme(legend.position = "none"), vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
leg <- ggplotGrob(g1 + guides(fill = guide_legend(nrow = 1, reverse = FALSE)))
k <- which(grepl("guide-box", leg$layout$name) & !sapply(leg$grobs, inherits, "zeroGrob")); leg <- leg$grobs[[k[1]]]
grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1:2)); grid::grid.draw(leg); grid::popViewport()
invisible(dev.off()); cat("wrote", f, "\n")
