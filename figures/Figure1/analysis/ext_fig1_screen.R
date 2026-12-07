# Extended Data Figure 1 (CRISPR screen): b, Gini index and c, missed sgRNAs per library (MAGeCK count summary);
# d-g, MAGeCK RRA rank views of SC-delta vs unsorted, SC-alpha, SC-beta, SC-EC; h, sgRNA count panels of MAFB,
# FOXA2, PLCE1, ALKBH5, SFMBT2 (with SC-delta).
# Run from figures/Figure1/: Rscript analysis/ext_fig1_screen.R   -> plot/ext_fig1/ (reruns overwrite)
source("analysis/screen_helpers.R")
suppressPackageStartupMessages(library(patchwork))
out_dir <- file.path("plot", "ext_fig1"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## b, c: count QC. One bar per library, drawn on top of each other within a population (as MAGeCKFlute::BarView:
## identity bars, no grouping), so each bar shows the population's highest library.
bar_view <- function(df, x, y, fill = "#FC6665", main = NA, ylab = NA) {
  df[, x] <- factor(df[, x], levels = unique(df[, x]))
  ggplot(df, aes(.data[[x]], .data[[y]])) +
    geom_bar(fill = fill, stat = "identity", position = "dodge") +
    scale_y_continuous(expand = c(0, 0)) +
    labs(fill = NULL, y = ylab, title = main) +
    theme_bw(base_size = 14) + theme(plot.title = element_text(hjust = 0.5))
}
countsummary <- read.delim(countsummary_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
countsummary$Label <- factor(countsummary$Label, levels = c("Unsort", "Alpha", "Beta", "EC", "Delta"))
countsummary <- countsummary %>% arrange(Label)
ggsave(file.path(out_dir, "ext_fig1b_gini_index.pdf"),
       bar_view(countsummary, "Label", "GiniIndex", ylab = "Gini index", main = "Evenness of sgRNA reads"),
       width = 5, height = 4, device = cairo_pdf)
countsummary$Missed <- log10(countsummary$Zerocounts)
ggsave(file.path(out_dir, "ext_fig1c_missed_sgRNAs.pdf"),
       bar_view(countsummary, "Label", "Missed", fill = "#394E80", ylab = expression(Log[10]~"missed sgRNAs"),
                main = "Missed sgRNAs"), width = 5, height = 4, device = cairo_pdf)
write.table(countsummary, file.path(out_dir, "ext_fig1bc_countsummary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## d-g: rank views. Signed score = log10(neg score) or -log10(pos score), whichever is larger in magnitude; for
## "Delta vs X" from the X_vs_Delta table the sign is flipped. Blue: depleted from SC-delta (FDR < 0.05), red:
## enriched in X; the 8 top and 8 bottom genes labelled.
make_rank_plot <- function(file, title_text, flip = FALSE) {
  gdata <- read.delim(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  gdata$neg_fdr <- as.numeric(gdata[["neg|fdr"]]); gdata$pos_fdr <- as.numeric(gdata[["pos|fdr"]])
  neg_s <- log10(as.numeric(gdata[["neg|score"]])); pos_s <- -log10(as.numeric(gdata[["pos|score"]]))
  gdata$Score <- ifelse(abs(neg_s) >= abs(pos_s), neg_s, pos_s)
  if (flip) gdata$Score <- -gdata$Score
  gdata <- gdata[is.finite(gdata$Score), ]
  gdata <- gdata[order(gdata$Score), ]
  gdata$Rank <- seq_len(nrow(gdata))
  gdata$Group <- "Other"
  if (!flip) { gdata$Group[gdata$neg_fdr < 0.05] <- "Depleted from A"; gdata$Group[gdata$pos_fdr < 0.05] <- "Enriched in B"
  } else { gdata$Group[gdata$pos_fdr < 0.05] <- "Depleted from A"; gdata$Group[gdata$neg_fdr < 0.05] <- "Enriched in B" }
  label_df <- rbind(head(gdata[order(gdata$Score), ], 8), head(gdata[order(-gdata$Score), ], 8))
  ggplot(gdata, aes(x = Rank, y = Score)) +
    geom_point(aes(color = Group), alpha = 0.7, size = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
    geom_text_repel(data = label_df, aes(label = id), size = 3.5, max.overlaps = 100, seed = 1) +
    scale_color_manual(values = c("Depleted from A" = "blue", "Enriched in B" = "red", "Other" = "grey75")) +
    labs(title = title_text, x = NULL, y = "Signed MAGeCK RRA score") +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", plot.title = element_text(size = 12, hjust = 0.5),
          axis.text = element_text(size = 10), axis.title = element_text(size = 11))
}
panels <- lapply(c("Unsort", "Alpha", "Beta", "EC"), function(B) {
  direct <- file.path(rra_dir, paste0("Delta_vs_", B, ".gene_summary.txt"))
  if (file.exists(direct)) make_rank_plot(direct, paste0("Delta vs ", B))
  else make_rank_plot(file.path(rra_dir, paste0(B, "_vs_Delta.gene_summary.txt")), paste0("Delta vs ", B), flip = TRUE)
})
pdf(file.path(out_dir, "ext_fig1d-g_rankview_delta.pdf"), width = 9.6, height = 3, useDingbats = FALSE)
print(wrap_plots(panels, nrow = 1))
dev.off()

## h: sgRNA count panels with SC-delta ----------------------------------------------------------------------------
counts <- read.delim(count_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
for (g in c("MAFB", "FOXA2", "PLCE1", "ALKBH5", "SFMBT2"))
  plot_sgrna_trajectory(g, include_delta = TRUE, out_dir = out_dir, counts = counts)
message("Extended Data Figure 1 panels: ", out_dir)
