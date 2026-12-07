# Shared helpers for fig1_screen.R and ext_fig1_screen.R (run from figures/Figure1/; read data/, write plot/).
suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(ggplot2); library(ggrepel); library(ggsignif)
})
if (!dir.exists("data/rra_results")) stop("run from figures/Figure1/ (data/rra_results not found)")
data_dir <- "data"
rra_dir <- file.path(data_dir, "rra_results")
countsummary_file <- file.path(data_dir, "countsummary.txt")
count_file <- file.path(data_dir, "normalized_counts.txt")
mle_file <- file.path(data_dir, "mle_results", "mle_gene_summary.txt")

# RRA comparisons behind the candidate sets, with their FDR cut-offs (0.05 vs unsorted, 0.01 between sorted
# populations); the specifying population is A for depleted (neg) hits and B for enriched (pos) hits of A_vs_B.
rra_config_all <- data.frame(
  file = c("Alpha_vs_Delta", "Alpha_vs_EC", "Alpha_vs_Unsort", "Beta_vs_Alpha", "Beta_vs_Delta", "Beta_vs_EC",
           "Beta_vs_Unsort", "Delta_vs_Unsort", "EC_vs_Delta", "EC_vs_Unsort"),
  fdr_cut = c(0.01, 0.01, 0.05, 0.01, 0.01, 0.01, 0.05, 0.01, 0.01, 0.05),
  stringsAsFactors = FALSE)
rra_config_all$file <- paste0(rra_config_all$file, ".gene_summary.txt")

get_stars <- function(fdr) {
  if (is.na(fdr)) return("")
  if (fdr < 0.0001) return("****")
  if (fdr < 0.001) return("***")
  if (fdr < 0.01) return("**")
  if (fdr < 0.05) return("*")
  ""
}

# Smaller of the gene's neg / pos RRA FDR in one comparison.
get_gene_fdr <- function(comp, gene) {
  f <- file.path(rra_dir, paste0(comp, ".gene_summary.txt"))
  if (!file.exists(f)) return(NA_real_)
  rra <- read.delim(f, header = TRUE, check.names = FALSE)
  row <- rra[rra$id == gene, ]
  if (nrow(row) == 0) return(NA_real_)
  min(as.numeric(row[["neg|fdr"]]), as.numeric(row[["pos|fdr"]]), na.rm = TRUE)
}

# Hits of one RRA comparison A_vs_B: neg FDR < cut and neg LFC < 0 -> specifying A; pos FDR < cut and pos LFC > 0
# -> specifying B; "Unsort" as specifying population is renamed Lineage_inhibitory.
read_rra_specifying_hits <- function(file, fdr_cut) {
  comp <- sub("\\.gene_summary\\.txt$", "", basename(file))
  parts <- strsplit(comp, "_vs_")[[1]]
  df <- read.delim(file, header = TRUE, check.names = FALSE) %>%
    mutate(neg_fdr = as.numeric(`neg|fdr`), pos_fdr = as.numeric(`pos|fdr`),
           neg_lfc = as.numeric(`neg|lfc`), pos_lfc = as.numeric(`pos|lfc`),
           neg_rank = as.numeric(`neg|rank`), pos_rank = as.numeric(`pos|rank`))
  neg_hits <- df %>% filter(!is.na(neg_fdr), !is.na(neg_lfc), neg_fdr < fdr_cut, neg_lfc < 0) %>%
    mutate(Comparison = comp, Source_file = basename(file), Hit_direction = "negative", Specifying_group = parts[1],
           Selected_fdr = neg_fdr, Selected_lfc = neg_lfc, Selected_rank = neg_rank, FDR_cutoff = fdr_cut)
  pos_hits <- df %>% filter(!is.na(pos_fdr), !is.na(pos_lfc), pos_fdr < fdr_cut, pos_lfc > 0) %>%
    mutate(Comparison = comp, Source_file = basename(file), Hit_direction = "positive", Specifying_group = parts[2],
           Selected_fdr = pos_fdr, Selected_lfc = pos_lfc, Selected_rank = pos_rank, FDR_cutoff = fdr_cut)
  bind_rows(neg_hits, pos_hits) %>%
    mutate(Specifying_group = ifelse(Specifying_group == "Unsort", "Lineage_inhibitory", Specifying_group))
}

# sgRNA trajectory: normalised count of each of the gene's sgRNAs across the populations (one line per sgRNA),
# with the RRA FDR stars of every population pair shown (FDR < 0.05).
plot_sgrna_trajectory <- function(gene_use, include_delta, out_dir, counts) {
  celltype_order <- if (include_delta) c("Unsort", "Alpha", "Beta", "EC", "Delta") else c("Unsort", "Alpha", "Beta", "EC")
  gene_df <- counts[counts$Gene == gene_use, ]
  if (nrow(gene_df) == 0) stop("Gene not found in normalized count file: ", gene_use)
  plot_df <- reshape(gene_df, varying = celltype_order, v.names = "Normalized_count", timevar = "Cell_type",
                     times = celltype_order, direction = "long")
  plot_df$Cell_type <- factor(plot_df$Cell_type, levels = celltype_order)
  comparison_table <- data.frame(
    Cell_1 = c("Unsort", "Unsort", "Unsort", "Alpha", "Alpha", "Beta", "Alpha", "Beta", "EC", "Unsort"),
    Cell_2 = c("Alpha", "Beta", "EC", "Beta", "EC", "EC", "Delta", "Delta", "Delta", "Delta"),
    RRA_comparison = c("Alpha_vs_Unsort", "Beta_vs_Unsort", "EC_vs_Unsort", "Beta_vs_Alpha", "Alpha_vs_EC",
                       "Beta_vs_EC", "Alpha_vs_Delta", "Beta_vs_Delta", "EC_vs_Delta", "Delta_vs_Unsort"),
    stringsAsFactors = FALSE)
  comparison_table <- comparison_table[comparison_table$Cell_1 %in% celltype_order &
                                         comparison_table$Cell_2 %in% celltype_order, ]
  comparison_table$FDR <- sapply(comparison_table$RRA_comparison, get_gene_fdr, gene = gene_use)
  comparison_table$Stars <- sapply(comparison_table$FDR, get_stars)
  sig_table <- comparison_table[comparison_table$Stars != "", ]
  y_max <- max(plot_df$Normalized_count, na.rm = TRUE)
  if (nrow(sig_table) > 0)
    sig_table$y_position <- y_max * seq(1.15, 1.15 + 0.12 * (nrow(sig_table) - 1), by = 0.12)
  p <- ggplot(plot_df, aes(x = Cell_type, y = Normalized_count, group = sgRNA, color = sgRNA)) +
    geom_line(linewidth = 1.2, alpha = 0.9) +
    geom_point(size = 4) +
    labs(title = paste0(gene_use, " sgRNA normalized counts"), x = NULL, y = "Normalized sgRNA count") +
    theme_classic(base_size = 18, base_family = "Helvetica") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  if (nrow(sig_table) > 0)
    p <- p + geom_signif(comparisons = lapply(seq_len(nrow(sig_table)), function(i) c(sig_table$Cell_1[i], sig_table$Cell_2[i])),
                         annotations = sig_table$Stars, y_position = sig_table$y_position,
                         tip_length = 0.02, textsize = 6, vjust = 0.4)
  suffix <- ifelse(include_delta, "with_delta", "no_delta")
  ggsave(file.path(out_dir, paste0(gene_use, "_sgRNA_count_trajectory_", suffix, ".pdf")), plot = p,
         width = ifelse(include_delta, 4.5, 4), height = 4, device = cairo_pdf)
  write.table(comparison_table, file.path(out_dir, paste0(gene_use, "_sgRNA_count_trajectory_", suffix, "_fdr.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
