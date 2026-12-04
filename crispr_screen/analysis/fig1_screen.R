# Figure 1 (CRISPR screen): b, UpSet of the lineage-specifying gene sets from MAGeCK RRA; c, RRA candidates
# clustered by their scaled MAGeCK MLE beta scores (SC-alpha, SC-beta, SC-EC vs unsorted); sgRNA count panels of
# ARX, PRKAR1A, PAX4, MAFA, PDX1, ISL1, INSM1, RFX3 (without SC-delta).
# Run from crispr_screen/: Rscript analysis/fig1_screen.R   -> plot/fig1/ (reruns overwrite)
source("analysis/screen_helpers.R")
suppressPackageStartupMessages({ library(UpSetR); library(openxlsx); library(pheatmap); library(RColorBrewer); library(grid) })
out_dir <- file.path("plot", "fig1"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tsv <- function(x, name) write.table(x, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)

## b: lineage-specifying gene sets (10 RRA comparisons) and their overlaps ---------------------------------------
rra_config <- rra_config_all
rra_config$path <- file.path(rra_dir, rra_config$file)
stopifnot(all(file.exists(rra_config$path)))
tsv(transform(rra_config, path = file.path("data", "rra_results", file)), "RRA_FDR_cutoff_config.tsv")
rra_hits_all <- bind_rows(lapply(seq_len(nrow(rra_config)), function(i)
  read_rra_specifying_hits(rra_config$path[i], rra_config$fdr_cut[i])))
tsv(rra_hits_all, "RRA_all_specifying_hit_records.tsv")

expected_groups <- c("Alpha", "Beta", "EC", "Delta", "Lineage_inhibitory")
specifying_lists <- lapply(split(rra_hits_all$id, rra_hits_all$Specifying_group), function(x) sort(unique(x)))
for (grp in expected_groups) if (!grp %in% names(specifying_lists)) specifying_lists[[grp]] <- character()
specifying_lists <- specifying_lists[expected_groups]
tsv(rra_hits_all %>% distinct(Specifying_group, id) %>% count(Specifying_group, name = "n_unique_genes") %>%
      arrange(Specifying_group), "RRA_specifying_gene_counts.tsv")
tsv(rra_hits_all %>% count(Comparison, Hit_direction, Specifying_group, FDR_cutoff, name = "n_hit_records") %>%
      arrange(Comparison, Hit_direction), "RRA_hit_counts_by_comparison.tsv")

membership_df <- data.frame(Gene = sort(unique(unlist(specifying_lists))))
for (grp in expected_groups) membership_df[[grp]] <- as.integer(membership_df$Gene %in% specifying_lists[[grp]])
tsv(membership_df, "specifying_gene_membership_matrix.tsv")
membership_df$Pattern <- apply(membership_df[, expected_groups], 1, function(x) {
  g <- expected_groups[which(x == 1)]; if (length(g) == 0) "None" else paste(g, collapse = "_AND_") })
pattern_gene_lists <- split(membership_df$Gene, membership_df$Pattern)
pattern_gene_lists <- pattern_gene_lists[order(sapply(pattern_gene_lists, length), decreasing = TRUE)]
wb <- createWorkbook()
for (pat in names(pattern_gene_lists)) {
  sheet_name <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", pat), 1, 31); base <- sheet_name; k <- 1
  while (sheet_name %in% names(wb)) { suf <- paste0("_", k); sheet_name <- paste0(substr(base, 1, 31 - nchar(suf)), suf); k <- k + 1 }
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet = sheet_name, x = data.frame(Gene = sort(unique(pattern_gene_lists[[pat]])), Intersection = pat))
  setColWidths(wb, sheet = sheet_name, cols = 1:2, widths = "auto")
}
saveWorkbook(wb, file.path(out_dir, "UpSet_intersection_gene_lists.xlsx"), overwrite = TRUE)

upset_groups <- c("Lineage_inhibitory", "Delta", "EC", "Beta", "Alpha")
pdf(file.path(out_dir, "fig1b_specifying_gene_sets_upset.pdf"), width = 12, height = 7, useDingbats = FALSE)
print(upset(membership_df[, upset_groups, drop = FALSE], sets = upset_groups, keep.order = TRUE, order.by = "freq",
            nsets = length(upset_groups), nintersects = 40, mainbar.y.label = "Gene intersections",
            sets.x.label = "Genes per category", text.scale = c(1.5, 1.4, 1.3, 1.2, 1.4, 1.2)))
dev.off()

## c: RRA candidates (6 comparisons without SC-delta) clustered by scaled MLE beta ------------------------------
k_clusters <- 6
cluster_order <- paste0("Cluster_", seq_len(k_clusters))
cluster_colors <- setNames(brewer.pal(k_clusters, "Set2"), cluster_order)
conditions <- c("Unsort", "Alpha", "Beta", "EC")
mle_comp <- c("Alpha_vs_EC", "Alpha_vs_Unsort", "Beta_vs_Alpha", "Beta_vs_EC", "Beta_vs_Unsort", "EC_vs_Unsort")
rra_config_mle <- rra_config[match(paste0(mle_comp, ".gene_summary.txt"), rra_config$file), ]
hits_mle <- bind_rows(lapply(seq_len(nrow(rra_config_mle)), function(i)
  read_rra_specifying_hits(rra_config_mle$path[i], rra_config_mle$fdr_cut[i])))
all_hit_genes <- sort(unique(hits_mle$id))

mle <- read.delim(mle_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
candidate_beta <- mle %>% select(Gene, Alpha = `Alpha|beta`, Beta = `Beta|beta`, EC = `EC|beta`) %>%
  mutate(across(c(Alpha, Beta, EC), as.numeric)) %>% filter(Gene %in% all_hit_genes)
beta_mat <- candidate_beta %>% column_to_rownames("Gene") %>% as.matrix()
beta_mat <- beta_mat[apply(beta_mat, 1, function(x) all(is.finite(x)) && sd(x) > 0), , drop = FALSE]
beta_mat_scaled <- t(scale(t(beta_mat)))
beta_mat_scaled <- beta_mat_scaled[apply(beta_mat_scaled, 1, function(x) all(is.finite(x))), , drop = FALSE]
hc_genes <- hclust(as.dist(1 - cor(t(beta_mat_scaled))), method = "ward.D2")
raw_clusters <- cutree(hc_genes, k = k_clusters)
# clusters numbered top to bottom of the dendrogram
cluster_map <- setNames(cluster_order, as.character(unique(raw_clusters[hc_genes$labels[hc_genes$order]])))
cluster_df <- data.frame(Gene = names(raw_clusters), Cluster = unname(cluster_map[as.character(raw_clusters)]))

# Candidate table per cluster: best RRA hit, MLE betas, agreement of the gene's sgRNAs (mean pairwise correlation
# of log2 normalised counts across the 4 populations).
counts <- read.delim(count_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
guide_consistency <- counts %>% filter(Gene %in% all_hit_genes) %>%
  mutate(across(all_of(conditions), ~ log2(.x + 1))) %>% group_by(Gene) %>%
  group_modify(~ data.frame(n_guides = nrow(.x), guide_consistency = {
    m <- as.matrix(.x[, conditions]); if (nrow(m) < 2) NA_real_ else {
      cc <- cor(t(m), use = "pairwise.complete.obs"); mean(cc[upper.tri(cc)], na.rm = TRUE) } })) %>% ungroup()
best_rra <- hits_mle %>% select(Gene = id, Comparison, Hit_direction, Selected_rank, Selected_fdr, Selected_lfc) %>%
  group_by(Gene) %>%
  summarise(n_RRA_comparisons = n_distinct(Comparison), Best_RRA_rank = min(Selected_rank, na.rm = TRUE),
            Best_RRA_fdr = Selected_fdr[which.min(Selected_rank)], Best_RRA_lfc = Selected_lfc[which.min(Selected_rank)],
            Best_RRA_comparison = Comparison[which.min(Selected_rank)],
            Best_RRA_direction = Hit_direction[which.min(Selected_rank)], .groups = "drop") %>%
  mutate(Rank_score = -log10(Best_RRA_rank + 1), FDR_score = -log10(pmax(Best_RRA_fdr, 1e-300)),
         Comparison_bonus = log2(n_RRA_comparisons + 1), Priority_score = FDR_score + Rank_score + Comparison_bonus)
rank_df <- cluster_df %>% left_join(best_rra, by = "Gene") %>% left_join(candidate_beta, by = "Gene") %>%
  left_join(guide_consistency, by = "Gene") %>%
  mutate(max_abs_beta = pmax(abs(Alpha), abs(Beta), abs(EC), na.rm = TRUE),
         guide_consistency_score = ifelse(is.na(guide_consistency), 0, pmax(guide_consistency, 0)),
         Priority_score_with_beta = Priority_score + max_abs_beta,
         Priority_score_with_beta_and_consistency = Priority_score + max_abs_beta + guide_consistency_score) %>%
  arrange(Cluster, Best_RRA_rank, desc(guide_consistency), desc(n_RRA_comparisons), Best_RRA_fdr, desc(max_abs_beta), Gene)
wb <- createWorkbook()
for (cl in cluster_order) {
  tmp <- rank_df %>% filter(Cluster == cl)
  addWorksheet(wb, cl); writeData(wb, sheet = cl, x = tmp)
  setColWidths(wb, sheet = cl, cols = seq_len(ncol(tmp)), widths = "auto")
}
saveWorkbook(wb, file.path(out_dir, "Ranked_candidates_by_cluster.xlsx"), overwrite = TRUE)

annotation_row <- cluster_df %>% filter(Gene %in% rownames(beta_mat_scaled)) %>% distinct(Gene, .keep_all = TRUE) %>%
  column_to_rownames("Gene")
annotation_row <- annotation_row[rownames(beta_mat_scaled), , drop = FALSE]
annotation_row$Cluster <- factor(annotation_row$Cluster, levels = cluster_order)
ph <- pheatmap(beta_mat_scaled, cluster_rows = hc_genes, cluster_cols = FALSE, annotation_row = annotation_row,
               annotation_colors = list(Cluster = cluster_colors), show_rownames = FALSE,
               main = "RRA candidates clustered by MLE beta scores", silent = TRUE)
pdf(file.path(out_dir, "fig1c_RRA_candidates_MLE_beta_heatmap.pdf"), width = 6, height = 8, useDingbats = FALSE)
grid.newpage(); grid.draw(ph$gtable)
dev.off()

## sgRNA count panels -------------------------------------------------------------------------------------------
for (g in c("ARX", "PRKAR1A", "PAX4", "MAFA", "PDX1", "ISL1", "INSM1", "RFX3"))
  plot_sgrna_trajectory(g, include_delta = FALSE, out_dir = out_dir, counts = counts)
message("Figure 1 panels: ", out_dir)
