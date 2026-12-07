# Step 12 (TFs and enrichment of the direct ISL1 targets per trajectory cluster; user, 2026-11-24: "focus on all the
# direct target genes in each cluster: 1. list all TFs in each gene cluster, write a csv table"; the enrichment part
# was dropped for publication).
# Direct ISL1 target = a C1-C10 gene bound at any stage (genes.tsv bound_any: a CUT&RUN site at the TSS or ABC-linked,
#   D15 / D18 / D22); no KO expression criterion (bulk RNA-seq not used in the paper).
# 1. TFs: Lambert 2018 human TFs (scRNAseq study_config/annotation/TF_names_v_1.01.txt, as 7.3h) among the targets.
#    -> target_TFs.csv: cluster, gene, bound / TSS-bound per stage, first-bound stage, sites; target_TF_counts.csv.
# Usage: Rscript 12_target_tf_enrich.R <step 12 out dir> <TF list>
suppressPackageStartupMessages({ library(data.table) })
a <- commandArgs(TRUE); od <- a[1]; tff <- a[2]
g <- fread(file.path(od, "genes.tsv"))
uni <- unique(g$gene)
tg <- g[grepl("^C[0-9]+$", group) & bound_any == TRUE]
CL <- paste0("C", 1:10)
tg[, group := factor(group, CL)]
cat("universe", length(uni), "genes; direct targets per cluster:\n"); print(tg[, .N, by = group][order(group)])

# ---- 1. TFs
tfs <- readLines(tff)
first <- function(b15, b18, b22) fifelse(b15, "D15", fifelse(b18, "D18", "D22"))
tf <- tg[gene %in% tfs, .(cluster = group, gene, bound_D15, bound_D18, bound_D22, tss_D15, tss_D18, tss_D22,
                          first_bound = first(bound_D15, bound_D18, bound_D22), n_sites)][order(cluster, gene)]
fwrite(tf, file.path(od, "target_TFs.csv"))
cnt <- merge(tg[, .(targets = .N), by = .(cluster = group)], tf[, .(TFs = .N, genes = paste(gene, collapse = ";")), by = cluster],
             by = "cluster", all.x = TRUE)[order(cluster)]
cnt[is.na(TFs), TFs := 0L]
fwrite(cnt, file.path(od, "target_TF_counts.csv"))
print(cnt[, .(cluster, targets, TFs)])

cat("wrote", file.path(od, c("target_TFs.csv", "target_TF_counts.csv")), sep = "\n")
