# Step 7.1c (part 1): SCTransform v2 (SCT B) on one day's merged object.
# Same cells and S - G2M scores as 7.1 (damaged NF > 0.6 already removed); the merged object as one sample (no
# per-sample models, which would act as a batch correction); S - G2M regressed; mitochondrial genes (MT-) dropped
# from the 3,000 variable features, topped back up from the next-ranked genes (residual variance); PCA 50.
# Neighbours and UMAP: 7.1c_day_umap.py.
# Input:  ${OUT_DIR}/day_analysis/{day}/{day}_merged.h5ad (layers/soupx_counts = SoupX counts; obs S_minus_G2M).
# Writes: ${OUT_DIR}/day_analysis/{day}/sct/ (reruns overwrite)
#   SCT_B_pca.csv.gz (cells x 50 PCs), SCT_B_variable_features.csv (gene, rank, residual_variance),
#   SCT_B_pca_variance.csv (PC, stdev, variance ratio of the 50)
# Usage: Rscript 7.1c_day_sct.R <D15|D22|D40>   (via 7.1c_day_sct.sb)
# Subset mode (7.1d subclustering): Rscript 7.1c_day_sct.R <day> <cells.txt> <out_dir>
#   -- same settings, run on the listed cells only (one barcode per line); outputs go to <out_dir>.
suppressPackageStartupMessages({
  library(rhdf5); library(Matrix); library(Seurat); library(glmGamPoi)
})
args <- commandArgs(TRUE); day <- args[1]; variant <- "SCT_B"
subset_file <- if (length(args) >= 3) args[2] else NA
res <- file.path(Sys.getenv("OUT_DIR"), "day_analysis", day)
sct_dir <- if (is.na(subset_file)) file.path(res, "sct") else args[3]
dir.create(sct_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(sct_dir, pattern = paste0("^", variant, "_(pca|variable|pca_variance)"), full.names = TRUE))
f <- file.path(res, paste0(day, "_merged.h5ad"))
SEED <- 1234; N_VF <- 3000; N_PC <- 50

rd <- function(p) h5read(f, p, bit64conversion = "double")
genes <- as.character(rd("var/_index")); cells <- as.character(rd("obs/_index"))
L <- "layers/soupx_counts"
# h5ad CSR (cells x genes) == CSC (genes x cells)
m <- new("dgCMatrix", i = as.integer(rd(paste0(L, "/indices"))), p = as.integer(rd(paste0(L, "/indptr"))),
         x = as.numeric(rd(paste0(L, "/data"))), Dim = c(length(genes), length(cells)))
stopifnot(all(m@x == round(m@x)))
seurat_names <- make.unique(gsub("_", "-", genes))      # Seurat's renaming, mapped back below
dimnames(m) <- list(seurat_names, cells)
smg <- as.numeric(rd("obs/S_minus_G2M"))
h5closeAll()
if (!is.na(subset_file)) {
  keep_cells <- readLines(subset_file)
  stopifnot(all(keep_cells %in% cells))
  j <- match(keep_cells, cells)
  m <- m[, j]; smg <- smg[j]; cells <- keep_cells
  # genes detected in no cell of the subset carry no information for SCTransform
  g <- tabulate(m@i + 1L, nbins = nrow(m)) > 0
  m <- m[g, ]; genes <- genes[g]; seurat_names <- seurat_names[g]
}
cat(day, variant, ":", ncol(m), "cells,", nrow(m), "genes, nnz", length(m@x), "\n")

so <- CreateSeuratObject(m, min.cells = 0, min.features = 0)
rm(m); invisible(gc())
so$S_minus_G2M <- smg
n_fit <- N_VF + 100   # spare ranked genes to replace MT- genes
so <- SCTransform(so, vst.flavor = "v2", method = "glmGamPoi", vars.to.regress = "S_minus_G2M",
                  variable.features.n = n_fit, seed.use = SEED, verbose = TRUE)
vf <- VariableFeatures(so)
mt <- grepl("^MT-", vf)
cat("MT- genes dropped from the top", N_VF, ":", sum(mt[seq_len(N_VF)]), "-",
    paste(vf[seq_len(N_VF)][mt[seq_len(N_VF)]], collapse = " "), "\n")
vf <- head(vf[!mt], N_VF)
VariableFeatures(so) <- vf
stopifnot(length(vf) == N_VF)
so <- RunPCA(so, features = vf, npcs = N_PC, seed.use = SEED, verbose = FALSE)

pca <- Embeddings(so, "pca")
stopifnot(identical(rownames(pca), cells))
gz <- gzfile(file.path(sct_dir, paste0(variant, "_pca.csv.gz")), "w")
write.csv(pca, gz); close(gz)
sd <- Stdev(so, "pca")
write.csv(data.frame(PC = seq_along(sd), stdev = sd, variance_ratio = sd^2 / sum(sd^2)),
          file.path(sct_dir, paste0(variant, "_pca_variance.csv")), row.names = FALSE)
fa <- SCTResults(so[["SCT"]], slot = "feature.attributes")
write.csv(data.frame(gene = genes[match(vf, seurat_names)], rank = seq_along(vf),
                     residual_variance = fa[vf, "residual_variance"]),
          file.path(sct_dir, paste0(variant, "_variable_features.csv")), row.names = FALSE)
cat("variable features:", length(vf), "; wrote", sct_dir, "\n")
