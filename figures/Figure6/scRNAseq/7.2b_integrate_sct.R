# Step 7.2b: SCT B on the merged D15 + D22 endocrine cells (after 7.2a): the 3,000 variable genes used by scVI (7.2c).
#
# SCT B as in the per-day work: SCTransform v2, glmGamPoi, S - G2M regressed, 3,000 variable features with MT- genes
# removed and topped up from the next-ranked genes.
# Input:  ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/merged_counts.h5ad + cells.tsv (7.2a)
# Writes: SCT_B_variable_features.csv (same folder; gene, rank, residual_variance; reruns overwrite)
# Usage: Rscript 7.2b_integrate_sct.R   (via 7.2b_integrate_sct.sb)
suppressPackageStartupMessages({
  library(rhdf5); library(Matrix); library(Seurat); library(glmGamPoi)
})
options(future.globals.maxSize = 20 * 1024^3)
out <- file.path(Sys.getenv("OUT_DIR"), "day_analysis", "integration_D15_D22_endocrine_alpha_beta_EC")
f <- file.path(out, "merged_counts.h5ad")
SEED <- 1234; N_VF <- 3000

rd <- function(p) h5read(f, p, bit64conversion = "double")
genes <- as.character(rd("var/_index")); cells <- as.character(rd("obs/_index"))
m <- new("dgCMatrix", i = as.integer(rd("X/indices")), p = as.integer(rd("X/indptr")),
         x = as.numeric(rd("X/data")), Dim = c(length(genes), length(cells)))
h5closeAll()
stopifnot(all(m@x == round(m@x)))
g <- tabulate(m@i + 1L, nbins = nrow(m)) > 0          # genes detected in no cell carry no information
m <- m[g, ]; genes <- genes[g]
seurat_names <- make.unique(gsub("_", "-", genes))
dimnames(m) <- list(seurat_names, cells)
obs <- read.delim(file.path(out, "cells.tsv"), row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(obs), cells))
cat("merged:", ncol(m), "cells,", nrow(m), "genes\n"); print(table(obs$stage, obs$genotype))

sct_b <- function(so) {   # SCT B: S - G2M regressed; MT- genes removed from the variable features
  so <- SCTransform(so, vst.flavor = "v2", method = "glmGamPoi", vars.to.regress = "S_minus_G2M",
                    variable.features.n = N_VF + 100, seed.use = SEED, verbose = FALSE)
  vf <- VariableFeatures(so); vf <- head(vf[!grepl("^MT-", vf)], N_VF)
  VariableFeatures(so) <- vf
  so
}

so <- CreateSeuratObject(m, meta.data = obs, min.cells = 0, min.features = 0)
so <- sct_b(so)
vf <- VariableFeatures(so); stopifnot(length(vf) == N_VF, !any(grepl("^MT-", vf)))
fa <- SCTResults(so[["SCT"]], slot = "feature.attributes")
write.csv(data.frame(gene = genes[match(vf, seurat_names)], rank = seq_along(vf),
                     residual_variance = fa[vf, "residual_variance"]),
          file.path(out, "SCT_B_variable_features.csv"), row.names = FALSE)
cat("done\n")
