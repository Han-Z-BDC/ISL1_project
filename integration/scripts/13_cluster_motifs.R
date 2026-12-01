# Step 13: HOMER motifs of the ISL1 promoter and enhancer peaks of each D15 trajectory gene cluster (user, 2026-12-01:
# "for each gene cluster direct target, separate promoter and enhancer peaks ... for each cluster do motif analysis
# separately for promoter peak and enhancer peaks ... with genomic region matched background"; plan accepted as
# recommended).
# Genes: the direct targets of C1-C10 (step 12 genes.tsv, ISL1 site at any stage). Peaks: every CUT&RUN step 13 site
#   linked to them (links.tsv; pooled D15 / D18 / D22 sites): promoter = within +/- 1 kb of a TSS of the gene (source
#   TSS or TSS+ABC), enhancer = linked only through an ABC element. Per cluster each site counted once; a site that is
#   a promoter peak of one target and an enhancer peak of another target of the same cluster counts as promoter. A
#   site can be in several clusters.
# Windows: 200 bp (HOMER_HALF_WIDTH 100) centred on the site's strongest MACS3 summit (isl1_summits.R, the CUT&RUN
#   step 06 / 10 rule).
# Backgrounds (CUT&RUN step 11a pools: 200 bp windows off all ISL1 consensus peaks, the blacklist and > 20 N):
#   matched  promoter sets: 10 x the targets from the promoter pool (windows within 1 kb of random TSSs); enhancer
#            sets: 10 x the targets of each genomic class (HOMER annotatePeaks with the 10x GTF: within 1 kb of a TSS
#            = promoter, from the promoter pool; intron, Intergenic, exon (UTR, non-coding included), TTS from the
#            genome pool); draws without replacement, seed 11 + set index
#   other    the same kind of peaks (promoter or enhancer) of the other nine clusters, minus the sites of this cluster
# HOMER (13b): findMotifsGenome.pl -size given -mask -len 8,10,12 -bg <background>, as CUT&RUN step 11b.
# usage: Rscript 13_cluster_motifs.R inputs <out dir> <step 12 dir> <links.tsv> <CUT&RUN macs3 dir>
#          -> sets.tsv (cluster, type, site, window), windows.bed (all target windows, for annotatePeaks)
#        Rscript 13_cluster_motifs.R background <out dir> <pool dir>
#          -> inputs/<set>.target.bed, inputs/<set>.bg_matched.bed, inputs/<set>.bg_other.bed, qc.tsv
#        Rscript 13_cluster_motifs.R summary <out dir>
#          -> known_motifs.tsv (all HOMER known motifs), cluster_motifs_heatmap_{matched,other}.pdf (plant and yeast
#             motifs left out: Arabidopsis DAP-seq / ChIP-seq and yeast entries; user, 2026-12-01)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "isl1_summits.R"))
a <- commandArgs(TRUE); mode <- a[1]; od <- a[2]
CL <- sprintf("C%d", 1:10); TYPES <- c("promoter", "enhancer"); HALF <- 100L; FOLD <- 10L
SETS <- as.vector(t(outer(CL, TYPES, paste, sep = "_")))   # C1_promoter, C1_enhancer, C2_promoter, ...
BGS <- c("matched", "other")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
wbed <- function(x, f) fwrite(x[order(chr, start, name), .(chr, start, end, name, score = 0, strand = "+")], f,
                              sep = "\t", col.names = FALSE)

if (mode == "inputs") {
  g <- fread(file.path(a[3], "genes.tsv"))[group %in% CL & bound_any == TRUE]
  ln <- fread(a[4], select = c("site", "chr", "start", "end", "days", "gene_id", "source"))[gene_id %in% g$gene_id]
  ln[g, group := i.group, on = "gene_id"]
  ln[, type := fifelse(grepl("TSS", source), "promoter", "enhancer")]
  st <- ln[, .(type = fifelse(any(type == "promoter"), "promoter", "enhancer"), n_genes = uniqueN(gene_id)),
           by = .(group, site, chr, start, end, days)]
  stopifnot(!anyDuplicated(st[, .(group, site)]))
  u <- strongest_summit(unique(st[, .(site, chr, start, end, days)]), a[5])
  st[u, `:=`(summit = i.summit, wstart = i.summit - HALF, wend = i.summit + HALF), on = "site"]
  setorderv(st, c("group", "type", "site"))
  fwrite(st[, .(cluster = group, type, site, chr, wstart, wend, summit, days, n_genes)], file.path(od, "sets.tsv"),
         sep = "\t")
  wbed(unique(st[, .(chr, start = wstart, end = wend, name = site)]), file.path(od, "windows.bed"))
  cat("sites per cluster and type:\n"); print(dcast(st[, .N, by = .(group, type)], group ~ type, value.var = "N"))
  cat("windows:", uniqueN(st$site), "\n")
}

# genomic class of annotatePeaks windows (as CUT&RUN homer_matched.py; UTR / non-coding folded into exon)
win_class <- function(f) {
  x <- fread(f, sep = "\t", quote = "", select = c(1, 2, 3, 4, 8, 10), colClasses = list(character = c(1, 8, 10)))
  setnames(x, c("name", "chr", "start", "end", "ann", "dist"))
  x[, d := abs(suppressWarnings(as.numeric(dist)))][is.na(d), d := 1e9]
  x[, cat := sub(" \\(.*", "", ann)]
  x[, class := fifelse(d <= 1000, "promoter",
                fifelse(cat %in% c("intron", "Intergenic", "exon", "TTS"), cat,
                fifelse(cat %in% c("3' UTR", "5' UTR", "non-coding"), "exon", "other")))]
  x[, start := start - 1L]   # annotatePeaks reports 1-based starts
  x[, .(name, chr, start, end, class)]
}

if (mode == "background") {
  pd <- a[3]; ind <- file.path(od, "inputs"); dir.create(ind, showWarnings = FALSE)
  st <- fread(file.path(od, "sets.tsv"))
  wc <- win_class(file.path(od, "windows.annotatePeaks.txt"))
  st[wc, class := i.class, on = c(site = "name")]; stopifnot(!anyNA(st$class))
  pg <- win_class(file.path(pd, "pool_genome.annotatePeaks.txt"))
  pp <- fread(file.path(pd, "pool_promoter.bed"), header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "name"))
  pool <- rbind(pp[, .(name, chr, start, end, class = "promoter")], pg[class != "promoter"])
  setorderv(pool, c("class", "name"))
  qc <- list()
  for (i in seq_along(SETS)) {
    k <- sub("_.*", "", SETS[i]); ty <- sub(".*_", "", SETS[i])
    tg <- st[cluster == k & type == ty]
    wbed(tg[, .(chr, start = wstart, end = wend, name = site)], file.path(ind, paste0(SETS[i], ".target.bed")))
    # matched: promoter sets all from the promoter pool; enhancer sets by the windows' genomic class
    need <- if (ty == "promoter") data.table(class = "promoter", n = nrow(tg)) else tg[, .(n = .N), by = class]
    set.seed(11 + i)
    bg <- rbindlist(lapply(seq_len(nrow(need)), function(j) {
      cl <- need$class[j]; p <- if (cl == "other") pool else pool[class == cl]
      m <- min(FOLD * need$n[j], nrow(p))
      if (m < FOLD * need$n[j]) cat("WARNING:", SETS[i], cl, "pool has", nrow(p), "windows, wanted", FOLD * need$n[j], "\n")
      p[sort(sample.int(nrow(p), m))]
    }))
    wbed(bg[, .(chr, start, end, name)], file.path(ind, paste0(SETS[i], ".bg_matched.bed")))
    # other: the same kind of peaks of the other nine clusters, minus this cluster's sites
    ot <- unique(st[cluster != k & type == ty & !site %in% st[cluster == k, site], .(chr, start = wstart, end = wend, name = site)])
    wbed(ot, file.path(ind, paste0(SETS[i], ".bg_other.bed")))
    qc[[i]] <- rbind(tg[, .(set = SETS[i], what = "target", .N), by = class],
                     bg[, .(set = SETS[i], what = "bg_matched", .N), by = class],
                     data.table(set = SETS[i], what = "bg_other", class = "all", N = nrow(ot)))
  }
  qc <- rbindlist(qc); fwrite(qc, file.path(od, "qc.tsv"), sep = "\t")
  print(dcast(qc, set ~ what + class, value.var = "N", fill = 0)[match(SETS, set)])
}

if (mode == "summary") {
  kr <- rbindlist(lapply(SETS, function(s) rbindlist(lapply(BGS, function(b) {
    f <- file.path(od, "homer", paste0(s, "_", b), "knownResults.txt")
    x <- fread(f, sep = "\t", quote = "", header = TRUE, colClasses = "character")
    x <- x[, 1:9]; setnames(x, c("motif", "consensus", "p", "logp", "q", "n_target", "pct_target", "n_bg", "pct_bg"))
    x[, `:=`(set = s, background = b, cluster = sub("_.*", "", s), type = sub(".*_", "", s))]
  }))))
  kr[, `:=`(logp = as.numeric(logp), q = as.numeric(q), pct_target = as.numeric(sub("%", "", pct_target)),
            pct_bg = as.numeric(sub("%", "", pct_bg)), n_target = as.numeric(n_target), n_bg = as.numeric(n_bg))]
  kr[, `:=`(mlog10p = -logp / log(10), enrichment = (pct_target + 0.1) / (pct_bg + 0.1))]
  kr[, p := NULL]
  fwrite(kr[, .(set, cluster, type, background, motif, consensus, mlog10p, q, n_target, pct_target, n_bg, pct_bg,
                enrichment)], file.path(od, "known_motifs.tsv"), sep = "\t")
  NONVERT <- "DAP-Seq|Arabidopsis|/Yeast-"   # plant (Arabidopsis DAP-seq, ChIP-seq, promoters) and yeast motifs
  cat("motifs left out of the heatmaps (plant / yeast):", uniqueN(kr[grepl(NONVERT, motif), motif]), "of",
      uniqueN(kr$motif), "\n")
  for (b in BGS) {
    x <- kr[background == b & !grepl(NONVERT, motif)]
    top <- x[q < 0.05][order(set, -mlog10p, motif)][, head(.SD, 10), by = set]
    mo <- unique(top$motif)
    cat(b, ": sets with >= 1 motif at q < 0.05:", uniqueN(top$set), "of", length(SETS), "| motifs shown:", length(mo), "\n")
    if (!length(mo)) next
    h <- x[motif %in% mo]
    CAP <- max(5, quantile(h$mlog10p, 0.98))
    h[, `:=`(fillv = pmin(mlog10p, CAP), lab = sub("/.*", "", motif))]
    # rows: hierarchical clustering of the -log10 p profiles (deterministic order)
    m <- as.matrix(dcast(h, motif ~ set, value.var = "fillv")[, -1]); rownames(m) <- dcast(h, motif ~ set, value.var = "fillv")$motif
    ord <- if (nrow(m) > 2) rownames(m)[hclust(dist(m), "average")$order] else rownames(m)
    labs <- setNames(make.unique(sub("/.*", "", ord)), ord)
    h[, `:=`(row = factor(labs[motif], levels = rev(labs[ord])), cluster = factor(cluster, levels = CL),
             type = factor(type, levels = TYPES))]
    p <- ggplot(h, aes(type, row, fill = fillv)) + geom_tile(colour = "white", linewidth = 0.2) +
      geom_point(data = h[q < 0.05], size = 0.35, colour = "black") +
      facet_grid(. ~ cluster) +
      scale_fill_gradientn(colours = c("white", "#fcbba1", "#ef3b2c", "#67000d"), limits = c(0, CAP),
                           name = "-log10 p") +
      scale_x_discrete(labels = c(promoter = "P", enhancer = "E")) +
      labs(x = NULL, y = NULL, title = paste0("HOMER known motifs at ISL1 promoter (P) and enhancer (E) peaks\nof the ",
                                              "cluster targets; background: ",
                                              if (b == "matched") "genomic-class matched" else "the other clusters' peaks"),
           subtitle = paste0("top 10 known motifs per set at q < 0.05 (union; plant and yeast motifs not shown);\n",
                             "dot = q < 0.05; colour capped at ", signif(CAP, 2))) +
      theme_minimal(base_size = 6) +
      theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 6),
            panel.spacing = unit(0.08, "cm"), plot.title = element_text(face = "bold", size = 7),
            plot.title.position = "plot", legend.key.height = unit(0.35, "cm"), legend.key.width = unit(0.2, "cm"))
    ggsave(file.path(od, sprintf("cluster_motifs_heatmap_%s.pdf", b)), p, width = 2.2 + 20 * 0.16,
           height = max(1.8, 1.2 + 0.085 * length(mo)), useDingbats = FALSE, limitsize = FALSE, bg = "white")
  }
  cat("wrote", file.path(od, "known_motifs.tsv"), "\n")
}
