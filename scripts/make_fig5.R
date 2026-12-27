#!/usr/bin/env Rscript
# Figure 5 (Tanglegrams, 178 mm print width, non-overlapping UFBoot labels)
# + Supplementary Figure S2 (16-taxon Mito M2 & Nuclear trees with gCF/sCF + full color legend, 178 mm print width)
suppressPackageStartupMessages({
  library(phytools)
  library(ape)
})

out_dir <- "/worker_data2/huyha/precisiongene/thai_nguyen_cp/revision_pipeline/publication_outputs/figures"
step4 <- "/worker_data2/huyha/precisiongene/thai_nguyen_cp/revision_pipeline/results/step4_phylogenomics"

tree_nc   <- read.tree(file.path(step4, "mito/nuclear_topology_15taxa.nwk"))
tree_cp   <- read.tree(file.path(step4, "trees/cp_cds_clean.treefile"))
tree_mito <- read.tree(file.path(step4, "trees/M2_15taxa_pruned.nwk"))

tree_nc   <- root(tree_nc, outgroup = "Theobroma_cacao", resolve.root = TRUE)
tree_cp   <- root(tree_cp, outgroup = "Theobroma_cacao", resolve.root = TRUE)
tree_mito <- root(tree_mito, outgroup = "Theobroma_cacao", resolve.root = TRUE)

fmt_tips <- function(tr) {
  tr$tip.label <- gsub("_", " ", tr$tip.label)
  tr
}
tree_nc   <- fmt_tips(tree_nc)
tree_cp   <- fmt_tips(tree_cp)
tree_mito <- fmt_tips(tree_mito)

clean_ufboot <- function(labels) {
  if (is.null(labels)) return(character(0))
  out <- ifelse(grepl("/", labels), sub(".*/", "", labels), labels)
  out[is.na(out) | out == "Root" | out == ""] <- ""
  out
}

cophy_nc_cp   <- cophylo(tree_nc, tree_cp, rotate = TRUE)
cophy_mito_cp <- cophylo(tree_mito, tree_cp, rotate = TRUE)

cols_nc_cp   <- ifelse(grepl("Parashorea", cophy_nc_cp$assoc[, 1]), "#D55E00", "#0072B2")
cols_mito_cp <- ifelse(grepl("Parashorea", cophy_mito_cp$assoc[, 1]), "#D55E00",
                ifelse(grepl("Hopea mollissima", cophy_mito_cp$assoc[, 1]), "#CC79A7", "#009E73"))

draw_fig5 <- function() {
  par(mfrow = c(2, 1), mar = c(0.5, 0.8, 2.8, 1.4), oma = c(2.6, 0.5, 0.5, 0.6))

  # Panel A: Nuclear Species Tree vs Plastid CDS Tree
  plot(cophy_nc_cp, link.type = "curved", link.col = cols_nc_cp, link.lwd = 1.9,
       fsize = 0.72, pts = FALSE, mar = c(0.4, 0.6, 2.6, 1.6))
  mtext("A", side = 3, line = 1.30, adj = 0.0, cex = 1.20, font = 2)
  mtext("Nuclear Species Tree vs. Plastid CDS (69 genes, 57,006 nt): 100% Concordant",
        side = 3, line = 1.35, adj = 0.54, cex = 0.80, font = 2)
  mtext("Nuclear Species Tree (OrthoFinder)", side = 3, line = 0.16, adj = 0.08, cex = 0.74, font = 2, col = "#222222")
  mtext("Plastid CDS Tree (UFBoot %)", side = 3, line = 0.16, adj = 0.90, cex = 0.74, font = 2, col = "#222222")
  r_lbls_a <- clean_ufboot(cophy_nc_cp$trees[[2]]$node.label)
  r_idx_a  <- which(r_lbls_a != "")
  nodelabels.cophylo(text = r_lbls_a[r_idx_a], node = Ntip(cophy_nc_cp$trees[[2]]) + r_idx_a,
                     which = "right", frame = "none", cex = 0.44, adj = c(-0.22, -0.35), col = "#111111", font = 2)

  # Panel B: Mitochondrial M2 Tree vs Plastid CDS Tree
  plot(cophy_mito_cp, link.type = "curved", link.col = cols_mito_cp, link.lwd = 1.9,
       fsize = 0.72, pts = FALSE, mar = c(0.4, 1.5, 2.6, 1.7))
  mtext("B", side = 3, line = 1.30, adj = 0.0, cex = 1.20, font = 2)
  mtext(expression(bold("Mitochondrial M2 (33 PCGs, 147 inf. sites) vs. Plastid CDS (AU ") * bolditalic("p") * bold(" < 10")^bold("-70") * bold(")")),
        side = 3, line = 1.35, adj = 0.54, cex = 0.80)
  mtext("Mitochondrial M2 Tree (UFBoot %)", side = 3, line = 0.16, adj = 0.08, cex = 0.74, font = 2, col = "#222222")
  mtext("Plastid CDS Tree (UFBoot %)", side = 3, line = 0.16, adj = 0.90, cex = 0.74, font = 2, col = "#222222")
  l_lbls_b <- clean_ufboot(cophy_mito_cp$trees[[1]]$node.label)
  l_idx_b  <- which(l_lbls_b != "")
  nodelabels.cophylo(text = l_lbls_b[l_idx_b], node = Ntip(cophy_mito_cp$trees[[1]]) + l_idx_b,
                     which = "left", frame = "none", cex = 0.44, adj = c(1.22, -0.35), col = "#111111", font = 2)
  r_lbls_b <- clean_ufboot(cophy_mito_cp$trees[[2]]$node.label)
  r_idx_b  <- which(r_lbls_b != "")
  nodelabels.cophylo(text = r_lbls_b[r_idx_b], node = Ntip(cophy_mito_cp$trees[[2]]) + r_idx_b,
                     which = "right", frame = "none", cex = 0.44, adj = c(-0.22, -0.35), col = "#111111", font = 2)

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", ncol = 2, bty = "n", cex = 0.70, lwd = 2.1, lty = 2, inset = c(0, 0.004),
         col = c("#D55E00", "#0072B2", "#009E73", "#CC79A7"),
         legend = c("Parashorea chinensis (VN1, CH1, CH2; n = 3)",
                    "Nuclear–plastid concordant taxa (n = 12)",
                    "Mito–plastid comparative taxa (n = 11)",
                    "Discordant Hopea mollissima (n = 1)"))
}

# 7.0 in = 177.8 mm true double-column print width
pdf(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.pdf"), width = 7.0, height = 7.9)
draw_fig5()
dev.off()
png(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.png"), width = 7.0, height = 7.9, units = "in", res = 600, bg = "white")
draw_fig5()
dev.off()
tiff(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.tiff"), width = 7.0, height = 7.9, units = "in", res = 600, compression = "lzw", bg = "white")
draw_fig5()
dev.off()
cat("Saved Fig_5_Phylogenomics_Tanglegrams (178 mm print width)\n")

# =====================================================================
# SUPPLEMENTARY FIGURE S2: 16-Taxon Mitochondrial M2 Tree & Nuclear Reference
# with gCF/sCF Concordance Factors + Complete Color Legend (178 mm print width)
# =====================================================================
t_m16 <- read.tree(file.path(step4, "trees/mito_on_mito_concordance.cf.tree"))
t_n16 <- read.tree(file.path(step4, "trees/mito_on_nuclear_concordance.cf.tree"))
t_m16 <- ladderize(root(t_m16, outgroup = "Theobroma_cacao", resolve.root = TRUE))
t_n16 <- ladderize(root(t_n16, outgroup = "Theobroma_cacao", resolve.root = TRUE))
t_m16 <- fmt_tips(t_m16)
t_n16 <- fmt_tips(t_n16)

fmt_cf_lbl <- function(lbls) {
  if (is.null(lbls)) return(character(0))
  out <- sapply(lbls, function(x) {
    if (is.na(x) || x == "" || x == "Root") return("")
    p <- strsplit(x, "/")[[1]]
    if (length(p) >= 4) {
      paste0(round(as.numeric(p[2]), 0), "/", round(as.numeric(p[3]), 1), "/", round(as.numeric(p[4]), 1))
    } else if (length(p) == 3) {
      paste0(round(as.numeric(p[1]), 0), "/", round(as.numeric(p[2]), 1), "/", round(as.numeric(p[3]), 1))
    } else if (length(p) == 2) {
      paste0(round(as.numeric(p[1]), 1), "/", round(as.numeric(p[2]), 1))
    } else {
      x
    }
  })
  unname(out)
}

draw_figS2 <- function() {
  par(mfrow = c(2, 1), mar = c(1.0, 0.8, 2.3, 1.0), oma = c(3.2, 0.4, 0.4, 0.4))

  plot_cladogram_panel <- function(tr, lbl_col, main_expr) {
    tip_cols <- ifelse(grepl("Parashorea", tr$tip.label), "#D55E00",
                ifelse(grepl("zeylanicus|mollissima", tr$tip.label), "#B03060", "#111111"))
    plot(tr, use.edge.length = FALSE, cex = 0.76, font = 3, tip.color = tip_cols,
         edge.width = 1.25, label.offset = 0.28, no.margin = FALSE, x.lim = c(-4.2, 23.0))
    nlbls <- fmt_cf_lbl(tr$node.label)
    non_empty <- which(nlbls != "")
    if (length(non_empty) > 0) {
      nodelabels(text = nlbls[non_empty], node = Ntip(tr) + non_empty,
                 frame = "rect", bg = rgb(1, 1, 1, 0.94), col = lbl_col,
                 cex = 0.56, adj = c(1.12, -0.35), font = 2, border = NA)
    }
    mtext(main_expr, side = 3, line = 0.65, adj = 0.0, cex = 0.78)
  }

  plot_cladogram_panel(
    t_m16, "#005587",
    expression(bold("A   16-Taxon Mitochondrial M2 Tree (33 PCGs, 147 inf. sites) — Blue Boxes: UFBoot / gCF / sCF (%)"))
  )
  plot_cladogram_panel(
    t_n16, "#990000",
    expression(bold("B   16-Taxon Nuclear Topology with Mitochondrial gCF / sCF (%) — Red Boxes (AU ") * bolditalic("p") * bold(" = 2.6 × 10")^bold("-117") * bold(")"))
  )

  # Self-contained bottom legend defining ALL tip colors & box colors
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", ncol = 2, bty = "n", cex = 0.66, inset = c(0, 0.005),
         pch = c(15, 15, 22, 22),
         pt.bg = c("#D55E00", "#B03060", "white", "white"),
         col = c("#D55E00", "#B03060", "#005587", "#990000"),
         pt.cex = 1.15,
         legend = c("Parashorea chinensis accessions (VN1, CH1, CH2)",
                    "Strongly discordant taxa (H. mollissima, D. zeylanicus)",
                    "Mitochondrial tree support: UFBoot / gCF / sCF (%)",
                    "Mitochondrial conflict on nuclear tree: gCF / sCF (%)"))
}

# 7.0 in = 177.8 mm true double-column print width
pdf(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.pdf"), width = 7.0, height = 8.4)
draw_figS2()
dev.off()
png(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.png"), width = 7.0, height = 8.4, units = "in", res = 600, bg = "white")
draw_figS2()
dev.off()
tiff(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.tiff"), width = 7.0, height = 8.4, units = "in", res = 600, compression = "lzw", bg = "white")
draw_figS2()
dev.off()
cat("Saved Fig_S2_Mito_16Taxa_gCF_sCF (178 mm print width + full legend)\n")
