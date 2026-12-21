#!/usr/bin/env Rscript
# Figure 5 (Tanglegrams, clean superscript p < 10^-70) + Supplementary Figure S2 (16-taxon Mito M2 tree with gCF/sCF incl. D. zeylanicus)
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
  par(mfrow = c(2, 1), mar = c(0.6, 0.8, 3.1, 1.0), oma = c(2.9, 0.6, 0.6, 0.6))

  # Panel A
  plot(cophy_nc_cp, link.type = "curved", link.col = cols_nc_cp, link.lwd = 2.2,
       fsize = 0.84, pts = FALSE, mar = c(0.5, 0.7, 2.8, 1.1))
  mtext("A", side = 3, line = 1.4, adj = 0.0, cex = 1.35, font = 2)
  mtext("Nuclear Orthologs vs. Plastid CDS (69 genes, 57,006 nt): 100% Concordant",
        side = 3, line = 1.45, adj = 0.54, cex = 0.94, font = 2)
  mtext("Nuclear Species Tree", side = 3, line = 0.18, adj = 0.14, cex = 0.88, font = 2, col = "#222222")
  mtext("Plastid CDS Tree (UFBoot)", side = 3, line = 0.18, adj = 0.86, cex = 0.88, font = 2, col = "#222222")
  nodelabels.cophylo(text = clean_ufboot(cophy_nc_cp$trees[[2]]$node.label),
                     which = "right", frame = "none", cex = 0.52, adj = c(-0.38, -0.50), col = "#111111")

  # Panel B
  plot(cophy_mito_cp, link.type = "curved", link.col = cols_mito_cp, link.lwd = 2.2,
       fsize = 0.84, pts = FALSE, mar = c(0.5, 1.1, 2.8, 1.1))
  mtext("B", side = 3, line = 1.4, adj = 0.0, cex = 1.35, font = 2)
  mtext(expression(bold("Mitochondrial M2 (33 PCGs, 147 inf. sites) vs. Plastid CDS (AU ") * bolditalic("p") * bold(" < 10")^bold("-70") * bold(")")),
        side = 3, line = 1.45, adj = 0.54, cex = 0.94)
  mtext("Mitochondrial M2 Tree (UFBoot)", side = 3, line = 0.18, adj = 0.12, cex = 0.88, font = 2, col = "#222222")
  mtext("Plastid CDS Tree (UFBoot)", side = 3, line = 0.18, adj = 0.86, cex = 0.88, font = 2, col = "#222222")
  nodelabels.cophylo(text = clean_ufboot(cophy_mito_cp$trees[[1]]$node.label),
                     which = "left", frame = "none", cex = 0.52, adj = c(1.38, -0.50), col = "#111111")
  nodelabels.cophylo(text = clean_ufboot(cophy_mito_cp$trees[[2]]$node.label),
                     which = "right", frame = "none", cex = 0.52, adj = c(-0.38, -0.50), col = "#111111")

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", ncol = 2, bty = "n", cex = 0.78, lwd = 2.4, lty = 2, inset = c(0, 0.005),
         col = c("#D55E00", "#0072B2", "#009E73", "#CC79A7"),
         legend = c("Parashorea chinensis (VN1/CH1/CH2)", "Nuclear-plastid concordant", "Mito-plastid comparative taxa", "Discordant Hopea mollissima"))
}

pdf(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.pdf"), width = 8.4, height = 9.2)
draw_fig5()
dev.off()
png(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.png"), width = 8.4, height = 9.2, units = "in", res = 600, bg = "white")
draw_fig5()
dev.off()
tiff(file.path(out_dir, "Fig_5_Phylogenomics_Tanglegrams.tiff"), width = 8.4, height = 9.2, units = "in", res = 600, compression = "lzw", bg = "white")
draw_fig5()
dev.off()
cat("Saved Fig_5_Phylogenomics_Tanglegrams\n")

# =====================================================================
# SUPPLEMENTARY FIGURE S2: 16-Taxon Mitochondrial M2 Tree & Nuclear Reference
# with gCF/sCF Concordance Factors (including Dipterocarpus zeylanicus!)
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
      # 4-field IQ-TREE cf.tree: SH-aLRT / UFBoot / gCF / sCF -> compact UF/gCF/sCF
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
  par(mfrow = c(2, 1), mar = c(1.5, 0.8, 2.8, 1.2), oma = c(0.6, 0.5, 0.5, 0.5))

  plot_cladogram_panel <- function(tr, lbl_col, main_expr) {
    tip_cols <- ifelse(grepl("Parashorea", tr$tip.label), "#D55E00",
                ifelse(grepl("zeylanicus|mollissima", tr$tip.label), "#B03060", "#111111"))
    plot(tr, use.edge.length = FALSE, cex = 0.84, font = 3, tip.color = tip_cols,
         edge.width = 1.4, label.offset = 0.25, no.margin = FALSE, x.lim = c(-2.6, 22.0))
    nlbls <- fmt_cf_lbl(tr$node.label)
    non_empty <- which(nlbls != "")
    if (length(non_empty) > 0) {
      nodelabels(text = nlbls[non_empty], node = Ntip(tr) + non_empty,
                 frame = "rect", bg = rgb(1, 1, 1, 0.90), col = lbl_col,
                 cex = 0.62, adj = c(1.06, -0.32), font = 2, border = NA)
    }
    mtext(main_expr, side = 3, line = 0.8, adj = 0.0, cex = 0.88)
  }

  plot_cladogram_panel(
    t_m16, "#005587",
    expression(bold("A   16-Taxon Mitochondrial M2 Tree (33 PCGs, 147 inf. sites) — Node Labels: UFBoot / gCF / sCF (%)"))
  )
  plot_cladogram_panel(
    t_n16, "#990000",
    expression(bold("B   16-Taxon Nuclear Topology with Mitochondrial gCF / sCF (%) Mapped (AU ") * bolditalic("p") * bold(" = 2.6 x 10")^bold("-117") * bold(")"))
  )
}

pdf(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.pdf"), width = 8.4, height = 9.4)
draw_figS2()
dev.off()
png(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.png"), width = 8.4, height = 9.4, units = "in", res = 600, bg = "white")
draw_figS2()
dev.off()
tiff(file.path(out_dir, "Fig_S2_Mito_16Taxa_gCF_sCF.tiff"), width = 8.4, height = 9.4, units = "in", res = 600, compression = "lzw", bg = "white")
draw_figS2()
dev.off()
cat("Saved Fig_S2_Mito_16Taxa_gCF_sCF\n")
