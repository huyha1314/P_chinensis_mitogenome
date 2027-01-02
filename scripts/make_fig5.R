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

# Helper: format tip label as R plotmath expression (upright VN1/CH1/CH2 + italic binomial)
make_tip_expr <- function(lbl) {
  if (grepl("^(VN1|CH1|CH2) ", lbl)) {
    pref <- sub(" .*", "", lbl)
    sp   <- sub("^[A-Z0-9]+ ", "", lbl)
    as.expression(bquote(.(paste0(pref, " ")) * italic(.(sp))))
  } else {
    as.expression(bquote(italic(.(lbl))))
  }
}

# Compute exact rectangular cladogram coordinates (x in [0, 1] root->tips, y in [1, ntip])
cladogram_coords <- function(tr) {
  n_tip  <- Ntip(tr)
  n_node <- tr$Nnode
  n_tot  <- n_tip + n_node
  tr_cl  <- tr
  tr_cl$edge.length <- NULL

  # Tip y coordinates in exact plotting order (top-down = n_tip..1)
  edge <- tr_cl$edge
  # Postorder traversal for node heights (cladogram depth = max steps to any descendant tip) and y-midpoints
  y <- rep(NA_real_, n_tot)
  y[1:n_tip] <- seq_len(n_tip)
  depth <- rep(0, n_tot)

  # Build children list
  kids <- vector("list", n_tot)
  for (i in seq_len(nrow(edge))) {
    kids[[edge[i, 1]]] <- c(kids[[edge[i, 1]]], edge[i, 2])
  }
  # Postorder via iterative DFS
  root_id <- n_tip + 1L
  stack <- root_id
  order_post <- integer(0)
  while (length(stack) > 0) {
    u <- stack[length(stack)]
    stack <- stack[-length(stack)]
    order_post <- c(u, order_post)
    if (length(kids[[u]]) > 0) stack <- c(stack, kids[[u]])
  }
  for (u in order_post) {
    if (u > n_tip) {
      ch <- kids[[u]]
      y[u] <- mean(y[ch])
      depth[u] <- max(depth[ch]) + 1
    }
  }
  max_d <- max(depth)
  x <- (max_d - depth) / max_d  # 0 at root, 1 at tips (uniform crisp cladogram spacing!)
  list(x = x, y = y, edge = edge, n_tip = n_tip, n_node = n_node)
}

draw_tanglegram_panel <- function(cophy, link_cols, panel_letter, main_expr,
                                  left_sub, right_sub, show_left_bs = TRUE, show_right_bs = TRUE) {
  tL <- cophy$trees[[1]]
  tR <- cophy$trees[[2]]
  cL <- cladogram_coords(tL)
  cR <- cladogram_coords(tR)
  n_tip <- cL$n_tip

  # Horizontal layout in [0, 1]:
  # Left cladogram: [0.015, 0.205] | Left tip labels: [0.212, 0.448] (generous room for Vatica xishuangbannaensis!)
  # Curved links:   [0.458, 0.542]
  # Right tip labels: [0.552, 0.788] | Right cladogram: [0.795, 0.985]
  xL_min <- 0.015; xL_max <- 0.205
  xR_max <- 0.985; xR_min <- 0.795
  xL_map <- function(v) xL_min + v * (xL_max - xL_min)
  xR_map <- function(v) xR_max - v * (xR_max - xR_min)

  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0.4, n_tip + 0.6))

  # Draw left cladogram edges
  for (i in seq_len(nrow(cL$edge))) {
    p <- cL$edge[i, 1]; ch <- cL$edge[i, 2]
    xp <- xL_map(cL$x[p]); xc <- xL_map(cL$x[ch])
    yp <- cL$y[p]; yc <- cL$y[ch]
    segments(xp, yp, xp, yc, col = "#222222", lwd = 1.15)
    segments(xp, yc, xc, yc, col = "#222222", lwd = 1.15)
  }
  # Draw right cladogram edges
  for (i in seq_len(nrow(cR$edge))) {
    p <- cR$edge[i, 1]; ch <- cR$edge[i, 2]
    xp <- xR_map(cR$x[p]); xc <- xR_map(cR$x[ch])
    yp <- cR$y[p]; yc <- cR$y[ch]
    segments(xp, yp, xp, yc, col = "#222222", lwd = 1.15)
    segments(xp, yc, xc, yc, col = "#222222", lwd = 1.15)
  }

  # Tip labels (upright VN1/CH1/CH2, italic binomials!) + subtle dotted guide to link anchor
  link_xL <- 0.458
  link_xR <- 0.542
  tip_cex <- 0.64
  for (i in seq_len(n_tip)) {
    lblL <- tL$tip.label[i]
    exL  <- make_tip_expr(lblL)
    colL <- if (grepl("Parashorea", lblL)) "#B23A00" else if (grepl("Hopea mollissima", lblL) && show_left_bs) "#993366" else "#111111"
    text(xL_max + 0.008, cL$y[i], labels = exL, adj = c(0, 0.5), cex = tip_cex, col = colL)
    wL <- strwidth(exL, cex = tip_cex)
    if (xL_max + 0.012 + wL < link_xL - 0.004) {
      segments(xL_max + 0.012 + wL, cL$y[i], link_xL - 0.004, cL$y[i], col = "#cccccc", lty = 3, lwd = 0.7)
    }

    lblR <- tR$tip.label[i]
    exR  <- make_tip_expr(lblR)
    colR <- if (grepl("Parashorea", lblR)) "#B23A00" else if (grepl("Hopea mollissima", lblR) && show_left_bs) "#993366" else "#111111"
    text(xR_min - 0.008, cR$y[i], labels = exR, adj = c(1, 0.5), cex = tip_cex, col = colR)
    wR <- strwidth(exR, cex = tip_cex)
    if (xR_min - 0.012 - wR > link_xR + 0.004) {
      segments(xR_min - 0.012 - wR, cR$y[i], link_xR + 0.004, cR$y[i], col = "#cccccc", lty = 3, lwd = 0.7)
    }
  }

  # Smooth cubic Bezier association curves
  t_seq <- seq(0, 1, length.out = 50)
  for (k in seq_len(nrow(cophy$assoc))) {
    iL <- match(cophy$assoc[k, 1], tL$tip.label)
    iR <- match(cophy$assoc[k, 2], tR$tip.label)
    y0 <- cL$y[iL]; y1 <- cR$y[iR]
    x0 <- link_xL; x1 <- link_xR
    xm <- 0.5 * (x0 + x1)
    bx <- (1 - t_seq)^3 * x0 + 3 * (1 - t_seq)^2 * t_seq * xm + 3 * (1 - t_seq) * t_seq^2 * xm + t_seq^3 * x1
    by <- (1 - t_seq)^3 * y0 + 3 * (1 - t_seq)^2 * t_seq * y0 + 3 * (1 - t_seq) * t_seq^2 * y1 + t_seq^3 * y1
    lines(bx, by, col = link_cols[k], lwd = 1.85, lty = 2)
  }

  # Non-overlapping UFBoot node labels with clean white pill behind text
  draw_bs <- function(tr, coords, x_mapper, side = "left") {
    lbls <- clean_ufboot(tr$node.label)
    for (j in seq_along(lbls)) {
      if (lbls[j] == "") next
      nid <- coords$n_tip + j
      if (nid == coords$n_tip + 1L) next  # skip root
      nx <- x_mapper(coords$x[nid])
      ny <- coords$y[nid]
      dx <- if (side == "left") -0.004 else 0.003
      adj_x <- if (side == "left") 1.0 else 0.0
      # Slight upward offset sits cleanly above the branch line without erasing it
      ty <- ny + 0.36
      text(nx + dx, ty, labels = lbls[j], adj = c(adj_x, 0.5), cex = 0.49, font = 2, col = "#111111")
    }
  }
  if (show_left_bs)  draw_bs(tL, cL, xL_map, side = "left")
  if (show_right_bs) draw_bs(tR, cR, xR_map, side = "right")

  # Panel header & tree subtitles
  mtext(panel_letter, side = 3, line = 1.45, adj = 0.0, cex = 1.22, font = 2)
  mtext(main_expr, side = 3, line = 1.50, adj = 0.53, cex = 0.78)
  mtext(left_sub,  side = 3, line = 0.25, adj = 0.05, cex = 0.72, font = 2, col = "#222222")
  mtext(right_sub, side = 3, line = 0.25, adj = 0.95, cex = 0.72, font = 2, col = "#222222")
}

draw_fig5 <- function() {
  par(mfrow = c(2, 1), mar = c(0.6, 0.5, 2.7, 0.5), oma = c(3.2, 0.3, 0.3, 0.3))

  draw_tanglegram_panel(
    cophy_nc_cp, cols_nc_cp, "A",
    expression(bold("Nuclear Species Tree vs. Plastid CDS (69 genes, 57,006 nt): 100% Concordant")),
    "Nuclear Species Tree (OrthoFinder)",
    "Plastid CDS Cladogram (UFBoot %)",
    show_left_bs = FALSE, show_right_bs = TRUE
  )

  draw_tanglegram_panel(
    cophy_mito_cp, cols_mito_cp, "B",
    expression(bold("Mitochondrial M2 (33 PCGs, 147 inf. sites) vs. Plastid CDS (AU ") * bolditalic("p") * bold(" < 10")^bold("-70") * bold(")")),
    "Mitochondrial M2 Cladogram (UFBoot %)",
    "Plastid CDS Cladogram (UFBoot %)",
    show_left_bs = TRUE, show_right_bs = TRUE
  )

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", ncol = 2, bty = "n", cex = 0.70, lwd = 2.1, lty = 2, inset = c(0, 0.022),
         col = c("#D55E00", "#0072B2", "#009E73", "#CC79A7"),
         legend = c(
           expression(italic("Parashorea chinensis") * " (VN1, CH1, CH2; n = 3)"),
           "Nuclear–plastid concordant taxa (n = 12)",
           "Mito–plastid comparative taxa (n = 11)",
           expression("Discordant " * italic("Hopea mollissima") * " (n = 1)")
         ))
  mtext("Cladogram topology for internal-node legibility; 16-taxon gCF/sCF concordance factors are shown in Supplementary Fig. S2.",
        side = 1, line = -0.95, cex = 0.60, font = 3, col = "#555555")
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
