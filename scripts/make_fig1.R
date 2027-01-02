#!/usr/bin/env Rscript
# Figure 1: Geographic provenance of Parashorea chinensis accessions (true double-column 176 mm width, no baked-in title)
suppressPackageStartupMessages({
  library(ggplot2)
  library(maps)
})

out_dir <- "/worker_data2/huyha/precisiongene/thai_nguyen_cp/revision_pipeline/publication_outputs/figures"
world_df <- map_data("world")

sample_data <- data.frame(
  Sample = c(
    "VN1: Thai Nguyen, Vietnam\n(Newly sequenced, wild native, n = 1)",
    "CH1: Yunnan, China\n(Public CNGBdb, wild native, n = 1)",
    "CH2: Hainan, China\n(Public NCBI, ex situ 1978, n = 1)"
  ),
  Lon = c(106.010565, 101.255000, 108.783333),
  Lat = c(21.843256, 21.922000, 18.700000),
  LblLon = c(108.55, 100.65, 109.65),
  LblLat = c(23.25, 19.65, 17.45),
  Status = factor(
    c("Wild native mainland (n = 2)", "Wild native mainland (n = 2)", "Ex situ introduced 1978 (n = 1)"),
    levels = c("Wild native mainland (n = 2)", "Ex situ introduced 1978 (n = 1)")
  )
)

region_labels <- data.frame(
  Name = c("CHINA", "VIETNAM", "LAOS", "Hainan\nIsland"),
  Lon = c(104.2, 105.0, 103.2, 109.75),
  Lat = c(23.75, 20.65, 18.65, 19.25)
)

# Accurate scale bar at ~17.1 deg N (1 deg lon ~ 106.4 km -> 200 km ~ 1.88 deg)
scale_df <- data.frame(x = 98.3, xend = 100.18, y = 17.05)

p <- ggplot() +
  geom_polygon(data = world_df, aes(x = long, y = lat, group = group),
               fill = "#ededed", color = "#ffffff", linewidth = 0.40) +
  geom_text(data = region_labels, aes(x = Lon, y = Lat, label = Name),
            size = 2.6, fontface = "italic", color = "#666666", lineheight = 0.9) +
  geom_segment(data = sample_data, aes(x = Lon, y = Lat, xend = LblLon, yend = LblLat),
               color = "#444444", linewidth = 0.45) +
  geom_point(data = sample_data, aes(x = Lon, y = Lat, color = Status, shape = Status),
             size = 4.0, stroke = 1.1) +
  geom_label(data = sample_data, aes(x = LblLon, y = LblLat, label = Sample),
             size = 2.65, fontface = "bold", fill = alpha("white", 0.93),
             label.size = 0.25, label.padding = unit(0.20, "lines")) +
  geom_segment(data = scale_df, aes(x = x, xend = xend, y = y, yend = y), color = "#222222", linewidth = 1.1) +
  geom_segment(data = scale_df, aes(x = x, xend = x, y = y - 0.12, yend = y + 0.12), color = "#222222", linewidth = 0.8) +
  geom_segment(data = scale_df, aes(x = xend, xend = xend, y = y - 0.12, yend = y + 0.12), color = "#222222", linewidth = 0.8) +
  annotate("text", x = 99.24, y = 17.34, label = "200 km", size = 2.5, fontface = "bold", color = "#222222") +
  coord_quickmap(xlim = c(97.5, 113.5), ylim = c(16.5, 24.5), expand = FALSE) +
  scale_color_manual(values = c("Wild native mainland (n = 2)" = "#0072B2", "Ex situ introduced 1978 (n = 1)" = "#D55E00")) +
  scale_shape_manual(values = c("Wild native mainland (n = 2)" = 16, "Ex situ introduced 1978 (n = 1)" = 17)) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  theme_bw(base_size = 9) +
  theme(
    panel.background = element_rect(fill = "#e6f2fa", color = "#333333"),
    panel.grid = element_line(color = alpha("white", 0.55), linewidth = 0.3),
    plot.margin = margin(t = 8, r = 10, b = 10, l = 14, unit = "pt"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.margin = margin(t = 4, b = 2, unit = "pt"),
    legend.key = element_rect(fill = "white", color = NA),
    legend.text = element_text(size = 8.4, face = "bold"),
    axis.title = element_text(size = 8.6, face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 7.8, color = "#222222")
  )

ggsave(file.path(out_dir, "Fig_1_Provenance_Map.pdf"), p, width = 176, height = 118, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Fig_1_Provenance_Map.png"), p, width = 176, height = 118, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Fig_1_Provenance_Map.tiff"), p, width = 176, height = 118, units = "mm", dpi = 600, compression = "lzw", bg = "white")
cat("Saved Fig_1_Provenance_Map (176 mm print width, no baked title, n shown)\n")
