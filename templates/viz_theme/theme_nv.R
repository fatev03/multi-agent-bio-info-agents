# Nature News & Views inspired publication-grade ggplot2 theme
nv_palette <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7",
  "#E69F00", "#56B4E9", "#332288", "#666666"
)

theme_nv <- function(base_size = 10, base_family = "Helvetica") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1.5, hjust = 0, color = "#111111"),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, hjust = 0, color = "#444444"),
      plot.caption = ggplot2::element_text(size = base_size - 2, hjust = 0, color = "#555555"),
      axis.line = ggplot2::element_line(color = "#222222", linewidth = 0.4),
      axis.ticks = ggplot2::element_line(color = "#222222", linewidth = 0.4),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "#E5E5E5", linewidth = 0.35),
      legend.position = "top",
      legend.justification = "left",
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0)
    )
}

save_nv_plot <- function(plot_obj, out_stem, width = 6.5, height = 4.2) {
  ggplot2::ggsave(paste0(out_stem, ".pdf"), plot = plot_obj, width = width, height = height, useDingbats = FALSE)
  ggplot2::ggsave(paste0(out_stem, ".png"), plot = plot_obj, width = width, height = height, dpi = 300)
}
