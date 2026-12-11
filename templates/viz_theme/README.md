# Publication Visualization Theme Slot (`templates/viz_theme/`)

This directory holds deterministic editorial figure themes used by **Agent 7 (`handoff-compiler`)**—and optionally clean palettes/typography for diagnostic plots—so every session produces uniform, journal-grade figures.

## Plugging in `wapsyed/nature-news-and-views-style`
Drop any cloned CSS/Quarto templates, R `ggplot2` themes, or `.mplstyle` files from `https://github.com/wapsyed/nature-news-and-views-style` directly into this folder (e.g., `templates/viz_theme/nature-news-and-views-style/`) and reference them from your Stage 5 report compiler.

## Included Starter Defaults (Active Immediately)
- `nature_nv.mplstyle`: Colorblind-safe muted palette (Okabe-Ito / Nature-inspired), sans-serif typography, clean open axes (no top/right spines), 300 DPI raster + editable vector fonts (`pdf.fonttype: 42`).
- `theme_nv.R`: Matching `ggplot2` theme (`theme_nv()`) and discrete colorblind-safe palette (`nv_palette`) plus `save_nv_plot()` helper exporting both `.pdf` and 300 DPI `.png`.

## Non-Negotiable Rule ("No Cosmetic Distortion")
- Never hide outliers, truncate axes misleadingly, drop error bars/CI, or omit independent donor $n$ and source table citations for visual polish.
- Never redraw data charts with generative image tools; render exclusively from verified CSV/TSV tables.
