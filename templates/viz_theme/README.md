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

## Physical Dimensions
Design every figure at its final printed size, so the export needs no scaling. These house defaults follow common Nature-family limits; check the target journal before submission.

| Layout | Width | Max height |
|---|---|---|
| Single column | 89 mm (3.5 in) | 247 mm |
| 1.5 column | 120–136 mm | 247 mm |
| Double column | 183 mm (7.2 in) | 247 mm |

- Text is 5–9.5 pt at final size (the style uses 8.5–9.5 pt). Lines are at least 0.5 pt, and marks stay distinguishable at that size.
- In matplotlib, set `figsize` in inches from these widths (mm / 25.4). Do not rely on `savefig.bbox: tight` to fit a figure to a column: tight cropping changes the physical width. In R, pass `width`/`height` with `units = "mm"`.

## Uncertainty: Say Which One
Every error bar, band or interval states its definition and the independent $n$ in the legend. Compute it over biological units (donors or samples), never over cells. Show only one definition per panel.

| Term | Definition | Use for |
|---|---|---|
| SD | Spread of the donor values around their mean | Describing variability between donors |
| SE (SEM) | SD / √n, the precision of the estimated mean | Rarely. Prefer a CI, and never use SE to make a spread look tight |
| 95% CI | Interval from the fitted model, stating the method (t, Wald, profile likelihood, bootstrap with B) | Effect sizes, log fold changes, meta-analytic and forest-plot estimates |

An FDR or BH-adjusted p-value is not an interval. If a panel shows point estimates only, say "no interval shown" and cite the table that holds the test statistics (the `uncertainty` field of `figure_manifest.json`).

## Selective Rasterization
Rasterize only the dense data layer. Axes, ticks, labels, legends, annotations and threshold lines stay editable vector.

- **Rasterize** dense scatter or point layers: scRNA UMAP/t-SNE, scATAC LSI/UMAP embeddings, volcano plots and Manhattan plots. Treat a layer as dense from about 5,000 marks, or when it makes the vector file unwieldy. In matplotlib use `ax.scatter(..., rasterized=True)` (or `ax.set_rasterization_zorder`) and export with `savefig(..., dpi=300)`. In R, `ggrastr::geom_point_rast(raster.dpi = 300)` works where the package is already in the pinned environment. Do not install packages for this.
- **Keep fully vector**: donor-level boxplots, strip/dot plots and forest plots. Every donor point and interval stays an individual vector mark.
- Embedded raster layers use 300 DPI at final size. Rasterization never thins, subsamples or hides points.

## Colour
Use the colorblind-safe palettes here (`nature_nv.mplstyle` cycle, `nv_palette` in R; Okabe-Ito based). Never encode a contrast with red versus green alone. Use a sequential palette for magnitudes and a diverging palette centred on zero for signed effects.

## Export Checks (before `final_handoff/`)
1. Each figure is exported as a vector file (`.pdf`/`.svg`) and a `.png` at 300 DPI, at most 7.2 in (183 mm) wide. Check the PNG resolution with `python3 -c "import sys; sys.path.insert(0,'scripts'); import visual_gate; print(visual_gate.png_dpi(__import__('pathlib').Path('<file>.png')))"`.
2. The PDF has embedded TrueType text (`pdf.fonttype: 42`). `pdffonts <file>.pdf` lists no Type 3 fonts.
3. The physical width matches the chosen column width.
4. Outliers, intervals, independent donor $n$ and the source table are all visible or cited.
5. The figure is listed in `final_handoff/figures/figure_manifest.json` with hashes of its source tables, plotting script and outputs. Every value comes from run files. State the donors behind each panel from the model outputs (fitted donors per cell type), never the cohort size alone.
6. Render every report PDF (`pdftoppm -png -r 100`) and look at the pages. Release still waits on the visual gate (`scripts/visual_gate.py`): `visual_inspection` stays `PENDING` until a receipt binds a `PASS` to those exact page hashes.
