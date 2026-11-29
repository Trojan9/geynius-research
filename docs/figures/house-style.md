# Geynius Research figure house style

This is the one visual system for every figure we make: the overview schematic, data plots, supplementary figures and
slides. It is built from three sources: an analysis of the professor's reference paper (SpatialMETA, Nat Commun 2025,
see `reference-paper-analysis.md`), the Nature Portfolio figure specifications, and colour-blind-safety checks we ran
ourselves. The code version lives in `src/geynius_research/plotting/style.py`. **If this document and the code disagree,
fix one of them in the same PR.**

Sources:
- Reference paper: https://www.nature.com/articles/s41467-025-63915-z
- Nature research figure guide: https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/
- Nature final-submission guide (sizes, lettering): https://www.nature.com/nature/for-authors/final-submission
- Nature Communications submission guide (figures): https://www.nature.com/ncomms/submit/how-to-submit
- Okabe & Ito, *Color Universal Design* (2008), https://jfly.uni-koeln.de/color/ ; Wong, B. *Points of view: Color blindness*, Nat Methods 8, 441 (2011), https://doi.org/10.1038/nmeth.1618
- Paul Tol, *Colour schemes*, https://personal.sron.nl/~pault/
- Machado, Oliveira & Fernandes (2009) CVD simulation matrices, used in our check (§4.6)

---

## 1. Journal specifications (hard rules)

| Item | Rule | Source |
|---|---|---|
| Width | **Single column 89 mm, 1.5 column 120–136 mm, double column 183 mm** (Nature). Nature Communications gives **88 mm / 180 mm**. When the target is NComms, design at 88/180 mm, which also fits Nature. | Nature final submission; NComms guide |
| Max height | 247 mm (full Nature page depth), and leave room for the legend. In practice keep it at or below 170 mm for a figure with a legend on the same page. | Nature final submission |
| Font | **Arial** (Helvetica is equivalent), the same family in every figure. Use the Symbol font or Unicode for Greek letters. Use Courier only for sequences. | Both |
| Text size | **5–7 pt** for all text. **Panel letters 8 pt bold, lower-case, upright** (a, b, c). | Nature research figure guide |
| Case | Sentence case: only the first letter of a label is capitalised. Units go in parentheses: "Expression (log2 CPM)". Put a space between number and unit. Use a comma in numbers of 10,000 or more. | NComms guide |
| Lines | Minimum line weight 0.5 pt. **The NComms guide says the "thinnest lines … no smaller than one point".** For an NComms submission, set schematic strokes to 1 pt and axes to at least 0.75 pt (open item for Publication Standards). | NComms guide |
| Text in files | Text must stay editable: never outline it. Embed TrueType (Type 42): `pdf.fonttype = 42`. | Nature figure guide |
| Colour space | RGB. | Both |
| Raster images | At least 300 dpi, and 450 dpi or more for the best online proof. **We export at 600 dpi.** | Nature figure guide |
| Avoid | Background gridlines, drop shadows, patterns or hatching, 3-D bars, truncated histogram axes, text over busy images, **coloured text** (use a black label plus a keyline or swatch), red/green pairs, rainbow or jet maps. | Nature figure guide; NComms |
| Required | Axis lines with ticks, labelled axes with units, a colour-blind-accessible palette, scale bars rather than magnification factors (the bar length goes in the legend), and error bars with the statistical treatment stated in the legend. | Both |
| Legend text | A title sentence followed by a description per panel, **at most 350 words** (NComms). | NComms guide |

## 2. Typography

| Element | Size | Weight | Notes |
|---|---|---|---|
| Panel letter | 8 pt | Bold | Lower-case, top-left, outside the axes (`style.panel_label`), aligned on one grid line per row |
| Stage banner / section title (schematics) | 7 pt | Bold | Centred in a `#EDEEEF` banner |
| Axis labels, plot titles | 7 pt | Regular | Panel titles are bold only when they name a dataset or method |
| Tick labels, legend entries | 6 pt | Regular | |
| Dense annotation (m/z, gene labels, stats subtitles) | 5 pt | Regular | Never below 5 pt |
| Gene symbols | | *Italic* | Human upper-case (*CD8A*), mouse title-case (*Vxn*). Proteins are upright |
| Ink colour | `#222222` | | Text is always ink. Never colour text (the reference paper does, and we do not copy that) |

## 3. Layout and panel conventions

- **Grid first.** Draw a column grid before content: 2 columns for single width, 4–6 for double width. Use a 2 mm gutter
  between panels and a 1.5 mm inset inside banners. Panels in one row share top and bottom edges, and panel letters line up.
- **Reading order:** left→right, then top→bottom. The letter order follows the reading order and never skips.
- **One idea per row.** A row is one comparison (for example, the same metric across datasets).
- **Group related panels** with a light dashed rounded rectangle (0.5 pt, `#BDBDBD`) and a small rotated label tab on the
  left in a neutral grey with ink text. This is the SpatialMETA device, but without coloured text.
- **Legends:** frameless. Use **one shared legend per figure** when panels share a key (a bottom strip or right column),
  otherwise put the legend to the right of the plot. Use swatches with black text, never coloured labels.
- **Colourbars:** short (about 15 mm), horizontal under a spatial map or vertical to the right. Show only end ticks plus
  the midpoint for diverging maps. Use consistent wording: "Scaled expression", "Scaled intensity", "z-score".
- **Axes:** left and bottom spines only, outward ticks of 2.5 mm, no gridlines. A dashed reference line (0.5 pt,
  `#BDBDBD`) is allowed at meaningful values (0, 1, a threshold).
- **Embeddings (UMAP/t-SNE):** no box or ticks; use a short L-shaped arrow pair labelled UMAP1/UMAP2 at the bottom-left
  (from the reference paper, Fig 4b).
- **Spatial maps:** equal aspect, no axes, a scale bar on its own layer, tissue outline in a 0.5 pt grey dashed line.
- **Sorting:** sort categories by value (benchmarks: best at top or left) unless the order is inherently meaningful.
  Highlight our method by **bold tick text** (our method's name in bold), never by colour alone.

### Plot-type conventions

| Need | Chart | Notes |
|---|---|---|
| Distribution per group | Violin + box (quartile lines) or split violin for 2 modalities; points overlaid when n ≤ 50 | Do not use bar + error bar for distributions |
| Group comparison with test | Box/strip; bracket + **exact p or q value** (`P = 3.2 × 10⁻⁴`) | Name the test, sidedness, correction and n in the legend. Asterisks only if a key is given and space is tight |
| Benchmark across many metrics | **Funky heatmap** (scIB style): rows = methods sorted by overall score, grouped pill headers, bars for aggregate scores, circles for metrics (size = score, colour = rank) | `funkyheatmap` (R) / `funkyheatmappy`; https://github.com/funkyheatmap/funkyheatmap |
| Single metric across methods | Horizontal bar, sorted, value labels at the bar end | Bars start at 0, never truncated |
| Differential expression | Volcano or mirrored strip (up above, down below); top hits labelled with leader lines; non-significant in `#BDBDBD` | Give thresholds in the legend (|log2FC| > x, FDR < y) |
| Enrichment | Dot plot: x = score or gene ratio, size = set overlap, colour = −log10(FDR) on a sequential map | |
| Heatmap | Row-scaled z-score, diverging map, dendrogram optional | Use a sequential map if the values are not centred |
| Survival | Kaplan–Meier + number-at-risk table, log-rank P | |
| Model performance | ROC/PR with AUC and 95% CI in the legend; calibration plot | Show the diagonal reference at 0.5 pt dashed |

## 4. Colour

### 4.1 Categorical: 8 colours, fixed order (Okabe–Ito based)

Use these in this order. A group keeps its colour across **every** figure in the paper, so assign colours once in a
project-level mapping and reuse it.

| # | Name | Hex | Use notes |
|---|---|---|---|
| 1 | blue | `#0072B2` | Default first series; control; down-regulated |
| 2 | orange | `#E69F00` | Second series |
| 3 | green | `#009E73` | Third series |
| 4 | vermillion | `#D55E00` | Case; up-regulated; "our method" |
| 5 | sky | `#56B4E9` | Do not pair alone with blue in thin lines (ΔE 26 under normal vision; fine for fills) |
| 6 | purple (reddish) | `#CC79A7` | |
| 7 | yellow | `#F0E442` | **Fills only**: 1.3:1 contrast on white, never lines, points or text |
| 8 | charcoal | `#333333` | Replaces Okabe–Ito pure black for an "other/reference" series |

- **Two groups:** blue + vermillion (case/control, down/up). **Three:** blue, orange, green.
- **More than 8 categories:** do not add colours. Facet, merge into "other" (`#BDBDBD`), or use **hierarchical colour**:
  family = one hue from the table, members = tints or shades of that hue (§4.3). This is the reference paper's Endo/Imm/Mal/Stro trick.
- **Paul Tol alternative** (only if a journal or collaborator prefers it): *bright* `#4477AA #EE6677 #228833 #CCBB44
  #66CCEE #AA3377 #BBBBBB`. Do not mix it with Okabe–Ito in one paper.

### 4.2 Data-type (modality) colour code for schematics

Learned from the reference paper (teal = transcriptomics, orange = metabolomics, magenta = joint): **a data type keeps
its hue from Fig 1 through every plot.** In code this is `style.MODALITY`.

| Data type | Hue | 20% tint (fills) | 40% tint | 70% shade (outline/text-free accents) |
|---|---|---|---|---|
| Genomics / DNA / variants | `#0072B2` | `#CCE3F0` | `#99C7E0` | `#00507D` |
| Transcriptomics / RNA | `#009E73` | `#CCECE3` | `#99D8C7` | `#006F50` |
| Proteomics / metabolomics | `#E69F00` | `#FAECCC` | `#F5D999` | `#A16F00` |
| Imaging / histology / spatial | `#CC79A7` | `#F5E4ED` | `#EBC9DC` | `#8F5575` |
| Clinical / metadata / covariates | `#56B4E9` | `#DDF0FB` | `#BBE1F6` | `#3C7EA3` |
| Model output / integrated / joint | `#D55E00` | `#F7DFCC` | `#EEBF99` | `#954200` |

`style.tint(hex, 0.2)` produces the tints.

### 4.3 Neutrals (for the machinery, not the data)

| Role | Hex | Reference-paper equivalent |
|---|---|---|
| Ink (text, arrows, axes) | `#222222` | `#231F20` |
| Stage banner / table band | `#EDEEEF` | `#EDEEEF` |
| Tile background (mini-plots) | `#F7F7F7` | `#F8F9F9` |
| Model blocks (encoder/decoder, "process" boxes) | `#E3E4E6` | `#ECEDEC` gradient |
| Label pill (white bold text) | `#7A7A7A` | `#797979` |
| Rules, reference lines | `#E6E6E6` | |
| Not significant / other / background points | `#BDBDBD` | light grey |

### 4.4 Sequential maps

- **Default: `viridis`** (perceptually uniform, CVD-safe, prints in greyscale). Stops:
  `#440154 #472D7B #3B528B #2C728E #21918C #28AE80 #5EC962 #ADDC30 #FDE725`
- **Alternative: `cividis`** (optimised for deuteranopia), for heatmaps that must survive greyscale and CVD:
  `#00224E #1A386F #434E6C #61656F #7D7C78 #9B9476 #BCAE6C #DEC958 #FEE838`
- **Single-hue (one modality's intensity, e.g. enrichment −log10 FDR):** white → modality tint → hue → shade. For RNA:
  `#FFFFFF #CCECE3 #99D8C7 #009E73 #006F50`. Use a single-hue map when the colour must also say *which* data type.
- Never use jet, rainbow, `hsv` or red–green maps.

### 4.5 Diverging maps (centred data: z-scores, log fold change, correlation)

- **Default `geynius_div`** (blue–white–vermillion, the Okabe–Ito endpoints, registered in matplotlib):
  `#0072B2 #9ECAE9 #F7F7F7 #F4A582 #D55E00`
- **9-step alternative** (ColorBrewer RdBu, endorsed by Paul Tol as CVD-safe):
  `#2166AC #4393C3 #92C5DE #D1E5F0 #F7F7F7 #FDDBC7 #F4A582 #D6604D #B2182B`
- Always centre at the meaningful zero (`TwoSlopeNorm(vcenter=0)`) and use symmetric limits unless stated otherwise.
- Use **one** diverging map per figure. The reference paper mixes blue–red and purple–coral in the same panel, and we do not.
- Exception: a **two-modality contribution map** may use the two modality hues as endpoints (green–white–orange), as the
  reference paper did in Fig 3b.

### 4.6 Colour-blind validation (done 29 Nov 2026)

We simulated protanopia, deuteranopia and tritanopia (Machado 2009, severity 1.0), converted to CIELAB and found the
smallest pairwise ΔE76 in each palette (ΔE ≥ about 15 counts as clearly distinct; below 10 is risky):

| Palette | Normal | Protan | Deutan | Tritan |
|---|---|---|---|---|
| Okabe–Ito + `#7F7F7F` (previous code) | 26.4 | 17.9 | **9.7** (green vs grey) | 16.1 |
| **Okabe–Ito + `#333333` (adopted)** | 26.4 | 20.7 | **17.0** | 16.1 |
| Okabe–Ito + pure black | 26.4 | 20.7 | 17.0 | 16.1 |
| Paul Tol bright (7) | 32.8 | 16.6 | 19.1 | 13.1 |
| Reference paper modality colours (ST/SM/joint/batch) | 45.8 | 23.5 | 13.2 | 29.3 |

Result: `style.py` was changed from grey `#7F7F7F` to charcoal `#333333`. Mid-grey stays reserved for
"not significant / other", never as a category next to green. Before submission, every final figure also gets a
visual check in **Color Oracle** (https://colororacle.org, free) or Coblis.

## 5. Overview schematic (Fig 1) recipe

The goal is a Fig 1 that does what SpatialMETA's does: the reader can follow the whole study in about 30 seconds, and
every later figure looks like a zoom into one of its boxes.

### 5.1 Storyboard (do this on paper first)
1. Write the pipeline as **4–6 numbered stages**, each a noun phrase: *1. Data, 2. Preprocessing/QC, 3. Model,
   4. Validation, 5. Biological insight*.
2. Decide which stage is the **novel contribution**. It gets the biggest area (about 50–65% of the figure, like
   SpatialMETA's model panel d).
3. List every data type and assign its hue from §4.2. **Nothing else gets a hue.**
4. List the result figures (Figs 2–5) and make one thumbnail per analysis for the "capabilities strip".

### 5.2 Layout template (double column, 180–183 mm x 120–150 mm)
```
+-------------------------+---------------------------------------------+
| a  1. Data              | c  3. Model  (largest panel: the novelty)   |
| b  2. Preprocessing     |    inputs -> blocks -> latent -> outputs     |
+-------------------------+---------------------------------------------+
| d  4. Analyses  — strip of 5-8 equal square mini-tiles (#F7F7F7)      |
+-----------------------------------------------------------------------+
| e  (optional) scenario x capability table, or validation cohorts      |
+-----------------------------------------------------------------------+
```

### 5.3 Building blocks
- **Stage banner:** a full-width rectangle of the column, `#EDEEEF`, about 5 mm tall, no stroke, bold 7 pt ink title
  "1. Alignment" style. **Number the stages so arrows between stages are not needed.**
- **Data icons from the data's own shapes:** tissue slides as skewed parallelograms (30° shear, 0.5 pt dashed inner border);
  spot lattices or cells as circle or hexagon grids in the modality tint; matrices as small 5 x 8 heatmap grids (stack
  three offset copies to mean "n samples"); sequencing reads as short horizontal bars; a cohort as a row of person
  icons. Prefer these to clip-art.
- **Model blocks:** neutral `#E3E4E6` shapes. **Trapezoids** for encoder/decoder (narrowing = compression), rounded
  rectangles for generic steps, a capsule for the latent (μ, σ), and **segmented vertical vectors** (4–5 cells, tint→hue
  ramp) for embeddings, coloured by data type.
- **Arrows:** 0.75–1 pt ink, small filled triangular heads, orthogonal routing (horizontal or vertical, no diagonal
  spaghetti). **Solid = main flow; dashed = optional or auxiliary path** (e.g. covariate injection, auxiliary loss). Use "+"
  or "⊕" glyphs for concatenation.
- **Outputs:** mini distribution sketches or loss symbols (ℒ with sub/superscripts) as real text, not images.
- **Inline key:** one small frameless key for the symbols used (embedding swatches, arrow types) placed where they are
  used, with no shadow (Nature: no drop shadows).
- **Pills:** `#7A7A7A` rounded rectangles with white bold 6 pt text for operation names ("KNN", "Rotation + translation").
- **Capabilities strip:** equal square tiles on `#F7F7F7`, a bold 6 pt title above each, and a **simplified real plot** from
  our own results inside (regenerated from the actual data at thumbnail size, with axes stripped). Each tile
  foreshadows a later figure panel.
- **White space:** at least 2 mm between blocks, 1.5 mm padding inside banners, nothing touching a panel edge. Line widths
  should all look the same when the figure is viewed at 100%.
- **Colour budget:** greys plus the data-type hues plus at most one accent (vermillion) for "our model/output".

### 5.4 Tools (free / open, no BioRender)

| Purpose | Tool | Licence / cost | Notes |
|---|---|---|---|
| Final assembly, schematics | **Inkscape 1.3+** (https://inkscape.org) | GPL, free | Native SVG; exports PDF with embedded fonts; set the document to 183 x N mm and use a grid. **Primary tool** |
| Collaborative drafting | **Figma** (https://figma.com) | Free tier (proprietary) | Good for storyboarding with the team; export SVG and finish in Inkscape |
| Flowchart-style diagrams | diagrams.net / draw.io (https://www.drawio.com) | Apache 2.0 | Quick pipeline boxes; export SVG |
| Icons: biology | **Bioicons** (https://bioicons.com) | Per icon: CC0, CC-BY, CC-BY-SA, MIT (check each) | SVG; the licence is listed per icon |
| Icons: neuroscience/lab | **SciDraw** (https://scidraw.io) | CC-BY 4.0 (most) | Credit the author |
| Icons: medical/anatomy | **Servier Medical Art** (https://smart.servier.com) | **CC-BY 4.0** | Credit "Servier Medical Art, CC BY 4.0" |
| Icons: pathways/molecules | Reactome Icon Library (https://reactome.org/icon-lib) | CC-BY 4.0 | |
| Icons: public domain | NIH BioArt (https://bioart.niaid.nih.gov) | Mostly public domain | Check each record |
| Organism silhouettes | PhyloPic (https://www.phylopic.org) | Per image (CC0 / CC-BY) | |
| Generic UI-type icons | Health Icons (https://healthicons.org) | CC0 | |
| Data panels | matplotlib via `geynius_research.plotting.style` | — | Export SVG/PDF and place in Inkscape **as linked or imported vector**, never as a screenshot |
| CVD check | Color Oracle (https://colororacle.org) | Free | Run on every final figure |

**Attribution:** keep a per-figure `ATTRIBUTION.md` (icon, source URL, licence, author). CC-BY credits go in the figure
legend or the Acknowledgements ("Icons adapted from Servier Medical Art (CC BY 4.0) and Bioicons (…)"). Recolour icons to
our palette. Remove their gradients and shadows.

### 5.5 Step-by-step build
1. Create a 183 mm (or 180 mm) Inkscape page, a 6-column grid and a 2 mm gutter. Add layers named `banners`, `icons`,
   `arrows`, `text`, `plots`.
2. Place the stage banners and panel letters (8 pt bold) first. This fixes the skeleton.
3. Generate the thumbnail plots with `style.apply()` at their final size (for example 25 x 25 mm) and `style.save()`, then import the SVGs.
4. Draw the data icons and model blocks from §5.3, using only palette hexes. Load `docs/figures/geynius.gpl` (Inkscape
   palette, to be generated from `style.py`) to avoid typing them.
5. Route arrows last, keeping them orthogonal and solid or dashed by meaning.
6. Check: all text 5–7 pt, all text editable, no coloured text, no shadows, CVD simulation passes, figure fits the column
   width at 100%.
7. Export `fig1.pdf` (Save as PDF, embed fonts, no text-to-path), `fig1.svg` (plain SVG) and `fig1.tiff` and `fig1.png`
   at 600 dpi (Export PNG, then convert to TIFF with LZW). Keep the `.svg` source in `manuscript_assets/`.

## 6. Statistics annotation

- Give **exact** P/q values on the panel when space allows (`P = 0.003`, `q = 7.1 × 10⁻⁸`). Use `P < 1 × 10⁻¹⁶` below machine
  precision. Use a capital italic *P*.
- The legend must state: the test, one- or two-sided, the multiple-testing correction, n and what n is (spots, samples,
  patients), and what the centre and error elements are (median, IQR, whiskers = 1.5 x IQR; mean ± s.d.; 95% CI).
- Show individual data points when n is small, and do not truncate axes on bar charts.
- When a panel shows a filter (|log2FC| > 0.25, FDR < 0.05), the threshold goes in the legend and the filtered-out points
  are drawn in `#BDBDBD`.
- **Every quantitative panel has source data** (`style.save(..., data=df)` writes `<name>_source_data.csv`), as Nature
  Portfolio requires and the reference paper does.

## 7. Export

| Output | Format | Settings |
|---|---|---|
| Vector (submission + editing) | **PDF** and **SVG** | `pdf.fonttype = 42`, `svg.fonttype = "none"` (text stays text) |
| Raster (fallback, photos, slides) | **TIFF (LZW) + PNG at 600 dpi** | RGB |
| Source data | CSV per figure | Next to the image in `results/figures/` |
| Metadata | JSON (`meta=`) | Git commit, seed, data accession, date |

Name files `fig{N}{panel}_{short_slug}` (e.g. `fig2b_benchmark_heatmap.pdf`) and assemble them into `fig2.pdf` in Inkscape.
Supplementary figures follow the same style with the prefix `supfig`.

## 8. Checklist before a figure leaves the lab

- [ ] Width 89/183 mm (or 88/180 for NComms) at 100%. Height ≤ 247 mm
- [ ] Arial throughout, 5–7 pt text, 8 pt bold lower-case panel letters
- [ ] Only palette hexes. Each data type keeps its hue. ≤ 8 categorical colours
- [ ] No coloured text, no shadows, no gridlines, no 3-D, no rainbow
- [ ] CVD simulation checked (Color Oracle)
- [ ] Axes labelled with units. Statistics stated (test, n, correction, error definition)
- [ ] Text editable in the PDF (select text in Acrobat or Inkscape)
- [ ] Source data CSV and icon attributions saved
- [ ] Legend ≤ 350 words, with a title sentence first
