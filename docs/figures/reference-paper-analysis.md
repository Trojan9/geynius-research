# Reference paper analysis: SpatialMETA (Nature Communications, 2025)

The professor sent this paper as a model of good pipeline and overview figures. This document records what the paper
contains and takes its four main figures apart one by one, so that `house-style.md` can borrow what works.

- **Article page:** https://www.nature.com/articles/s41467-025-63915-z
- **PDF:** https://www.nature.com/articles/s41467-025-63915-z.pdf
- **Full-size figures** (all 4 were downloaded and inspected at about 2000 px wide):
  - Fig. 1: https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41467-025-63915-z/MediaObjects/41467_2025_63915_Fig1_HTML.png
  - Fig. 2: same URL ending `Fig2_HTML.png` (1964 x 2499 px)
  - Fig. 3: same URL ending `Fig3_HTML.png` (1999 x 2119 px)
  - Fig. 4: same URL ending `Fig4_HTML.png` (1999 x 1554 px)
  - Figure pages: https://www.nature.com/articles/s41467-025-63915-z/figures/1 (through /4)
- Accessed 29 Nov 2026. Hex colours were measured by sampling pixels and median-cut quantising the web PNGs (40
  colours per figure). JPEG/PNG resampling shifts colours slightly, so treat every hex value as **approximate (±3 per channel)**.

---

## 1. Bibliographic record

| Field | Value |
|---|---|
| Title | *Integrating cross-sample and cross-modal data for spatial transcriptomics and metabolomics with SpatialMETA* |
| Journal | Nature Communications **16**, 8855 (2025) |
| DOI | 10.1038/s41467-025-63915-z |
| Published | 6 October 2025 (open access, CC BY) |
| Authors | Ruonan Tian, Ziwei Xue, Yiru Chen, Yicheng Qi, Jian Zhang, Jie Yuan, Dengfeng Ruan, Junxin Lin, Jia Liu, Di Wang, Youqiong Ye, Wanlu Liu (corresponding) |
| Lab | Wanlu Liu Lab (Zhejiang University / ZJU-UoE Institute). GitHub org `WanluLiuLab` |
| Subjects | Computational models; Data integration; Machine learning |
| Competing interests | W.L., R.T. and Z.X. filed a Chinese patent on the SpatialMETA algorithm (application 2025110969999) |

## 2. Topic in one paragraph

Spatial transcriptomics (ST, here 10x Visium) and spatial metabolomics (SM, MALDI or DESI mass-spectrometry
imaging) are measured on the same or adjacent tissue sections. Combining them is hard for three reasons. Gene counts
and metabolite intensities follow different distributions. The two sections differ in shape, orientation and spot
resolution. And when several samples are combined, batch effects appear. **SpatialMETA** is a conditional variational
autoencoder (CVAE) framework with four modules: **alignment → reassignment → integration (vertical = across
modalities, horizontal = across samples) → analysis**. It is benchmarked against 13+ tools and applied to clear-cell
renal cell carcinoma (ccRCC), glioblastoma (GBM) and mouse brain, where it finds immune spatial clusters that have
distinct metabolic features.

## 3. Methods (summary)

- **Alignment:** rotation, translation and non-linear distortion, with optional LDDMM (diffeomorphic mapping) of the SM spot
  coordinates onto the ST spots or the H&E histology image. It is optimised by gradient descent, adapted from STalign,
  and rasterises spots to images.
- **Reassignment:** k-nearest-neighbours (default k = 3) averages SM spots onto ST coordinates, giving one shared
  resolution. In the ccRCC Y7_T sample, 10,145 SM spots become 2,018. The direction can be reversed for high-resolution ST.
- **SVF selection:** spatially variable genes/metabolites (SVGs/SVMs) are found with Moran's I (Squidpy). Features
  biased to one batch are filtered out, and each feature must be shared by at least `min_samples` = 2 samples.
- **Integration model:** separate batch-invariant ST and SM encoders produce embeddings that are concatenated and
  passed through a linear projection to a joint embedding (μ, σ). Batch-variant decoders reconstruct the gene expression
  matrix (GEM) with a **ZINB** loss and the metabolite intensity matrix (MIM) with a **Gaussian NLL** loss. Extra
  reconstruction losses from the ST-only and SM-only embeddings (L^cor) keep the single-modality embeddings close to
  the joint one. The **angular similarity** between the single-modality and joint embeddings gives each modality's
  "contribution", which makes the model interpretable. Batch labels are injected only at decoding, and an **MMD loss**
  aligns joint embeddings across samples.
- **Benchmark metrics:** PCC, cosine similarity (reconstruction); CHAOS, PAS (spatial continuity); Moran's I, Geary's C,
  specificity, logistic and mutual-information scores (marker score); ARI, NMI, isolated-label silhouette, cLISI, cell-type ASW
  (bio-conservation); batch ASW, graph iLISI, PCR batch (batch correction); time, memory (scalability). Most of these come from the scIB framework.
- **Downstream:** Leiden clustering (`scanpy.tl.leiden` defaults), Wilcoxon DE, HMDB m/z annotation (adducts with a ppm
  tolerance), hypergeometric metabolite-set enrichment, GO enrichment, and a Plotly Dash interactive viewer
  (lasso/box select, trajectories of interest, regions of interest).
- **Compared tools:** scVI, scANVI, totalVI, scPoli, spaVAE, spaMultiVAE, SpatialGLUE, MISO, Seurat RPCA/CCA/BNN,
  StabMap, PCA.

## 4. Datasets

| Dataset | Tissue | ST platform | SM platform | Source |
|---|---|---|---|---|
| ccRCC (Y7_T, R29_T, R114_T, S15_T, X49_T, Y27_T) | Human kidney tumour | 10x Visium | MALDI-MSI | Zenodo 14986870 (also with scRNA-seq) |
| GBM (248_T) | Human glioblastoma | 10x Visium | MALDI-MSI | Dryad doi:10.5061/dryad.h70rxwdmj |
| Mouse brain (m3_FMP) | Mouse brain | 10x Visium | DESI/MALDI | Mendeley doi:10.17632/w7nw4km7xd.1 |
| Processed outputs | — | — | — | Zenodo 12528191 |

All data are re-used from earlier publications. Per-dataset details are in Supplementary Data 2.

## 5. Structure of the paper

- **Abstract**, **Introduction**
- **Results** (5 subsections): SpatialMETA model architecture · Alignment and reassignment of ST and SM data ·
  Vertical integration of ST and SM data and benchmark analysis · Comprehensive downstream analyses ·
  Simultaneous vertical and horizontal integration and benchmark analysis
- **Discussion**
- **Methods** (11 subsections, 15 sub-subsections): Datasets and preprocessing · Overview of SpatialMETA ·
  Alignment between ST and SM · Reassignment between ST and SM · Vertical and horizontal integration among ST and SM
  (Encoding; Vertical integration; Latent embeddings for each modality; Decoding for joint embedding; Batch embeddings;
  Decoding for ST and SM embedding; ST and SM contribution calculation; ST and SM decoder outputs; Total loss function) ·
  Horizontal integration for SM data · Benchmark metrics calculation (PCC; Cosine similarity; Specificity score;
  Logistic score; Mutual information score; Batch correction) · Extensive analysis and visualization ·
  Calculation of spatially variable genes and metabolites · Annotation of spatial clusters · Reporting summary
- **Data availability**: "The combined ST and SM data, along with the scRNA-seq data for ccRCC processed in this study,
  have been deposited in the Zenodo database under accession code (https://zenodo.org/records/14986870). The combined ST
  and SM data for GBM are available in the Dryad database … (https://doi.org/10.5061/dryad.h70rxwdmj), and the combined
  ST and SM data for the mouse brain are available at Mendeley Data … (https://doi.org/10.17632/w7nw4km7xd.1). The
  processed datasets generated by SpatialMETA are available at Zenodo … (https://zenodo.org/records/12528191). Source
  data for all Figures and Supplementary Figures are provided with this paper."
- **Code availability**: "…deposited in Github at https://github.com/WanluLiuLab/SpatialMETA, under BSD 3-Clause
  License… documentation available at https://spatialmeta.readthedocs.io/en/latest/. The specific version of the code
  associated with this publication is archived in Zenodo … https://doi.org/10.5281/zenodo.16750012."
  This is the pattern to copy: **GitHub + licence + docs + a versioned Zenodo DOI**.
- **Display items:** **4 main figures**, **0 tables**, and about **11 Supplementary Figures**. The highest number cited in
  the text is Supplementary Fig. 11, and they cover benchmarks, alignment and reassignment examples, metabolite
  annotation and the like. There are also Supplementary Data 1–2 (XLSX), a Reporting Summary, a Transparent Peer Review
  file and a Source Data ZIP covering every figure.
- **Lesson:** a methods paper can be told in **four** dense figures: (1) overview, (2) benchmark plus case studies,
  (3) biology and interpretability, (4) multi-sample extension. Everything else goes to the supplement.

---

## 6. Figure-by-figure analysis

### Global observations (all four figures)

| Property | Observation |
|---|---|
| Width | All four are full-width (double column, about 180–183 mm). The pixel aspect ratios are 1.30 (Fig 1), 0.79 (Fig 2), 0.94 (Fig 3) and 1.29 (Fig 4), so Fig 2 uses close to the full page depth. |
| Font | A neo-grotesque sans (**Arial/Helvetica**) throughout. Bold for section banners, method names and panel titles; regular for everything else; *italic* for gene symbols (*CD8A*, *CYP2J2*) and for "Gaussian distribution" annotations. |
| Text colour | Rich black **#231F20**, not pure #000000. This is Adobe Illustrator's default "registration black" and shows that the figures were assembled in Illustrator. |
| Panel letters | Bold, lower-case, upright, top-left, outside the panel content (a, b, c…). If the 2000 px images are scaled to 183 mm, the letters come out around **14–16 pt**, roughly twice Nature's 8 pt guideline. Our house style keeps 8 pt and gets emphasis from white space instead. |
| Text sizes (estimated at 183 mm) | Section banners about 8–9 pt bold; axis and tick labels about 6–7 pt; dense labels (legends, m/z values) about 5 pt. |
| Background | White everywhere. Light-grey bands are used **only** for structure (section banners, alternating table rows), never behind data. |
| Section banners | Full-width light-grey bars (**#EDEEEF**) with centred bold titles ("1. Alignment", "ccRCC (Y7_T)"). This is the single most recognisable device in the paper. |
| Grouping | Dashed rounded rectangles group panels (Fig 2: teal dashed = "Reconstruction", orange/blue dashed = "Continuity & Markerscore"), with a **rotated coloured tab** on the left edge as the group label. |
| Modality colour code | **ST = teal/green, SM = orange/peach, joint = magenta/pink, batch = lilac.** This is consistent from schematic to bar charts to violins. It is the main reason the paper reads as one system. |
| Axes | Left and bottom spines only, no gridlines, outward ticks. Bar charts sometimes add faint dashed reference lines. |
| Legends | Frameless, placed right of the plot or in a **shared legend strip at the bottom of the figure** (Fig 2). Colourbars are short, horizontal under spatial maps or vertical to the right, labelled "Scaled expression" or "Scaled intensity" with only the min and max ticks. |
| Statistics | Written as text over the panel ("log2 FC = 1.79; FDR = 7.09e-08"). Tests are named in the caption (Wilcoxon with adjusted p; hypergeometric). Thresholds are given in the caption (log2FC > 0.25, FDR < 0.05). No asterisks, no error bars. Benchmark scores are shown as bubble/bar matrices. "Source data are provided as a Source Data file" is stated for every quantitative panel. |

### Measured palette (approximate)

| Role | Hex (sampled) | Where |
|---|---|---|
| Text / line black | `#231F20` | all text, arrows, axes |
| Banner grey | `#EDEEEF` | section banners, table bands, alternate rows |
| Panel tile grey | `#F8F9F9` / `#F6F6F6` | background tiles of the Fig 1e mini-plots, Fig 4a boxes |
| Label pill grey | `#797979` | "Rotation+Translation+Distortion", "KNN" pills (white bold text) |
| Encoder/decoder trapezoid | `#ECEDEC` → white gradient | Fig 1d network blocks |
| ST spot (schematic tint) | `#96D0CD` / `#94D4CF` | Fig 1a–c spots, SVG bars |
| ST (data, saturated) | `#25A498` / `#24AC9C` | ST bars and violins (Figs 2–3) |
| ST embedding | `#3FABBB` | Fig 1d embedding vector |
| SM spot (schematic tint) | `#F7D3A1` / `#E9CD89` | Fig 1a–c spots, SVM bars |
| SM (data) | `#E5AA74` / `#E6AB7B` | SM bars and violins |
| SM embedding | `#DCB45A` | Fig 1d |
| Joint embedding | `#AF4D95` | Fig 1d magenta vector |
| Batch embedding | `#C2C6E2` | Fig 1d lilac vector |
| Highlight / KNN target | `#B95771` | Fig 1b selected spot, red dashed circles |
| "Same resolution" annotation | about `#1F5AA6` | Fig 1b blue bracket text |
| Histology (H&E-like) | `#826695` purple | Fig 1a stylised tissue |
| Benchmark group headers | Overall about `#8E6A93`, Reconstruction `#408C71`, Continuity `#DB5E4C`, Marker score about `#4F9AD6`, Bio conservation `#C3478C`, Scalability `#6A6C6E` | Figs 2b and 4d pill headers |
| Tool colours (Fig 2) | SpatialMETA `#797294`, totalVI `#874765`, spaMultiVAE `#1691A6` | bar charts |
| Diverging (expression) | blue `#3369A0` → white → dark red | "Scaled expression" maps (RdBu-like) |
| Diverging (metabolite) | deep purple `#504A8D` → white → coral `#E58458` | "Scaled intensity" maps |

**CVD check of their modality colours** (Machado 2009 simulation, CIE76 ΔE; see `house-style.md` §4): ST teal versus
joint magenta drops to **ΔE ≈ 13 under deuteranopia**, which is marginal. The teal/orange ST/SM pair stays well
separated. Their 30+ colour Leiden legends (Fig 2 bottom, Fig 4b) are **not** colour-blind-safe, which is a weakness we
should not copy.

---

### Fig. 1: Schematic of the integrated ST + SM analysis with SpatialMETA (the model overview)

**Caption gist:** (a) alignment, (b) reassignment by KNN, (c) SVF identification, (d) CVAE vertical/horizontal integration,
(e) downstream analysis capabilities, (f) table of supported scenarios.

**Layout (double column, about 183 x 140 mm):**
```
+------------------------+-----------------------------------------------+
| a  1. Alignment        | d  3.2 Vertical and horizontal Integration    |
| b  2. Reassignment     |   (matrices -> encoders -> embeddings ->      |
| c  3.1 SVFs calculation|    decoders -> distributions -> losses)       |
+------------------------+-----------------------------------------------+
| e  4. Analysis  (8 equal mini-tiles in one row)                         |
+-------------------------------------------------------------------------+
| f  scenario x capability check-mark table                               |
+-------------------------------------------------------------------------+
```
- The left column (about 35% of the width) stacks the three preprocessing steps. The right column (about 65%) gives the model
  the most room. The rows below run the full width.
- **Numbered stage banners** ("1.", "2.", "3.1", "3.2", "4.") turn the figure into a pipeline that reads top-left to bottom
  without any big arrows between stages. Numbering does the work that arrows would otherwise do.

**How the schematic is built:**
1. **Icons are made from the data itself, not clip-art.** Tissue sections are drawn as tilted parallelogram "slides" in
   faux 3-D (about 30° skew, a dashed inner border, a thin drop edge). Spots are hexagon or circle lattices in the modality
   colour. The histology is a stylised purple H&E blob. Matrices are small heatmap grids (warm YlOrBr for metabolites,
   Blues for genes), drawn as three stacked offset copies so they read as "many samples".
2. **The neural network** is drawn as grey gradient **trapezoids** (wide→narrow for the encoder, narrow→wide for the decoder)
   with the label inside in bold. Embeddings are **vertical segmented vectors** (4–5 cells, light-to-dark ramp of the
   modality colour). Rounded capsules hold the "μ / σ" latent.
3. **Flow arrows** are thin (about 0.5 pt) black lines with small filled heads. **Solid = main data flow; dashed = auxiliary
   or optional path** (batch injection, L^cor branches). "+" signs mark concatenation or addition.
4. **Outputs** are drawn as mini distribution sketches (Gaussian, ZINB) with axis stubs and an italic grey label, then a
   reconstructed matrix, then the loss symbol in script **ℒ** with sub/superscripts. The faded copies (grey text, lighter
   fill) mean "auxiliary loss".
5. **An inline legend** sits in a white rounded box with a soft shadow, showing the four embedding swatches (Batch / ST / SM /
   Joint emb.). It sits inside the panel, near where the swatches are used.
6. **Panel e** is a "capabilities strip" of 8 identical square tiles (`#F8F9F9`), each a cartoon of a real output
   (UMAP-like scatter, volcano, MS spectrum to database, clustered heatmap, trajectory, ROI, split violins, network). Each
   has a bold title above. These thumbnails are simplified versions of plots that appear later in the paper, which
   promises the reader what is coming.
7. **Panel f** is a "feature matrix" table with check marks, alternating `#EDEEEF` row bands, bold row headers and two-line
   column headers. It answers "which scenario supports what" without any prose.
8. **Typography:** about 8–9 pt bold banners, 6–7 pt labels, subscripts for Spot₁…Spotₙ, rotated axis titles for matrices.
9. **White space:** generous internal padding inside each banner block. Elements align to a clear 2-column grid. Nothing
   touches a panel edge.
10. **Colour coding:** every object belonging to a modality carries its hue (teal ST, peach SM). Neutral machinery is grey,
    joint is magenta, batch is lilac. There are no decorative colours.

**Weak points to avoid:** a typo ("Maker feature", "clustring") survived into the table; the coloured text in the
mini-tiles goes against Nature's "avoid coloured text" advice; the panel letters are oversized.

### Fig. 2: Benchmarking and application of vertical integration

**Panels (14: a–n):**
- **a** is a small faux-3-D schematic: two tissue slides (ST green, SM orange) merging into a middle slide with arrows
  labelled "Vertical integration". It **reuses the Fig 1 slide icon**.
- **b** is a **funky-heatmap / scIB-style benchmark table**. Rows are tools (sorted by overall score), columns are metrics
  grouped under coloured **pill headers** (Overall, Reconstruction, Continuity, Marker score, Bio conservation,
  Scalability). Aggregate scores are horizontal **bars** inside cells. Individual metrics are **circles** whose size
  encodes the score (0–100%) and whose colour encodes rank (one sequential ramp per group: purple, red, blue, green,
  magenta, grey). Grey and white row bands alternate. Metric names are rotated 45° at the bottom. On the right are a
  "Ranking" legend (6 stacked ramps, 9 → 1) and a "Score" size legend.
- **c–e** form a 3 dataset x 2 state grid (Original/Denoised, shown as rotated grey row tabs) x (gene map | metabolite
  map | bar chart). Spatial maps have short horizontal colourbars underneath. The bar charts compare 3 tools on PCC and
  cosine similarity, with method names rotated 45°.
- **f–h** are small multiples: 8 tools x 3 datasets of Leiden cluster maps, with the tool name in bold and the cluster
  range (C0–C21) underneath.
- **i–k** are bar charts of 1-CHAOS and 1-PAS (higher is better, which is why they are inverted) sorted descending.
  Bars are coloured by tool.
- **l–n** are **stacked bars** (ST green bottom, SM orange top) for Geary's C and Moran's I. The winning tool's name is
  bold on the x axis.
- **Bottom legend strip:** three boxed legends (Tools; Leiden C0–C31; SpatialMETA spot annotation), so every panel
  shares one key.
- **Grouping:** a dashed green box labelled with a rotated "Reconstruction" tab, and a dashed orange box labelled with a
  rotated "Continuity & Markerscore" tab.
- **Statistics:** metric values are shown directly; there are no significance tests. Benchmark source data are provided.

### Fig. 3: ST/SM contributions and immune-enriched spatial clusters

- **a, c** are **split violins** (ST teal left half, SM orange right half) per Leiden cluster, with dashed quartile lines
  and a frameless legend at the top-left. In (a) the x-tick labels are coloured by cluster (Endo blue, Imm purple, Mal
  green, Stro orange).
- **b, d** are spatial maps of ST/SM contribution on a **teal–white–orange diverging map** that matches the modality
  colours, with **dashed cluster outlines** coloured to match Fig 2f (black dashed for the cortex in d).
- **e** is an H&E background with immune subclusters overlaid as large dots (5 purples/blues) and a red dotted outline
  around Imm_4. The legend is a single row underneath.
- **f** is a **strip/jitter "Manhattan-style" DE plot**: genes plotted upward, metabolites mirrored downward (labelled
  inside the plot), the top hits labelled with leader lines, and non-significant points in light grey.
- **g** is a 2 x 2 spatial grid (2 marker genes in a blue–red map; 2 metabolites in a purple–coral map). Each panel has
  a **stats subtitle** ("log2 FC = 1.79; FDR = 7.09e-08") and a vertical colourbar labelled "Scaled expression" or
  "Scaled intensity".
- **h** is a **lollipop/dot plot** of GO terms: x = combined score, dot colour = log10(1/FDR) on a lilac ramp, dot
  size = % genes in set.
- **i** is a horizontal **bar plot** of metabolite-set enrichment, coloured by log10(1/p). Non-significant bars are grey.
- **Statistics:** the test is named in the caption (Wilcoxon, adjusted; hypergeometric, with and without adjustment),
  thresholds are in the caption, and exact FDR values are printed on the panels.

### Fig. 4: Multi-sample (vertical + horizontal) integration of 5 ccRCC samples

- **a** is a schematic in three light-grey tiles: stacked slides for Sample 1…n with a "Vertical and horizontal
  integration" double arrow. The SM and ST modality scatter clouds are coloured by sample (orange shades for SM, green
  shades for ST), labelled "Batch effect", then grey down-arrows lead to the integrated result with **dashed cluster
  hulls C1–C4**. Batch effect is shown as several shades of one modality colour, which is a neat trick.
- **b** shows two UMAPs (coloured by sample, coloured by annotated cluster) with **short L-shaped axis arrows** (UMAP1/UMAP2)
  instead of full axes, and legends in 1–2 columns to the right. Cluster families share a hue (Endo blues, Stro
  oranges/reds, Mal greens, Imm purples): **hierarchical colour = cell-type family → hue, subcluster → lightness**.
- **c** is a network: node size = spot count, node colour = cluster, edge width = reciprocal spatial distance, top 4 edges kept.
- **d** is a larger benchmark funky-heatmap (as in Fig 2b) that adds "Batch correction" and cross-sample scores.
- **e** shows 5 spatial maps in boxed frames, with the sample name as the title **in the sample's colour** from (b).

---

## 7. What makes these figures work (to adopt)

1. **One modality → one hue, everywhere.** The same colour appears in the schematic, the bars, the violins and the diverging map endpoints.
2. **Numbered stage banners** make Fig 1 read as a pipeline without heavy arrows.
3. **Icons drawn from the data** (slides, spot lattices, heatmap matrices, embedding vectors) instead of generic clip-art.
4. **A capabilities strip** of mini-plot thumbnails that previews the results figures.
5. **Neutral machinery:** grey trapezoids, grey banners and grey pills, with colour kept for meaning.
6. **Solid arrows for main flow and dashed for auxiliary flow**, with ℒ loss notation shown at the outputs.
7. **Benchmark as a funky heatmap** (bars for aggregate scores, circles for individual metrics, grouped pill headers, sorted rows).
8. **Hierarchical cluster colours** (family hue, member lightness).
9. **Shared legend strips** and consistent colourbar wording ("Scaled expression").
10. **Stats printed on the panel and the test named in the caption**, plus source data for every quantitative panel.

## 8. What to improve on (not to copy)

- Panel letters are about 2x the Nature 8 pt spec, and the banners compete with them.
- 30+ colour categorical legends are not CVD-safe. Our limit is 8 categorical colours and we facet beyond that.
- Coloured text (sample titles, x-ticks, tile labels) goes against Nature's figure guide ("avoid coloured text; use keylines").
- Red–blue and purple–coral maps are used side by side for different modalities, which gives two diverging maps in one panel.
- A few typos in Fig 1f.
