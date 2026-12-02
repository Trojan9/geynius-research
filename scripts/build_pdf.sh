#!/usr/bin/env bash
# Build the submission files from paper/manuscript.md: manuscript PDF (double-spaced, line numbers, Nature
# reference style, figures after the legends), Supplementary Information PDF, and a Word copy of the main text.
# Runs on Colab (installs pandoc and TeX there); do not run on a laptop.
#   GEYNIUS_RESULTS=<results dir> OUT=<output dir> bash scripts/build_pdf.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RES="${GEYNIUS_RESULTS:-$ROOT/results}"
OUT="${OUT:-$ROOT/outputs/submission}"
PANDOC_VERSION=3.1.11.1
WORK="$(mktemp -d)"
mkdir -p "$OUT"

if ! pandoc --version 2>/dev/null | head -1 | grep -q "$PANDOC_VERSION"; then
  wget -q -O "$WORK/pandoc.deb" \
    "https://github.com/jgm/pandoc/releases/download/$PANDOC_VERSION/pandoc-$PANDOC_VERSION-1-amd64.deb"
  dpkg -i "$WORK/pandoc.deb" >/dev/null
fi
if ! command -v xelatex >/dev/null; then
  apt-get -qq update >/dev/null
  DEBIAN_FRONTEND=noninteractive apt-get -qq install -y texlive-xetex texlive-latex-extra \
    texlive-fonts-recommended fonts-liberation2 >/dev/null
fi
# Nature citation style from the official CSL repository.
wget -q -O "$WORK/nature.csl" "https://raw.githubusercontent.com/citation-style-language/styles/master/nature.csl"

# Main text + figures: legends stay where they are, then one figure per page.
cp "$ROOT/paper/manuscript.md" "$WORK/main.md"
{
  for f in "$RES"/figures/fig[1-9]_*.pdf; do
    n="$(basename "$f" | sed -E 's/^fig([0-9]+)_.*/\1/')"
    printf '\n\\newpage\n\n![Figure %s](%s){width=100%%}\n' "$n" "$f"
  done
} >> "$WORK/main.md"

cat > "$WORK/header.tex" <<'EOF'
\usepackage{lineno}
\linenumbers
\usepackage{setspace}
\doublespacing
\usepackage{float}
\floatplacement{figure}{H}
\usepackage{caption}
\captionsetup[figure]{labelformat=empty}
EOF

COMMON=(--citeproc --csl "$WORK/nature.csl" --resource-path "$ROOT/paper:$RES/figures"
        --pdf-engine xelatex -V mainfont="Liberation Serif" -V fontsize=11pt -V geometry:margin=2.5cm
        -V colorlinks=true -V linkcolor=black -V urlcolor=blue -V citecolor=black)

( cd "$ROOT/paper" && pandoc "$WORK/main.md" "${COMMON[@]}" -H "$WORK/header.tex" -o "$OUT/manuscript.pdf" )
( cd "$ROOT/paper" && pandoc "$ROOT/paper/manuscript.md" --citeproc --csl "$WORK/nature.csl" -o "$OUT/manuscript.docx" )

# Supplementary Information: the supplementary tables, landscape, small type.
cat > "$WORK/si_header.tex" <<'EOF'
\usepackage{pdflscape}
\usepackage{longtable}
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.1}
EOF
{
  printf -- '---\ntitle: "Supplementary Information"\nsubtitle: "Neither metabolic fluxes nor foundation-model embeddings improve on clinical covariates for cancer prognosis"\nauthor: "Oluwatimilehin Emmanuel Banjo"\n---\n\n'
  printf 'Full tables, including Supplementary Table 2 (performance for every cohort, model and specification), are provided as CSV files with this submission and in the data deposit (https://doi.org/10.5281/zenodo.24732979).\n\n'
  awk 'NR==1 && /^# Supplementary Tables/ {next} {print}' "$ROOT/paper/supplementary/supplementary_tables.md"
} > "$WORK/si.md"
pandoc "$WORK/si.md" --pdf-engine xelatex -V mainfont="Liberation Serif" -V fontsize=10pt \
  -V geometry:"landscape,margin=1.5cm" -H "$WORK/si_header.tex" -o "$OUT/supplementary_information.pdf"

# Supplementary tables as CSV, and figure source data in one folder.
mkdir -p "$OUT/supplementary_tables" "$OUT/source_data"
cp "$ROOT"/paper/supplementary/ST*.csv "$OUT/supplementary_tables/"
cp "$RES"/figures/*_source_data.csv "$OUT/source_data/"
# High-resolution figures for upload.
mkdir -p "$OUT/figures"
cp "$RES"/figures/fig[1-9]_*.pdf "$RES"/figures/fig[1-9]_*.tiff "$OUT/figures/"
rm -rf "$WORK"
ls -la "$OUT"
echo "All done"
