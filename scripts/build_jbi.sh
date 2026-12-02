#!/usr/bin/env bash
# Build the Journal of Biomedical Informatics submission files: manuscript (Word source as Elsevier asks,
# plus a PDF with line numbers and figures for review), cover letter, graphical abstract, figures,
# Supplementary Information and supplementary tables. Runs on Colab (installs pandoc and TeX there);
# do not run on a laptop.
#   GEYNIUS_RESULTS=<results dir> OUT=<output dir> bash scripts/build_jbi.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RES="${GEYNIUS_RESULTS:-$ROOT/results}"
OUT="${OUT:-$ROOT/outputs/submission_jbi}"
NUMBERS="$ROOT/paper/manuscript_numbers.json"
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
# Numbered references in square brackets, as the JBI guide asks.
wget -q -O "$WORK/elsevier.csl" \
  "https://raw.githubusercontent.com/citation-style-language/styles/master/elsevier-with-titles.csl"

# Sources: rebuild the JBI arrangement from the main source and fill the numbers.
python "$ROOT/scripts/make_jbi_source.py"
python "$ROOT/scripts/render_manuscript.py" --numbers "$NUMBERS" \
  --src "$ROOT/paper/jbi/manuscript_jbi.src.md" --out "$ROOT/paper/jbi/manuscript_jbi.md"
python "$ROOT/scripts/render_manuscript.py" --numbers "$NUMBERS" \
  --src "$ROOT/paper/jbi/cover_letter.src.md" --out "$ROOT/paper/jbi/cover_letter.md"
if grep -q "{{TBD" "$ROOT/paper/jbi/manuscript_jbi.md"; then
  echo "manuscript_jbi.md still has {{TBD...}} placeholders; fill them in paper/jbi/parts.md" >&2
  exit 1
fi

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
COMMON=(--citeproc --csl "$WORK/elsevier.csl" --resource-path "$ROOT/paper:$RES/figures"
        -V mainfont="Liberation Serif" -V fontsize=11pt -V geometry:margin=2.5cm
        -V colorlinks=true -V linkcolor=black -V urlcolor=blue -V citecolor=black)

cd "$ROOT/paper"
# Word source (single column, no embedded figures: figures are uploaded as separate files).
pandoc jbi/manuscript_jbi.md --citeproc --csl "$WORK/elsevier.csl" -o "$OUT/manuscript_jbi.docx"
# Review PDF: legends in place, then one figure per page.
cp jbi/manuscript_jbi.md "$WORK/main.md"
for f in "$RES"/figures/fig[1-9]_*.pdf; do
  n="$(basename "$f" | sed -E 's/^fig([0-9]+)_.*/\1/')"
  printf '\n\\newpage\n\n![Figure %s](%s){width=100%%}\n' "$n" "$f" >> "$WORK/main.md"
done
pandoc "$WORK/main.md" "${COMMON[@]}" --pdf-engine xelatex -H "$WORK/header.tex" -o "$OUT/manuscript_jbi.pdf"
# Cover letter.
pandoc jbi/cover_letter.md -o "$OUT/cover_letter.docx"
pandoc jbi/cover_letter.md --pdf-engine xelatex -V mainfont="Liberation Serif" -V fontsize=11pt \
  -V geometry:margin=2.5cm -o "$OUT/cover_letter.pdf"
cd "$ROOT"

python "$ROOT/scripts/make_graphical_abstract.py" --numbers "$NUMBERS" --out "$OUT"

mkdir -p "$OUT/figures" "$OUT/supplementary_tables" "$OUT/source_data"
cp "$RES"/figures/fig[1-9]_*.pdf "$RES"/figures/fig[1-9]_*.tiff "$OUT/figures/"
cp "$ROOT"/paper/supplementary/ST*.csv "$OUT/supplementary_tables/"
cp "$RES"/figures/*_source_data.csv "$OUT/source_data/"
# The Supplementary Information PDF is the one built by build_pdf.sh, if present.
SI="$(dirname "$OUT")/submission/supplementary_information.pdf"
[ -f "$SI" ] && cp "$SI" "$OUT/"
rm -rf "$WORK"
ls -la "$OUT"
echo "All done"
