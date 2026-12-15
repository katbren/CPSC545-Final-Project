#!/bin/bash
# usage: render.sh <md> <out.pdf>
S=$(mktemp -d)
cd "$(dirname "$0")"
sed -E -e 's#\((figures/fig1_ecotypes.png)\)$#(\1){width=90%}#' \
       -e 's#\((figures/fig2_accuracy.png)\)$#(\1){width=55%}#' \
       -e 's#\((figures/fig3_insample.png)\)$#(\1){width=75%}#' \
       -e 's#\((figures/fig4_metabric.png)\)$#(\1){width=100%}#' \
       -e 's#\((figures/fig5_ari.png)\)$#(\1){width=45%}#' \
       -e 's#\((figures/fig6_coherence.png)\)$#(\1){width=50%}#' "$1" > $S/tmp_render.md
cat > $S/hdr.tex <<'H'
\usepackage{caption}
\captionsetup{labelformat=empty,font=small,skip=4pt}
\setlength{\textfloatsep}{8pt}
\setlength{\intextsep}{8pt}
\usepackage{titlesec}
\titlespacing*{\section}{0pt}{8pt}{3pt}
\titlespacing*{\subsection}{0pt}{6pt}{2pt}
H
pandoc $S/tmp_render.md -o "$2" --pdf-engine=xelatex --resource-path=. -H $S/hdr.tex \
  -V fontsize=10pt -V geometry:margin=0.8in -V colorlinks=true 2>&1 | grep -v Missing | head
pdfinfo "$2" | grep Pages
