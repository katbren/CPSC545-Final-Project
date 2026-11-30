#!/bin/bash
# scripts/download_metabric.sh
# Downloads the public cBioPortal METABRIC study (brca_metabric; no account or token needed)
# and extracts the three files scripts/01_prep_metabric.R reads into data/raw/metabric/
# (or $METABRIC_DIR), then checks them against the versions used for our results (md5sums).
# Usage (repo root):  bash scripts/download_metabric.sh
# Note: https://cbioportal-datahub.s3.amazonaws.com/... now returns 403; use datahub.assets.
set -euo pipefail
URL=https://datahub.assets.cbioportal.org/brca_metabric.tar.gz
OUT=${METABRIC_DIR:-data/raw/metabric}
FILES="data_mrna_illumina_microarray.txt data_clinical_patient.txt data_clinical_sample.txt"
mkdir -p "$OUT"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
echo "== downloading $URL"
curl -fL --retry 3 -o "$tmp/brca_metabric.tar.gz" "$URL"
for f in $FILES; do tar -xzf "$tmp/brca_metabric.tar.gz" -C "$tmp" "brca_metabric/$f"; mv "$tmp/brca_metabric/$f" "$OUT/"; done
cd "$OUT"
# Clinical files: must match Steven's copy exactly.
md5sum -c - <<'MD5' || { echo "ERROR: clinical files differ from the version used for our results"; exit 1; }
8d78491e8a15c2c5133a052073720962  data_clinical_patient.txt
f7bab7b71abaac001a77f3ab7fcfde10  data_clinical_sample.txt
MD5
# Expression: two known versions, both fine. Their values are byte-identical; only 14 Hugo_Symbol
# entries differ (datahub has older names, e.g. SEPT11 vs SEPTIN11). After update_symbols(), 3 of
# them agree and the other 11 are not in resources/genes_common.txt, so every deconvolution input
# (restricted to genes_common) is identical. Only ref/metabric_*.rds row names (and md5) differ.
#   a62c864b3f927cb965f0247d63fcf880  Steven's copy (used for the results)
#   c29f26b2f49b1a1cb0c977387c90bb71  datahub.assets.cbioportal.org, checked 2026-11-29
m=$(md5sum data_mrna_illumina_microarray.txt | cut -d' ' -f1)
case $m in
  a62c864b3f927cb965f0247d63fcf880|c29f26b2f49b1a1cb0c977387c90bb71) echo "data_mrna_illumina_microarray.txt: OK ($m)" ;;
  *) echo "ERROR: expression file is a new version ($m); compare it with the versions above"; exit 1 ;;
esac
echo "== done: $OUT"
