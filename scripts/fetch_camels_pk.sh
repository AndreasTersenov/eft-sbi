#!/bin/bash
# Fetch precomputed CAMELS matter power spectra (Pk_m) from the public release.
# Needed because the local /project mirror has only the DM-only IC stage (logged
# deviation, 2026-07-10). Small ASCII files; total ~ a few MB.
#
# Layout mirrored under data/camels_pk/<suite>/<set>/<sim>/Pk_m_z=<z>.txt
set -u
BASE="https://users.flatironinstitute.org/~camels/Pk"
DEST="$(dirname "$0")/../data/camels_pk"
ZS="0.00 0.27 0.54 0.86 1.25 1.73 2.30 3.00"
SUITES="IllustrisTNG IllustrisTNG_DM SIMBA SIMBA_DM"
CV_SIMS=$(seq -f "CV_%g" 0 26)
# feedback-parameter extremes (p3..p6 = A_SN1, A_AGN1, A_SN2, A_AGN2) + fiducial
ONEP_SIMS="1P_p3_n2 1P_p3_2 1P_p4_n2 1P_p4_2 1P_p5_n2 1P_p5_2 1P_p6_n2 1P_p6_2 1P_p3_0"

joblist() {
  for suite in $SUITES; do
    for sim in $CV_SIMS; do echo "$suite CV $sim"; done
    for sim in $ONEP_SIMS; do echo "$suite 1P $sim"; done
  done
}

fetch_one() {
  local suite=$1 set=$2 sim=$3
  local dir="$DEST/$suite/$set/$sim"
  mkdir -p "$dir"
  for z in $ZS; do
    local f="Pk_m_z=$z.txt"
    [ -s "$dir/$f" ] && continue
    curl -sf --max-time 60 "$BASE/$suite/L25n256/$set/$sim/$f" -o "$dir/$f" \
      || rm -f "$dir/$f"     # 404s (e.g. missing 1P variants) leave no stub
  done
}
export -f fetch_one; export BASE DEST ZS

joblist | xargs -P 8 -L 1 bash -c 'fetch_one "$@"' _
echo "fetched: $(find "$DEST" -name 'Pk_m_*.txt' | wc -l) files"
find "$DEST" -name 'Pk_m_*.txt' | sed "s|$DEST/||" | sort > "$DEST/MANIFEST.txt"
