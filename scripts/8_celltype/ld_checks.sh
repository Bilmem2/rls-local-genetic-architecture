#!/usr/bin/env bash
# Pairwise LD (r2) quoted in the cell-type results, from the 1000 Genomes Phase 3 European samples distributed
# with LDSC (n = 489):
#  - TOX3: the RLS-PD lead rs3104769 and the oligodendrocyte TOX3 eQTL lead rs3104774 (r2 = 1.00)
#  - GBA1 region: the PD x oligodendrocyte ADAM15 eQTL colocalization lead rs3765087 and the PD-RBD lead
#    rs35749011 (r2 = 0.15)
set -uo pipefail
ROOT=/path/to/analysis
PLINK=${PLINK:-plink}
B=$ROOT/data/ldsc_ref/1000G_EUR_Phase3_plink/1000G.EUR.QC
O=$ROOT/results/celltype; mkdir -p "$O"
$PLINK --bfile "$B.16" --ld rs3104769 rs3104774 --out "$O/ld_tox3"   | grep -E "R-sq"
$PLINK --bfile "$B.1"  --ld rs3765087 rs35749011 --out "$O/ld_gba1" | grep -E "R-sq"
