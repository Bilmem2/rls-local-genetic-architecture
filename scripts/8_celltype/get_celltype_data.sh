#!/usr/bin/env bash
# Brain cell-type reference data for the follow-up of the colocalizing pairs.
#  - SingleBrain single-nucleus eQTL meta-analysis (Jang et al. 2026; Zenodo record 14908182; hg38), seven major
#    cell types: the top-association file of each cell type, and the full association file streamed and reduced
#    to +-1 Mb around the lead variant of each colocalizing locus (MEIS1, CCDC148/PKP4, SEMA6D, TOX3, SKOR2, GBA1).
#  - CATlas adult human brain cCREs with their cell-subclass assignment (Li et al. 2023, Table S7; hg38).
# The Descartes fetal chromatin-accessibility bigWigs are read remotely by fetal_atac_overlap.py.
set -uo pipefail
ROOT=/path/to/analysis
D=$ROOT/data/celltype/singlebrain; C=$ROOT/data/celltype/catlas
mkdir -p "$D/regions" "$C" "$ROOT/results/celltype"
Z=https://zenodo.org/api/records/14908182/files

for c in OD OPC Ast MG Ext IN End; do
  curl -sS -L --retry 3 -o "$D/${c}_eqtl_top_assoc.tsv.gz" "$Z/${c}_eqtl_top_assoc.tsv.gz/content"
  curl -sS -L --retry 3 -m 3600 "$Z/${c}_eqtl_full_assoc.tsv.gz/content" | zcat | \
  awk 'BEGIN{FS=OFS="\t"} NR==1{print; next}
    ($3=="chr2" && (($4>=65523432 && $4<=67523432) || ($4>=157443890 && $4<=159443890))) ||
    ($3=="chr15" && $4>=46726001 && $4<=48726001) || ($3=="chr16" && $4>=51593319 && $4<=53593319) ||
    ($3=="chr18" && $4>=46261903 && $4<=48261903) || ($3=="chr1" && $4>=154162560 && $4<=156162560)' | \
  gzip > "$D/regions/${c}_regions.tsv.gz"
  echo "$c: $(zcat "$D/regions/${c}_regions.tsv.gz" | wc -l) rows"
done

curl -sS -L -m 600 -o "$C/S7_celltype_assignment_cCREs.bed.gz" \
  "https://decoder-genetics.wustl.edu/catlasv1/humanbrain/data/Supplementary_Tables/Table%20S7%20-%20Cell%20type%20assignment%20of%20cCREs%20in%20bed%20format.gz"
