#!/usr/bin/env bash
# Split one processed sample into enzyme-treatment groups A/B/C and repeat summaries.
# Usage:
#   bash pipeline/run_abc_split.sh SAMPLE OUTDIR
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 SAMPLE OUTDIR" >&2
  exit 1
fi

SAMPLE=$1
OUTDIR=$2
ROOT=$(cd "$(dirname "$0")/.." && pwd)
RS="$ROOT/scripts/r"
PL="$ROOT/scripts/perl"
SH="$ROOT/scripts/shell"

cd "$OUTDIR"

Rscript "$RS/Ex_ED_reads_new.R" "${SAMPLE}.reads_mapping_pos.txt" "${SAMPLE}.ex_part_read_id.txt"
for part in A B C; do
  Rscript "$RS/bam_ex_id2.R" "${SAMPLE}.ex_part_read_id.txt_${part}" "${SAMPLE}.ex_part.read_id.txt_${part}"
  Rscript "$RS/ED_reads_stat1.R" \
    "${SAMPLE}.ex_part.read_id.txt_${part}" \
    "${SAMPLE}_addsmsx_variation_details.txt" \
    "${SAMPLE}.infoout_2.txt" \
    "${SAMPLE}.infoout_sx.txt" \
    "${SAMPLE}.matching_results.txt" \
    "${SAMPLE}.flag_values.txt" \
    "${SAMPLE}.variation_details.f10.txt_${part}" \
    "${SAMPLE}.variation_details.f20.txt_${part}" \
    "${SAMPLE}.variation_details_info.f10.txt_${part}" \
    "${SAMPLE}.variation_details_info.f20.txt_${part}" \
    "${SAMPLE}.variation_details_info.txt_${part}"
  perl "$PL/00RemoveSameMutation.pl" "${SAMPLE}.variation_details_info.f10.txt_${part}" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2"
  perl "$PL/00LessThan2Mutation.pl" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2.M2"
  Rscript "$RS/reads_stat_sum_ins.R" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2.M2" "${SAMPLE}.flag_values.txt" "${SAMPLE}_${part}" "${SAMPLE}.infoout.txt"
  Rscript "$RS/reads_stat_sum_del.R" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2.M2" "${SAMPLE}.flag_values.txt" "${SAMPLE}_${part}" "${SAMPLE}.infoout.txt" "${SAMPLE}.deletion_reads_id.txt"
  Rscript "$RS/reads_stat_sum_mis.R" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2.M2" "${SAMPLE}.flag_values.txt" "${SAMPLE}_${part}" "${SAMPLE}.infoout.txt"
  bash "$SH/SumLength.sh" "${SAMPLE}.variation_details_info.f10.txt_${part}.R2.M2"
  Rscript "$RS/un_indel_pairs.R" "${SAMPLE}.ex_part.read_id.txt_${part}" "${SAMPLE}_addsmsx_variation_details.txt" "${SAMPLE}.matching_results.txt" "${SAMPLE}.infoout_2.txt" "${SAMPLE}.infoout_sx.txt"
done

echo "Done ABC split: $SAMPLE"
