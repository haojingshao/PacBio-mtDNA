#!/usr/bin/env bash
# Run the HiFi PacBio analysis for one sample.
# Usage:
#   bash pipeline/run_one_sample.sh SAMPLE INPUT_BAM REF_FA OUTDIR
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 SAMPLE INPUT_BAM REF_FA OUTDIR" >&2
  exit 1
fi

SAMPLE=$1
INPUT_BAM=$2
REF_FA=$3
OUTDIR=$4

ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY="$ROOT/scripts/python"
RS="$ROOT/scripts/r"
PL="$ROOT/scripts/perl"
SH="$ROOT/scripts/shell"

mkdir -p "$OUTDIR"
cd "$OUTDIR"

echo "[1/8] BAM to FASTQ and BWA-MEM mapping"
samtools fastq "$INPUT_BAM" > "${SAMPLE}.hifi.fastq"
bwa mem "$REF_FA" -t 8 "${SAMPLE}.hifi.fastq" > "${SAMPLE}.mapping.new.sam"
samtools view -bS "${SAMPLE}.mapping.new.sam" | samtools sort -o "${SAMPLE}.sort.new.bam" -
samtools index "${SAMPLE}.sort.new.bam"

echo "[2/8] Extract mapped read IDs and keep complete fwd/rev pairs"
samtools view "${SAMPLE}.sort.new.bam" | cut -f1 > "${SAMPLE}.all.read_ids.txt"
samtools view -h "${SAMPLE}.sort.new.bam" | awk '$1 ~ /^@/ || $6 ~ /I|D/' | samtools view -bS - > "${SAMPLE}.indel_reads.new.bam"
samtools view "${SAMPLE}.indel_reads.new.bam" | cut -f1 > "${SAMPLE}.indel_reads.read_ids.txt"
Rscript "$RS/bam_ex_id.R" "$SAMPLE" "${SAMPLE}.all.read_ids.txt" "${SAMPLE}.indel_reads.read_ids.txt"

samtools view -H "${SAMPLE}.sort.new.bam" > header.sam
samtools view "${SAMPLE}.sort.new.bam" | grep -F -f "${SAMPLE}.read_id.txt" > body.sam
cat header.sam body.sam | samtools view -b -o "${SAMPLE}.extracted.bam" -
rm -f header.sam body.sam
cp "${SAMPLE}.extracted.bam" "${SAMPLE}.filtered.bam"
samtools sort "${SAMPLE}.filtered.bam" -o "${SAMPLE}.filtered.sort.bam"
samtools index "${SAMPLE}.filtered.sort.bam"

echo "[3/8] Collect FLAG, quality, SM and SX"
samtools view "${SAMPLE}.filtered.sort.bam" | awk '{print $1 "\t" $2}' > "${SAMPLE}.flag_values.txt"
samtools view "${SAMPLE}.sort.new.bam" | awk '{print $1 "\t" $10 "\t" $11 "\t" $12}' > "${SAMPLE}.baminfo.txt"
samtools sort "$INPUT_BAM" -o "${SAMPLE}.hifi_reads.sort.bam"
samtools view "${SAMPLE}.hifi_reads.sort.bam" | awk '{print $1 "\t" $22}' > "${SAMPLE}.baminfo_2.txt"
samtools view "${SAMPLE}.hifi_reads.sort.bam" | awk '{print $1 "\t" $24}' > "${SAMPLE}.baminfo_sx.txt"

echo "[4/8] Pair matching, average quality/SM/SX, and variation tables"
python "$PY/read_group_matching.py" "$REF_FA" "${SAMPLE}.filtered.sort.bam" "${SAMPLE}.matching_results.txt"
python "$PY/process_baminfo.py" "${SAMPLE}.baminfo.txt" "${SAMPLE}.infoout.txt"
python "$PY/process_sm_stat.py" "${SAMPLE}.baminfo_2.txt" "${SAMPLE}.infoout_2.txt"
python "$PY/process_sm_stat.py" "${SAMPLE}.baminfo_sx.txt" "${SAMPLE}.infoout_sx.txt"
python "$PY/read_variation_analysis_add_sm_sx.py" "$REF_FA" "${SAMPLE}.filtered.sort.bam" "${SAMPLE}.baminfo_2.txt" "${SAMPLE}.baminfo_sx.txt" "${SAMPLE}_addsmsx"
python "$PY/read_variation_ins_del.py" "$REF_FA" "${SAMPLE}.filtered.sort.bam" "${SAMPLE}.baminfo_2.txt" "${SAMPLE}.baminfo_sx.txt" "${SAMPLE}_delins_stat"
python "$PY/get_mapping_positions.py" "${SAMPLE}.extracted.bam" "${SAMPLE}.reads_mapping_pos.txt"

echo "[5/8] Enzyme-fragment filtering and SM+SX filters"
Rscript "$RS/Ex_ED_reads.R" "${SAMPLE}.reads_mapping_pos.txt" "${SAMPLE}.ex_part_read_id.txt"
Rscript "$RS/bam_ex_id2.R" "${SAMPLE}.ex_part_read_id.txt" "${SAMPLE}.ex_part.read_id.txt"
Rscript "$RS/ED_reads_stat1.R" \
  "${SAMPLE}.ex_part.read_id.txt" \
  "${SAMPLE}_addsmsx_variation_details.txt" \
  "${SAMPLE}.infoout_2.txt" \
  "${SAMPLE}.infoout_sx.txt" \
  "${SAMPLE}.matching_results.txt" \
  "${SAMPLE}.flag_values.txt" \
  "${SAMPLE}.variation_details.f10.txt" \
  "${SAMPLE}.variation_details.f20.txt" \
  "${SAMPLE}.variation_details_info.f10.txt" \
  "${SAMPLE}.variation_details_info.f20.txt" \
  "${SAMPLE}.variation_details_info.txt"

echo "[6/8] Remove shared pair mutations and keep pairs with mismatch count <= 2"
perl "$PL/00RemoveSameMutation.pl" "${SAMPLE}.variation_details_info.f10.txt" "${SAMPLE}.variation_details_info.f10.txt.R2"
perl "$PL/00LessThan2Mutation.pl" "${SAMPLE}.variation_details_info.f10.txt.R2" "${SAMPLE}.variation_details_info.f10.txt.R2.M2"

echo "[7/8] Split insertions/deletions and filter deletions by flanking quality >= 75"
awk -F '\t' '$2 == "insertion" {print}' "${SAMPLE}_delins_stat_variation_details.txt" > "${SAMPLE}_insertions.txt"
awk -F '\t' '$2 == "deletion" {print}' "${SAMPLE}_delins_stat_variation_details.txt" > "${SAMPLE}_deletions.txt"
python - "$SAMPLE" <<'PY'
import sys
sample = sys.argv[1]
keep = []
with open(f"{sample}_deletions.txt") as fh:
    for line in fh:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 10:
            continue
        def ok(text):
            try:
                nums = [float(x) for x in text.split(",") if x not in ("", "-")]
            except ValueError:
                return False
            return bool(nums) and all(n >= 75 for n in nums)
        if ok(cols[8]) and ok(cols[9]):
            keep.append(f"{cols[0]}/{cols[2]}_{cols[3]}")
with open(f"{sample}.deletion_reads_id.txt", "w") as out:
    out.write('"x"\n')
    for i, item in enumerate(keep, 1):
        out.write(f'"{i}" "{item}"\n')
PY

echo "[8/8] Strand-aware mismatch/indel summaries"
Rscript "$RS/reads_stat_sum_mis.R" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" "${SAMPLE}.flag_values.txt" "$SAMPLE" "${SAMPLE}.infoout.txt"
Rscript "$RS/reads_stat_sum_ins.R" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" "${SAMPLE}.flag_values.txt" "$SAMPLE" "${SAMPLE}.infoout.txt"
Rscript "$RS/reads_stat_sum_del.R" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" "${SAMPLE}.flag_values.txt" "$SAMPLE" "${SAMPLE}.infoout.txt" "${SAMPLE}.deletion_reads_id.txt"
bash "$SH/SumLength.sh" "${SAMPLE}.variation_details_info.f10.txt.R2.M2"
Rscript "$RS/un_indel_pairs.R" "${SAMPLE}.ex_part.read_id.txt" "${SAMPLE}_addsmsx_variation_details.txt" "${SAMPLE}.matching_results.txt" "${SAMPLE}.infoout_2.txt" "${SAMPLE}.infoout_sx.txt"

mkdir -p indel_stat
Rscript "$RS/run_script.R" "$SAMPLE" "${SAMPLE}_insertions.txt" "${SAMPLE}_deletions.txt" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" indel_stat/ "${SAMPLE}.flag_values.txt"
Rscript "$RS/run_script2.R" "$SAMPLE" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" "${SAMPLE}.flag_values.txt" "${SAMPLE}.deletion_reads_id.txt" indel_stat/
Rscript "$RS/run_script3.R" "$SAMPLE" "${SAMPLE}_insertions.txt" "${SAMPLE}_deletions.txt" "${SAMPLE}.variation_details_info.f10.txt.R2.M2" indel_stat/ "${SAMPLE}.flag_values.txt" "${SAMPLE}.deletion_reads_id.txt"

echo "Done: $SAMPLE"
