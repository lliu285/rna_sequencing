#!/usr/bin/env bash

echo "Script started."

set -euo pipefail

#INPUT_PATH="sample_P0_1_100000.fastq"

R1_PATH="sample_P0_1_100000.fastq"
R2_PATH="sample_P0_2_100000.fastq"

# OUT_UNTRIMMED="matched_untrimmed.fastq"
# OUT_TRIMMED="matched_trimmed.fastq"

REPORT_DIR="clip_seq_report.txt"

PRIMER="CGCAAATGGGCGGTAGGCGTGTA"

cutadapt \
    -g "$PRIMER" \
    --discard-untrimmed \
    --overlap 12 \
    --error-rate 0.1 \
    --no-trim \
    -o "P0_R1_untrimmed.fastq" \
    -p "P0_R2_untrimmed.fastq" \
    "$R1_PATH" "$R2_PATH" > "$REPORT_DIR"

cutadapt \
    -g "$PRIMER" \
    --overlap 12 \
    --error-rate 0.1 \
    -o "P0_R1_trimmed.fastq" \
    -p "P0_R2_trimmed.fastq" \
    P0_R1_untrimmed.fastq P0_R2_untrimmed.fastq

# only find pairs where R1 contains primer

# reverse complement R2
seqtk seq -r P0_R2_untrimmed.fastq > P0_R2_untrimmed_rc.fastq 

# cutadapt \
#     -g "$PRIMER" \
#     --discard-untrimmed \
#     --overlap 12 \
#     --error-rate 0.1 \
#     --no-trim \
#     -o "$OUT_UNTRIMMED" \
#     -j 2 \
#     "$INPUT_PATH" > "$REPORT_DIR"

# cutadapt \
#     -g "$PRIMER" \
#     --overlap 12 \
#     --error-rate 0.1 \
#     -o "$OUT_TRIMMED" \
#     -j 2 \
#     matched_untrimmed.fastq

# cutadapt \
#     -g "$PRIMER" \
#     --discard-untrimmed \
#     --overlap 20 \
#     --error-rate 0.1 \
#     -o "$OUT_TRIMMED" \
#     -j 2 \
#     "$INPUT_PATH" > "$REPORT_DIR"

# -g "$PRIMER": trim the primer at the 5' end
# --discard-untrimmed: only keep reads where primer is found
# --overlap 20: require at least 20 bp overlap
# --error-rate 0.1: allow 10% mismatches
# -o "$OUT_TRIMMED": output trimmed reads
# "$REPORT_DIR": save the report

#--info-file=trim_info.txt \

echo "Cutadapt finished successfully."