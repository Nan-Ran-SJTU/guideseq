#!/usr/bin/env bash
# run_cutadapt_demux.sh
# 逐 adapter pair 运行 cutadapt（保留序列 --no-trim）
set -euo pipefail

# --- 环境变量优先，可由外部（run_full_guideseq_pipeline.sh）导出覆盖 ---
# 必要变量（可在调用脚本中导出）
# ADAPTER_PREFIX : 前缀 (脚本会读取 ${ADAPTER_PREFIX}_R1.fasta / ${ADAPTER_PREFIX}_R2.fasta)
# RAW_R1, RAW_R2 : 原始 reads 路径
# OUT_ROOT       : 输出根目录
# THREADS, CUTADAPT_ERROR_RATE, CUTADAPT_MIN_OVERLAP

PROJECT_ROOT="${PROJECT_ROOT:-/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1}"
RAW_R1="${RAW_R1:-/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/data/raw/VE2-seq51-LJA31130_L2_1.fq.gz}"
RAW_R2="${RAW_R2:-/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/data/raw/VE2-seq51-LJA31130_L2_2.fq.gz}"
ADAPTER_PREFIX="${ADAPTER_PREFIX:-${PROJECT_ROOT}/cutadapt_adapters}"
OUT_ROOT="${OUT_ROOT:-${PROJECT_ROOT}/results/cutadapt_demux}"
THREADS="${THREADS:-8}"
CUTADAPT_ERROR_RATE="${CUTADAPT_ERROR_RATE:-0.00}"
CUTADAPT_MIN_OVERLAP="${CUTADAPT_MIN_OVERLAP:-24}"

mkdir -p "${OUT_ROOT}/tmp/adapters"
mkdir -p "${OUT_ROOT}/logs" "${OUT_ROOT}/data/processed"

R1_FA="${ADAPTER_PREFIX}_R1.fasta"
R2_FA="${ADAPTER_PREFIX}_R2.fasta"

if [[ ! -f "${R1_FA}" || ! -f "${R2_FA}" ]]; then
  echo "ERROR: Adapter FASTA not found. Expected: ${R1_FA} and ${R2_FA}"
  exit 1
fi

# split adapters fasta into individual per-adapter files (output: ${OUT_ROOT}/tmp/adapters/{header}_R1.fasta)
awk '/^>/{if (se) close(se); se=sprintf("%s/tmp/adapters/%s_R1.fasta","'"${OUT_ROOT}"'",substr($0,2)); print $0 > se; next} {print $0 > se}' "${R1_FA}"
awk '/^>/{if (se) close(se); se=sprintf("%s/tmp/adapters/%s_R2.fasta","'"${OUT_ROOT}"'",substr($0,2)); print $0 > se; next} {print $0 > se}' "${R2_FA}"

# count adapters
AD_LIST=( "${OUT_ROOT}"/tmp/adapters/*_R1.fasta )
TOTAL=${#AD_LIST[@]}
echo "Found $TOTAL adapters to test."

# init summary
echo -e "adapter\ttotal_pairs\tR1_with_adapter\tR2_with_adapter" > "${OUT_ROOT}/cutadapt_summary.tsv"

idx=0
for a1 in "${OUT_ROOT}"/tmp/adapters/*_R1.fasta; do
  idx=$((idx+1))
  sample=$(basename "$a1" _R1.fasta)
  a2="${OUT_ROOT}/tmp/adapters/${sample}_R2.fasta"

  if [[ ! -f "${a2}" ]]; then
    echo "Warning: Missing paired adapter for ${sample}, skipping."
    continue
  fi

  echo "[$idx/$TOTAL] Running cutadapt for adapter pair: ${sample}"

  ADAPTER_DIR="${OUT_ROOT}/data/processed/${sample}"
  mkdir -p "${ADAPTER_DIR}" "${ADAPTER_DIR}/logs" "${ADAPTER_DIR}/reports"

  # output names
  OUT_R1="${ADAPTER_DIR}/trimmed_${sample}.R1.fastq.gz"
  OUT_R2="${ADAPTER_DIR}/trimmed_${sample}.R2.fastq.gz"
  UNTRIM_R1="${ADAPTER_DIR}/untrimmed_${sample}.R1.fastq.gz"
  UNTRIM_R2="${ADAPTER_DIR}/untrimmed_${sample}.R2.fastq.gz"

  # run cutadapt: use ^file: and --revcomp, keep original sequences (--no-trim)
  # note: --pair-adapters 让 cutadapt 匹配成对 adapter
  cutadapt -j "${THREADS}" \
    -e "${CUTADAPT_ERROR_RATE}" -O "${CUTADAPT_MIN_OVERLAP}" --no-indels \
    --revcomp --pair-adapters --no-trim \
    -g ^file:"${a1}" -G ^file:"${a2}" \
    -o "${OUT_R1}" -p "${OUT_R2}" \
    --untrimmed-output "${UNTRIM_R1}" --untrimmed-paired-output "${UNTRIM_R2}" \
    "${RAW_R1}" "${RAW_R2}" \
    > "${ADAPTER_DIR}/logs/cutadapt_stdout.log" 2> "${ADAPTER_DIR}/logs/cutadapt_stderr.log" || true

  # parse some key stats (best-effort)
  LOG="${ADAPTER_DIR}/logs/cutadapt_stdout.log"
  total_pairs=$(grep -E "Total read pairs processed" "${LOG}" | grep -oE '[0-9,]+' | tr -d ',' || echo 0)
  r1_with=$(grep -E "Read 1 with adapter" "${LOG}" | sed -n 's/^.*: *\([0-9,]*\).*$/\1/p' | tr -d ',' || echo 0)
  r2_with=$(grep -E "Read 2 with adapter" "${LOG}" | sed -n 's/^.*: *\([0-9,]*\).*$/\1/p' | tr -d ',' || echo 0)
  echo -e "${sample}\t${total_pairs}\t${r1_with}\t${r2_with}" >> "${OUT_ROOT}/cutadapt_summary.tsv"

done

echo "cutadapt demux finished. Summary: ${OUT_ROOT}/cutadapt_summary.tsv"
