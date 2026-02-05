#!/bin/bash
#SBATCH --job-name=guideseq_cutadapt_pipeline
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=40
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --output=/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/logs/guideseq_pipeline_%j.out
#SBATCH --error=/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/errors/guideseq_pipeline_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=hanzhaoxi@sjtu.edu.cn

set -eo pipefail
echo "=== [$(date)] 开始GUIDE-seq分析流程"

# ==================== 参数设置 ====================
# 用户可通过修改这些变量或通过命令行参数覆盖
export PROJECT_ROOT="/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1"
export MANIFEST="${PROJECT_ROOT}/data/Manifest.yaml"
export RAW_R1="/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/data/raw/VE2-seq51-LJA31130_L2_1.fq.gz"
export RAW_R2="/lustre/home/acct-yutingshuai/yutingshuai/project_SYT/guide_seq_1/data/raw/VE2-seq51-LJA31130_L2_2.fq.gz"

# cutadapt参数
export CUTADAPT_ERROR_RATE=0.00
export CUTADAPT_MIN_OVERLAP=24
export THREADS=8

# UMI提取参数
export SKIP_PRIMER=20    # 跳过前20bp的primer
export BARCODE_LEN=24    # barcode长度
export UMI_LEN=8         # UMI长度

export RUN_QC=1
export RUN_FASTP=1
export RUN_CUTADAPT_DEMUX=1
export RUN_UMI_EXTRACTION=1
export RUN_GUIDESEQ_MAIN=1

# 输出目录
export ADAPTER_PREFIX="${PROJECT_ROOT}/cutadapt_adapters"
export OUT_ROOT="${PROJECT_ROOT}/results"
export CUTADAPT_OUT="${OUT_ROOT}/cutadapt_demux"
export UMI_EXTRACTED_OUT="${OUT_ROOT}/umi_extracted"


# ==================== 环境加载 ====================
module purge
module load miniconda3/24.3.0
source activate ngs_env
echo "当前环境: $CONDA_DEFAULT_ENV"

# ==================== 步骤函数 ====================
step() {
    local step_name="$1"
    local step_cmd="$2"
    local step_skip_var="$3"
    
    if [[ ${!step_skip_var} -eq 0 ]]; then
        echo ">>> [$(date)] 跳过步骤: $step_name"
        return 0
    fi
    
    echo ">>> [$(date)] 开始步骤: $step_name"
    echo "命令: $step_cmd"
    
    if eval "$step_cmd"; then
        echo "✅ [$(date)] 步骤完成: $step_name"
    else
        echo "❌ [$(date)] 步骤失败: $step_name"
        exit 1
    fi
}

# ==================== 管线执行 ====================
mkdir -p "${OUT_ROOT}/logs" "${OUT_ROOT}/data"

# 步骤1: QC检查
step "原始数据QC检查" \
'bash "/lustre/home/acct-yutingshuai/yutingshuai/application/NGS_ZYY/src/01-run_qc.sh"' \
"RUN_QC"

# 步骤2: fastp预处理
step "fastp质控和过滤" \
'bash "/lustre/home/acct-yutingshuai/yutingshuai/application/NGS_ZYY/src/02-run_fastp.sh"' \
"RUN_FASTP"


# 步骤3: 从YAML生成cutadapt adapters
step "生成cutadapt adapters文件" \
"python ${PROJECT_ROOT}/src/yaml_to_adapters.py ${MANIFEST} ${ADAPTER_PREFIX}" \
"RUN_CUTADAPT_DEMUX"

# 步骤4: cutadapt demultiplexing
step "cutadapt barcode分拣" \
"bash ${PROJECT_ROOT}/src/run_cutadapt_demux.sh" \
"RUN_CUTADAPT_DEMUX"

echo ">>> [$(date)] 正在切换环境至: ngs_env"
conda deactivate
source activate guide_seq_env
echo "当前环境: $CONDA_DEFAULT_ENV"

# 步骤5: 使用 bash 提取 UMI 并追加到 header
if [[ ${RUN_UMI_EXTRACTION} -eq 1 ]]; then
    echo ">>> [$(date)] 开始步骤: 提取UMI并追加到header（保持R1/R2不变）"
    mkdir -p "${UMI_EXTRACTED_OUT}"

    SAMPLE_DIRS=(${CUTADAPT_OUT}/data/processed/*)

    for SAMPLE_DIR in "${SAMPLE_DIRS[@]}"; do
        if [[ -d "${SAMPLE_DIR}" ]]; then
            SAMPLE_NAME=$(basename "${SAMPLE_DIR}")
            echo "处理样本: ${SAMPLE_NAME}"

            # 支持 fastq 或 fastq.gz
            if [[ -f "${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R1.fastq.gz" ]]; then
                IN1="${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R1.fastq.gz"
            elif [[ -f "${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R1.fastq" ]]; then
                IN1="${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R1.fastq"
            else
                echo "  警告: 找不到 ${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R1.fastq(.gz)，跳过"
                continue
            fi

            if [[ -f "${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R2.fastq.gz" ]]; then
                IN2="${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R2.fastq.gz"
            elif [[ -f "${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R2.fastq" ]]; then
                IN2="${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R2.fastq"
            else
                echo "  警告: 找不到 ${SAMPLE_DIR}/trimmed_${SAMPLE_NAME}.R2.fastq(.gz)，跳过"
                continue
            fi

            OUT1_TMP=$(mktemp "${UMI_EXTRACTED_OUT}/tmp.${SAMPLE_NAME}.R1.XXXXXX")
            OUT2_TMP=$(mktemp "${UMI_EXTRACTED_OUT}/tmp.${SAMPLE_NAME}.R2.XXXXXX")
            OUT1_FINAL="${UMI_EXTRACTED_OUT}/${SAMPLE_NAME}_umi.R1.fastq.gz"
            OUT2_FINAL="${UMI_EXTRACTED_OUT}/${SAMPLE_NAME}_umi.R2.fastq.gz"

            echo "  输入:"
            echo "    R1: ${IN1}"
            echo "    R2: ${IN2}"
            echo "  将输出:"
            echo "    R1: ${OUT1_FINAL}"
            echo "    R2: ${OUT2_FINAL}"
            echo "  参数: skip_primer=${SKIP_PRIMER}, barcode_len=${BARCODE_LEN}, umi_len=${UMI_LEN}"

            # choose cat command for gz or not
            if [[ "${IN1}" == *.gz ]]; then IN1_CMD="zcat --"; else IN1_CMD="cat --"; fi
            if [[ "${IN2}" == *.gz ]]; then IN2_CMD="zcat --"; else IN2_CMD="cat --"; fi

            # Read both FASTQ streams in parallel using file descriptors
            exec 3< <(${IN1_CMD} "${IN1}")
            exec 4< <(${IN2_CMD} "${IN2}")

            # Process reads: read 4 lines from fd3 and 4 lines from fd4 each loop
            while true; do
                if ! read -r h1 <&3; then break; fi
                read -r s1 <&3 || break
                read -r plus1 <&3 || break
                read -r q1 <&3 || break

                if ! read -r h2 <&4; then break; fi
                read -r s2 <&4 || break
                read -r plus2 <&4 || break
                read -r q2 <&4 || break

                # remove trailing newlines/spaces (just in case)
                h1="${h1%$'\r'}"
                h2="${h2%$'\r'}"

                # default: no appended UMI
                appended_h1="$h1"
                appended_h2="$h2"

                # attempt to extract UMI from R1 after skipping primer
                if [[ ${#s1} -gt ${SKIP_PRIMER} ]]; then
                    seq_after="${s1:${SKIP_PRIMER}}"
                    if [[ ${#seq_after} -ge $((BARCODE_LEN + UMI_LEN)) ]]; then
                        umi="${seq_after:${BARCODE_LEN}:${UMI_LEN}}"
                        # append using underscore, no labels, no spaces
                        appended_h1="${h1}_${umi}"
                        appended_h2="${h2}_${umi}"
                    fi
                fi

                # write unchanged sequences/quality, only modified header if umi found
                printf "%s\n%s\n%s\n%s\n" "${appended_h1}" "${s1}" "${plus1}" "${q1}" >> "${OUT1_TMP}"
                printf "%s\n%s\n%s\n%s\n" "${appended_h2}" "${s2}" "${plus2}" "${q2}" >> "${OUT2_TMP}"
            done

            # close fds
            exec 3<&-
            exec 4<&-

            # compress tmp files to final gz outputs (overwrite)
            gzip -c "${OUT1_TMP}" > "${OUT1_FINAL}"
            gzip -c "${OUT2_TMP}" > "${OUT2_FINAL}"

            # cleanup
            rm -f "${OUT1_TMP}" "${OUT2_TMP}"

            echo "  ${SAMPLE_NAME}: UMI追加至header完成 -> ${OUT1_FINAL}, ${OUT2_FINAL}"
        fi
    done

    echo "✅ [$(date)] 步骤完成: UMI提取并写入header（R1/R2序列不变）"
fi

if [[ ${RUN_GUIDESEQ_MAIN} -eq 1 ]]; then
    echo ">>> [$(date)] 开始步骤: 准备GUIDE-seq输入"
    GUIDESEQ_INPUT_DIR="${OUT_ROOT}/guideseq_input"
    mkdir -p "${GUIDESEQ_INPUT_DIR}"

    # 找到 UMI 提取后的 R1/R2 文件，按 sample 名建立软链接，命名为 SampleName.r1.fastq.gz / SampleName.r2.fastq.gz
    # 支持原始文件名形如: <SampleName>_umi.R1.fastq.gz  或  <SampleName>_umi.R2.fastq.gz
    shopt -s nullglob
    for f in "${UMI_EXTRACTED_OUT}"/*_umi.R1.fastq.gz; do
        fname=$(basename "${f}")
        # remove suffixes like _umi.R1.fastq.gz to obtain sample name
        sample_name=$(echo "${fname}" | sed -E 's/_umi\.R1\.fastq\.gz$//')
        if [[ -z "${sample_name}" ]]; then
            continue
        fi
        src_r1="${UMI_EXTRACTED_OUT}/${sample_name}_umi.R1.fastq.gz"
        src_r2="${UMI_EXTRACTED_OUT}/${sample_name}_umi.R2.fastq.gz"
        # target names: SampleName.r1.fastq.gz, SampleName.r2.fastq.gz
        ln -sf "${src_r1}" "${GUIDESEQ_INPUT_DIR}/${sample_name}.r1.fastq.gz"
        ln -sf "${src_r2}" "${GUIDESEQ_INPUT_DIR}/${sample_name}.r2.fastq.gz"
    done
    shopt -u nullglob

    echo "✅ [$(date)] 步骤完成: 数据已软链接至 ${GUIDESEQ_INPUT_DIR}"
fi

# 步骤7: 运行GUIDE-seq主流程，跳过demultiplex步骤
step "GUIDE-seq主流程" \
"cd ${OUT_ROOT}/guideseq_input && \
python /lustre/home/acct-yutingshuai/yutingshuai/application/NGS_SYT/guide_seq_nr/guideseq-2/guideseq/guideseq.py main \
-m ${MANIFEST} \
--step align+identify+visualize" \
"RUN_GUIDESEQ_MAIN"

# ==================== 清理和报告 ====================
echo "=== [$(date)] GUIDE-seq分析流程完成 ==="
echo "输出目录:"
echo "  - cutadapt demux结果: ${CUTADAPT_OUT}"
echo "  - UMI提取结果: ${UMI_EXTRACTED_OUT}"
echo "  - GUIDE-seq分析结果: ${OUT_ROOT}/identified/ 和 ${OUT_ROOT}/visualization/"
echo "Manifest文件位置: ${MANIFEST}"
echo "=== 分析结束 ==="