#!/bin/bash
# ==============================================================================
# 檔案名稱: variant_stats.sh
# 功能說明: 彙整各樣本 VCF 變異位點數、Variant Rate 與 SnpEff 影響等級統計總表
# ==============================================================================

set -euo pipefail

# 若尚未載入設定與日誌模組，則自動載入
if [ -z "${BASE_DIR:-}" ]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    source "$SCRIPT_DIR/contig.sh"
fi

if ! declare -f log_message >/dev/null 2>&1; then
    source "$CODE_DIR/record.sh"
fi

mkdir -p "$REPORT_DIR"

log_message "INFO" "開始彙整 VCF 變異統計總表..."

# 1. 取得參考基因體並計算總長度 (bp)
shopt -s nullglob
FASTA_FILES=("$REF_DIR"/*.fasta "$REF_DIR"/*.fa)
FINAL_VCF_FILES=("$OUT_VCF_DIR"/*_annotated.vcf)
shopt -u nullglob

if [ ${#FASTA_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到參考基因體 (.fasta/.fa)，無法計算 Variant Rate: $REF_DIR"
    exit 1
fi

if [ ${#FINAL_VCF_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到最終註解 VCF 檔案，請檢查: $OUT_VCF_DIR"
    exit 1
fi

FASTA_FILE="${FASTA_FILES[0]}"
GENOME_LEN=$(awk '!/^>/ {
    gsub(/\r/, "", $0);
    total += length($0);
}
END {
    print total + 0;
}' "$FASTA_FILE")

log_message "INFO" "參考基因體 ($FASTA_FILE) 總長度: ${GENOME_LEN} bp"

# 2. 建立統計總表標頭
echo -e "Sample\tVCF_File\tGenome_Length\tVariant_Sites\tVariant_Rate\tHIGH_Impact\tMODERATE_Impact\tLOW_Impact\tMODIFIER_Impact" > "$SUMMARY_REPORT_TSV"

# 3. 逐一統計各樣本 VCF
SAMPLE_COUNT=0
for VCF_FILE in "${FINAL_VCF_FILES[@]}"; do
    [ -e "$VCF_FILE" ] || continue

    VCF_BASENAME=$(basename "$VCF_FILE")
    SAMPLE_NAME="${VCF_BASENAME%_annotated.vcf}"

    VAR_COUNT=$(grep -v "^#" "$VCF_FILE" | wc -l | tr -d ' \t\r')
    HIGH_COUNT=$(grep -v "^#" "$VCF_FILE" | grep -c "|HIGH|" || true)
    MOD_COUNT=$(grep -v "^#" "$VCF_FILE" | grep -c "|MODERATE|" || true)
    LOW_COUNT=$(grep -v "^#" "$VCF_FILE" | grep -c "|LOW|" || true)
    MODIFIER_COUNT=$(grep -v "^#" "$VCF_FILE" | grep -c "|MODIFIER|" || true)

    # 計算 Variant Rate (1 variant every X bases)
    if [[ "$GENOME_LEN" =~ ^[0-9]+$ ]] && [ "$GENOME_LEN" -gt 0 ] && [[ "$VAR_COUNT" =~ ^[0-9]+$ ]]; then
        if [ "$VAR_COUNT" -gt 0 ]; then
            BASE_INTERVAL=$(LC_NUMERIC="C" awk -v vc="$VAR_COUNT" -v gl="$GENOME_LEN" 'BEGIN {printf "%.0f", gl / vc}')
            VAR_RATE="1 variant every ${BASE_INTERVAL} bases"
        else
            VAR_RATE="No variants"
        fi
    else
        VAR_RATE="N/A"
    fi

    echo -e "${SAMPLE_NAME}\t${VCF_BASENAME}\t${GENOME_LEN}\t${VAR_COUNT}\t${VAR_RATE}\t${HIGH_COUNT}\t${MOD_COUNT}\t${LOW_COUNT}\t${MODIFIER_COUNT}" >> "$SUMMARY_REPORT_TSV"
    log_message "INFO" "樣本 ${SAMPLE_NAME}: 變異數=${VAR_COUNT} | ${VAR_RATE}"
    SAMPLE_COUNT=$((SAMPLE_COUNT + 1))
done

log_location "$SUMMARY_REPORT_TSV"
log_message "SUCCESS" "VCF 變異統計總表產出完成，共彙整 ${SAMPLE_COUNT} 個樣本。"