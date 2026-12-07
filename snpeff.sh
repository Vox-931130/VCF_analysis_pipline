#!/bin/bash
# ==============================================================================
# 檔案名稱: snpeff.sh
# 功能說明: 建立/更新 SnpEff 資料庫，並對已標記 GFF3 資訊的 VCF 執行影響預測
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

GFF_ANNOTATED_TMP_DIR="$TMP_DIR/gff_annotated"
SNPEFF_DB_DIR="$SNPEFF_DIR/data/${SNPEFF_DB_NAME}"

mkdir -p "$OUT_VCF_DIR" "$SNPEFF_HTML_DIR" "$SNPEFF_DB_DIR"

log_message "INFO" "開始執行 SnpEff 資料庫建置與突變影響預測..."

# 1. 取得參考基因體與 GFF3 檔案
shopt -s nullglob
FASTA_FILES=("$REF_DIR"/*.fasta "$REF_DIR"/*.fa)
GFF_FILES=("$REF_DIR"/*.gff3)
TMP_VCF_FILES=("$GFF_ANNOTATED_TMP_DIR"/*_gff_ann.vcf)
shopt -u nullglob

if [ ${#FASTA_FILES[@]} -eq 0 ] || [ ${#GFF_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到參考基因體 (.fasta/.fa) 或註解檔 (.gff3)，請檢查: $REF_DIR"
    exit 1
fi

if [ ${#TMP_VCF_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到已通過 GFF3 註解的中間 VCF 檔，請檢查: $GFF_ANNOTATED_TMP_DIR"
    exit 1
fi

FASTA_FILE="${FASTA_FILES[0]}"
GFF_FILE="${GFF_FILES[0]}"

# 2. 複製序列與註解檔至 SnpEff 資料庫目錄並更新 snpEff.config
cp "$FASTA_FILE" "$SNPEFF_DB_DIR/sequences.fa"
cp "$GFF_FILE" "$SNPEFF_DB_DIR/genes.gff"

if ! grep -q "^${SNPEFF_DB_NAME}\.genome" "$SNPEFF_CONFIG"; then
    {
        echo ""
        echo "${SNPEFF_DB_NAME}.genome : ${SNPEFF_GENOME_DESC}"
    } >> "$SNPEFF_CONFIG"
    log_message "INFO" "已於 snpEff.config 新增資料庫設定: ${SNPEFF_DB_NAME}"
fi

# 3. 建立 SnpEff 資料庫
log_message "INFO" "正在建置 SnpEff 資料庫 (${SNPEFF_DB_NAME})..."
if ! (cd "$SNPEFF_DIR" && java -jar "$SNPEFF_JAR" build -gff3 -v -noCheckCds -noCheckProtein "$SNPEFF_DB_NAME" >> "$PIPELINE_LOG" 2>&1); then
    log_message "ERROR" "SnpEff 資料庫 (${SNPEFF_DB_NAME}) 建立失敗，請查看日誌: $PIPELINE_LOG"
    exit 1
fi
log_message "SUCCESS" "SnpEff 資料庫 (${SNPEFF_DB_NAME}) 建立完成。"

# 4. 逐一執行 SnpEff 影響預測與 HTML 統計報告輸出
PROCESSED_COUNT=0
for ANN_IN_VCF in "${TMP_VCF_FILES[@]}"; do
    [ -e "$ANN_IN_VCF" ] || continue

    BASENAME=$(basename "$ANN_IN_VCF")
    SAMPLE_NAME="${BASENAME%_gff_ann.vcf}"

    FINAL_VCF="$OUT_VCF_DIR/${SAMPLE_NAME}_annotated.vcf"
    HTML_REPORT="$SNPEFF_HTML_DIR/${SAMPLE_NAME}_snpeff_summary.html"
    TMP_OUT_VCF="$TMP_DIR/.tmp_snpeff_${SAMPLE_NAME}.vcf"

    log_message "INFO" "正在執行 SnpEff 影響預測: $SAMPLE_NAME"

    if ! (cd "$SNPEFF_DIR" && java -jar "$SNPEFF_JAR" eff -v -stats "$HTML_REPORT" "$SNPEFF_DB_NAME" "$ANN_IN_VCF" > "$TMP_OUT_VCF" 2>> "$PIPELINE_LOG"); then
        log_message "ERROR" "樣本 $SAMPLE_NAME 執行 SnpEff 預測失敗。"
        exit 1
    fi

    mv "$TMP_OUT_VCF" "$FINAL_VCF"
    log_location "$FINAL_VCF"
    log_location "$HTML_REPORT"
    PROCESSED_COUNT=$((PROCESSED_COUNT + 1))
done

log_message "SUCCESS" "SnpEff 突變影響預測完成，共產出 ${PROCESSED_COUNT} 份最終註解 VCF。"