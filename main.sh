#!/bin/bash
# ==============================================================================
# 檔案名稱: main.sh
# 功能說明: 整合式 VCF 分析管線主控腳本
#           流程: 設定載入 -> 環境檢查 -> GFF3 蛋白標記 -> SnpEff 預測
#                 -> 變異統計彙整 -> 互動熱圖繪製 -> 暫存清理
# ==============================================================================

set -euo pipefail

# 1. 載入全域設定檔與日誌模組
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/contig.sh"
source "$CODE_DIR/record.sh"

# 發生非預期中斷或錯誤時的收尾提示（保留 $TMP_DIR 方便除錯，正常結束則清理）
cleanup_on_error() {
    local exit_code=$?
    if [ "$exit_code" -ne 0 ]; then
        log_message "ERROR" "管線於執行過程中發生錯誤（Exit Code: $exit_code）。暫存檔保留於: $TMP_DIR"
        log_message "INFO" "請檢視執行日誌以排查問題: $PIPELINE_LOG"
    fi
}
trap cleanup_on_error EXIT

log_section "VCF 整合分析管線啟動"
log_message "INFO" "專案根目錄: $BASE_DIR"
log_message "INFO" "輸入 VCF 目錄: $SAMPLE_VCF_DIR"
log_message "INFO" "參考資料目錄: $REF_DIR"
log_message "INFO" "最終 VCF 輸出: $OUT_VCF_DIR"
log_message "INFO" "分析報告輸出: $REPORT_DIR"

# 2. 執行環境與依賴套件檢查
log_message "INFO" "[Step 1/5] 執行環境檢查..."
bash "$CODE_DIR/env_check.sh"
log_message "SUCCESS" "[Step 1/5] 環境檢查完成。"

# 3. 執行 GFF3 病毒蛋白座標標記
log_message "INFO" "[Step 2/5] 執行 GFF3 病毒蛋白註解..."
bash "$CODE_DIR/gff_annotate.sh"
log_message "SUCCESS" "[Step 2/5] GFF3 病毒蛋白註解完成。"

# 4. 執行 SnpEff 資料庫建置與突變影響預測
log_message "INFO" "[Step 3/5] 執行 SnpEff 建庫與變異影響預測..."
bash "$CODE_DIR/snpeff.sh"
log_message "SUCCESS" "[Step 3/5] SnpEff 預測完成。"

# 5. 彙整變異位點數、Variant Rate 與影響等級統計總表
log_message "INFO" "[Step 4/5] 彙整 VCF 變異統計總表..."
bash "$CODE_DIR/variant_stats.sh"
log_message "SUCCESS" "[Step 4/5] 變異統計總表完成。"

# 6. 呼叫 Python 繪製跨樣本變異密度互動熱圖
if [ -f "$CODE_DIR/plot_heatmap.py" ]; then
    log_message "INFO" "[Step 5/5] 執行跨樣本基因組變異密度熱圖繪製..."
    shopt -s nullglob
    GFF_CANDIDATES=("$REF_DIR"/*.gff3)
    shopt -u nullglob

    if [ ${#GFF_CANDIDATES[@]} -gt 0 ]; then
        python3 "$CODE_DIR/plot_heatmap.py" \
            --gff "${GFF_CANDIDATES[0]}" \
            --vcf-dir "$OUT_VCF_DIR" \
            --out-dir "$REPORT_DIR" \
            --window-size "$HEATMAP_WINDOW_SIZE" >> "$PIPELINE_LOG" 2>&1
        log_message "SUCCESS" "[Step 5/5] 互動熱圖產出完成。"
    else
        log_message "WARNING" "找不到 GFF3 檔案，略過熱圖繪製。"
    fi
else
    log_message "WARNING" "尚未找到 $CODE_DIR/plot_heatmap.py，略過熱圖繪製步驟。"
fi

# 7. 正常完成後清理暫存目錄
trap - EXIT
if [ -d "$TMP_DIR" ]; then
    rm -rf "$TMP_DIR"
    log_message "INFO" "已清理暫存目錄: $TMP_DIR"
fi

log_section "VCF 整合分析管線全部執行完畢"
log_message "INFO" "最終 VCF 位置: $OUT_VCF_DIR"
log_message "INFO" "統計報表位置: $SUMMARY_REPORT_TSV"
log_message "INFO" "SnpEff HTML 報告: $SNPEFF_HTML_DIR"
log_message "INFO" "完整執行日誌: $PIPELINE_LOG"