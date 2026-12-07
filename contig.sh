#!/bin/bash
# ==============================================================================
# 檔案名稱: contig.sh
# 功能說明: 集中管理 VCF 分析管線的所有目錄路徑、檔案前綴與全域參數
# ==============================================================================

# 動態取得 05_Code 與專案根目錄的絕對路徑
CODE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$CODE_DIR")"

# 1. 輸入與參考資料目錄
SAMPLE_VCF_DIR="$BASE_DIR/01_Sample_VCF"
REF_DIR="$BASE_DIR/02_Reference"

# 2. 輸出結果與報告目錄
OUT_VCF_DIR="$BASE_DIR/03_Output_Annotated_VCF"
REPORT_DIR="$BASE_DIR/04_Output_Reports"
SNPEFF_HTML_DIR="$REPORT_DIR/snpeff_html"

# 3. 程式碼、日誌與外部工具目錄
RECORD_DIR="$BASE_DIR/06_Record"
SNPEFF_DIR="$BASE_DIR/snpEff"
SNPEFF_JAR="$SNPEFF_DIR/snpEff.jar"
SNPEFF_CONFIG="$SNPEFF_DIR/snpEff.config"

# 4. 暫存工作目錄
TMP_DIR="$BASE_DIR/.tmp_vcf_pipeline"

# 5. 日誌與統計報表檔案路徑
PIPELINE_LOG="$RECORD_DIR/pipeline_execution.log"
TOOL_VERSION_LOG="$RECORD_DIR/tools_version.txt"
SUMMARY_REPORT_TSV="$REPORT_DIR/vcf_summary_report.tsv"

# 6. 分析參數設定
SNPEFF_DB_NAME="my_virus"          # SnpEff 自建病毒資料庫名稱
SNPEFF_GENOME_DESC="Custom Virus"  # 寫入 snpEff.config 的描述
HEATMAP_WINDOW_SIZE=1000           # 變異密度熱圖的滑動窗口大小 (bp)

# 匯出所有關鍵變數供子程序使用
export CODE_DIR BASE_DIR SAMPLE_VCF_DIR REF_DIR OUT_VCF_DIR
export REPORT_DIR SNPEFF_HTML_DIR RECORD_DIR TMP_DIR
export SNPEFF_DIR SNPEFF_JAR SNPEFF_CONFIG
export PIPELINE_LOG TOOL_VERSION_LOG SUMMARY_REPORT_TSV
export SNPEFF_DB_NAME SNPEFF_GENOME_DESC HEATMAP_WINDOW_SIZE
