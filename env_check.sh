#!/bin/bash
# ==============================================================================
# 檔案名稱: env_check.sh
# 功能說明: 檢查執行環境、外部工具 (Java, SnpEff, Python套件) 與輸入檔案完整性
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/contig.sh"

echo "--------------------------------------------------"
echo "[INFO] 開始執行環境與依賴套件檢查..."

# 1. 自動建立必要的輸出與紀錄資料夾
mkdir -p "$OUT_VCF_DIR" "$REPORT_DIR" "$SNPEFF_HTML_DIR" "$RECORD_DIR" "$TMP_DIR"

ERROR_COUNT=0

# 2. 檢查必要系統指令
for cmd in java python3 gzip; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "[ERROR] 找不到必要系統指令: $cmd"
        ERROR_COUNT=$((ERROR_COUNT + 1))
    fi
done

# 3. 檢查 SnpEff 主程式與設定檔是否存在
if [ -z "${SNPEFF_JAR:-}" ] || [ ! -f "$SNPEFF_JAR" ]; then
    echo "[ERROR] 找不到 SnpEff 主程式: ${SNPEFF_JAR:-<未設定>}"
    ERROR_COUNT=$((ERROR_COUNT + 1))
fi

if [ -z "${SNPEFF_CONFIG:-}" ] || [ ! -f "$SNPEFF_CONFIG" ]; then
    echo "[ERROR] 找不到 SnpEff 設定檔: ${SNPEFF_CONFIG:-<未設定>}"
    ERROR_COUNT=$((ERROR_COUNT + 1))
fi

# 4. 檢查 Python 必要套件 (numpy, pandas, plotly)
if command -v python3 >/dev/null 2>&1; then
    if ! python3 -c "import numpy, pandas, plotly" >/dev/null 2>&1; then
        echo "[ERROR] Python3 缺少必要套件（需安裝 numpy、pandas、plotly）。"
        ERROR_COUNT=$((ERROR_COUNT + 1))
    fi
fi

# 5. 檢查參考基因體與 GFF3 檔案
shopt -s nullglob
FASTA_FILES=("$REF_DIR"/*.fa "$REF_DIR"/*.fasta "$REF_DIR"/*.fna)
GFF_FILES=("$REF_DIR"/*.gff "$REF_DIR"/*.gff3)
VCF_FILES=("$SAMPLE_VCF_DIR"/*.vcf "$SAMPLE_VCF_DIR"/*.vcf.gz)
shopt -u nullglob

if [ "${#FASTA_FILES[@]}" -eq 0 ]; then
    echo "[ERROR] 參考資料目錄中找不到 FASTA 檔案: $REF_DIR"
    ERROR_COUNT=$((ERROR_COUNT + 1))
fi

if [ "${#GFF_FILES[@]}" -eq 0 ]; then
    echo "[ERROR] 參考資料目錄中找不到 GFF/GFF3 檔案: $REF_DIR"
    ERROR_COUNT=$((ERROR_COUNT + 1))
fi

if [ "${#VCF_FILES[@]}" -eq 0 ]; then
    echo "[ERROR] 輸入目錄中找不到 .vcf 或 .vcf.gz 檔案: $SAMPLE_VCF_DIR"
    ERROR_COUNT=$((ERROR_COUNT + 1))
fi

if [ "$ERROR_COUNT" -gt 0 ]; then
    echo "[FATAL] 環境檢查未通過（共發現 ${ERROR_COUNT} 項錯誤），管線終止。"
    echo "--------------------------------------------------"
    exit 1
fi

# 6. 記錄工具版本資訊
{
    echo "=== Environment & Tool Versions ($(date '+%Y-%m-%d %H:%M:%S')) ==="
    echo "[Java]"
    java -version 2>&1 | head -n 2 || true
    echo "[SnpEff]"
    java -jar "$SNPEFF_JAR" -version 2>&1 || true
    echo "[Python]"
    python3 --version 2>&1 || true
    python3 -c "import numpy, pandas, plotly; print('numpy:', numpy.__version__, 'pandas:', pandas.__version__, 'plotly:', plotly.__version__)" 2>&1 || true
} > "$TOOL_VERSION_LOG"

echo "[INFO] 環境與依賴套件檢查通過（共檢查 ${#VCF_FILES[@]} 份 VCF 樣本）。"
echo "--------------------------------------------------"
exit 0
