#!/bin/bash
# ==============================================================================
# 檔案名稱: record.sh
# 功能說明: 統一管理管線執行日誌、狀態提示與產物路徑記錄
# ==============================================================================

# 若尚未載入 contig.sh，則自動載入
if [ -z "${BASE_DIR:-}" ]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    source "$SCRIPT_DIR/contig.sh"
fi

mkdir -p "$RECORD_DIR"
touch "$PIPELINE_LOG"

# 核心日誌寫入函式：同時輸出至終端機與日誌檔
log_message() {
    local level="$1"
    shift
    local msg="$*"
    local timestamp
    timestamp="$(date '+%Y-%m-%d %H:%M:%S')"
    local formatted_line="[$timestamp] [$level]$msg"

    case "$level" in
        ERROR|FATAL)
            echo "$formatted_line" >&2
            ;;
        *)
            echo "$formatted_line"
            ;;
    esac

    echo "$formatted_line" >> "$PIPELINE_LOG"
}

# 保留相容性介面，方便舊腳本邏輯轉移
log_history() {
    log_message "INFO" "$*"
}

log_location() {
    local target_path="$1"
    log_message "OUTPUT" "產物已寫入: $target_path"
}

log_section() {
    local title="$1"
    local line="=================================================="
    echo "$line" >> "$PIPELINE_LOG"
    log_message "INFO" "$title"
    echo "$line" >> "$PIPELINE_LOG"
}