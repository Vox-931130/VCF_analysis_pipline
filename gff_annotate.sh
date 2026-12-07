#!/bin/bash
# ==============================================================================
# 檔案名稱: gff_annotate.sh
# 功能說明: 依據 GFF3 的 CDS 座標比對 VCF 位點，於 INFO 欄位標記 VIRAL_PROTEIN
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/contig.sh"

if ! declare -f log_message >/dev/null 2>&1; then
    source "$CODE_DIR/record.sh"
fi

GFF_ANNOTATED_TMP_DIR="$TMP_DIR/gff_annotated"
mkdir -p "$GFF_ANNOTATED_TMP_DIR"

log_message "INFO" "開始執行 GFF3 病毒蛋白座標註解..."

# 1. 取得 02_Reference 下的 GFF3 檔案與輸入 VCF 檔案
shopt -s nullglob
GFF_FILES=("$REF_DIR"/*.gff3)
VCF_FILES=("$SAMPLE_VCF_DIR"/*.vcf "$SAMPLE_VCF_DIR"/*.vcf.gz)
shopt -u nullglob

if [ ${#GFF_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到 GFF3 參考檔，請檢查路徑: $REF_DIR"
    exit 1
fi

if [ ${#VCF_FILES[@]} -eq 0 ]; then
    log_message "ERROR" "找不到任何輸入 VCF 檔，請檢查路徑: $SAMPLE_VCF_DIR"
    exit 1
fi

GFF_FILE="${GFF_FILES[0]}"
log_message "INFO" "使用 GFF3 參考檔: $GFF_FILE"

# 2. 提取 GFF3 中 CDS 區段建立暫存 BED 檔
TMP_BED="$TMP_DIR/shared_virus_cds.bed"
awk -F'\t' '$0 !~ /^#/ && $3 == "CDS" {
    chrom = $1;
    sub(/\r$/, "", chrom);
    start = $4 + 0;
    end = $5 + 0;
    name = "Unknown";

    if ($9 ~ /product=/) {
        match($9, /product=([^;]+)/, arr);
        name = arr[1];
    } else if ($9 ~ /gene=/) {
        match($9, /gene=([^;]+)/, arr);
        name = arr[1];
    } else if ($9 ~ /Name=/) {
        match($9, /Name=([^;]+)/, arr);
        name = arr[1];
    }

    gsub(/ /, "_", name);
    printf "%s\t%d\t%d\t%s\n", chrom, start - 1, end, name;
}' "$GFF_FILE" > "$TMP_BED"

CDS_COUNT=$(wc -l < "$TMP_BED" | tr -d ' \t\r')
log_message "INFO" "已從 GFF3 提取 ${CDS_COUNT} 筆 CDS 區段資訊。"

# 3. 逐一處理 VCF 檔案並寫入 VIRAL_PROTEIN 註解（維持 Tab 分隔 OFS='\t'）
PROCESSED_COUNT=0
for VCF_PATH in "${VCF_FILES[@]}"; do
    [ -e "$VCF_PATH" ] || continue

    VCF_BASENAME=$(basename "$VCF_PATH")
    SAMPLE_NAME="${VCF_BASENAME%.vcf.gz}"
    SAMPLE_NAME="${SAMPLE_NAME%.vcf}"

    OUT_TMP_VCF="$GFF_ANNOTATED_TMP_DIR/${SAMPLE_NAME}_gff_ann.vcf"
    TMP_FINAL_VCF="$TMP_DIR/.tmp_final_${SAMPLE_NAME}.vcf"

    log_message "INFO" "正在進行 GFF3 蛋白註解: $VCF_BASENAME"

    if [[ "$VCF_PATH" == *.gz ]]; then
        READ_STREAM="zcat \"$VCF_PATH\""
    else
        READ_STREAM="cat \"$VCF_PATH\""
    fi

    eval "$READ_STREAM" | awk -F'[ \t]+' -v OFS='\t' '
    FNR == NR {
        c[FNR] = $1;
        s[FNR] = $2 + 0;
        e[FNR] = $3 + 0;
        name[FNR] = $4;
        n = FNR;
        next;
    }
    {
        sub(/\r$/, "", $0);

        if ($0 ~ /^##/) {
            out_line = $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8;
        for (k = 9; k <= NF; k++) {
            out_line = out_line "\t" $k;
        }
        print out_line;
            next;
        }
        if ($0 ~ /^#CHROM/) {
            print "##INFO=<ID=VIRAL_PROTEIN,Number=1,Type=String,Description=\"Annotated viral protein from GFF3\">";
            print $0;
            next;
        }
        if ($0 ~ /^#/) {
            print $0;
            next;
        }

        chrom = $1;
        sub(/\r$/, "", chrom);
        pos = $2 + 0;

        annotated_protein = ".";
        for (i = 1; i <= n; i++) {
            if (chrom == c[i] && pos >= s[i] && pos <= e[i]) {
                annotated_protein = name[i];
                break;
            }
        }

        if (annotated_protein != ".") {
            if ($8 == ".") {
                $8 = "VIRAL_PROTEIN=" annotated_protein;
            } else {
                $8 = $8 ";VIRAL_PROTEIN=" annotated_protein;
            }
        }

        print $0;
    }' "$TMP_BED" - > "$TMP_FINAL_VCF"

    mv "$TMP_FINAL_VCF" "$OUT_TMP_VCF"
    log_location "$OUT_TMP_VCF"
    PROCESSED_COUNT=$((PROCESSED_COUNT + 1))
done

rm -f "$TMP_BED"
log_message "SUCCESS" "GFF3 蛋白註解完成，共處理 ${PROCESSED_COUNT} 個 VCF 樣本。"
