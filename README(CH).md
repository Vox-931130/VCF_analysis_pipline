# 🧬 病毒 VCF 變異註解與視覺化分析管線 (Viral VCF Annotation & Visualization Pipeline)

本專案是一套專為病毒基因體變異分析設計的自動化生物資訊管線（Pipeline）。透過整合自定義 GFF3 病毒蛋白座標標記、SnpEff 資料庫自動建置與突變影響預測、跨樣本變異統計彙整，以及基於 Plotly 的互動式基因組變異密度熱圖，協助研究人員從原始 VCF 檔案一鍵產出具備完整功能註解的 VCF 與多維度視覺化報告。

## 📋 目錄

- [分析流程架構](#-分析流程架構)
- [專案目錄結構](#-專案目錄結構)
- [環境需求與前置準備](#-環境需求與前置準備)
- [參數設定說明 (`contig.sh`)](#-參數設定說明-contigsh)
- [快速開始與執行方式](#-快速開始與執行方式)
- [輸出結果說明](#-輸出結果說明)
- [模組腳本總覽](#-模組腳本總覽)

## 🔄 分析流程架構

當啟動主控腳本時，管線會依序執行以下五個核心步驟：

```mermaid
graph TD
    A[01_Sample_VCF 原始變異檔 & 02_Reference 參考序列/GFF3] --> B(Step 1: env_check.sh 環境與檔案完整性檢查)
    B --> C(Step 2: gff_annotate.sh 依據 GFF3 CDS 標記 VIRAL_PROTEIN)
    C --> D(Step 3: snpeff.sh 自動建置 SnpEff 資料庫與突變影響預測)
    D --> E(Step 4: variant_stats.sh 彙整變異率與影響等級統計總表)
    E --> F(Step 5: plot_heatmap.py 繪製基因軌道與跨樣本變異密度熱圖)
    F --> G[產出最終註解 VCF、TSV 統計總表、HTML 報告與執行日誌]
```

1. **環境與依賴套件檢查 (`env_check.sh`)**：確認 `java`、`python3`、`gzip`、SnpEff 主程式與設定檔，以及 Python 套件（`numpy`、`pandas`、`plotly`）與輸入資料皆已就緒，並自動記錄工具版本。
2. **GFF3 病毒蛋白座標註解 (`gff_annotate.sh`)**：解析參考 GFF3 檔案中的 `CDS` 區段，比對每個變異位點座標，並於 VCF 的 `INFO` 欄位寫入 `VIRAL_PROTEIN=<蛋白名稱>` 標記。
3. **SnpEff 建庫與突變影響預測 (`snpeff.sh`)**：自動將參考基因體與 GFF3 匯入 SnpEff 目錄並更新 `snpEff.config`，建置自定義病毒資料庫後執行突變效應預測（`HIGH`、`MODERATE`、`LOW`、`MODIFIER`）與個別樣本的 HTML 統計報告。
4. **變異統計總表彙整 (`variant_stats.sh`)**：計算參考基因體總長度、各樣本總變異位點數、變異發生率（Variant Rate），以及各影響等級的變異數量分佈，輸出為標準 TSV 表格。
5. **跨樣本變異密度熱圖繪製 (`plot_heatmap.py`)**：結合 GFF3 基因結構軌道與滑動窗口（Sliding Window）變異計數，產出支援滑鼠懸停檢視的互動式 HTML 基因組變異密度熱圖。

## 📁 專案目錄結構

執行主程式後，系統會自動建立並維護以下標準化資料夾結構（所有核心程式碼預設放置於 `05_Code/` 目錄下）：

```text
Project_Root/
├── 01_Sample_VCF/                  # [輸入] 放置待分析的樣本 VCF 檔案 (.vcf / .vcf.gz)
├── 02_Reference/                   # [輸入] 放置病毒參考基因體 (.fa/.fasta/.fna) 與註解檔 (.gff/.gff3)
├── 03_Output_Annotated_VCF/        # [輸出] 包含 VIRAL_PROTEIN 與 SnpEff 註解的最終 VCF (*_annotated.vcf)
├── 04_Output_Reports/              # [輸出] 分析統計與視覺化報告
│   ├── snpeff_html/                #        各樣本 SnpEff 突變統計網頁報告 (*_snpeff_summary.html)
│   ├── vcf_summary_report.tsv      #        跨樣本變異位點數、Variant Rate 與影響等級總表
│   └── universal_genome_heatmap.html #      跨樣本基因組變異密度與基因結構互動熱圖
├── 05_Code/                        # [程式] 核心自動化管線腳本
│   ├── main.sh (或 main_2.sh)      #        主控執行腳本
│   ├── contig.sh                   #        全域目錄路徑與分析參數設定檔
│   ├── env_check.sh                #        環境、工具、Python 套件與輸入資料檢查腳本
│   ├── gff_annotate.sh             #        GFF3 CDS 病毒蛋白座標標記模組
│   ├── snpeff.sh                   #        SnpEff 資料庫建置與突變影響預測模組
│   ├── variant_stats.sh            #        VCF 變異統計總表彙整模組
│   ├── plot_heatmap.py             #        Plotly 基因軌道與變異密度互動熱圖繪製腳本
│   └── record.sh                   #        統一管理終端機輸出與執行日誌寫入的共用函式庫
├── 06_Record/                      # [紀錄] 執行日誌與版本追蹤
│   ├── pipeline_execution.log      #        完整管線執行過程與除錯日誌
│   └── tools_version.txt           #        執行當下的 Java、SnpEff 與 Python 套件版本紀錄
├── snpEff/                         # [工具] SnpEff 主程式目錄 (需包含 snpEff.jar 與 snpEff.config)
└── .tmp_vcf_pipeline/              # [暫存] 執行期間的中間檔案目錄（正常完成後自動清除）
```

## 🛠 環境需求與前置準備

### 1. 系統與命令列工具
- **Java (JRE/JDK 8 以上)**：用於執行 SnpEff。
- **Python 3**：用於執行基因組變異密度熱圖繪製。
- **gzip / zcat**：用於處理 `.vcf.gz` 壓縮檔。

### 2. Python 必要套件
請確保 Python 環境中已安裝以下資料處理與視覺化套件：
```bash
pip install numpy pandas plotly
```

### 3. SnpEff 軟體配置
- 請將解壓縮後的 `snpEff/` 資料夾放置於專案根目錄（`Project_Root/snpEff/`），並確認其中包含 `snpEff.jar` 與 `snpEff.config`（若存放位置不同，可於 `05_Code/contig.sh` 中調整 `SNPEFF_DIR` 路徑）。

## ⚙️ 參數設定說明 (`contig.sh`)

所有路徑與分析參數皆集中管理於 `05_Code/contig.sh`，您可依需求修改以下核心變數：

| 參數名稱 | 預設值 | 說明 |
| :--- | :--- | :--- |
| `SNPEFF_DB_NAME` | `"my_virus"` | SnpEff 自動建立的自定義病毒資料庫名稱。 |
| `SNPEFF_GENOME_DESC` | `"Custom Virus"` | 寫入 `snpEff.config` 的基因體描述文字。 |
| `HEATMAP_WINDOW_SIZE` | `1000` | 基因組變異密度熱圖的滑動窗口大小（單位：bp）。 |
| `SNPEFF_DIR` | `$BASE_DIR/snpEff` | SnpEff 軟體所在目錄路徑。 |

## 🚀 快速開始與執行方式

### 步驟 1：準備輸入與參考檔案
1. 將待分析的 VCF 檔案（支援 `.vcf` 或 `.vcf.gz`）放入 `01_Sample_VCF/`。
2. 將病毒參考基因體（`.fa` / `.fasta`）與對應的基因註解檔（`.gff3`）放入 `02_Reference/`。

### 步驟 2：啟動自動化分析主程式
在專案根目錄下執行主控腳本（請依實際檔名執行 `main.sh` 或 `main_2.sh`）：
```bash
bash 05_Code/main_2.sh
```
> **💡 除錯提示**：若管線在執行中途發生錯誤而中斷，系統會自動保留 `.tmp_vcf_pipeline/` 暫存目錄，並將詳細錯誤訊息寫入 `06_Record/pipeline_execution.log` 供排查。

## 📊 輸出結果說明

分析完成後，所有關鍵產物皆集中於以下目錄：

1. **最終註解 VCF (`03_Output_Annotated_VCF/<樣本名稱>_annotated.vcf`)**：
   - 保留原始變異資訊，並於 `INFO` 欄位新增 GFF3 比對得到的 `VIRAL_PROTEIN` 標籤，以及 SnpEff 預測的 `ANN` 胺基酸改變與影響等級註解。
2. **跨樣本變異統計總表 (`04_Output_Reports/vcf_summary_report.tsv`)**：
   - 包含欄位：`Sample`、`VCF_File`、`Genome_Length`、`Variant_Sites`、`Variant_Rate`（每多少鹼基發生 1 個變異）、`HIGH_Impact`、`MODERATE_Impact`、`LOW_Impact` 與 `MODIFIER_Impact`。
3. **互動式基因組變異密度熱圖 (`04_Output_Reports/universal_genome_heatmap.html`)**：
   - 上方軌道顯示由 GFF3 解析出的病毒基因/CDS 結構區塊；下方熱圖呈現各樣本在每個基因組區間（Window）內的變異數量分佈，可直接以瀏覽器開啟進行縮放與數值檢視。
4. **SnpEff 單樣本詳細報表 (`04_Output_Reports/snpeff_html/<樣本名稱>_snpeff_summary.html`)**：
   - 提供鹼基替換類型（Ts/Tv）、變異區域分佈（外顯子、基因間區等）與密碼子改變的詳細統計圖表。

## 🧩 模組腳本總覽

| 腳本名稱 | 功能定位 | 單獨呼叫語法範例 |
| :--- | :--- | :--- |
| `main_2.sh` | 主控管線，串接環境檢查、註解、統計與繪圖全流程 | `bash 05_Code/main_2.sh` |
| `contig.sh` | 集中管理目錄路徑、日誌路徑與分析參數變數 | 由其他腳本透過 `source` 載入 |
| `record.sh` | 提供格式化日誌輸出 (`log_message`、`log_section`) | 由其他腳本透過 `source` 載入 |
| `env_check.sh` | 檢查系統指令、Python 套件、SnpEff 與輸入檔案 | `bash 05_Code/env_check.sh` |
| `gff_annotate.sh` | 解析 GFF3 CDS 並於 VCF 寫入 `VIRAL_PROTEIN` | `bash 05_Code/gff_annotate.sh` |
| `snpeff.sh` | 自動建置 SnpEff 病毒庫並執行變異影響預測 | `bash 05_Code/snpeff.sh` |
| `variant_stats.sh` | 計算基因體長度、Variant Rate 並產出 TSV 總表 | `bash 05_Code/variant_stats.sh` |
| `plot_heatmap.py` | 繪製基因軌道與多樣本變異密度互動 HTML 熱圖 | `python3 05_Code/plot_heatmap.py --window-size 1000` |
