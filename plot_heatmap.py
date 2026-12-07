#!/usr/bin/env python3
# ==============================================================================
# 檔案名稱: plot_heatmap.py
# 功能說明: 解析 GFF3 基因座標與最終註解 VCF，繪製基因軌道與跨樣本變異密度互動熱圖
# ==============================================================================

import argparse
import gzip
import os
import sys
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots


def parse_args():
    # 推導預設相對路徑，方便在沒有傳參數時也能直接單獨執行
    code_dir = os.path.dirname(os.path.abspath(__file__))
    base_dir = os.path.dirname(code_dir)
    default_ref_dir = os.path.join(base_dir, "02_Reference")
    default_vcf_dir = os.path.join(base_dir, "03_Output_Annotated_VCF")
    default_out_dir = os.path.join(base_dir, "04_Output_Reports")

    default_gff = None
    if os.path.isdir(default_ref_dir):
        gffs = [f for f in os.listdir(default_ref_dir) if f.endswith(".gff3")]
        if gffs:
            default_gff = os.path.join(default_ref_dir, sorted(gffs)[0])

    parser = argparse.ArgumentParser(
        description="Generate Multi-Sample Genomic Variant Density & Gene Track Heatmap"
    )
    parser.add_argument("--gff", default=default_gff, help="GFF3 參考註解檔路徑")
    parser.add_argument("--vcf-dir", default=default_vcf_dir, help="已註解 VCF 資料夾路徑")
    parser.add_argument("--out-dir", default=default_out_dir, help="HTML 報告輸出資料夾路徑")
    parser.add_argument(
        "--window-size",
        type=int,
        default=int(os.environ.get("HEATMAP_WINDOW_SIZE", 1000)),
        help="基因組滑動窗口大小 (bp)，預設 1000",
    )
    return parser.parse_args()


def parse_gff3(gff_path):
    viral_genes = []
    max_coord = 0
    color_pool = [
        "#7ec0ee", "#ff8282", "#98fb98", "#dda0dd", "#f0e68c",
        "#ffb347", "#87cefa", "#b0e0e6", "#f4a460", "#c3b1e1"
    ]

    with open(gff_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            feature_type = parts[2]
            end_coord = int(parts[4])
            max_coord = max(max_coord, end_coord)

            # 優先抓取 gene 層級；若 GFF3 僅有 CDS 則於後續備援處理
            if feature_type == "gene":
                start = int(parts[3])
                end = end_coord
                attr = parts[8]
                gene_name = f"Gene_{len(viral_genes) + 1}"

                for item in attr.split(";"):
                    if item.startswith("Name=") or item.startswith("gene="):
                        gene_name = item.split("=", 1)[1]
                        break
                    elif item.startswith("ID="):
                        gene_name = item.split("=", 1)[1]

                color = color_pool[len(viral_genes) % len(color_pool)]
                viral_genes.append((gene_name, start, end, color))

    # 若 GFF3 檔中沒有標註 feature == 'gene'，改以 'CDS' 作為軌道顯示備援
    if not viral_genes:
        with open(gff_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.strip().split("\t")
                if len(parts) >= 9 and parts[2] == "CDS":
                    start = int(parts[3])
                    end = int(parts[4])
                    attr = parts[8]
                    gene_name = f"CDS_{len(viral_genes) + 1}"
                    for item in attr.split(";"):
                        if item.startswith("product=") or item.startswith("gene=") or item.startswith("Name="):
                            gene_name = item.split("=", 1)[1]
                            break
                    color = color_pool[len(viral_genes) % len(color_pool)]
                    viral_genes.append((gene_name, start, end, color))

    genome_length = max_coord if max_coord > 0 else 30000
    return viral_genes, genome_length


def clean_sample_name(filename):
    name = filename
    for suffix in ["_annotated.vcf.gz", "_annotated.vcf", ".ann.vcf.gz", ".ann.vcf", ".vcf.gz", ".vcf"]:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name


def open_vcf(filepath):
    if filepath.endswith(".gz"):
        return gzip.open(filepath, "rt", encoding="utf-8", errors="replace")
    return open(filepath, "r", encoding="utf-8", errors="replace")


def main():
    args = parse_args()

    if not args.gff or not os.path.isfile(args.gff):
        print(f"[ERROR] 找不到有效的 GFF3 檔案: {args.gff}", file=sys.stderr)
        sys.exit(1)

    if not os.path.isdir(args.vcf_dir):
        print(f"[ERROR] 找不到 VCF 資料夾: {args.vcf_dir}", file=sys.stderr)
        sys.exit(1)

    os.makedirs(args.out_dir, exist_ok=True)

    # 1. 解析 GFF3
    viral_genes, genome_length = parse_gff3(args.gff)
    window_size = max(1, args.window_size)

    # 2. 建立 Genomic Windows 與變異計數矩陣
    num_windows = (genome_length // window_size) + 1
    window_labels = []
    for i in range(num_windows):
        start = i * window_size + 1
        end = min((i + 1) * window_size, genome_length)
        if start <= genome_length:
            window_labels.append(f"{start}-{end}")

    actual_num_windows = len(window_labels)

    vcf_files = sorted(
        f for f in os.listdir(args.vcf_dir)
        if f.endswith(".vcf") or f.endswith(".vcf.gz")
    )
    if not vcf_files:
        print(f"[ERROR] 在 {args.vcf_dir} 中找不到任何 VCF 檔案。", file=sys.stderr)
        sys.exit(1)

    sample_names = [clean_sample_name(f) for f in vcf_files]
    heatmap_matrix = pd.DataFrame(0, index=sample_names, columns=window_labels)

    for vcf_file, sample_name in zip(vcf_files, sample_names):
        vcf_path = os.path.join(args.vcf_dir, vcf_file)
        with open_vcf(vcf_path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.strip().split("\t")
                if len(parts) >= 2:
                    try:
                        pos = int(parts[1])
                        window_idx = (pos - 1) // window_size
                        if 0 <= window_idx < actual_num_windows:
                            heatmap_matrix.loc[sample_name, window_labels[window_idx]] += 1
                    except ValueError:
                        continue

    # 3. 建立雙子圖：上方基因結構軌道 + 下方跨樣本變異密度熱圖
    fig = make_subplots(
        rows=2,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.12,
        row_heights=[0.25, 0.75],
    )

    gene_shapes = []
    for i, (name, start, end, color) in enumerate(viral_genes):
        gene_shapes.append(
            dict(
                type="rect",
                xref="x1",
                yref="y1",
                x0=start,
                y0=0.3,
                x1=end,
                y1=0.7,
                fillcolor=color,
                line=dict(color="black", width=1),
            )
        )

        if len(viral_genes) <= 4 or i < 2:
            fig.add_annotation(
                x=(start + end) / 2,
                y=0.5,
                text=name,
                showarrow=False,
                font=dict(size=9, color="black", family="Arial", weight="bold"),
                xref="x1",
                yref="y1",
            )
        else:
            is_upper = i % 2 == 0
            ax_y = 1.15 if is_upper else -0.15
            fig.add_annotation(
                x=(start + end) / 2,
                y=ax_y,
                text=name,
                showarrow=True,
                arrowhead=2,
                arrowsize=1,
                arrowwidth=1,
                arrowcolor="#666666",
                ax=0,
                ay=-18 if is_upper else 18,
                font=dict(size=8.5, color="black", family="Arial", weight="bold"),
                xref="x1",
                yref="y1",
            )

    fig.update_layout(shapes=gene_shapes)
    fig.update_xaxes(range=[0, genome_length], row=1, col=1, showticklabels=False, showgrid=False)
    fig.update_yaxes(showticklabels=False, range=[-0.4, 1.4], row=1, col=1, showgrid=False)

    fig.add_trace(
        go.Heatmap(
            z=heatmap_matrix.values,
            x=window_labels,
            y=sample_names,
            colorscale="Blues",
            colorbar=dict(
                title=f"Variants/{window_size}bp",
                len=0.75,
                y=0.3,
                x=1.06,
                xanchor="left",
            ),
            hovertemplate="Sample: %{y}<br>Region: %{x}<br>Variants: %{z}<extra></extra>",
        ),
        row=2,
        col=1,
    )

    # 依據樣本數量動態調整高度，確保多樣本時不會擁擠
    dynamic_height = max(520, 320 + len(sample_names) * 35)

    fig.update_layout(
        title=dict(
            text="<b>Multi-Sample Genomic Variant Density & Gene Track Report</b>",
            font=dict(size=15),
            x=0.05,
            y=0.95,
        ),
        height=dynamic_height,
        width=1120,
        template="plotly_white",
        margin=dict(t=80, b=60, l=110, r=90),
    )

    fig.update_xaxes(
        title_text="Genomic Coordinate (bp)",
        tickangle=-45,
        row=2,
        col=1,
        title_font=dict(size=11),
    )
    fig.update_yaxes(
        title_text="Samples",
        row=2,
        col=1,
        title_font=dict(size=11),
    )

    # 4. 輸出互動 HTML 檔案
    output_html_path = os.path.join(args.out_dir, "universal_genome_heatmap.html")
    fig.write_html(output_html_path)
    print(f"[SUCCESS] 互動熱圖報告已成功產出: {os.path.abspath(output_html_path)}")


if __name__ == "__main__":
    main()