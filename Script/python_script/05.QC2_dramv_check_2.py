#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import sys
from collections import defaultdict
from Bio import SeqIO

def eprint(*a, **k):
    print(*a, file=sys.stderr, **k)

def must_exist(path, desc):
    if not os.path.exists(path):
        eprint(f"[ERROR] {desc} 不存在: {path}")
        sys.exit(1)

def norm_contig_from_gene(gene_id: str) -> str:
    """从基因ID还原 contigID：仅去掉最后一个'-'及其右侧"""
    gene_id = gene_id.strip().split()[0]     # 去掉空白后的尾注
    gene_id = gene_id.split('||')[0]         # 去掉 VirSorter 的 '||' 后缀（若有）
    if '-' in gene_id:
        return gene_id.rsplit('-', 1)[0]
    return gene_id

def main():
    parser = argparse.ArgumentParser(description="Q2-Dram_v_suspect (健壮版)")
    parser.add_argument('--dram','-d',required=True, help='DRAM-v 分片目录（里面应有 annotate/）或直接传 annotate/ 目录')
    parser.add_argument('--output','-o',required=True, help='输出可疑 contig 列表文件')
    parser.add_argument('--threshold', type=float, default=0.15, help='可疑评分阈值，默认 0.15 = sus_gene_count / protein_count')
    args = parser.parse_args()

    # 允许 -d 直接给到 annotate 目录，或其父目录
    annot_dir = args.dram
    if os.path.basename(os.path.normpath(annot_dir)) != "annotate":
        annot_dir = os.path.join(args.dram, "annotate")

    annotations_tsv = os.path.join(annot_dir, "annotations.tsv")
    genes_faa       = os.path.join(annot_dir, "genes.faa")

    must_exist(annot_dir, "annotate 目录")
    must_exist(annotations_tsv, "annotations.tsv")
    must_exist(genes_faa, "genes.faa")

    # 可疑关键词（统一小写比较）
    sus_list = {
        "carbohydrate kinase","carbohydrate-kinase",
        "glycosyltransferase","glycosyl transferase","glycosyl transferaseendonuclease",
        "nucleotide sugar epimerase","nucleotide sugar-epimerase",
        "nucleotide-sugar epimerase","nucleotide-sugar-epimerase",
        "nucleotidyltransferase","nucleotidyl transferase","nucleotidyl-transferase",
        "plasmid stability","endonuclease"
    }

    # 读取 annotations.tsv，统计每个 contig 的“可疑基因数”
    seq_inf = defaultdict(int)
    with open(annotations_tsv, 'r', encoding='utf-8', errors='ignore') as f:
        header = f.readline().rstrip('\n').split('\t')
        # 可能的列名（不同版本有差异），优先选择能表达“基因ID”的列
        candidates = ["gene_id", "gene", "orf", "peg_id", "protein_id", "query_name"]
        gene_idx = None
        for name in candidates:
            if name in header:
                gene_idx = header.index(name)
                break
        # 如果没有标准列，就退回到第一列（和你原脚本一致）
        if gene_idx is None:
            gene_idx = 0

        for line in f:
            line_lc = line.lower()
            # 是否包含任一可疑词
            if not any(s in line_lc for s in sus_list):
                continue
            cols = line.rstrip('\n').split('\t')
            if gene_idx >= len(cols):
                continue
            gene_id = cols[gene_idx]
            contig = norm_contig_from_gene(gene_id)
            seq_inf[contig] += 1

    # 读取 genes.faa，统计每个 contig 的蛋白数量
    protein_inf = defaultdict(int)
    for record in SeqIO.parse(genes_faa, "fasta"):
        rid = record.id.strip().split()[0].split('||')[0]
        contig = norm_contig_from_gene(rid)
        protein_inf[contig] += 1

    # 计算分数并输出
    out_path = args.output
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    n_written = 0
    skipped_zero_prot = 0

    with open(out_path, 'w') as out:
        for contig, sus_cnt in seq_inf.items():
            prot_cnt = protein_inf.get(contig, 0)
            if prot_cnt == 0:
                skipped_zero_prot += 1
                # 也可以改为：直接判可疑写出，或给一个极大分值
                # out.write(f"{contig}\n"); n_written += 1; continue
                continue
            score = sus_cnt / prot_cnt
            if score > args.threshold:
                out.write(f"{contig}\n")
                n_written += 1

    eprint(f"[INFO] 有可疑基因的 contig 数: {len(seq_inf)}")
    eprint(f"[INFO] 无蛋白记录而被跳过的 contig 数: {skipped_zero_prot}")
    eprint(f"[INFO] 输出到: {out_path}  （写入 {n_written} 条, 阈值={args.threshold}）")

if __name__ == "__main__":
    main()
