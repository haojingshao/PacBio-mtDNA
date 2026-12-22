# -*- coding: utf-8 -*-
import pysam
from collections import defaultdict
import sys

def count_indels(bam_file, ref_fasta, out_file):
    samfile = pysam.AlignmentFile(bam_file, "rb")
    ref = pysam.FastaFile(ref_fasta)
    coverage = defaultdict(int)
    ins_count = defaultdict(int)
    del_count = defaultdict(int)
    
    for read in samfile.fetch():
        if not read.cigar:
            continue
        
        ref_pos = read.reference_start  # 0-based起始位置
        
        for op, length in read.cigar:
            if op == 0:  # M: 匹配或错配
                for i in range(length):
                    coverage[(read.reference_name, ref_pos + i)] += 1
                ref_pos += length
                
            elif op == 1:  # I: 插入
                # 插入发生在ref_pos之后的位置（1-based表示为ref_pos+1）
                ins_count[(read.reference_name, ref_pos)] += 1
                
            elif op == 2:  # D: 缺失
                # 缺失的位置是当前ref_pos，影响length个碱基
                for i in range(length):
                    del_count[(read.reference_name, ref_pos + i)] += 1
                    coverage[(read.reference_name, ref_pos + i)] += 1
                ref_pos += length
                
            elif op == 3:  # N: 跳过（如内含子）
                ref_pos += length
    
    # 输出结果（1-based坐标）
    with open(out_file, "w") as f:
        f.write("CHROM\tPOS\tCOV\tINS\tDEL\tINS_RATIO\tDEL_RATIO\n")
        for chrom in samfile.references:
            chrom_length = samfile.get_reference_length(chrom)
            for pos in range(chrom_length):
                # 转换为1-based坐标
                pos_1based = pos + 1
                cov = coverage.get((chrom, pos), 0)
                ins = ins_count.get((chrom, pos), 0)
                dels = del_count.get((chrom, pos), 0)
                ins_ratio = ins / cov if cov > 0 else 0
                del_ratio = dels / cov if cov > 0 else 0
                f.write(f"{chrom}\t{pos_1based}\t{cov}\t{ins}\t{dels}\t{ins_ratio:.4f}\t{del_ratio:.4f}\n")
    
    samfile.close()
    ref.close()

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("用法: python test.py <input.bam> <reference.fa> <out.txt>")
        sys.exit(1)
    
    bam_file = sys.argv[1]
    ref_fasta = sys.argv[2]
    out_file = sys.argv[3]

count_indels(bam_file, ref_fasta, out_file)