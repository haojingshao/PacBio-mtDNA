# -*- coding: utf-8 -*-
#!/usr/bin/env python3
import pysam
import sys
import re
from collections import defaultdict

def parse_cigar(cigar):
    """解析CIGAR字符串，生成参考位置到read位置的映射"""
    cigar_ops = re.findall(r'(\d+)([MIDNSHPX=])', cigar)
    ref_pos = 0  # 参考序列相对位置
    read_pos = 0  # 读段相对位置
    pos_map = {}  # {ref_pos: read_pos}, -1表示删除（参考有，读段无）

    for length, op in cigar_ops:
        length = int(length)
        if op in ['M', '=', 'X']:  # 匹配/错配（消耗参考和读段位置）
            for _ in range(length):
                pos_map[ref_pos] = read_pos
                ref_pos += 1
                read_pos += 1
        elif op == 'I':  # 插入（仅消耗读段位置）
            read_pos += length
        elif op == 'D':  # 删除（仅消耗参考位置）
            for _ in range(length):
                pos_map[ref_pos] = -1  # 标记删除
                ref_pos += 1
        elif op == 'N':  # 跳过区域（仅消耗参考位置）
            ref_pos += length
        elif op == 'S':  # 软剪辑（仅消耗读段位置）
            read_pos += length
        elif op in ['H', 'P']:  # 硬剪辑和填充（不消耗位置）
            pass
    return pos_map

def analyze_pair(fwd_read, rev_read, ref_seq):
    """分析一对reads的碱基匹配情况（负链已反转，直接使用）"""
    # 过滤未比对或不同参考序列的read对
    if (fwd_read.is_unmapped or rev_read.is_unmapped or
        fwd_read.reference_name != rev_read.reference_name):
        return None

    # 解析CIGAR字符串，获取位置映射
    fwd_cigar = parse_cigar(fwd_read.cigarstring)
    rev_cigar = parse_cigar(rev_read.cigarstring)

    # 参考序列上的比对范围
    fwd_start, fwd_end = fwd_read.reference_start, fwd_read.reference_end
    rev_start, rev_end = rev_read.reference_start, rev_read.reference_end

    # 计算重叠区域
    overlap_start = max(fwd_start, rev_start)
    overlap_end = min(fwd_end, rev_end)
    if overlap_start >= overlap_end:
        return None  # 无重叠区域

    # 初始化统计
    stats = {
        'pair_id': '/'.join(fwd_read.query_name.split('/')[:-1]),
        'total_ref_bases': 0,         # 重叠区域参考碱基数
        'both_matched': 0,            # 正负链都匹配
        'fwd_only_matched': 0,        # 仅正链匹配
        'rev_only_matched': 0,        # 仅负链匹配
        'neither_matched': 0,         # 都不匹配
        'fwd_insertions': sum(int(m[0]) for m in re.findall(r'(\d+)I', fwd_read.cigarstring)),
        'rev_insertions': sum(int(m[0]) for m in re.findall(r'(\d+)I', rev_read.cigarstring)),
        'fwd_deletions': sum(int(m[0]) for m in re.findall(r'(\d+)D', fwd_read.cigarstring)),
        'rev_deletions': sum(int(m[0]) for m in re.findall(r'(\d+)D', rev_read.cigarstring))
    }

    # 分析重叠区域每个参考位置
    for ref_global in range(overlap_start, overlap_end):
        stats['total_ref_bases'] += 1
        ref_base = ref_seq[ref_global].upper()

        # 转换为相对当前read的参考位置
        fwd_rel = ref_global - fwd_start
        rev_rel = ref_global - rev_start

        # 正链匹配判断
        fwd_match = False
        if fwd_rel in fwd_cigar:
            fwd_rpos = fwd_cigar[fwd_rel]
            if fwd_rpos != -1:  # 不是删除
                if 0 <= fwd_rpos < len(fwd_read.query_sequence):
                    fwd_base = fwd_read.query_sequence[fwd_rpos].upper()
                    fwd_match = (fwd_base == ref_base) or (ref_base == 'N') or (fwd_base == 'N')

        # 负链匹配判断（已反转，直接使用序列）
        rev_match = False
        if rev_rel in rev_cigar:
            rev_rpos = rev_cigar[rev_rel]
            if rev_rpos != -1:  # 不是删除
                if 0 <= rev_rpos < len(rev_read.query_sequence):
                    rev_base = rev_read.query_sequence[rev_rpos].upper()  # 无需反向互补
                    rev_match = (rev_base == ref_base) or (ref_base == 'N') or (rev_base == 'N')

        # 更新匹配类型统计
        if fwd_match and rev_match:
            stats['both_matched'] += 1
        elif fwd_match:
            stats['fwd_only_matched'] += 1
        elif rev_match:
            stats['rev_only_matched'] += 1
        else:
            stats['neither_matched'] += 1

    return stats

def main():
    if len(sys.argv) != 4:
        print(f"用法: {sys.argv[0]} <参考序列ref.fa> <BAM文件> <输出文件>")
        sys.exit(1)

    ref_path, bam_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]

    # 读取参考序列
    try:
        ref = pysam.FastaFile(ref_path)
        ref_chrom = ref.references[0]
        ref_seq = ref.fetch(ref_chrom)
    except Exception as e:
        print(f"参考序列读取失败: {e}")
        sys.exit(1)

    # 按ID分组正负链reads
    read_pairs = defaultdict(dict)  # {base_id: {'fwd': read, 'rev': read}}
    try:
        bam = pysam.AlignmentFile(bam_path, "rb")
        for read in bam:
            parts = read.query_name.split('/')
            if len(parts) >= 2 and parts[-1].lower() in ['fwd', 'rev']:
                base_id = '/'.join(parts[:-1])
                strand = parts[-1].lower()
                read_pairs[base_id][strand] = read
        bam.close()
    except Exception as e:
        print(f"BAM文件读取失败: {e}")
        sys.exit(1)

    # 生成结果
    results = []
    # 表头
    results.append("\t".join([
        "pair_id", "total_ref_bases", "both_matched",
        "fwd_only_matched", "rev_only_matched", "neither_matched",
        "fwd_insertions", "rev_insertions", "fwd_deletions", "rev_deletions"
    ]))

    # 处理每对reads
    valid_pairs = 0
    for base_id, strands in read_pairs.items():
        if 'fwd' in strands and 'rev' in strands:
            valid_pairs += 1
            stats = analyze_pair(strands['fwd'], strands['rev'], ref_seq)
            if stats:
                results.append("\t".join(map(str, [
                    stats['pair_id'],
                    stats['total_ref_bases'],
                    stats['both_matched'],
                    stats['fwd_only_matched'],
                    stats['rev_only_matched'],
                    stats['neither_matched'],
                    stats['fwd_insertions'],
                    stats['rev_insertions'],
                    stats['fwd_deletions'],
                    stats['rev_deletions']
                ])))

    # 保存结果
    with open(out_path, 'w') as f:
        f.write('\n'.join(results))
    print(f"处理完成，共 {valid_pairs} 对reads，结果保存到 {out_path}")

if __name__ == "__main__":
    main()
