# -*- coding: utf-8 -*-
#!/usr/bin/env python3
import pysam
import sys
import re
import sqlite3
from collections import defaultdict

def parse_cigar(cigar):
    """解析CIGAR字符串，返回操作列表"""
    return re.findall(r'(\d+)([MIDNSHPX=])', cigar)

def get_variations(read, ref_seq, sm_values ,sx_values):
    """
    分析单个read的变异情况
    返回: 包含错配、插入、删除信息的字典
    """
    if read.is_unmapped:
        return None
    
    variations = {
        'mismatches': [],  # [(ref_pos, read_base, ref_base, quality), ...]
        'insertions': [],  # [(ref_pos, inserted_bases, qualities), ...]
        'deletions': []    # [(ref_pos, deleted_length, ref_bases), ...]
    }
    
    cigar_ops = parse_cigar(read.cigarstring)
    ref_pos = read.reference_start  # 参考序列上的绝对位置
    read_pos = 0                    # read上的位置
    
    for length, op in cigar_ops:
        length = int(length)
        
        if op in ['M', 'X', '=']:  # 匹配/错配
            for _ in range(length):
                # 获取参考碱基和read碱基
                ref_base = ref_seq[ref_pos].upper() if ref_pos < len(ref_seq) else 'N'
                read_base = read.query_sequence[read_pos].upper() if read_pos < len(read.query_sequence) else 'N'
                
                # 错配判断 (不考虑N)
                if op == 'X' or (op == 'M' and read_base != ref_base and read_base != 'N' and ref_base != 'N'):
                    # 获取质量值 (Phred+33编码)
                    quality = ord(read.qual[read_pos]) - 33 if read_pos < len(read.qual) else 0
                    variations['mismatches'].append((ref_pos, read_base, ref_base, quality,
                                                    sm_values[read_pos] if read_pos < len(sm_values) else 0,
                                                    sx_values[read_pos] if read_pos < len(sx_values) else 0))
                
                ref_pos += 1
                read_pos += 1
                
        elif op == 'I':  # 插入
            # 插入发生在当前参考位置之后
            inserted_bases = read.query_sequence[read_pos:read_pos+length]
            qualities = [ord(q) - 33 for q in read.qual[read_pos:read_pos+length]] if read.qual else [0]*length
            
            # 获取插入区域的SM值和SX值
            sm_insert = []
            sx_insert = []
            for i in range(read_pos, read_pos + length):
                sm_insert.append(sm_values[i] if i < len(sm_values) else 0)
                sx_insert.append(sx_values[i] if i < len(sx_values) else 0)
            
            # 仅添加一次包含SM/SX的插入信息
            variations['insertions'].append((ref_pos - 1, inserted_bases, qualities, sm_insert, sx_insert))
            read_pos += length
            
        elif op == 'D':  # 删除
            # 记录删除的参考碱基
            deleted_bases = []
            for i in range(length):
                if ref_pos + i < len(ref_seq):
                    deleted_bases.append(ref_seq[ref_pos + i].upper())
                else:
                    deleted_bases.append('N')
            variations['deletions'].append((ref_pos, length, ''.join(deleted_bases)))
            ref_pos += length
            
        elif op == 'N':  # 跳过区域
            ref_pos += length
            
        elif op == 'S':  # 软剪辑
            read_pos += length
            
        # 忽略硬剪辑(H)和填充(P)
    
    return variations

def compare_strands(fwd_vars, rev_vars):
    """比较正负链在相同位置的变异"""
    common = {
        'mismatches': 0,
        'insertions': 0,
        'deletions': 0
    }
    
    # 比较错配
    fwd_mismatch_pos = set(pos for pos, _, _, _, _, _ in fwd_vars['mismatches'])
    rev_mismatch_pos = set(pos for pos, _, _, _, _, _ in rev_vars['mismatches'])
    common['mismatches'] = len(fwd_mismatch_pos & rev_mismatch_pos)
    
    # 比较插入 (插入位置记录的是插入前的参考位置)
    fwd_insert_pos = set(pos for pos, _, _, _, _ in fwd_vars['insertions'])
    rev_insert_pos = set(pos for pos, _, _, _, _ in rev_vars['insertions'])
    common['insertions'] = len(fwd_insert_pos & rev_insert_pos)
    
    # 比较删除 (检查删除区域是否重叠)
    fwd_deletion_ranges = [(pos, pos + length - 1) for pos, length, _ in fwd_vars['deletions']]
    rev_deletion_ranges = [(pos, pos + length - 1) for pos, length, _ in rev_vars['deletions']]
    
    common_deletions = 0
    for f_start, f_end in fwd_deletion_ranges:
        for r_start, r_end in rev_deletion_ranges:
            if not (f_end < r_start or f_start > r_end):
                common_deletions += 1
                break  # 每个正向删除只计数一次
    
    common['deletions'] = common_deletions
    return common

# 修复：修改数据库列名，避免使用SQL关键字"values"
def init_sm_sx_db(sm_path, sx_path, db_path):
    """将SM/SX值存入SQLite数据库"""
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
    # 将"values"改为"value_list"避免关键字冲突
    c.execute('''CREATE TABLE IF NOT EXISTS sm (read_id TEXT PRIMARY KEY, value_list TEXT)''')
    c.execute('''CREATE TABLE IF NOT EXISTS sx (read_id TEXT PRIMARY KEY, value_list TEXT)''')
    
    # 插入SM值
    with open(sm_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) == 2:
                read_id, sm_str = parts
                sm_str1 = sm_str[7:]  # 移除"sm:"前缀
                # 同步修改列名
                c.execute("INSERT OR IGNORE INTO sm VALUES (?, ?)", (read_id, sm_str1))
    
    # 插入SX值
    with open(sx_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) == 2:
                read_id, sx_str = parts
                sx_str1 = sx_str[7:]  # 移除"sx:"前缀
                # 同步修改列名
                c.execute("INSERT OR IGNORE INTO sx VALUES (?, ?)", (read_id, sx_str1))
    
    conn.commit()
    conn.close()

def get_sm_values(read_id, db_path):
    """从数据库查询SM值"""
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
    # 查询时使用修改后的列名
    c.execute("SELECT value_list FROM sm WHERE read_id = ?", (read_id,))
    result = c.fetchone()
    conn.close()
    if result:
        return list(map(float, result[0].split(',')))
    return []

def get_sx_values(read_id, db_path):
    """从数据库查询SX值"""
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
    # 查询时使用修改后的列名
    c.execute("SELECT value_list FROM sx WHERE read_id = ?", (read_id,))
    result = c.fetchone()
    conn.close()
    if result:
        return list(map(float, result[0].split(',')))
    return []

def process_pair(base_id, fwd_read, rev_read, ref_seq, db_path, detail_f, summary_f):
    """处理单对read并写入结果"""
    # 从数据库获取SM/SX值
    fwd_sm = get_sm_values(fwd_read.query_name, db_path)
    rev_sm = get_sm_values(rev_read.query_name, db_path)
    fwd_sx = get_sx_values(fwd_read.query_name, db_path)
    rev_sx = get_sx_values(rev_read.query_name, db_path)
    
    # 分析变异
    fwd_vars = get_variations(fwd_read, ref_seq, fwd_sm, fwd_sx)
    rev_vars = get_variations(rev_read, ref_seq, rev_sm, rev_sx)
    
    if not fwd_vars or not rev_vars:
        return
    
    # 比较正负链变异
    common_vars = compare_strands(fwd_vars, rev_vars)
    
    # 写入详细信息
    # 正链错配
    for pos, read_base, ref_base, quality, sm, sx in fwd_vars['mismatches']:
        detail_f.write(f"{base_id}\tmismatch\tfwd\t{pos}\t{read_base}\t{ref_base}\t{quality}\t{sm}\t{sx}\n")
    # 正链插入
    for pos, bases, qualities, sm_list, sx_list in fwd_vars['insertions']:
        detail_f.write(f"{base_id}\tinsertion\tfwd\t{pos}\t{bases}\t-\t{','.join(map(str, qualities))}\t{','.join(map(str, sm_list))}\t{','.join(map(str, sx_list))}\n")
    # 正链删除
    for pos, length, bases in fwd_vars['deletions']:
        detail_f.write(f"{base_id}\tdeletion\tfwd\t{pos}\t{length}\t{bases}\t-\t-\t-\n")
    
    # 负链错配
    for pos, read_base, ref_base, quality, sm, sx in rev_vars['mismatches']:
        detail_f.write(f"{base_id}\tmismatch\trev\t{pos}\t{read_base}\t{ref_base}\t{quality}\t{sm}\t{sx}\n")
    # 负链插入
    for pos, bases, qualities, sm_list, sx_list in rev_vars['insertions']:
        detail_f.write(f"{base_id}\tinsertion\trev\t{pos}\t{bases}\t-\t{','.join(map(str, qualities))}\t{','.join(map(str, sm_list))}\t{','.join(map(str, sx_list))}\n")
    # 负链删除
    for pos, length, bases in rev_vars['deletions']:
        detail_f.write(f"{base_id}\tdeletion\trev\t{pos}\t{length}\t{bases}\t-\t-\t-\n")
    
    # 写入汇总信息
    summary_f.write(f"{base_id}\t")
    summary_f.write(f"{len(fwd_vars['mismatches'])}\t{len(fwd_vars['insertions'])}\t{len(fwd_vars['deletions'])}\t")
    summary_f.write(f"{len(rev_vars['mismatches'])}\t{len(rev_vars['insertions'])}\t{len(rev_vars['deletions'])}\t")
    summary_f.write(f"{common_vars['mismatches']}\t{common_vars['insertions']}\t{common_vars['deletions']}\n")

def main():
    if len(sys.argv) != 6:
        print(f"用法: {sys.argv[0]} <参考序列ref.fa> <BAM文件> <SM文件> <SX文件> <输出前缀>")
        print("示例: ./optimized_read_variation_analysis.py ref.fa input.bam sm_values.txt sx_values.txt sample1")
        sys.exit(1)

    ref_path, bam_path, sm_path, sx_path, output_prefix = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
    db_path = f"{output_prefix}_sm_sx.db"  # 数据库文件路径
    
    # 1. 初始化SM/SX数据库
    print("正在创建SM/SX数据库...")
    init_sm_sx_db(sm_path, sx_path, db_path)
    
    # 2. 读取参考序列
    try:
        ref = pysam.FastaFile(ref_path)
        ref_chrom = ref.references[0]
        ref_seq = ref.fetch(ref_chrom)
        ref.close()  # 及时关闭文件
    except Exception as e:
        print(f"读取参考序列失败: {e}")
        sys.exit(1)
    
    # 3. 准备输出文件
    detail_file = f"{output_prefix}_variation_details.txt"
    summary_file = f"{output_prefix}_variation_summary.txt"
    
    # 4. 流式处理BAM文件
    cache = {}  # 仅缓存未配对的read
    valid_pairs = 0
    
    # 保持输出文件句柄打开，减少IO操作
    with open(detail_file, 'w') as detail_f, open(summary_file, 'w') as summary_f:
        # 写入表头
        detail_f.write("pair_id\tvariation_type\tstrand\tposition\tlength/base\tref_base\tquality\tsm_value\tsx_value\n")
        summary_f.write("pair_id\tfwd_mismatches\tfwd_insertions\tfwd_deletions\trev_mismatches\trev_insertions\trev_deletions\tcommon_mismatches\tcommon_insertions\tcommon_deletions\n")
        
        # 流式读取BAM
        try:
            bam = pysam.AlignmentFile(bam_path, "rb")
            for read in bam:
                parts = read.query_name.split('/')
                if len(parts) >= 2 and parts[-1].lower() in ['fwd', 'rev']:
                    base_id = '/'.join(parts[:-1])
                    strand = parts[-1].lower()
                    
                    if base_id in cache:
                        # 检查缓存中是否为互补链
                        cached_strand, cached_read = cache[base_id]
                        if cached_strand != strand:
                            # 找到配对，处理并释放缓存
                            fwd_read = cached_read if cached_strand == 'fwd' else read
                            rev_read = read if cached_strand == 'fwd' else cached_read
                            process_pair(base_id, fwd_read, rev_read, ref_seq, db_path, detail_f, summary_f)
                            valid_pairs += 1
                            del cache[base_id]  # 移除缓存释放内存
                        else:
                            # 同链重复，覆盖缓存
                            cache[base_id] = (strand, read)
                    else:
                        # 首次出现，加入缓存
                        cache[base_id] = (strand, read)
            bam.close()
        except Exception as e:
            print(f"读取BAM文件失败: {e}")
            sys.exit(1)
    
    print(f"处理完成，共分析 {valid_pairs} 对reads")
    print(f"详细变异信息保存到: {detail_file}")
    print(f"汇总统计结果保存到: {summary_file}")
    print(f"SM/SX数据库文件: {db_path}")

if __name__ == "__main__":
    main()
