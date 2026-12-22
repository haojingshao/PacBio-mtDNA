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
    分析单个read的变异情况（仅保留插入和删除）
    返回: 包含插入、删除信息的字典
    """
    if read.is_unmapped:
        return None
    
    variations = {
        'insertions': [],  # [(ref_pos, inserted_bases, qualities, sm_insert, sx_insert, 
                          #   prev_bases, next_bases, prev_quals, next_quals,
                          #   prev_sm, next_sm, prev_sx, next_sx), ...]
        'deletions': []    # [(ref_pos, deleted_length, ref_bases,
                          #   prev_bases, next_bases, prev_quals, next_quals,
                          #   prev_sm, next_sm, prev_sx, next_sx), ...]
    }
    
    cigar_ops = parse_cigar(read.cigarstring)
    ref_pos = read.reference_start  # 参考序列上的绝对位置
    read_pos = 0                    # read上的位置
    
    # 先收集所有匹配区域的位置映射关系（read_pos -> ref_pos）
    pos_map = {}
    temp_ref = ref_pos
    temp_read = 0
    for length, op in cigar_ops:
        length = int(length)
        if op in ['M', 'X', '=']:  # 匹配/错配区域
            for i in range(length):
                pos_map[temp_read + i] = temp_ref + i
            temp_ref += length
            temp_read += length
        elif op == 'I':  # 插入，仅移动read位置
            temp_read += length
        elif op in ['D', 'N']:  # 删除或跳过，仅移动参考位置
            temp_ref += length
        elif op == 'S':  # 软剪辑，仅移动read位置
            temp_read += length
    
    # 重新处理CIGAR获取插入和删除信息
    ref_pos = read.reference_start
    read_pos = 0
    read_seq = read.query_sequence or ''
    read_qual = read.qual or ''
    
    for length, op in cigar_ops:
        length = int(length)
        
        if op == 'I':  # 插入
            # 插入发生在当前参考位置之后
            inserted_bases = read_seq[read_pos:read_pos+length] if read_pos + length <= len(read_seq) else ''
            qualities = [ord(q) - 33 for q in read_qual[read_pos:read_pos+length]] if read_qual else [0]*length
            
            # 获取插入区域的SM值和SX值
            sm_insert = []
            sx_insert = []
            for i in range(read_pos, read_pos + length):
                sm_insert.append(sm_values[i] if i < len(sm_values) else 0)
                sx_insert.append(sx_values[i] if i < len(sx_values) else 0)
            
            # 获取插入前的参考位置
            insertion_ref_pos = ref_pos - 1
            
            # 获取前3个碱基（read上插入位置之前的3个碱基）
            prev_read_positions = range(max(0, read_pos - 3), read_pos)
            prev_bases = ''.join([read_seq[i] if i < len(read_seq) else 'N' for i in prev_read_positions])
            prev_quals = [ord(read_qual[i]) - 33 if i < len(read_qual) else 0 for i in prev_read_positions]
            prev_sm = [sm_values[i] if i < len(sm_values) else 0 for i in prev_read_positions]
            prev_sx = [sx_values[i] if i < len(sx_values) else 0 for i in prev_read_positions]
            
            # 获取后3个碱基（read上插入位置之后的3个碱基）
            next_read_positions = range(read_pos + length, min(len(read_seq), read_pos + length + 3))
            next_bases = ''.join([read_seq[i] if i < len(read_seq) else 'N' for i in next_read_positions])
            next_quals = [ord(read_qual[i]) - 33 if i < len(read_qual) else 0 for i in next_read_positions]
            next_sm = [sm_values[i] if i < len(sm_values) else 0 for i in next_read_positions]
            next_sx = [sx_values[i] if i < len(sx_values) else 0 for i in next_read_positions]
            
            variations['insertions'].append((
                insertion_ref_pos, inserted_bases, qualities, sm_insert, sx_insert,
                prev_bases, next_bases, prev_quals, next_quals,
                prev_sm, next_sm, prev_sx, next_sx
            ))
            read_pos += length
            
        elif op == 'D':  # 删除
            # 记录删除的参考碱基
            deleted_bases = []
            for i in range(length):
                if ref_pos + i < len(ref_seq):
                    deleted_bases.append(ref_seq[ref_pos + i].upper())
                else:
                    deleted_bases.append('N')
            deleted_str = ''.join(deleted_bases)
            
            # 获取删除前3个参考碱基
            prev_ref_positions = range(max(0, ref_pos - 3), ref_pos)
            prev_bases = ''.join([ref_seq[i].upper() if i < len(ref_seq) else 'N' for i in prev_ref_positions])
            
            # 获取删除后3个参考碱基
            next_ref_positions = range(ref_pos + length, min(len(ref_seq), ref_pos + length + 3))
            next_bases = ''.join([ref_seq[i].upper() if i < len(ref_seq) else 'N' for i in next_ref_positions])
            
            # 查找删除对应的read位置（前后各3个）
            # 前3个read位置
            prev_read_pos = []
            # 从当前read_pos往前找3个有映射的位置
            temp_read = read_pos - 1
            while len(prev_read_pos) < 3 and temp_read >= 0:
                if temp_read in pos_map:
                    prev_read_pos.append(temp_read)
                temp_read -= 1
            prev_read_pos.sort()  # 按位置排序
            
            prev_quals = [ord(read_qual[i]) - 33 if i < len(read_qual) else 0 for i in prev_read_pos]
            prev_sm = [sm_values[i] if i < len(sm_values) else 0 for i in prev_read_pos]
            prev_sx = [sx_values[i] if i < len(sx_values) else 0 for i in prev_read_pos]
            
            # 后3个read位置
            next_read_pos = []
            temp_read = read_pos
            while len(next_read_pos) < 3 and temp_read < len(read_seq):
                if temp_read in pos_map:
                    next_read_pos.append(temp_read)
                temp_read += 1
            
            next_quals = [ord(read_qual[i]) - 33 if i < len(read_qual) else 0 for i in next_read_pos]
            next_sm = [sm_values[i] if i < len(sm_values) else 0 for i in next_read_pos]
            next_sx = [sx_values[i] if i < len(sx_values) else 0 for i in next_read_pos]
            
            variations['deletions'].append((
                ref_pos, length, deleted_str,
                prev_bases, next_bases, prev_quals, next_quals,
                prev_sm, next_sm, prev_sx, next_sx
            ))
            ref_pos += length
            
        elif op in ['M', 'X', '=']:  # 匹配/错配，仅移动位置
            ref_pos += length
            read_pos += length
            
        elif op == 'N':  # 跳过区域
            ref_pos += length
            
        elif op == 'S':  # 软剪辑
            read_pos += length
            
        # 忽略硬剪辑(H)和填充(P)
    
    return variations

def compare_strands(fwd_vars, rev_vars):
    """比较正负链在相同位置的变异（仅保留插入和删除）"""
    common = {
        'insertions': 0,
        'deletions': 0
    }
    
    # 比较插入 (插入位置记录的是插入前的参考位置)
    fwd_insert_pos = set(pos for pos, _, _, _, _, _, _, _, _, _, _, _, _ in fwd_vars['insertions'])
    rev_insert_pos = set(pos for pos, _, _, _, _, _, _, _, _, _, _, _, _ in rev_vars['insertions'])
    common['insertions'] = len(fwd_insert_pos & rev_insert_pos)
    
    # 比较删除 (检查删除区域是否重叠)
    fwd_deletion_ranges = [(pos, pos + length - 1) for pos, length, _, _, _, _, _, _, _, _, _ in fwd_vars['deletions']]
    rev_deletion_ranges = [(pos, pos + length - 1) for pos, length, _, _, _, _, _, _, _, _, _ in rev_vars['deletions']]
    
    common_deletions = 0
    for f_start, f_end in fwd_deletion_ranges:
        for r_start, r_end in rev_deletion_ranges:
            if not (f_end < r_start or f_start > r_end):
                common_deletions += 1
                break  # 每个正向删除只计数一次
    
    common['deletions'] = common_deletions
    return common

def init_sm_sx_db(sm_path, sx_path, db_path):
    """将SM/SX值存入SQLite数据库"""
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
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
                c.execute("INSERT OR IGNORE INTO sx VALUES (?, ?)", (read_id, sx_str1))
    
    conn.commit()
    conn.close()

def get_sm_values(read_id, db_path):
    """从数据库查询SM值"""
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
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
    c.execute("SELECT value_list FROM sx WHERE read_id = ?", (read_id,))
    result = c.fetchone()
    conn.close()
    if result:
        return list(map(float, result[0].split(',')))
    return []

def process_pair(base_id, fwd_read, rev_read, ref_seq, db_path, detail_f, summary_f):
    """处理单对read并写入结果（仅处理插入和删除）"""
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
    # 正链插入
    for (pos, bases, qualities, sm_list, sx_list,
         prev_bases, next_bases, prev_quals, next_quals,
         prev_sm, next_sm, prev_sx, next_sx) in fwd_vars['insertions']:
        detail_f.write(
            f"{base_id}\tinsertion\tfwd\t{pos}\t{bases}\t{prev_bases}\t{next_bases}\t"
            f"{','.join(map(str, qualities))}\t{','.join(map(str, prev_quals))}\t{','.join(map(str, next_quals))}\t"
            f"{','.join(map(str, sm_list))}\t{','.join(map(str, prev_sm))}\t{','.join(map(str, next_sm))}\t"
            f"{','.join(map(str, sx_list))}\t{','.join(map(str, prev_sx))}\t{','.join(map(str, next_sx))}\n"
        )
    # 正链删除
    for (pos, length, del_bases, prev_bases, next_bases, prev_quals, next_quals,
         prev_sm, next_sm, prev_sx, next_sx) in fwd_vars['deletions']:
        detail_f.write(
            f"{base_id}\tdeletion\tfwd\t{pos}\t{length}\t{del_bases}\t{prev_bases}\t{next_bases}\t"
            f"{','.join(map(str, prev_quals))}\t{','.join(map(str, next_quals))}\t"
            f"{','.join(map(str, prev_sm))}\t{','.join(map(str, next_sm))}\t"
            f"{','.join(map(str, prev_sx))}\t{','.join(map(str, next_sx))}\n"
        )
    
    # 负链插入
    for (pos, bases, qualities, sm_list, sx_list,
         prev_bases, next_bases, prev_quals, next_quals,
         prev_sm, next_sm, prev_sx, next_sx) in rev_vars['insertions']:
        detail_f.write(
            f"{base_id}\tinsertion\trev\t{pos}\t{bases}\t{prev_bases}\t{next_bases}\t"
            f"{','.join(map(str, qualities))}\t{','.join(map(str, prev_quals))}\t{','.join(map(str, next_quals))}\t"
            f"{','.join(map(str, sm_list))}\t{','.join(map(str, prev_sm))}\t{','.join(map(str, next_sm))}\t"
            f"{','.join(map(str, sx_list))}\t{','.join(map(str, prev_sx))}\t{','.join(map(str, next_sx))}\n"
        )
    # 负链删除
    for (pos, length, del_bases, prev_bases, next_bases, prev_quals, next_quals,
         prev_sm, next_sm, prev_sx, next_sx) in rev_vars['deletions']:
        detail_f.write(
            f"{base_id}\tdeletion\trev\t{pos}\t{length}\t{del_bases}\t{prev_bases}\t{next_bases}\t"
            f"{','.join(map(str, prev_quals))}\t{','.join(map(str, next_quals))}\t"
            f"{','.join(map(str, prev_sm))}\t{','.join(map(str, next_sm))}\t"
            f"{','.join(map(str, prev_sx))}\t{','.join(map(str, next_sx))}\n"
        )
    
    # 写入汇总信息
    summary_f.write(f"{base_id}\t")
    summary_f.write(f"{len(fwd_vars['insertions'])}\t{len(fwd_vars['deletions'])}\t")
    summary_f.write(f"{len(rev_vars['insertions'])}\t{len(rev_vars['deletions'])}\t")
    summary_f.write(f"{common_vars['insertions']}\t{common_vars['deletions']}\n")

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
        detail_f.write("pair_id\tvariation_type\tstrand\tposition\tlength/base\tdeleted_bases\tprev_bases\tnext_bases\t"
                      "qualities\tprev_quals\tnext_quals\tsm_value\tprev_sm\tnext_sm\tsx_value\tprev_sx\tnext_sx\n")
        summary_f.write("pair_id\tfwd_insertions\tfwd_deletions\trev_insertions\trev_deletions\tcommon_insertions\tcommon_deletions\n")
        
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
