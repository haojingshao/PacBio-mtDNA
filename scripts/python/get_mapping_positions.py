#!/usr/bin/env python3
import pysam
import sys
import re

def calculate_alignment_length(cigar):
    """
    解析CIGAR字符串，计算比对到参考序列的总长度（仅包含消耗参考序列的操作）
    CIGAR操作说明：
    - M/X/=：匹配/错配（消耗参考和read长度）
    - D/N：删除/跳过区域（仅消耗参考长度）
    - I/S/H/P：插入/软剪辑/硬剪辑/填充（不消耗参考长度）
    """
    if not cigar:
        return 0
    # 解析CIGAR为 (长度, 操作) 列表（如"5M2D3I" → [('5','M'), ('2','D'), ('3','I')]）
    cigar_ops = re.findall(r'(\d+)([MIDNSHPX=])', cigar)
    ref_length = 0
    for length, op in cigar_ops:
        # 累加消耗参考序列的操作长度
        if op in ['M', 'D', 'N', 'X', '=']:
            ref_length += int(length)
    return ref_length

def get_mapping_start_end(bam_path, output_path):
    """
    从单端BAM文件提取reads的比对起止位置（0-based坐标）
    """
    try:
        # 打开BAM文件（需确保文件已索引，否则添加参数check_sq=False）
        bam = pysam.AlignmentFile(bam_path, "rb")
        
        with open(output_path, 'w') as out_f:
            # 表头：read_id、参考序列名称、起始位置、终止位置、链方向、是否比对
            out_f.write("read_id\tref_name\tstart_pos\tend_pos\tstrand\tis_mapped\n")
            
            for read in bam:
                read_id = read.query_name
                is_mapped = not read.is_unmapped
                
                if is_mapped:
                    ref_name = read.reference_name
                    start_pos = read.reference_start  # 起始位置（0-based）
                    
                    # 计算比对到参考序列的长度（用于推导终止位置）
                    cigar = read.cigarstring
                    ref_length = calculate_alignment_length(cigar)
                    
                    # 终止位置 = 起始位置 + 参考序列上的比对长度 - 1（保持0-based）
                    end_pos = start_pos + ref_length - 1 if ref_length > 0 else start_pos
                    
                    # 链方向（+：正向，-：反向）
                    strand = '+' if not read.is_reverse else '-'
                else:
                    # 未比对的read填充占位符
                    ref_name = '-'
                    start_pos = '-'
                    end_pos = '-'
                    strand = '-'
                
                # 写入结果
                out_f.write(f"{read_id}\t{ref_name}\t{start_pos}\t{end_pos}\t{strand}\t{is_mapped}\n")
        
        bam.close()
        print(f"处理完成，结果保存至：{output_path}")
        
    except Exception as e:
        print(f"错误：{str(e)}")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"用法：{sys.argv[0]} <单端BAM文件> <输出文件>")
        print("示例：python get_mapping_positions.py input.se.bam mapping_positions.txt")
        sys.exit(1)
    
    bam_file = sys.argv[1]
    output_file = sys.argv[2]
    get_mapping_start_end(bam_file, output_file)
