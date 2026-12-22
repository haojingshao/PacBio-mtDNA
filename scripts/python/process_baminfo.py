#!/usr/bin/env python3
import sys
import csv

def calculate_average_quality(quality_str):
    """
    将Phred质量字符串转换为平均质量值
    Phred质量值 = ASCII码值 - 33（Sanger编码）
    """
    if not quality_str:
        return 0.0
    # 计算每个字符的Phred质量值并取平均
    total = sum(ord(c) - 33 for c in quality_str)
    return round(total / len(quality_str), 2)

def main():
    csv.field_size_limit(1000 * 1024 * 1024)
    if len(sys.argv) != 3:
        print(f"用法: {sys.argv[0]} <input.baminfo.txt> <output.stats.txt>")
        print("示例: ./bam_info_processor.py sample.baminfo.txt sample_stats.txt")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    with open(input_file, 'r', newline='') as in_f, \
         open(output_file, 'w', newline='') as out_f:
        
        reader = csv.reader(in_f, delimiter='\t')
        writer = csv.writer(out_f, delimiter='\t')
        
        # 写入表头
        writer.writerow([
            "reads_id", 
            "length", 
            "edit_distance", 
            "mutation_rate",
            "average_quality"
        ])
        
        for row_num, row in enumerate(reader, 1):
            if not row:
                continue
            
            # 验证列数
            if len(row) < 4:
                print(f"警告: 第{row_num}行列数不足，已跳过")
                continue
            
            read_id = row[0]
            sequence = row[1]
            quality_str = row[2]
            edit_distance_str = row[3]
            
            # 计算序列长度
            length_seq = len(sequence)
            
            # 提取编辑距离（NM:i:xx格式）
            try:
                edit_distance = int(edit_distance_str.split(':')[2])
            except (IndexError, ValueError):
                print(f"警告: 第{row_num}行编辑距离格式错误，已设为0")
                edit_distance = 0
            
            # 计算变异率
            if length_seq > 0:
                mutation_rate = round(edit_distance / length_seq, 4)
            else:
                mutation_rate = 0.0
            
            # 计算平均测序质量
            avg_quality = calculate_average_quality(quality_str)
            
            # 写入结果
            writer.writerow([
                read_id,
                length_seq,
                edit_distance,
                mutation_rate,
                avg_quality
            ])
    
    print(f"处理完成，结果保存至: {output_file}")

if __name__ == "__main__":
    main()
