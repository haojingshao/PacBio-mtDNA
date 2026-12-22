#!/usr/bin/env python3
import sys
import csv
import io

def calculate_average_sm(sm_str):
    """
    从sm字符串中提取数值并计算平均值
    输入格式示例: "sm:B:C,12,15,14,15"
    """
    try:
        # 分割字符串，获取数值部分（逗号分隔的数字）
        # 先按冒号分割，取最后一部分，再按逗号分割
        numbers_str = sm_str[7:]
        numbers = list(map(int, numbers_str.split(',')))
        
        # 计算平均值
        if numbers:
            return round(sum(numbers) / len(numbers), 2)
        else:
            return None  # 没有数值
        
    except (ValueError, IndexError) as e:
        print(f"解析sm值出错: {e}，字符串: {sm_str}")
        return None

def main():
    # 调整CSV字段大小限制
    csv.field_size_limit(1000 * 1024 * 1024)  # 10MB
    
    if len(sys.argv) != 3:
        print(f"用法: {sys.argv[0]} <input.baminfo_2.txt> <output.sm_stats.txt>")
        print("示例: ./process_sm_stats.py sample.baminfo_2.txt sample_sm_stats.txt")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    with io.open(input_file, 'r', newline='', encoding='utf-8') as in_f, \
         io.open(output_file, 'w', newline='', encoding='utf-8') as out_f:
        
        reader = csv.reader(in_f, delimiter='\t')
        writer = csv.writer(out_f, delimiter='\t')
        
        # 写入表头
        writer.writerow(["reads_id", "average_sm"])
        
        for row_num, row in enumerate(reader, 1):
            if not row:
                continue
            
            if len(row) < 2:
                print(f"警告: 第{row_num}行列数不足（{len(row)}列），已跳过")
                continue
            
            try:
                read_id = row[0]
                sm_str = row[1]
                
                # 计算平均sm值
                avg_sm = calculate_average_sm(sm_str)
                
                if avg_sm is not None:
                    writer.writerow([read_id, avg_sm])
                else:
                    print(f"警告: 第{row_num}行无法解析sm值，已跳过")
            
            except Exception as e:
                print(f"警告: 第{row_num}行处理出错 - {str(e)}，已跳过")
                continue
    
    print(f"处理完成，结果保存至: {output_file}")

if __name__ == "__main__":
    main()

