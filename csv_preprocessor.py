import pandas as pd
import re
import os

class CSVPreprocessor:
    def __init__(self):
        # 初始化正则表达式模式
        self.bracket_pattern = re.compile(r'\([^)]*\)')  # 匹配括号及其内容
        self.continuous_5g_pattern = re.compile(r'G{5,}')  # 匹配连续5个或更多G
        
    def remove_brackets(self, text):
        """移除括号及其内部内容"""
        return self.bracket_pattern.sub('', text)
    
    def has_excessive_g(self, text):
        """检查文本是否包含过多的G"""
        # 检查是否有连续5个G
        if self.continuous_5g_pattern.search(text):
            return True
        
        # 查找所有连续2个或3个G的位置
        g_pattern = re.compile(r'G{2,3}')
        matches = list(g_pattern.finditer(text))
        
        # 如果找到的G序列少于2个，不需要进一步检查
        if len(matches) < 2:
            return False
        
        # 检查是否有两个G序列间隔不超过5个字母
        for i in range(len(matches) - 1):
            current = matches[i]
            next_match = matches[i + 1]
            
            # 计算两个G序列之间的距离
            distance = next_match.start() - current.end()
            
            # 如果间隔不超过5个字母，返回True
            if distance <= 5:
                return True
        
        return False
    
    def process_csv(self, input_file, output_file=None):
        """处理CSV文件"""
        # 如果没有指定输出文件路径，默认在输入文件目录下生成
        if output_file is None:
            input_dir = os.path.dirname(input_file)
            input_name = os.path.basename(input_file)
            output_file = os.path.join(input_dir, f"processed_{input_name}")
        
        # 读取CSV文件
        print(f"正在读取文件: {input_file}")
        df = pd.read_csv(input_file)
        
        # 保存原始数据行数
        original_count = len(df)
        print(f"原始数据行数: {original_count}")
        
        # 处理第1列的Peptide数据，移除括号及其内容
        if 'Peptide' in df.columns:
            print("正在处理括号内容...")
            df['Peptide'] = df['Peptide'].apply(self.remove_brackets)
        
        # 删除包含过多G的行
        if 'Peptide' in df.columns:
            print("正在筛选包含过多G的行...")
            # 使用apply方法创建布尔索引，True表示需要保留的行
            mask = ~df['Peptide'].apply(self.has_excessive_g)
            filtered_df = df[mask]
        else:
            filtered_df = df
        
        # 保存处理后的数据行数
        processed_count = len(filtered_df)
        removed_count = original_count - processed_count
        print(f"处理后数据行数: {processed_count}")
        print(f"移除的行数: {removed_count}")
        
        # 保存处理后的文件
        filtered_df.to_csv(output_file, index=False)
        print(f"处理完成！结果已保存到: {output_file}")
        
        return filtered_df

if __name__ == "__main__":
    import argparse
    
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='CSV数据预处理工具')
    parser.add_argument('--input', '-i', required=True, help='输入CSV文件路径')
    parser.add_argument('--output', '-o', help='输出CSV文件路径')
    
    # 解析命令行参数
    args = parser.parse_args()
    
    # 创建预处理实例并处理文件
    preprocessor = CSVPreprocessor()
    preprocessor.process_csv(args.input, args.output)
