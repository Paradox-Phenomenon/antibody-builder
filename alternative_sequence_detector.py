import os
import re
from collections import Counter
import logging
import argparse
import pandas as pd

# 确保logs文件夹存在
os.makedirs('logs', exist_ok=True)

# 设置日志
log_file = os.path.join('logs', 'alternative_sequence_detector.log')
logging.basicConfig(
    level=logging.INFO, 
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(log_file),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)

# 从test_search_function导入search_for_next_part函数
try:
    # 尝试不同的导入方式
    try:
        from test_search_function import search_for_next_part
    except ImportError:
        # 尝试添加当前目录到Python路径
        import sys
        sys.path.append(os.path.dirname(os.path.abspath(__file__)))
        from test_search_function import search_for_next_part
    except Exception as e:
        logger.error(f"无法导入test_search_function模块中的search_for_next_part函数: {str(e)}")
        raise
except Exception as e:
    logger.error(f"导入模块时出错: {str(e)}")
    raise

class AlternativeSequenceDetector:
    def __init__(self, logs_dir=None):
        # 如果没有指定logs_dir，默认使用当前目录下的logs文件夹
        if logs_dir is None:
            self.logs_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')
        else:
            self.logs_dir = logs_dir
        self.alternative_sequences = []
    
    def extract_peptides(self, file_path):
        """从CSV文件中提取肽段序列"""
        logger.info(f"正在读取文件: {file_path}...")
        try:
            # 检查文件是否存在
            if not os.path.exists(file_path):
                raise FileNotFoundError(f"文件不存在: {file_path}")
            
            # 读取CSV文件
            df = pd.read_csv(file_path, header=0, low_memory=False, encoding='utf-8')
            logger.info(f"文件读取完成，形状: {df.shape}")
            
            # 尝试找到包含肽段的列
            peptide_column = None
            for col in df.columns:
                # 检查该列是否包含全大写字母的序列
                sample_data = df[col].dropna().head(10)
                has_uppercase = any(isinstance(x, str) and x.isupper() and len(x) >= 3 for x in sample_data)
                if has_uppercase:
                    peptide_column = col
                    break
            
            # 提取肽段序列
            peptides = []
            if peptide_column:
                logger.info(f"找到肽段列: {peptide_column}")
                peptides = df[peptide_column].dropna().tolist()
                peptides = [p for p in peptides if isinstance(p, str) and p.isupper() and len(p) >= 3]
                logger.info(f"提取到 {len(peptides)} 个肽段序列")
            else:
                logger.warning("未找到明显的肽段列，将检查所有列...")
                all_potential_peptides = []
                for col in df.columns:
                    try:
                        sample_data = df[col].dropna()
                        for x in sample_data:
                            if isinstance(x, str) and x.isupper() and 3 <= len(x) <= 50:
                                all_potential_peptides.append(x)
                    except Exception as e:
                        logger.warning(f"处理列 {col} 时出错: {str(e)}")
                        continue
                peptides = list(set(all_potential_peptides))  # 去重
                logger.info(f"找到 {len(peptides)} 个可能的肽段")
            
            if not peptides:
                logger.warning("未能从CSV文件中提取到任何肽段序列")
                raise ValueError("未能从CSV文件中提取到任何肽段序列")
            
            return peptides
        except Exception as e:
            logger.error(f"读取文件时出错: {str(e)}")
            raise
    
    def read_first_second_sequences(self, log_file):
        """从日志文件中读取第一与第二顺位序列"""
        sequences = []
        try:
            with open(log_file, 'r', encoding='utf-8') as f:
                lines = f.readlines()
                
                # 解析序列类型和初始序列
                sequence_type = None
                initial_sequence = None
                for i, line in enumerate(lines):
                    if line.startswith('序列类型:'):
                        sequence_type = line.split(':', 1)[1].strip()
                    elif line.startswith('初始序列:'):
                        initial_sequence = line.split(':', 1)[1].strip()
                    elif line.strip() == '迭代\t搜索序列\t第一顺位\t第二顺位':
                        # 找到数据行的开始
                        data_lines = lines[i+1:]
                        break
                
                # 解析数据行
                for line in data_lines:
                    line = line.strip()
                    if line:
                        parts = line.split('\t')
                        if len(parts) >= 4:
                            sequences.append({
                                'iteration': int(parts[0]),
                                'search_sequence': parts[1],
                                'first_sequence': parts[2],
                                'second_sequence': parts[3],
                                'sequence_type': sequence_type,
                                'initial_sequence': initial_sequence
                            })
            
            logger.info(f"从 {log_file} 读取了 {len(sequences)} 个序列对")
            return sequences
        except Exception as e:
            logger.error(f"读取日志文件时出错: {str(e)}")
            return []
    
    def test_strong_search(self, peptides, search_seq, iterations=2):
        """使用search_for_next_part方法进行多次迭代搜索"""
        current_sequence = search_seq
        full_sequence = current_sequence
        all_iterations = []
        
        for i in range(1, iterations + 1):
            try:
                logger.info(f"迭代 {i}: 搜索序列 '{current_sequence}'")
                
                # 获取最后5位序列进行搜索（不带前缀部分）
                search_end = current_sequence[-5:] if len(current_sequence) >= 5 else current_sequence
                
                # 调用search_for_next_part函数
                matching_seqs, next_part, second_next_part = search_for_next_part(
                    peptides, 
                    search_end,  # 只使用最后5位，不带前缀部分
                    current_sequence  # 但传递完整序列用于上下文
                )
                
                iteration_result = {
                    'iteration': i,
                    'current_sequence': current_sequence,
                    'search_end': search_end,
                    'next_part': next_part,
                    'second_next_part': second_next_part,
                    'matching_count': len(matching_seqs) if isinstance(matching_seqs, list) else 0
                }
                all_iterations.append(iteration_result)
                
                if next_part and isinstance(next_part, str):
                    current_sequence += next_part
                    full_sequence += next_part
                    logger.info(f"迭代 {i}: 找到下一部分 '{next_part}'")
                else:
                    logger.warning(f"迭代 {i}: 未找到下一部分")
                    break
            except Exception as e:
                logger.error(f"迭代 {i} 出错: {str(e)}")
                break
        
        return full_sequence, all_iterations
    
    def check_sequence_match(self, first_sequence, second_sequence):
        """检查第二顺位序列的第7-10位是否能在第一顺位序列中匹配，或检查两个序列最后5位的子序列匹配"""
        # 现有检查：第二顺位序列的第7-10位是否在第一顺位序列中匹配
        if len(second_sequence) >= 10:
            # 提取第二顺位序列的第7-10位（索引6-9）
            target_subseq = second_sequence[6:10]
            logger.info(f"检查第二顺位序列的第7-10位 '{target_subseq}' 是否在第一顺位序列中匹配")
            
            # 在第一顺位序列中查找匹配
            if len(first_sequence) >= 4:
                # 只在第一顺位序列的前半部分查找（更可能的匹配位置）
                search_range = min(len(first_sequence) // 2 + 4, len(first_sequence))
                for i in range(search_range - 4 + 1):
                    if first_sequence[i:i+4] == target_subseq:
                        logger.info(f"找到匹配！在第一顺位序列的位置 {i+1}-{i+4} 匹配")
                        return True, i
        
        # 新检查：两个序列最后5位的子序列匹配（只有当两个序列长度均超过5时才执行）
        if len(first_sequence) > 5 and len(second_sequence) > 5:
            logger.info(f"执行新检查：两个序列最后5位的子序列匹配")
            
            # 获取两个序列的最后5位
            first_last5 = first_sequence[-5:]
            second_last5 = second_sequence[-5:]
            
            logger.info(f"第一顺位最后5位: '{first_last5}'")
            logger.info(f"第二顺位最后5位: '{second_last5}'")
            
            # 检查第二顺位的最后5位是否是第一顺位的子序列
            if self.is_subsequence(second_last5, first_sequence):
                logger.info(f"找到匹配！第二顺位的最后5位 '{second_last5}' 是第一顺位序列的子序列")
                return True, len(first_sequence) - len(second_last5)
            
            # 检查第一顺位的最后5位是否是第二顺位的子序列
            if self.is_subsequence(first_last5, second_sequence):
                logger.info(f"找到匹配！第一顺位的最后5位 '{first_last5}' 是第二顺位序列的子序列")
                return True, len(second_sequence) - len(first_last5)
        
        logger.info(f"未找到匹配")
        return False, None
    
    def is_subsequence(self, subseq, sequence):
        """检查subseq是否是sequence的子序列"""
        if not subseq:
            return True
        if not sequence:
            return False
        
        subseq_idx = 0
        for char in sequence:
            if char == subseq[subseq_idx]:
                subseq_idx += 1
                if subseq_idx == len(subseq):
                    return True
        return False
    
    def detect_alternative_sequences(self, csv_file, tsv_file=None):
        """检测备选序列"""
        try:
            # 读取CSV文件提取肽段
            peptides = self.extract_peptides(csv_file)
            
            # 如果没有指定tsv文件路径，则默认查找custom_sequence开头的tsv文件
            if tsv_file is None:
                # 在logs目录中查找以custom_sequence开头且包含_first_second_sequences的文件
                log_files = []
                try:
                    for filename in os.listdir(self.logs_dir):
                        if '_first_second_sequences' in filename:
                            log_files.append(os.path.join(self.logs_dir, filename))
                except Exception as e:
                    logger.error(f"读取logs文件夹时出错: {str(e)}")
                    return
                
                if not log_files:
                    logger.warning("在logs文件夹中未找到custom_sequence开头的第一第二顺位序列文件")
                    return
                
                # 使用找到的第一个文件
                log_file = log_files[0]
                logger.info(f"找到并使用文件: {log_file}")
            else:
                # 检查指定的tsv文件是否存在
                if not os.path.exists(tsv_file):
                    logger.error(f"指定的tsv文件不存在: {tsv_file}")
                    return
                log_file = tsv_file
                logger.info(f"使用指定的文件: {log_file}")
            
            # 处理指定的日志文件
            logger.info(f"处理文件: {log_file}")
            sequences = self.read_first_second_sequences(log_file)
            
            # 用于去重的集合
            seen_sequence_pairs = set()
            
            for seq_pair in sequences:
                    try:
                        logger.info(f"\n处理迭代 {seq_pair['iteration']} 的序列对:")
                        logger.info(f"搜索序列: {seq_pair['search_sequence']}")
                        logger.info(f"第一顺位: {seq_pair['first_sequence']}")
                        logger.info(f"第二顺位: {seq_pair['second_sequence']}")
                        
                        # 检查序列是否有效
                        if not (seq_pair['search_sequence'] and seq_pair['first_sequence'] and seq_pair['second_sequence']):
                            logger.warning("序列对包含空值，跳过处理")
                            continue
                        
                        # 检查是否存在包含关系：如果第一顺位是第二顺位的子序列，或者第二顺位是第一顺位的子序列，则不记录
                        first_seq = seq_pair['first_sequence']
                        second_seq = seq_pair['second_sequence']
                        if first_seq in second_seq or second_seq in first_seq:
                            logger.info(f"检测到包含关系：{first_seq} 是 {second_seq} 的子序列，或反之，跳过处理")
                            continue
                        
                        # 去重检查：基于搜索序列、第一顺位和第二顺位序列
                        sequence_key = (seq_pair['search_sequence'], seq_pair['first_sequence'], seq_pair['second_sequence'])
                        if sequence_key in seen_sequence_pairs:
                            logger.info("检测到重复的序列对，跳过处理")
                            continue
                        
                        # 记录已处理的序列对
                        seen_sequence_pairs.add(sequence_key)
                        
                        # 对第一顺位序列继续搜索2个迭代，使用"搜索序列+第一顺位序列"取最后5位作为初始序列
                        first_initial_seq = (seq_pair['search_sequence'] + seq_pair['first_sequence'])[-5:]
                        first_full_seq, first_iterations = self.test_strong_search(
                            peptides, 
                            first_initial_seq,
                            iterations=2
                        )
                        # 确保返回的是正确的扩展序列
                        # 计算第一顺位序列的长度x
                        x_first = len(seq_pair['first_sequence'])
                        if x_first > 5:
                            # 如果长度大于5，输出完整拓展序列
                            first_extended = first_full_seq
                        else:
                            # 如果长度小于等于5，从开头删去(5-x)个字符
                            trim_length = 5 - x_first
                            first_extended = first_full_seq[trim_length:]
                        logger.info(f"第一顺位扩展后序列: {first_extended} (长度: {len(first_extended)})")
                        
                        # 对第二顺位序列继续搜索2个迭代，使用"搜索序列+第二顺位序列"取最后5位作为初始序列
                        second_initial_seq = (seq_pair['search_sequence'] + seq_pair['second_sequence'])[-5:]
                        second_full_seq, second_iterations = self.test_strong_search(
                            peptides, 
                            second_initial_seq,
                            iterations=2
                        )
                        # 确保返回的是正确的扩展序列
                        # 计算第二顺位序列的长度x
                        x_second = len(seq_pair['second_sequence'])
                        if x_second > 5:
                            # 如果长度大于5，输出完整拓展序列
                            second_extended = second_full_seq
                        else:
                            # 如果长度小于等于5，从开头删去(5-x)个字符
                            trim_length = 5 - x_second
                            second_extended = second_full_seq[trim_length:]
                        logger.info(f"第二顺位扩展后序列: {second_extended} (长度: {len(second_extended)})")
                        
                        # 记录所有序列对作为备选序列
                        # 检查匹配（即使长度不足10也记录）
                        matched, position = self.check_sequence_match(first_full_seq, second_full_seq)
                        
                        # 记录备选序列信息
                        alternative_info = {
                            'sequence_type': seq_pair.get('sequence_type', 'Unknown'),
                            'original_iteration': seq_pair['iteration'],
                            'search_sequence': seq_pair['search_sequence'],
                            'first_sequence': seq_pair['first_sequence'],
                            'second_sequence': seq_pair['second_sequence'],
                            'first_extended': first_extended,
                            'second_extended': second_extended,
                            'match_position': position,
                            'match_subsequence': second_extended[6:10] if len(second_extended) >= 10 else second_extended[-4:] if len(second_extended) >= 4 else second_extended,
                            'replacement_start': len(seq_pair['search_sequence']),
                            'replacement_end': len(seq_pair['search_sequence']) + len(seq_pair['first_sequence']),
                            'matched': matched,
                            'length_check_passed': len(second_extended) > 10
                        }
                        self.alternative_sequences.append(alternative_info)
                        if matched:
                            logger.info(f"记录匹配成功的备选序列！将在位置 {alternative_info['replacement_start']}-{alternative_info['replacement_end']} 替换")
                            logger.info(f"序列匹配成功！匹配位置: {position}")
                        else:
                            logger.info(f"记录未匹配的备选序列！")
                    except Exception as e:
                        logger.error(f"处理序列对时出错: {str(e)}")
                        continue
        except Exception as e:
            logger.error(f"检测备选序列时出错: {str(e)}")
            raise
        finally:
            # 无论如何都保存结果
            self.save_results()
        
        # 保存检测结果
        self.save_results()
    
    def save_results(self):
        """保存备选序列检测结果，将匹配成功和未匹配的序列分开保存"""
        if not self.alternative_sequences:
            logger.info("未找到任何备选序列")
            return
        
        # 生成时间戳
        import datetime
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        
        # 分离匹配成功和未匹配的序列
        matched_sequences = [seq for seq in self.alternative_sequences if seq.get('matched', False)]
        unmatched_sequences = [seq for seq in self.alternative_sequences if not seq.get('matched', False)]
        
        # 在保存之前对匹配成功的序列进行过滤
        filtered_matched_sequences = []
        seen_pairs = set()  # 用于去重
        
        for alt_seq in matched_sequences:
            # 计算原序列部分和替代序列部分
            first_extended = alt_seq['first_extended']
            
            # 计算原序列部分
            if alt_seq['match_position'] is not None:
                # 匹配位置是0-based索引，需要转换为1-based起始位置
                match_start_1based = alt_seq['match_position'] + 1  # 转换为1-based起始位置
                original_length = match_start_1based - 1  # 原序列长度 = 匹配位置起始位置 - 1
                original_part = first_extended[:original_length] if len(first_extended) >= original_length else first_extended
            else:
                original_part = ""
            
            # 替代序列部分：取第二顺位扩展后序列的前6个字符
            second_extended = alt_seq['second_extended']
            if len(second_extended) >= 6:
                alternative_part = second_extended[:6]
            else:
                # 如果长度不足6位，填充到6位
                alternative_part = second_extended.ljust(6, ' ')
            
            # 过滤条件1：跳过原序列与替代序列相同的记录
            if original_part == alternative_part:
                logger.debug(f"过滤掉原序列与替代序列相同的记录: {original_part}")
                continue
            
            # 过滤条件2：对相同(original_part, alternative_part)组合去重
            pair_key = (original_part, alternative_part)
            if pair_key in seen_pairs:
                logger.debug(f"过滤掉重复记录: {original_part} -> {alternative_part}")
                continue
            
            # 记录有效的替换记录
            seen_pairs.add(pair_key)
            filtered_matched_sequences.append(alt_seq)
        
        logger.info(f"原始匹配成功序列数量: {len(matched_sequences)}")
        logger.info(f"过滤后匹配成功序列数量: {len(filtered_matched_sequences)}")
        
        # 使用过滤后的序列列表
        matched_sequences = filtered_matched_sequences
        
        # 保存匹配成功的序列
        if matched_sequences:
            matched_file = os.path.join(self.logs_dir, f"alternative_sequences_matched_{timestamp}.txt")
            with open(matched_file, "w", encoding="utf-8") as f:
                f.write("匹配成功的备选序列\n")
                f.write(f"检测时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
                f.write(f"找到的匹配成功序列数量: {len(matched_sequences)}\n\n")
                
                for i, alt_seq in enumerate(matched_sequences, 1):
                    f.write(f"\n=== 备选序列 {i} ===\n")
                    f.write(f"序列类型: {alt_seq.get('sequence_type', 'Unknown')}\n")
                    f.write(f"原始迭代: {alt_seq['original_iteration']}\n")
                    f.write(f"搜索序列: {alt_seq['search_sequence']}\n")
                    f.write(f"第一顺位序列: {alt_seq['first_sequence']}\n")
                    f.write(f"第二顺位序列: {alt_seq['second_sequence']}\n")
                    f.write(f"第一顺位扩展后序列: {alt_seq['first_extended']}\n")
                    f.write(f"第二顺位扩展后序列: {alt_seq['second_extended']}\n")
                    f.write(f"匹配状态: 成功\n")
                    if alt_seq['match_position'] is not None:
                        f.write(f"匹配位置: {alt_seq['match_position']+1}-{alt_seq['match_position']+4} (在第一顺位序列中)\n")
                    f.write(f"检查的子序列: {alt_seq['match_subsequence']}\n")
                    f.write(f"长度检查: {'通过' if alt_seq.get('length_check_passed', False) else '未通过'} (要求>10，实际长度: {len(alt_seq['second_extended'])})\n")
                    
                    # 计算原序列和替代序列
                    # 根据用户要求：
                    # - 原序列长度 = 匹配位置起始位置 - 1（因为匹配位置是1-based）
                    # - 替代序列长度固定为6
                    first_extended = alt_seq['first_extended']
                    
                    # 计算原序列部分
                    if alt_seq['match_position'] is not None:
                        # 匹配位置是0-based索引，需要转换为1-based起始位置
                        match_start_1based = alt_seq['match_position'] + 1  # 转换为1-based起始位置
                        original_length = match_start_1based - 1  # 原序列长度 = 匹配位置起始位置 - 1
                        original_part = first_extended[:original_length] if len(first_extended) >= original_length else first_extended
                    else:
                        original_part = ""
                    
                    # 替代序列部分：取第二顺位扩展后序列的前6个字符
                    second_extended = alt_seq['second_extended']
                    if len(second_extended) >= 6:
                        alternative_part = second_extended[:6]
                    else:
                        # 如果长度不足6位，填充到6位
                        alternative_part = second_extended.ljust(6, ' ')
                    
                    f.write(f"原序列部分: {original_part}\n")
                    f.write(f"替代序列部分: {alternative_part}\n")
            
            logger.info(f"匹配成功的备选序列已保存到: {matched_file}")
        
        # 保存未匹配的序列
        if unmatched_sequences:
            unmatched_file = os.path.join(self.logs_dir, f"alternative_sequences_unmatched_{timestamp}.txt")
            with open(unmatched_file, "w", encoding="utf-8") as f:
                f.write("未匹配的备选序列\n")
                f.write(f"检测时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
                f.write(f"找到的未匹配序列数量: {len(unmatched_sequences)}\n\n")
                
                for i, alt_seq in enumerate(unmatched_sequences, 1):
                    f.write(f"\n=== 备选序列 {i} ===\n")
                    f.write(f"序列类型: {alt_seq.get('sequence_type', 'Unknown')}\n")
                    f.write(f"原始迭代: {alt_seq['original_iteration']}\n")
                    f.write(f"搜索序列: {alt_seq['search_sequence']}\n")
                    f.write(f"第一顺位序列: {alt_seq['first_sequence']}\n")
                    f.write(f"第二顺位序列: {alt_seq['second_sequence']}\n")
                    f.write(f"第一顺位扩展后序列: {alt_seq['first_extended']}\n")
                    f.write(f"第二顺位扩展后序列: {alt_seq['second_extended']}\n")
                    f.write(f"匹配状态: 未匹配\n")
                    f.write(f"匹配位置: 未找到匹配\n")
                    f.write(f"检查的子序列: {alt_seq['match_subsequence']}\n")
                    f.write(f"长度检查: {'通过' if alt_seq.get('length_check_passed', False) else '未通过'} (要求>10，实际长度: {len(alt_seq['second_extended'])})\n")
            
            logger.info(f"未匹配的备选序列已保存到: {unmatched_file}")
        
        logger.info(f"检测到的总备选序列数量: {len(self.alternative_sequences)}")
        logger.info(f"匹配成功的序列数量: {len(matched_sequences)}")
        logger.info(f"未匹配的序列数量: {len(unmatched_sequences)}")

def main():
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='备选序列检测器')
    parser.add_argument('--csv_file', '-f', type=str, required=True,
                        help='肽段数据源CSV文件路径')
    parser.add_argument('--tsv_file', '-t', type=str, default=None,
                        help='指定要处理的第一第二顺位序列TSV文件路径（可选，如果不指定则查找custom_sequence开头的文件）')
    
    args = parser.parse_args()
    
    # 运行备选序列检测
    detector = AlternativeSequenceDetector()
    detector.detect_alternative_sequences(args.csv_file, args.tsv_file)

if __name__ == "__main__":
    main()