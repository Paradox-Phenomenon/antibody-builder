# WebUI预备序列组装脚本
# 支持所有序列类型的序列组装，带有备选逻辑和标准化配置接口
# -*- coding: utf-8 -*-

import os
import sys
import json
import subprocess
import logging
import re
import glob
from collections import Counter
from datetime import datetime
import shutil

# 导入iterative_sequence_strong_search.py中的get_sequence_config函数
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from iterative_sequence_strong_search import get_sequence_config

# 配置日志
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)
logger = logging.getLogger(__name__)

def load_input_config(config_file):
    """加载输入配置文件
    
    Args:
        config_file: 配置文件路径
        
    Returns:
        配置字典
    """
    try:
        with open(config_file, 'r', encoding='utf-8') as f:
            config = json.load(f)
        
        # 验证必要的字段
        required_fields = ['sequence_source', 'file_path']
        for field in required_fields:
            if field not in config:
                raise ValueError(f"配置文件缺少必要字段: {field}")
        
        # 验证sequence_source
        if config['sequence_source'] not in ['selected', 'custom']:
            raise ValueError("sequence_source必须是'selected'或'custom'")
        
        # 如果是selected类型，验证sequence_type
        if config['sequence_source'] == 'selected':
            if 'sequence_type' not in config:
                raise ValueError("当sequence_source为'selected'时，必须提供sequence_type")
            valid_types = ['VHH', 'RbLC', 'MLC', 'RbHC', 'MHC']
            if config['sequence_type'] not in valid_types:
                raise ValueError(f"sequence_type必须是以下之一: {', '.join(valid_types)}")
        
        # 如果是custom类型，验证custom_sequence
        if config['sequence_source'] == 'custom':
            if 'custom_sequence' not in config:
                raise ValueError("当sequence_source为'custom'时，必须提供custom_sequence")
        
        # 验证长度/迭代次数配置
        if 'expected_length' not in config and 'iterations' not in config:
            raise ValueError("必须提供expected_length或iterations")
        
        # 验证文件存在
        if not os.path.exists(config['file_path']):
            raise FileNotFoundError(f"指定的文件不存在: {config['file_path']}")
        
        return config
    except json.JSONDecodeError as e:
        logger.error(f"配置文件格式错误: {str(e)}")
        raise
    except Exception as e:
        logger.error(f"加载配置文件时出错: {str(e)}")
        raise

def extract_peptides(file_path):
    """从文件中提取肽段数据"""
    try:
        import pandas as pd
        # 尝试多种方式读取CSV文件
        encodings = ['utf-8', 'latin1', 'gbk']
        for encoding in encodings:
            try:
                df = pd.read_csv(file_path, encoding=encoding)
                # 假设肽段列名可能是以下几种之一
                peptide_columns = ['Peptide', 'peptide', 'Sequence', 'sequence', '序列']
                for col in peptide_columns:
                    if col in df.columns:
                        return df[col].tolist()
                # 如果没有找到标准列名，尝试使用第一列
                return df.iloc[:, 0].tolist()
            except UnicodeDecodeError:
                continue
        raise UnicodeDecodeError("无法解码文件，请检查文件编码")
    except Exception as e:
        logger.error(f"提取肽段时出错: {str(e)}")
        return []

def find_vhh_initial_sequence(peptides):
    """查找符合VHH开头模式的序列
    
    Returns:
        tuple: (initial_sequence, matched_pattern_index) - 找到的序列和匹配的模式索引
               如果未找到，返回("", -1)
    """
    logger.info("正在查找符合VHH开头模式的序列...")
    
    # 定义VHH开头模式的正则表达式（更全面的模式）
    patterns = [
        re.compile(r'^[QE]V[QK]L[VQE]ESGGG'),  # 标准模式
        re.compile(r'^[QE]V[QK]L[VQE][A-Z]ESGGG'),  # 可能有插入
        re.compile(r'^[QE]V[QK]L[VQE].*?ESGGG'),  # 更宽松的模式
        re.compile(r'ESGGG')  # 最后的备选，直接查找ESGGG
    ]
    
    for i, pattern in enumerate(patterns):
        matching_sequences = []
        for peptide in peptides:
            if isinstance(peptide, str):
                match = pattern.search(peptide)
                if match:
                    # 提取匹配部分作为候选
                    match_seq = peptide[match.start():match.end()]
                    # 对于宽松模式，尝试提取完整的开头部分
                    if i == 2:  # 第三个模式是宽松模式
                        # 尝试找到ESGGG，并提取前面的部分
                        esggg_pos = match_seq.find('ESGGG')
                        if esggg_pos > 0:
                            # 尝试提取ESGGG前面5个氨基酸加上ESGGG
                            start_pos = max(0, esggg_pos - 5)
                            match_seq = match_seq[start_pos:esggg_pos + 5]
                    matching_sequences.append(match_seq)
        
        if matching_sequences:
            # 统计出现次数最多的序列
            sequence_counter = Counter(matching_sequences)
            most_common_seq, count = sequence_counter.most_common(1)[0]
            
            logger.info(f"找到符合VHH模式的序列: {most_common_seq}，出现次数: {count}")
            logger.info(f"总共找到 {len(matching_sequences)} 个符合模式的序列")
            logger.info(f"匹配的模式索引: {i}")
            return (most_common_seq, i)
    
    logger.warning("未找到符合VHH开头模式的序列")
    return ("", -1)

def find_initial_sequence_by_type(peptides, sequence_type):
    """根据序列类型查找符合相应模式的初始序列
    
    Args:
        peptides: 肽段列表
        sequence_type: 序列类型（MLC、RbLC、RbHC、MHC）
        
    Returns:
        str: 找到的初始序列，如果未找到返回空字符串
    """
    logger.info(f"正在查找符合{sequence_type}模式的序列...")
    
    try:
        # 获取指定序列类型的配置
        config = get_sequence_config(sequence_type)
        pattern = config['pattern']
        
        # 编译正则表达式模式
        compiled_pattern = re.compile(pattern)
        
        # 收集所有符合模式的序列
        matching_sequences = []
        for peptide in peptides:
            if isinstance(peptide, str):
                # 在整个肽段中搜索匹配模式
                match = compiled_pattern.search(peptide)
                if match:
                    # 提取匹配部分作为初始序列
                    initial_part = peptide[match.start():match.end()]
                    matching_sequences.append(initial_part)
        
        if not matching_sequences:
            logger.warning(f"未找到符合{sequence_type}模式的序列")
            return ""
        
        # 统计出现次数最多的初始序列
        sequence_counter = Counter(matching_sequences)
        most_common_seq, count = sequence_counter.most_common(1)[0]
        
        logger.info(f"找到符合{sequence_type}模式的序列: {most_common_seq}，出现次数: {count}")
        logger.info(f"总共找到 {len(matching_sequences)} 个符合模式的序列")
        
        return most_common_seq
    except ValueError as e:
        logger.error(f"获取{sequence_type}序列配置时出错: {str(e)}")
        return ""

def run_bidirectional_search(initial_sequence, file_path, reverse_iterations=1, sequence_type=None, iteration_increment=30):
    """
    运行双向序列搜索：正向和反向
    
    Args:
        initial_sequence: 初始序列
        file_path: 肽段数据源文件路径
        reverse_iterations: 反向推断的迭代次数
        sequence_type: 序列类型（可选）
        
    Returns:
        整合后的结果
    """
    logger.info(f"开始双向序列搜索，初始序列: {initial_sequence}")
    
    # 获取项目根目录和脚本路径
    base_dir = os.path.dirname(os.path.abspath(__file__))
    log_dir = os.path.join(base_dir, 'logs')
    os.makedirs(log_dir, exist_ok=True)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    
    # 1. 运行正向序列推断
    forward_log = os.path.join(log_dir, f"vhh_forward_log_{timestamp}.txt")
    logger.info(f"运行正向序列推断...")
    forward_script = os.path.join(base_dir, 'iterative_sequence_strong_search.py')
    
    # 构建命令行参数
    forward_cmd = [
        "python", forward_script,
        "--sequence_type", sequence_type,
        "--custom_sequence", initial_sequence,
        "--file_path", file_path,
        "--num_iterations", "100",  # 正向使用较大的迭代次数
        "--strong_search",
        "--iteration_increment", str(iteration_increment)  # 添加迭代增量参数
    ]
    
    forward_result = subprocess.run(
        forward_cmd,
        capture_output=True,
        text=True
    )
    
    # 保存正向结果文本
    forward_result_text = forward_result.stdout
    forward_returncode = forward_result.returncode
    
    # 打印正向命令的输出，用于调试
    with open(os.path.join(log_dir, f"forward_debug_{timestamp}.txt"), 'w', encoding='utf-8') as f:
        f.write(f"正向命令: {' '.join(forward_cmd)}\n")
        f.write(f"返回码: {forward_returncode}\n")
        f.write(f"标准输出:\n{forward_result_text}\n")
        f.write(f"标准错误:\n{forward_result.stderr}\n")
    
    # 2. 运行反向序列推断，限制迭代次数
    reverse_log = os.path.join(log_dir, f"reverse_log_{timestamp}.txt")
    print(f"\n=== 反向推断信息 ===")
    print(f"初始序列: {initial_sequence}")
    print(f"迭代次数: {reverse_iterations}")
    print(f"文件路径: {file_path}")
    
    logger.info(f"运行反向序列推断，限制为 {reverse_iterations} 次迭代...")
    reverse_script = os.path.join(base_dir, 'reverse_sequence_search.py')
    print(f"反向脚本路径: {reverse_script}")
    
    # 构建反向序列推断命令
    reverse_cmd = [
        "python", reverse_script,
        "--initial_sequence", initial_sequence,
        "--file_path", file_path,
        "--num_iterations", str(reverse_iterations),  # 限制反向迭代次数
        "--strong_search"
    ]
    
    print(f"反向命令: {' '.join(reverse_cmd)}")
    print(f"工作目录: {log_dir}")
    
    # 执行反向序列推断
    reverse_result = subprocess.run(
        reverse_cmd,
        cwd=log_dir,
        capture_output=True,
        text=True
    )
    print(f"反向命令返回码: {reverse_result.returncode}")
    
    # 保存反向结果文本
    reverse_result_text = reverse_result.stdout
    reverse_returncode = reverse_result.returncode
    
    # 解析结果
    forward_sequence = None
    reverse_sequence = None
    
    # 尝试从输出中提取正向结果
    if forward_result.returncode == 0:
        # 查找正向结果日志文件
        custom_log_file = None
        if sequence_type == 'custom':
            # 对于自定义序列，日志文件名格式为 custom_sequence_<sequence>_iterative_log.txt
            # 查找所有匹配的日志文件
            log_files = glob.glob(os.path.join(log_dir, "custom_sequence_*_iterative_log.txt"))
            if log_files:
                # 使用最新创建的日志文件
                custom_log_file = max(log_files, key=os.path.getctime)
        else:
            # 对于其他序列类型，使用标准命名格式
            custom_log_prefix = f"{sequence_type}_iterative_log.txt"
            custom_log_file = os.path.join(log_dir, custom_log_prefix)
        
        if custom_log_file and os.path.exists(custom_log_file):
            with open(custom_log_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if '最终确定的开头序列:' in line:
                        forward_sequence = line.split(': ')[1].strip()
                        break
    
    # 尝试从输出中提取反向结果
    if reverse_returncode == 0:
        file_basename = os.path.basename(file_path)
        file_name_without_ext = os.path.splitext(file_basename)[0]
        
        # 尝试查找并读取日志文件
        reverse_log_file = os.path.join(log_dir, f"test_reverse_{file_name_without_ext}_iterative_log.txt")
        if os.path.exists(reverse_log_file):
            with open(reverse_log_file, 'r', encoding='utf-8') as f:
                log_content = f.read()
                if '反向推断后的序列:' in log_content:
                    start_idx = log_content.find('反向推断后的序列:') + len('反向推断后的序列:')
                    end_idx = log_content.find('\n', start_idx)
                    if end_idx == -1:
                        end_idx = len(log_content)
                    reverse_sequence = log_content[start_idx:end_idx].strip()
        
        # 如果日志文件中没有找到，尝试从stdout中提取
        if not reverse_sequence and reverse_result_text:
            if '反向推断后的序列:' in reverse_result_text:
                start_idx = reverse_result_text.find('反向推断后的序列:') + len('反向推断后的序列:')
                end_idx = reverse_result_text.find('\n', start_idx)
                if end_idx == -1:
                    end_idx = len(reverse_result_text)
                reverse_sequence = reverse_result_text[start_idx:end_idx].strip()
    
    # 整合结果
    combined_sequence = None
    if forward_sequence and reverse_sequence:
        # 尝试找到初始序列在两个方向结果中的位置
        if initial_sequence in forward_sequence and initial_sequence in reverse_sequence:
            # 提取初始序列前后的部分
            forward_extension = forward_sequence.replace(initial_sequence, '')
            reverse_extension = reverse_sequence.replace(initial_sequence, '')
            
            # 组合序列
            combined_sequence = reverse_extension + initial_sequence + forward_extension
    
    # 保存整合结果
    combined_log = os.path.join(log_dir, f"webui_combined_result_{timestamp}.txt")
    with open(combined_log, 'w', encoding='utf-8') as f:
        f.write(f"初始序列: {initial_sequence}\n")
        f.write(f"正向推断后序列: {forward_sequence or '失败'}\n")
        f.write(f"反向推断后序列: {reverse_sequence or '失败'}\n")
        f.write(f"组合后序列: {combined_sequence or '无法组合'}\n")
        if combined_sequence:
            f.write(f"组合序列长度: {len(combined_sequence)}\n")
    
    # 调用备选序列检测器生成备选序列文件
    alternative_sequences = []
    try:
        from alternative_sequence_detector import AlternativeSequenceDetector
        detector = AlternativeSequenceDetector()
        # 查找正向推断生成的TSV文件
        tsv_files = []
        if sequence_type == 'custom':
            # 对于自定义序列，TSV文件名格式为 custom_sequence_<sequence>_first_second_sequences.tsv
            tsv_files = glob.glob(os.path.join(log_dir, "custom_sequence_*_first_second_sequences.tsv"))
            if tsv_files:
                # 使用最新创建的TSV文件
                tsv_files = [max(tsv_files, key=os.path.getctime)]
        else:
            # 对于其他序列类型，使用标准命名格式
            tsv_files = glob.glob(os.path.join(log_dir, f"{sequence_type}_first_second_sequences.tsv"))
        
        if tsv_files:
            # 使用找到的TSV文件
            tsv_file = tsv_files[0]
            logger.info(f"找到TSV文件: {tsv_file}")
            # 运行备选序列检测
            detector.detect_alternative_sequences(file_path, tsv_file)
            # 获取备选序列信息
            alternative_sequences = detector.alternative_sequences
            logger.info(f"获取到 {len(alternative_sequences)} 个备选序列")
        else:
            logger.warning("未找到TSV文件，无法生成备选序列")
    except Exception as e:
        logger.error(f"生成备选序列时出错: {str(e)}")
    
    # 分离匹配成功和未匹配的序列
    matched_sequences = [seq for seq in alternative_sequences if seq.get('matched', False)]
    unmatched_sequences = [seq for seq in alternative_sequences if not seq.get('matched', False)]
    
    # 组合完整的备选序列信息
    full_alternative_sequences = {
        'matched': matched_sequences,
        'unmatched': unmatched_sequences
    }
    
    # 将结果保存到一个特殊的临时文件，供app.py读取
    result_temp_file = "webui_result_temp.txt"
    with open(result_temp_file, 'w', encoding='utf-8') as f:
        # 写入结果摘要
        f.write(f"\n结果摘要:\n")
        f.write(f"- 初始序列: {initial_sequence}\n")
        f.write(f"- 正向推断后序列: {forward_sequence or '失败'}\n")
        f.write(f"- 反向推断后序列: {reverse_sequence or '失败'}\n")
        f.write(f"- 组合后序列: {combined_sequence or '无法组合'}\n")
        if combined_sequence:
            f.write(f"- 组合序列长度: {len(combined_sequence)}\n")
        f.write(f"\n详细日志已保存到: {combined_log}\n")
        
        # 写入备选序列信息
        f.write(f"\n备选序列信息:\n")
        f.write(f"- 匹配成功序列数量: {len(matched_sequences)}\n")
        f.write(f"- 未匹配序列数量: {len(unmatched_sequences)}\n")
        
        if matched_sequences:
            f.write(f"\n匹配成功的备选序列:\n")
            for i, seq in enumerate(matched_sequences, 1):
                f.write(f"备选序列 {i}:\n")
                f.write(f"  迭代: {seq['original_iteration']}\n")
                f.write(f"  搜索序列: {seq['search_sequence']}\n")
                f.write(f"  第一顺位: {seq['first_sequence']}\n")
                f.write(f"  第二顺位: {seq['second_sequence']}\n")
                f.write(f"  第一顺位扩展: {seq['first_extended']}\n")
                f.write(f"  第二顺位扩展: {seq['second_extended']}\n")
                f.write(f"  匹配位置: {seq['match_position']}\n")
                f.write(f"  匹配子序列: {seq['match_subsequence']}\n")
                f.write(f"  替换位置: {seq['replacement_start']}-{seq['replacement_end']}\n")
                f.write(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}\n")
        
        if unmatched_sequences:
            f.write(f"\n未匹配的备选序列:\n")
            for i, seq in enumerate(unmatched_sequences, 1):
                f.write(f"备选序列 {i}:\n")
                f.write(f"  迭代: {seq['original_iteration']}\n")
                f.write(f"  搜索序列: {seq['search_sequence']}\n")
                f.write(f"  第一顺位: {seq['first_sequence']}\n")
                f.write(f"  第二顺位: {seq['second_sequence']}\n")
                f.write(f"  第一顺位扩展: {seq['first_extended']}\n")
                f.write(f"  第二顺位扩展: {seq['second_extended']}\n")
                f.write(f"  匹配位置: {seq['match_position']}\n")
                f.write(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}\n")
    
    return {
        'forward_sequence': forward_sequence,
        'reverse_sequence': reverse_sequence,
        'combined_sequence': combined_sequence,
        'forward_log': forward_log,
        'reverse_log': reverse_log,
        'combined_log': combined_log,
        'alternative_sequences': full_alternative_sequences
    }

def main():
    """主函数"""
    # 创建命令行参数解析器
    import argparse
    parser = argparse.ArgumentParser(description='WebUI序列组装工具（带备选逻辑）')
    parser.add_argument('--config', '-c', type=str, required=True,
                        help='JSON配置文件路径')
    parser.add_argument('--fallback_reverse_iterations', '-r', type=int, default=1,
                        help='当使用ESGGG作为备选时，反向推断的迭代次数 (默认: 1)')
    
    args = parser.parse_args()
    
    try:
        # 加载配置
        config = load_input_config(args.config)
        
        # 打印配置信息
        print(f"\n配置信息:")
        print(f"- 序列来源: {config['sequence_source']}")
        if config['sequence_source'] == 'selected':
            print(f"- 序列类型: {config['sequence_type']}")
        else:
            print(f"- 自定义序列: {config['custom_sequence']}")
        print(f"- 数据源文件: {config['file_path']}")
        if 'expected_length' in config:
            print(f"- 期望长度: {config['expected_length']}")
        if 'iterations' in config:
            print(f"- 迭代次数: {config['iterations']}")
        
        # 对于VHH类型，实现备选逻辑
        if config['sequence_source'] == 'selected' and config['sequence_type'] == 'VHH':
            print(f"\n处理VHH类型序列，启用备选逻辑...")
            
            # 提取肽段
            peptides = extract_peptides(config['file_path'])
            if not peptides:
                print("无法从文件中提取肽段数据")
                sys.exit(1)
            
            # 尝试查找符合VHH模式的序列
            initial_sequence, matched_pattern_index = find_vhh_initial_sequence(peptides)
            
            if initial_sequence and initial_sequence != 'ESGGG':
                print(f"找到符合VHH模式的初始序列: {initial_sequence}")
                print(f"匹配的模式索引: {matched_pattern_index}")
                
                # 前3种模式（索引0、1、2）：不进行反向序列推断，直接使用正向序列
                if 0 <= matched_pattern_index <= 2:
                    print(f"检测到VHH前3种模式之一，直接输出正向序列结果")
                    
                    # 只运行正向序列推断
                    base_dir = os.path.dirname(os.path.abspath(__file__))
                    log_dir = os.path.join(base_dir, 'logs')
                    os.makedirs(log_dir, exist_ok=True)
                    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
                    forward_log = os.path.join(log_dir, f"vhh_forward_log_{timestamp}.txt")
                    logger.info(f"运行正向序列推断...")
                    forward_script = os.path.join(base_dir, 'iterative_sequence_strong_search.py')
                    forward_cmd = [
                        "python", forward_script,
                        "--sequence_type", config['sequence_type'],
                        "--custom_sequence", initial_sequence,
                        "--file_path", config['file_path'],
                        "--num_iterations", "100",  # 正向使用较大的迭代次数
                        "--strong_search"
                    ]
                    
                    forward_result = subprocess.run(
                        forward_cmd,
                        capture_output=True,
                        text=True
                    )
                    
                    # 解析正向结果
                    forward_sequence = None
                    if forward_result.returncode == 0:
                        custom_log_prefix = f"{config['sequence_type']}_iterative_log.txt"
                        custom_log_file = os.path.join(log_dir, custom_log_prefix)
                        if os.path.exists(custom_log_file):
                            with open(custom_log_file, 'r', encoding='utf-8') as f:
                                for line in f:
                                    if '最终确定的开头序列:' in line:
                                        forward_sequence = line.split(': ')[1].strip()
                                        break
                    
                    # 构建结果，不包含反向序列推断
                    combined_sequence = forward_sequence  # 直接使用正向序列作为结果
                    
                    # 保存整合结果
                    combined_log = os.path.join(log_dir, f"webui_combined_result_{timestamp}.txt")
                    with open(combined_log, 'w', encoding='utf-8') as f:
                        f.write(f"初始序列: {initial_sequence}\n")
                        f.write(f"正向推断后序列: {forward_sequence or '失败'}\n")
                        f.write(f"反向推断后序列: 未执行 (匹配前3种VHH模式)\n")
                        f.write(f"组合后序列: {combined_sequence or '无法组合'}\n")
                        if combined_sequence:
                            f.write(f"组合序列长度: {len(combined_sequence)}\n")
                    
                    # 调用备选序列检测器
                    alternative_sequences = []
                    try:
                        from alternative_sequence_detector import AlternativeSequenceDetector
                        detector = AlternativeSequenceDetector()
                        tsv_files = glob.glob(os.path.join(log_dir, f"{config['sequence_type']}_first_second_sequences.tsv"))
                        if tsv_files:
                            tsv_file = tsv_files[0]
                            logger.info(f"找到TSV文件: {tsv_file}")
                            detector.detect_alternative_sequences(config['file_path'], tsv_file)
                            alternative_sequences = detector.alternative_sequences
                            logger.info(f"获取到 {len(alternative_sequences)} 个备选序列")
                        else:
                            logger.warning("未找到TSV文件，无法生成备选序列")
                    except Exception as e:
                        logger.error(f"生成备选序列时出错: {str(e)}")
                    
                    # 分离匹配成功和未匹配的序列
                    matched_sequences = [seq for seq in alternative_sequences if seq.get('matched', False)]
                    unmatched_sequences = [seq for seq in alternative_sequences if not seq.get('matched', False)]
                    
                    # 组合完整的备选序列信息
                    full_alternative_sequences = {
                        'matched': matched_sequences,
                        'unmatched': unmatched_sequences
                    }
                    
                    # 构建结果对象
                    result = {
                        'initial_sequence': initial_sequence,
                        'forward_sequence': forward_sequence,
                        'reverse_sequence': None,  # 不进行反向推断
                        'combined_sequence': combined_sequence,
                        'combined_log': combined_log,
                        'alternative_sequences': full_alternative_sequences
                    }
                    
                    # 将结果保存到临时文件，供app.py读取
                    result_temp_file = "webui_result_temp.txt"
                    with open(result_temp_file, 'w', encoding='utf-8') as f:
                        # 写入结果摘要
                        f.write(f"\n结果摘要:\n")
                        f.write(f"- 初始序列: {initial_sequence}\n")
                        f.write(f"- 正向推断后序列: {forward_sequence or '失败'}\n")
                        f.write(f"- 反向推断后序列: 未执行 (匹配前3种VHH模式)\n")
                        f.write(f"- 组合后序列: {combined_sequence or '无法组合'}\n")
                        if combined_sequence:
                            f.write(f"- 组合序列长度: {len(combined_sequence)}\n")
                        f.write(f"\n详细日志已保存到: {combined_log}\n")
                        
                        # 写入备选序列信息
                        f.write(f"\n备选序列信息:\n")
                        f.write(f"- 匹配成功序列数量: {len(matched_sequences)}\n")
                        f.write(f"- 未匹配序列数量: {len(unmatched_sequences)}\n")
                        
                        if matched_sequences:
                            f.write(f"\n匹配成功的备选序列:\n")
                            for i, seq in enumerate(matched_sequences, 1):
                                f.write(f"备选序列 {i}:\n")
                                f.write(f"  迭代: {seq['original_iteration']}\n")
                                f.write(f"  搜索序列: {seq['search_sequence']}\n")
                                f.write(f"  第一顺位: {seq['first_sequence']}\n")
                                f.write(f"  第二顺位: {seq['second_sequence']}\n")
                                f.write(f"  第一顺位扩展: {seq['first_extended']}\n")
                                f.write(f"  第二顺位扩展: {seq['second_extended']}\n")
                                f.write(f"  匹配位置: {seq['match_position']}\n")
                                f.write(f"  匹配子序列: {seq['match_subsequence']}\n")
                                f.write(f"  替换位置: {seq['replacement_start']}-{seq['replacement_end']}\n")
                                f.write(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}\n")
                        
                        if unmatched_sequences:
                            f.write(f"\n未匹配的备选序列:\n")
                            for i, seq in enumerate(unmatched_sequences, 1):
                                f.write(f"备选序列 {i}:\n")
                                f.write(f"  迭代: {seq['original_iteration']}\n")
                                f.write(f"  搜索序列: {seq['search_sequence']}\n")
                                f.write(f"  第一顺位: {seq['first_sequence']}\n")
                                f.write(f"  第二顺位: {seq['second_sequence']}\n")
                                f.write(f"  第一顺位扩展: {seq['first_extended']}\n")
                                f.write(f"  第二顺位扩展: {seq['second_extended']}\n")
                                f.write(f"  匹配位置: {seq['match_position']}\n")
                                f.write(f"  匹配子序列: {seq['match_subsequence']}\n")
                                f.write(f"  替换位置: {seq['replacement_start']}-{seq['replacement_end']}\n")
                                f.write(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}\n")
                else:
                    # 其他模式：进行双向推断
                    iteration_increment = config.get('iteration_increment', 30)
                    result = run_bidirectional_search(
                        initial_sequence, 
                        config['file_path'],
                        reverse_iterations=2,  # 非自定义序列类型，反向推断迭代数设定为2
                        sequence_type=config['sequence_type'],
                        iteration_increment=iteration_increment
                    )
            else:
                print(f"未找到符合VHH模式的序列，使用ESGGG作为备选")
                # 使用ESGGG作为备选，反向推断限制为1次
                iteration_increment = config.get('iteration_increment', 30)
                result = run_bidirectional_search(
                    'ESGGG',
                    config['file_path'],
                    reverse_iterations=args.fallback_reverse_iterations,
                    sequence_type='VHH',
                    iteration_increment=iteration_increment
                )
        
        # 对于其他类型或自定义序列
        else:
            if config['sequence_source'] == 'selected':
                # 根据不同的序列类型查找相应的初始序列
                print(f"\n处理{config['sequence_type']}序列类型...")
                
                # 提取肽段
                peptides = extract_peptides(config['file_path'])
                if not peptides:
                    print("无法从文件中提取肽段数据")
                    sys.exit(1)
                
                # 查找符合指定序列类型模式的初始序列
                initial_sequence = find_initial_sequence_by_type(peptides, config['sequence_type'])
                
                if not initial_sequence:
                    print(f"未找到符合{config['sequence_type']}模式的序列")
                    print(f"{config['sequence_type']}模式: {get_sequence_config(config['sequence_type'])['pattern']}")
                    print("无法继续序列组装")
                    sys.exit(1)
                
                # 确保非VHH序列类型不会使用ESGGG
                if config['sequence_type'] != 'VHH' and initial_sequence == 'ESGGG':
                    print(f"{config['sequence_type']}序列类型不支持ESGGG作为初始序列")
                    print("无法继续序列组装")
                    sys.exit(1)
                
                print(f"找到符合{config['sequence_type']}模式的初始序列: {initial_sequence}")
            else:
                # 自定义序列类型，直接使用用户提供的序列
                initial_sequence = config['custom_sequence']
                
                # 确保非VHH的自定义序列不会使用ESGGG
                if initial_sequence == 'ESGGG' and config.get('sequence_type', '') != 'VHH':
                    print("ESGGG只允许在VHH序列类型中使用")
                    print("无法继续序列组装")
                    sys.exit(1)
            
            print(f"\n使用初始序列进行双向推断: {initial_sequence}")
            # 确定序列类型
            if config['sequence_source'] == 'custom':
                sequence_type = 'custom'
            else:
                sequence_type = config.get('sequence_type', 'custom')
            # 非自定义序列类型，反向推断迭代数设定为2
            if config['sequence_source'] == 'selected':
                reverse_iterations = 2
            else:
                reverse_iterations = config.get('iterations', 10)
            # 获取迭代增量参数
            iteration_increment = config.get('iteration_increment', 30)
            result = run_bidirectional_search(
                initial_sequence,
                config['file_path'],
                reverse_iterations=reverse_iterations,
                sequence_type=sequence_type,
                iteration_increment=iteration_increment
            )
        
        # 打印结果
        print(f"\n\n结果摘要:")
        print(f"- 初始序列: {result.get('initial_sequence', 'N/A')}")
        print(f"- 正向推断后序列: {result['forward_sequence'] or '失败'}")
        print(f"- 反向推断后序列: {result['reverse_sequence'] or '失败'}")
        print(f"- 组合后序列: {result['combined_sequence'] or '无法组合'}")
        if result['combined_sequence']:
            print(f"- 组合序列长度: {len(result['combined_sequence'])}")
        print(f"\n详细日志已保存到: {result['combined_log']}")
        
        # 打印备选序列信息
        if 'alternative_sequences' in result and result['alternative_sequences']:
            matched = result['alternative_sequences']['matched']
            unmatched = result['alternative_sequences']['unmatched']
            print(f"\n备选序列信息:")
            print(f"- 匹配成功序列数量: {len(matched)}")
            print(f"- 未匹配序列数量: {len(unmatched)}")
            
            # 打印匹配成功的序列
            if matched:
                print(f"\n匹配成功的备选序列:")
                for i, seq in enumerate(matched, 1):
                    print(f"备选序列 {i}:")
                    print(f"  迭代: {seq['original_iteration']}")
                    print(f"  搜索序列: {seq['search_sequence']}")
                    print(f"  第一顺位: {seq['first_sequence']}")
                    print(f"  第二顺位: {seq['second_sequence']}")
                    print(f"  第一顺位扩展: {seq['first_extended']}")
                    print(f"  第二顺位扩展: {seq['second_extended']}")
                    print(f"  匹配位置: {seq['match_position']}")
                    print(f"  匹配子序列: {seq['match_subsequence']}")
                    print(f"  替换位置: {seq['replacement_start']}-{seq['replacement_end']}")
                    print(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}")
            
            # 打印未匹配的序列
            if unmatched:
                print(f"\n未匹配的备选序列:")
                for i, seq in enumerate(unmatched, 1):
                    print(f"备选序列 {i}:")
                    print(f"  迭代: {seq['original_iteration']}")
                    print(f"  搜索序列: {seq['search_sequence']}")
                    print(f"  第一顺位: {seq['first_sequence']}")
                    print(f"  第二顺位: {seq['second_sequence']}")
                    print(f"  第一顺位扩展: {seq['first_extended']}")
                    print(f"  第二顺位扩展: {seq['second_extended']}")
                    print(f"  匹配位置: {seq['match_position']}")
                    print(f"  长度检查: {'通过' if seq['length_check_passed'] else '失败'}")
        
    except Exception as e:
        print(f"\n\n执行过程中发生错误: {str(e)}")
        logger.error(f"执行过程中发生错误: {str(e)}")
        sys.exit(1)

# 创建示例配置文件的函数
def create_example_config():
    """创建示例配置文件"""
    example_config = {
        "sequence_source": "selected",  # 'selected' 或 'custom'
        "sequence_type": "VHH",  # 当sequence_source为'selected'时，可选值: 'VHH', 'RBLC', 'MLC', 'RbHC', 'MHC'
        "custom_sequence": "ESGGG",  # 当sequence_source为'custom'时使用
        "expected_length": 150,  # 可选，期望的序列长度
        "iterations": 10,  # 可选，迭代次数
        "file_path": "peptide_data.csv"  # 肽段数据源文件路径
    }
    
    # 保存示例配置到当前目录
    with open('example_vhh_config.json', 'w', encoding='utf-8') as f:
        json.dump(example_config, f, indent=2, ensure_ascii=False)
    
    print("示例配置文件已创建: example_vhh_config.json")

if __name__ == "__main__":
    # 确保logs目录存在
    logs_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs")
    os.makedirs(logs_dir, exist_ok=True)
    
    # 添加调试日志文件
    with open(os.path.join(logs_dir, "debug_webui.log"), "a", encoding="utf-8") as f:
        f.write(f"\n=== {datetime.now()} ===\n")
        f.write(f"命令行参数: {sys.argv}\n")
        f.write(f"工作目录: {os.getcwd()}\n")
        f.write(f"stdout编码: {sys.stdout.encoding}\n")
        f.write(f"stderr编码: {sys.stderr.encoding}\n")
    
    # 如果运行脚本时不带参数，显示使用说明
    if len(sys.argv) == 1:
        print("VHH序列搜索工具（带备选逻辑）")
        print("\n用法:")
        print("  python vhh_sequence_with_fallback.py --config <配置文件路径> [选项]")
        print("\n选项:")
        print("  --config, -c     JSON配置文件路径 (必需)")
        print("  --fallback_reverse_iterations, -r  当使用ESGGG作为备选时，反向推断的迭代次数 (默认: 1)")
        print("\n创建示例配置文件:")
        print("  python vhh_sequence_with_fallback.py --create_example")
        
        # 检查是否需要创建示例配置
        if len(sys.argv) == 2 and sys.argv[1] == '--create_example':
            create_example_config()
        
        sys.exit(0)
    
    # 如果指定了创建示例配置
    if len(sys.argv) == 2 and sys.argv[1] == '--create_example':
        create_example_config()
        sys.exit(0)
    
    # 正常执行
    main()