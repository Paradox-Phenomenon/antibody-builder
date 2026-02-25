import re
from collections import Counter
import logging
import argparse
import os
import pandas as pd

# 设置日志
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# 定义不同序列类型的配置
def get_sequence_config(sequence_type):
    """根据选择的序列类型返回相应的配置"""
    configs = {
        'test_reverse': {
            'pattern': r'FLYSKLSVPTSEWQ',  # 从RbHC序列结尾附近的模式
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Lac.csv',
            'log_file': 'reverse_sequence_iterative_log.txt',
            'expected_length': 300  # 预计长度为400
        }
    }
    
    if sequence_type not in configs:
        raise ValueError(f"不支持的序列类型: {sequence_type}。支持的类型有: {', '.join(configs.keys())}")
    
    return configs[sequence_type]

# 读取CSV文件并提取肽段
def extract_peptides(file_path):
    """从CSV文件中提取肽段序列"""
    logger.info(f"正在读取文件: {file_path}...")
    # 尝试多种编码读取CSV文件
    encodings = ['utf-8', 'gbk', 'latin1']
    df = None
    for encoding in encodings:
        try:
            df = pd.read_csv(file_path, header=0, low_memory=False, encoding=encoding)
            break
        except UnicodeDecodeError:
            logger.warning(f"尝试使用{encoding}编码失败，将尝试下一种编码")
            continue
    
    if df is None:
        raise UnicodeDecodeError("所有编码尝试都失败了，请检查文件编码")
    
    logger.info(f"文件读取完成，形状: {df.shape}")
    logger.info(f"列名: {df.columns.tolist()}")
    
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
    if peptide_column:
        logger.info(f"找到肽段列: {peptide_column}")
        # 从找到的肽段列中提取肽段
        peptides = df[peptide_column].dropna().tolist()
        peptides = [p for p in peptides if isinstance(p, str) and p.isupper() and len(p) >= 3]
        logger.info(f"提取到 {len(peptides)} 个肽段序列")
        return peptides
    else:
        logger.warning("未找到明显的肽段列，将检查所有列...")
        # 尝试另一种方法：搜索所有列中符合肽段特征的单元格
        all_potential_peptides = []
        for col in df.columns:
            sample_data = df[col].dropna()
            for x in sample_data:
                if isinstance(x, str) and x.isupper() and 3 <= len(x) <= 50:
                    all_potential_peptides.append(x)
        logger.info(f"找到 {len(all_potential_peptides)} 个可能的肽段")
        # 使用这些肽段进行分析
        return all_potential_peptides

# 查找符合指定模式的初始序列
def find_initial_sequence(peptides, pattern, sequence_type):
    """查找符合指定模式的初始序列"""
    logger.info(f"正在查找符合{sequence_type}模式的序列...")
    
    # 编译正则表达式模式
    compiled_pattern = re.compile(pattern)
    
    # 收集所有符合模式的序列
    matching_sequences = []
    for peptide in peptides:
        if isinstance(peptide, str):
            # 在整个肽段中搜索匹配模式，不仅限于开头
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

# 搜索前一部分序列（反向推断）
def search_for_previous_part(peptides, search_seq, current_sequence=None, max_extend=8, min_extend=3):
    """
    搜索包含特定序列的肽段，并根据结果向前推3-8位
    这是正向search_for_next_part的反向实现
    """
    # 找到所有包含search_seq的肽段
    matching_peptides = []
    for peptide in peptides:
        if isinstance(peptide, str) and search_seq in peptide:
            matching_peptides.append(peptide)
    
    # 找到search_seq在每个肽段中的位置，并提取前面的氨基酸
    previous_parts = []
    for peptide in matching_peptides:
        pos = peptide.find(search_seq)
        if pos > 0:  # 确保前面有氨基酸
            # 提取前面的所有可能的氨基酸
            previous_parts.append(peptide[:pos])
    
    # 确定向前推多少位
    if not previous_parts:
        return matching_peptides, "", ""
    
    # 分析肽段长度分布，动态调整min_extend
    total_parts = len(previous_parts)
    if total_parts > 0:
        # 计算有多少肽段的长度至少可以推导到3位、2位、1位
        enough_for_3 = sum(1 for part in previous_parts if len(part) >= 3)
        enough_for_2 = sum(1 for part in previous_parts if len(part) >= 2)
        enough_for_1 = sum(1 for part in previous_parts if len(part) >= 1)
        
        # 计算百分比
        percent_for_3 = enough_for_3 / total_parts
        percent_for_2 = enough_for_2 / total_parts
        
        # 根据80%阈值动态调整min_extend
        if percent_for_3 < 0.8:
            if percent_for_2 < 0.8:
                adjusted_min_extend = 1  # 减少两位
            else:
                adjusted_min_extend = 2  # 减少一位
        else:
            adjusted_min_extend = min_extend
    else:
        adjusted_min_extend = min_extend
    
    # 从后往前检查每一位的一致性（因为是向前推导）
    consensus_part = ""
    second_consensus_part = ""
    
    # 找出最长的部分长度
    max_length = max(len(part) for part in previous_parts) if previous_parts else 0
    
    # 首先使用原始方法获取第一和第二顺位序列
    for i in range(1, max_length + 1):
        # 收集倒数第i位的所有氨基酸
        position_amino_acids = []
        for part in previous_parts:
            if i <= len(part):
                position_amino_acids.append(part[-i])
        
        # 如果没有足够的数据，停止
        if not position_amino_acids:
            break
        
        # 统计每个氨基酸的出现次数
        amino_acid_counts = Counter(position_amino_acids)
        
        # 获取最常见的两种氨基酸
        common_aas = amino_acid_counts.most_common(2)
        most_common_aa, most_common_count = common_aas[0]
        
        # 获取第二常见的氨基酸（如果有）
        second_common_aa = common_aas[1][0] if len(common_aas) > 1 else ""
        
        # 计算百分比
        percentage = most_common_count / len(position_amino_acids)
        
        # 使用调整后的最小推导位数
        if (i <= adjusted_min_extend) or (percentage >= 0.7):
            consensus_part = most_common_aa + consensus_part  # 注意顺序，新的氨基酸加在前面
            second_consensus_part = second_common_aa + second_consensus_part
        else:
            # 一致性不足70%，停止扩展
            break
    
    # 检测是否存在第二顺位序列
    has_second_consensus = second_consensus_part and any(aa != '' for aa in second_consensus_part)
    
    # 如果存在第二顺位序列，尝试使用5-1个氨基酸为基本单位进行推导
    if has_second_consensus and max_length >= 5:
        logger.info(f"检测到第二顺位序列，尝试使用多氨基酸单位进行反向推导")
        
        # 尝试从5个氨基酸单位开始，逐步减少到1个
        for unit_length in range(5, 0, -1):
            # 确保有足够的肽段可以提供至少unit_length长度的序列
            valid_parts = [part for part in previous_parts if len(part) >= unit_length]
            if len(valid_parts) < 3:  # 需要至少3个肽段来保证一致性
                continue
            
            # 收集所有可能的unit_length长度的片段
            all_fragments = []
            for part in valid_parts:
                # 从part的末尾取unit_length长度的片段（因为是向前推导）
                fragment = part[-unit_length:]
                all_fragments.append(fragment)
            
            # 统计片段出现次数
            fragment_counts = Counter(all_fragments)
            most_common_fragment, fragment_count = fragment_counts.most_common(1)[0]
            fragment_percentage = fragment_count / len(all_fragments)
            
            # 如果最常见片段的占比超过60%，使用它
            if fragment_percentage >= 0.6:
                logger.info(f"成功使用{unit_length}个氨基酸单位进行反向推导，片段: {most_common_fragment}，占比: {fragment_percentage:.2f}")
                
                # 检查是否有第二常见的片段作为第二顺位
                common_fragments = fragment_counts.most_common(2)
                second_fragment = common_fragments[1][0] if len(common_fragments) > 1 else ""
                
                return matching_peptides, most_common_fragment, second_fragment
        
        logger.info("多氨基酸单位反向推导失败，回退到原始方法")
    
    # 如果没有检测到第二顺位序列或多氨基酸单位推导失败，返回原始方法的结果
    return matching_peptides, consensus_part, second_consensus_part
    
    return matching_peptides, consensus_part, second_consensus_part

# 反向迭代搜索前一部分序列
def find_previous_sequences(peptides, current_seq, iteration_num, min_results=1, max_attempts=5, strong_search=False):
    """
    根据给定的当前序列搜索前一部分序列（反向推断）
    类似于find_next_sequences，但方向相反
    """
    # 记录所有尝试的结果
    all_attempts_results = {}
    second_attempts_results = {}
    
    logger.info(f"反向迭代 {iteration_num}: 当前序列: {current_seq}")
    logger.info(f"反向迭代 {iteration_num}: 强检索模式 {'已启用' if strong_search else '未启用'}")
    
    # 尝试使用前五位
    first_five = current_seq[:5]
    logger.info(f"反向迭代 {iteration_num}: 尝试搜索包含 '{first_five}' 的序列...")
    matching_seqs, prev_part, second_prev_part = search_for_previous_part(peptides, first_five, current_seq)
    all_attempts_results[f"first_5_{first_five}"] = (len(matching_seqs), prev_part)
    second_attempts_results[f"first_5_{first_five}"] = (len(matching_seqs), second_prev_part)
    
    # 只计算能推导出前面序列的匹配肽段
    search_seq = first_five
    count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) > 0])
    if count_able_to_extend >= min_results:
        if count_able_to_extend > min_results:
            logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，超过最小要求")
        else:
            logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，达到最小要求")
        return matching_seqs, prev_part, all_attempts_results, None, second_prev_part
    
    # 尝试使用前四位
    first_four = current_seq[:4]
    logger.info(f"反向迭代 {iteration_num}: 结果不足，尝试搜索包含 '{first_four}' 的序列...")
    matching_seqs, prev_part, second_prev_part = search_for_previous_part(peptides, first_four, current_seq)
    all_attempts_results[f"first_4_{first_four}"] = (len(matching_seqs), prev_part)
    second_attempts_results[f"first_4_{first_four}"] = (len(matching_seqs), second_prev_part)
    
    # 只计算能推导出前面序列的匹配肽段
    search_seq = first_four
    count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) > 0])
    if count_able_to_extend >= min_results:
        if count_able_to_extend > min_results:
            logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，超过最小要求")
        else:
            logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，达到最小要求")
        return matching_seqs, prev_part, all_attempts_results, None, second_prev_part
    
    # 开始尝试更换前两位
    logger.info(f"反向迭代 {iteration_num}: 结果仍然不足，尝试更换前两位...")
    base_seq = current_seq[2:]  # 去掉前两位
    first_two = current_seq[:2]  # 当前前两位
    
    # 查找所有包含base_seq的序列，收集可能的前两位
    possible_first_two = []
    pattern = re.compile(f"(..){re.escape(base_seq)}")
    
    for peptide in peptides:
        match = pattern.search(peptide)
        if match:
            possible_first_two.append(match.group(1))
    
    # 统计可能的前两位
    first_two_counter = Counter(possible_first_two)
    logger.info(f"反向迭代 {iteration_num}: 找到 {len(first_two_counter)} 种可能的前两位组合")
    
    # 按出现次数排序，排除当前的前两位
    sorted_first_two = [seq for seq, _ in first_two_counter.most_common() if seq != first_two]
    
    # 最多尝试指定次数
    attempts = 0
    for new_first_two in sorted_first_two[:max_attempts]:
        attempts += 1
        new_seq = new_first_two + base_seq
        logger.info(f"反向迭代 {iteration_num}: 尝试 {attempts}/{max_attempts}: 使用序列 '{new_seq}'")
        
        # 使用新序列的前五位进行搜索
        new_first_five = new_seq[:5]
        matching_seqs, prev_part, second_prev_part = search_for_previous_part(peptides, new_first_five, new_seq)
        all_attempts_results[f"attempt_{attempts}_seq_{new_seq}"] = (len(matching_seqs), prev_part)
        second_attempts_results[f"attempt_{attempts}_seq_{new_seq}"] = (len(matching_seqs), second_prev_part)
        
        # 只计算能推导出前面序列的匹配肽段
        search_seq = new_first_five
        count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) > 0])
        if count_able_to_extend >= min_results:
            if count_able_to_extend > min_results:
                logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，超过最小要求")
            else:
                logger.info(f"反向迭代 {iteration_num}: 找到 {count_able_to_extend} 个能进行前面推断的匹配序列，达到最小要求")
            return matching_seqs, prev_part, all_attempts_results, new_seq, second_prev_part
    
    # 如果所有尝试都失败，检查是否启用了强检索模式
    if strong_search:
        logger.info(f"反向迭代 {iteration_num}: 启用强检索方法")
        
        # 尝试使用前三位进行搜索，即搜索包含前三位的序列
        # 例如，对于序列ABCDEFGH，搜索包含ABC的序列
        first_three = current_seq[:3]
        logger.info(f"反向迭代 {iteration_num}: 强检索 - 尝试搜索包含 '{first_three}' 的序列...")
        
        # 搜索包含first_three的肽段
        strong_matching_peptides = []
        for peptide in peptides:
            if isinstance(peptide, str) and first_three in peptide:
                strong_matching_peptides.append(peptide)
        
        logger.info(f"反向迭代 {iteration_num}: 强检索 - 找到 {len(strong_matching_peptides)} 个包含 '{first_three}' 的肽段")
        
        if strong_matching_peptides:
            # 提取前面序列并统计出现次数 - 截断为提前3个氨基酸判断数量
            previous_parts = []
            for peptide in strong_matching_peptides:
                pos = peptide.find(first_three)
                if pos > 0:  # 确保前面有氨基酸
                    # 截断为提前3个氨基酸
                    if pos >= 3:
                        previous_parts.append(peptide[pos-3:pos])  # 提取前面3个氨基酸
                    else:
                        previous_parts.append(peptide[:pos])  # 如果不足3个，提取所有
            
            # 选择出现次数最多的前面序列
            if previous_parts:
                part_counter = Counter(previous_parts)
                most_common_part, part_count = part_counter.most_common(1)[0]
                
                # 获取第二常见的前面序列（如果有）
                second_most_common_part = part_counter.most_common(2)[1][0] if len(part_counter) > 1 else ""
                
                logger.info(f"反向迭代 {iteration_num}: 强检索成功 - 找到最常见的前面序列: '{most_common_part}'，出现次数: {part_count}")
                if second_most_common_part:
                    logger.info(f"反向迭代 {iteration_num}: 强检索 - 第二常见的前面序列: '{second_most_common_part}'，出现次数: {part_counter.most_common(2)[1][1]}")
                logger.info(f"反向迭代 {iteration_num}: 强检索 - 总共有 {len(previous_parts)} 个前面序列")
                
                # 将强检索结果添加到尝试记录中
                all_attempts_results["strong_search"] = (len(strong_matching_peptides), most_common_part)
                second_attempts_results["strong_search"] = (len(strong_matching_peptides), second_most_common_part)
                
                return strong_matching_peptides, most_common_part, all_attempts_results, None, second_most_common_part
            else:
                logger.warning(f"反向迭代 {iteration_num}: 强检索 - 没有足够长度的肽段来提取前面序列")
        else:
            logger.warning(f"反向迭代 {iteration_num}: 强检索 - 没有找到以 '{first_three}' 开头的肽段")
    
    # 如果强检索也失败或未启用，选择之前结果最好的
    if all_attempts_results:
        best_attempt = max(all_attempts_results.items(), key=lambda x: x[1][0])
        logger.info(f"反向迭代 {iteration_num}: 选择结果最好的尝试: {best_attempt[0]}，找到 {best_attempt[1][0]} 个匹配序列")
        
        # 获取对应的匹配序列
        best_seq_part = best_attempt[0].split('_')[-1][:5]  # 取前5个字符
        best_matching_seqs, best_prev_part, best_second_prev_part = search_for_previous_part(peptides, best_seq_part, current_seq)
        
        return best_matching_seqs, best_prev_part, all_attempts_results, None, best_second_prev_part
    
    return [], "", all_attempts_results, None, ""

def generate_test_peptides(initial_sequence):
    """生成测试用的模拟肽段数据"""
    # 以初始序列为基础，生成一些模拟肽段
    test_peptides = []
    
    # 生成包含初始序列的肽段
    for prefix in ['MVK', 'MAQ', 'MNK', 'MLQ', 'MQT']:
        test_peptides.append(prefix + initial_sequence)
        # 添加一些变体
        test_peptides.append(prefix + 'X' + initial_sequence[1:])
        test_peptides.append(prefix + initial_sequence[:-1] + 'X')
    
    # 添加一些更长的肽段，包含初始序列
    for i in range(5):
        test_peptides.append('ABCDEFGHIJKLMNOPQRSTUVWXYZ'[:10+i] + initial_sequence)
    
    # 添加一些在中间包含初始序列的肽段
    for i in range(3):
        test_peptides.append('NOPQRSTUVWXYZ'[:5+i] + initial_sequence + 'ABCDEFGHIJKLM'[:3+i])
    
    # 确保有足够的肽段来进行测试
    for _ in range(50):
        # 随机选择一个已有的肽段，稍微修改一下
        import random
        base_peptide = random.choice(test_peptides)
        if len(base_peptide) > 5:
            # 随机替换一个位置的氨基酸
            pos = random.randint(0, len(base_peptide)-1)
            new_aa = random.choice('ACDEFGHIKLMNPQRSTVWY')
            modified_peptide = base_peptide[:pos] + new_aa + base_peptide[pos+1:]
            test_peptides.append(modified_peptide)
    
    return test_peptides

def main():
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='反向序列迭代搜索测试工具')
    parser.add_argument('--file_path', '-f', type=str, 
                        help='肽段数据源文件路径 (可选，不提供则使用默认文件)')
    parser.add_argument('--min_results', '-m', type=int, default=10, 
                        help='每次迭代期望的最小结果数 (默认: 10)')
    parser.add_argument('--max_attempts', '-a', type=int, default=5, 
                        help='每次迭代更换前两位的最大尝试次数 (默认: 5)')
    parser.add_argument('--num_iterations', '-n', type=int, default=50, 
                        help='反向迭代次数 (默认: 50)')
    parser.add_argument('--initial_sequence', '-s', type=str, 
                        help='手动指定初始序列进行反向推断 (可选，不提供则尝试从文件中查找)')
    parser.add_argument('--use_test_data', '-t', action='store_true', 
                        help='使用测试数据而不是实际文件数据')
    parser.add_argument('--strong_search', '-r', action='store_false', default=True, 
                        help='禁用强检索方法: 当5个和4个字符都检索不出时，不进行3个字符的检索')
    parser.add_argument('--custom_sequence', '-c', type=str, 
                        help='自定义序列ID，用于生成特定名称的日志文件')
    
    args = parser.parse_args()
    
    # 设置参数
    min_results = args.min_results
    max_attempts_per_iteration = args.max_attempts
    num_iterations = args.num_iterations
    strong_search_enabled = args.strong_search
    
    # 确定序列类型
    if args.custom_sequence:
        sequence_type = f"custom_sequence_{args.custom_sequence[:10]}"
    else:
        sequence_type = 'test_reverse'  # 默认使用test_reverse类型
    
    # 获取配置
    if args.file_path:
        # 如果指定了文件路径，使用自定义配置
        config = get_sequence_config(sequence_type)
        config['file_path'] = args.file_path
        # 为自定义文件路径创建唯一的日志文件名
        base_name = os.path.basename(args.file_path)
        name_without_ext = os.path.splitext(base_name)[0]
        config['log_file'] = f"{sequence_type}_{name_without_ext}_iterative_log.txt"
    else:
        # 使用默认配置
        config = get_sequence_config(sequence_type)
    
    print(f"\n开始{sequence_type}序列反向迭代搜索测试...")
    print(f"配置信息:")
    print(f"- 数据源文件: {config['file_path']}")
    print(f"- 期望最小结果数: {min_results}")
    print(f"- 最大尝试次数: {max_attempts_per_iteration}")
    print(f"- 反向迭代次数: {num_iterations}")
    print(f"- 强检索模式: {'已启用' if strong_search_enabled else '未启用'}")
    
    try:
        # 提取肽段
        if args.use_test_data:
            # 如果指定了使用测试数据，生成模拟肽段
            print("使用测试数据进行反向推断测试...")
            # 优先使用命令行参数提供的初始序列，否则报错终止
            if args.initial_sequence:
                initial_sequence = args.initial_sequence
                print(f"使用手动指定的测试初始序列: {initial_sequence}")
            else:
                # 如果未提供初始序列，直接报错终止
                raise ValueError(f"在测试数据模式下必须通过--initial_sequence参数指定初始序列")
            peptides = generate_test_peptides(initial_sequence)
            print(f"生成了 {len(peptides)} 条测试肽段")
        else:
            # 从文件中提取肽段
            peptides = extract_peptides(config['file_path'])
            
            # 查找符合指定模式的初始序列或使用手动指定的初始序列
            if args.initial_sequence:
                initial_sequence = args.initial_sequence
                print(f"使用手动指定的初始序列: {initial_sequence}")
            else:
                initial_sequence = find_initial_sequence(peptides, config['pattern'], sequence_type)
            
            if not initial_sequence:
                # 如果未找到初始序列且未手动指定，直接报错终止
                raise ValueError(f"未找到符合{sequence_type}模式的序列，且未手动指定初始序列，无法继续操作")
        
        print(f"\n找到初始序列: {initial_sequence}")
        print(f"初始序列长度: {len(initial_sequence)}")
        
        # 初始化当前序列
        current_sequence = initial_sequence
        
        # 记录每次反向迭代的结果
        reverse_iteration_results = []
        
        # 记录最后一个有效的反向序列
        last_valid_reverse_sequence = current_sequence
        last_valid_reverse_iteration = 0
        
        # 执行反向迭代
        print(f"\n开始反向迭代搜索...")
        for i in range(1, num_iterations + 1):
            # 搜索前一部分序列
            matching_seqs, prev_part, all_attempts, modified_seq, second_prev_part = find_previous_sequences(
                peptides, 
                current_sequence, 
                i, 
                min_results, 
                max_attempts_per_iteration,
                strong_search_enabled
            )
            
            # 记录结果
            iteration_result = {
                'iteration': i,
                'current_sequence': current_sequence,
                'prev_part': prev_part,
                'second_prev_part': second_prev_part,
                'total_length': len(current_sequence) + len(prev_part),
                'matching_count': len(matching_seqs),
                'attempts': all_attempts,
                'modified_sequence': modified_seq
            }
            reverse_iteration_results.append(iteration_result)
            
            # 更新当前序列
            if prev_part:
                current_sequence = prev_part + current_sequence
            elif modified_seq:
                # 如果没有推导出新的部分，但是使用了修改后的序列，继续使用修改后的序列
                current_sequence = modified_seq
            
            print(f"\n反向迭代 {i} 结果:")
            print(f"当前序列: {iteration_result['current_sequence']}")
            print(f"推导的前一部分(第一顺位): {prev_part}")
            print(f"推导的前一部分(第二顺位): {second_prev_part}")
            print(f"更新后的序列: {current_sequence}")
            print(f"总序列长度: {iteration_result['total_length']}")
            print(f"匹配的肽段数量: {iteration_result['matching_count']}")
            
            # 检查是否达到了最小结果数要求，如果达到则更新最后有效序列
            if len(matching_seqs) >= min_results:
                last_valid_reverse_sequence = current_sequence
                last_valid_reverse_iteration = i
            else:
                # 如果未达到最小结果数要求，检查是否是连续两次未达标
                if i > 1 and reverse_iteration_results[i-2]['matching_count'] < min_results:
                    print(f"\n反向迭代 {i} 和反向迭代 {i-1} 连续两次匹配数量不足，终止反向推断")
                    break
        
        # 输出反向推断的最终结果
        print(f"\n\n{sequence_type}序列反向推断最终结果:")
        print(f"原始初始序列: {initial_sequence}")
        print(f"反向迭代 {last_valid_reverse_iteration} 次后的有效完整序列: {last_valid_reverse_sequence}")
        print(f"有效序列长度: {len(last_valid_reverse_sequence)}")
        print(f"扩展长度: {len(last_valid_reverse_sequence) - len(initial_sequence)}")
        print(f"预计长度: {config['expected_length']}")
        
        # 保存日志
        log_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')
        os.makedirs(log_dir, exist_ok=True)
        log_file_path = os.path.join(log_dir, config['log_file'])
        with open(log_file_path, "w", encoding="utf-8") as f:
            f.write(f"===== 反向推断测试信息 =====\n")
            f.write(f"序列类型: {sequence_type}\n")
            f.write(f"初始序列: {initial_sequence}\n")
            f.write(f"反向迭代次数: {last_valid_reverse_iteration}\n")
            f.write(f"反向推断后的序列: {last_valid_reverse_sequence}\n")
            f.write(f"反向推断后的序列长度: {len(last_valid_reverse_sequence)}")
            f.write(f"原始长度: {len(initial_sequence)}\n")
            f.write(f"扩展长度: {len(last_valid_reverse_sequence) - len(initial_sequence)}\n\n")
            
            for result in reverse_iteration_results:
                f.write(f"\n反向迭代 {result['iteration']} 结果:\n")
                f.write(f"当前序列: {result['current_sequence']}\n")
                f.write(f"推导的前一部分(第一顺位): {result['prev_part']}\n")
                f.write(f"推导的前一部分(第二顺位): {result.get('second_prev_part', '')}\n")
                f.write(f"总序列长度: {result['total_length']}\n")
                f.write(f"匹配的肽段数量: {result['matching_count']}\n")
                
                if result['modified_sequence']:
                    f.write(f"使用修改后的序列: {result['modified_sequence']}\n")
                
                f.write("尝试结果:\n")
                for attempt, (count, part) in result['attempts'].items():
                    f.write(f"  {attempt}: 匹配数量={count}, 推断序列={part}\n")
        
        print(f"\n反向推断测试完成！结果已保存到: {log_file_path}")
        
    except Exception as e:
        logger.error(f"处理{sequence_type}序列反向推断测试时出错: {str(e)}")

if __name__ == "__main__":
    main()