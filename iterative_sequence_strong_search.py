import pandas as pd
import re
from collections import Counter
import logging
import argparse
import os
import pandas as pd

# 确保当前脚本所在目录下的logs文件夹存在
script_dir = os.path.dirname(os.path.abspath(__file__))
logs_dir = os.path.join(script_dir, 'logs')
os.makedirs(logs_dir, exist_ok=True)

# 设置日志
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# 定义不同序列类型的配置
def get_sequence_config(sequence_type):
    """根据选择的序列类型返回相应的配置"""
    configs = {
        'MLC': {
            'pattern': r'[LIAV][VQ][ML]TQ[A-Z]P',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Ub.csv',
            'log_file': os.path.join('logs', 'mlc_sequence_iterative_log.txt'),
            'expected_length': 180  # 预计长度为180
        },
        'RbLC': {
            'pattern': r'[LIPQV][VQ][ML]TQ[TS]P',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Lac.csv',
            'log_file': os.path.join('logs', 'rblc_sequence_iterative_log.txt'),
            'expected_length': 180  # 预计长度为180
        },
        'VHH': {
            'pattern': r'^[QEA]V[QKR]L[VQE]ESGGG',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-VHH.csv',
            'log_file': os.path.join('logs', 'vhh_sequence_iterative_log.txt'),
            'expected_length': 100  # 预计长度为100
        },
        'RbHC': {
            'pattern': r'[QV][L][EKV]ESGG[RGD]LV',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Lac.csv',
            'log_file': os.path.join('logs', 'rbhc_sequence_iterative_log.txt'),
            'expected_length': 400  # 预计长度为400
        },
        'MHC': {
            'pattern': r'L[VQE][EQ]SG[GAPT][GDEV]L[VKA]',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Ub.csv',
            'log_file': os.path.join('logs', 'mhc_sequence_iterative_log.txt'),
            'expected_length': 400  # 预计长度为400
        },
        'test_reverse': {
            'pattern': r'FLYSKLSVPTSEWQ',
            'file_path': '/mnt/e/InstaNexus/InstaNexus-main_9.2/inputs/DB search psm-Lac.csv',
            'log_file': os.path.join('logs', 'test_reverse_sequence_iterative_log.txt'),
            'expected_length': 400  # 预计长度为400
        }
    }
    
    if sequence_type not in configs:
        raise ValueError(f"不支持的序列类型: {sequence_type}。支持的类型有: {', '.join(configs.keys())}")
    
    return configs[sequence_type]

# 获取指定文件路径的配置
def get_custom_file_config(file_path, sequence_type):
    """获取指定文件路径的配置"""
    # 获取基础配置
    base_config = get_sequence_config(sequence_type)
    
    # 修改文件路径
    custom_config = base_config.copy()
    custom_config['file_path'] = file_path
    
    # 为自定义文件路径创建唯一的日志文件名
    base_name = os.path.basename(file_path)
    name_without_ext = os.path.splitext(base_name)[0]
    custom_config['log_file'] = os.path.join('logs', f"{sequence_type}_{name_without_ext}_iterative_log.txt")
    
    return custom_config

# 使用第二顺位序列继续组装的函数
def continue_with_second_option(peptides, iteration_results, sequence_type, config, min_results, max_attempts_per_iteration, iteration_increment=30):
    """尝试使用第二顺位序列继续组装"""
    print(f"\n\n{sequence_type}序列长度未达到预计长度({config['expected_length']}位)，尝试使用第二顺位序列继续组装...")
    
    # 查找上一次有第二顺位序列的迭代
    for i in range(len(iteration_results)-1, -1, -1):
        result = iteration_results[i]
        if result['second_next_part']:
            # 找到了有第二顺位序列的迭代
            print(f"找到第{result['iteration']}次迭代有第二顺位序列: {result['second_next_part']}")
            
            # 从该迭代的当前序列开始，使用第二顺位序列
            current_sequence = result['current_sequence']
            print(f"将从序列: {current_sequence} 开始继续组装")
            
            # 保存原始最后有效序列信息
            original_last_valid_sequence = current_sequence
            original_last_valid_iteration = result['iteration']
            
            # 记录新的迭代结果
            second_option_results = iteration_results.copy()
            
            # 执行新的迭代，继续组装
            for j in range(result['iteration'] + 1, 31):  # 最多再尝试30次迭代
                # 序列长度检查，无论是否高于预计，都显示搜索序列和检索数量
                
                if j == result['iteration'] + 1:
                    # 第一次迭代，使用第二顺位序列
                    next_part = result['second_next_part']
                    current_sequence += next_part
                    print(f"\n使用第二顺位序列继续组装 (迭代 {j}):")
                    print(f"当前序列: {result['current_sequence']}")
                    print(f"使用第二顺位序列: {next_part}")
                    
                    # 搜索使用第二顺位序列后的肽段匹配数量
                    search_seq = current_sequence[-5:]
                    matching_seqs, _, _ = search_for_next_part(peptides, search_seq, current_sequence)
                    print(f"搜索序列: {search_seq}")
                    print(f"匹配的肽段数量: {len(matching_seqs)}")
                    print(f"更新后的序列: {current_sequence}")
                    print(f"总序列长度: {len(current_sequence)}")
                else:
                    # 之后的迭代，正常搜索下一部分
                    search_seq = current_sequence[-5:]
                    matching_seqs, next_part, all_attempts, modified_seq, second_next_part = find_next_sequences(
                        peptides, 
                        current_sequence, 
                        j, 
                        min_results, 
                        max_attempts_per_iteration,
                        strong_search=True,  # 启用强检索
                        iteration_increment=iteration_increment  # 传入迭代增量参数
                    )
                    
                    # 显示搜索序列和检索到的序列数量
                    print(f"\n迭代 {j} 结果:")
                    print(f"当前序列: {current_sequence}")
                    print(f"搜索序列: {search_seq}")
                    print(f"匹配的肽段数量: {len(matching_seqs)}")
                    
                    if next_part:
                        current_sequence += next_part
                        print(f"推导的下一部分: {next_part}")
                        print(f"更新后的序列: {current_sequence}")
                        print(f"总序列长度: {len(current_sequence)}")
                    else:
                        # 没有找到新的序列部分，停止前显示详细信息报告
                        print(f"\n迭代 {j}: 未能找到新的序列部分，停止继续组装")
                        
                        # 显示最后一步迭代的详细信息报告
                        print(f"\n\n{sequence_type}序列最后一步迭代详细信息报告:")
                        print(f"迭代轮次: {j}")
                        print(f"搜索序列: {search_seq}")
                        print(f"匹配的肽段数量: {len(matching_seqs)}")
                        print(f"当前序列: {current_sequence}")
                        print(f"总序列长度: {len(current_sequence)}")
                        
                        # 显示匹配的肽段
                        print("\n匹配的肽段:")
                        for peptide in matching_seqs:
                            print(f"  {peptide}")
                        
                        break
                    
                    # 检查是否达到了预计长度
                    if len(current_sequence) >= config['expected_length']:
                        # 达到预计长度前显示详细信息报告
                        print(f"\n\n{sequence_type}序列最后一步迭代详细信息报告:")
                        print(f"迭代轮次: {j}")
                        print(f"搜索序列: {search_seq}")
                        print(f"匹配的肽段数量: {len(matching_seqs)}")
                        print(f"当前序列: {current_sequence}")
                        print(f"总序列长度: {len(current_sequence)}")
                        
                        # 显示匹配的肽段
                        print("\n匹配的肽段:")
                        for peptide in matching_seqs:
                            print(f"  {peptide}")
                        
                        print(f"\n序列长度已达到预计长度({config['expected_length']}位)")
                        break
            
            # 比较使用第二顺位序列后的结果与原始结果
            print(f"\n使用第二顺位序列后的最终结果:")
            print(f"原始有效序列: {original_last_valid_sequence}")
            print(f"原始序列长度: {len(original_last_valid_sequence)}")
            print(f"新组装序列: {current_sequence}")
            print(f"新序列长度: {len(current_sequence)}")
            
            # 如果新组装的序列更长，则更新最终结果
            if len(current_sequence) > len(original_last_valid_sequence):
                print("\n使用第二顺位序列得到了更长的序列！")
                # 将新结果保存到日志文件
                second_option_log_file = config['log_file'].replace('.txt', '_second_option.txt')
                with open(second_option_log_file, "w", encoding="utf-8") as f:
                    f.write(f"使用第二顺位序列的组装结果\n")
                    f.write(f"原始有效序列: {original_last_valid_sequence}\n")
                    f.write(f"原始序列长度: {len(original_last_valid_sequence)}\n")
                    f.write(f"新组装序列: {current_sequence}\n")
                    f.write(f"新序列长度: {len(current_sequence)}\n")
                return current_sequence
            else:
                print("\n使用第二顺位序列未能得到更长的序列")
                break
    
    # 如果没有找到可用的第二顺位序列
    print("\n未找到可用的第二顺位序列继续组装")
    return None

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

# 搜索下一部分序列
def find_next_sequences(peptides, current_seq, iteration_num, min_results=1, max_attempts=5, strong_search=False, iteration_increment=30):
    """
    根据给定的当前序列搜索下一部分序列
    按照用户指定的算法进行迭代搜索
    """
    # 记录所有尝试的结果
    all_attempts_results = {}
    second_attempts_results = {}
    
    logger.info(f"迭代 {iteration_num}: 当前序列: {current_seq}")
    logger.info(f"迭代 {iteration_num}: 强检索模式 {'已启用' if strong_search else '未启用'}")
    
    # 尝试使用最后五位
    last_five = current_seq[-5:]
    logger.info(f"迭代 {iteration_num}: 尝试搜索包含 '{last_five}' 的序列...")
    matching_seqs, next_part, second_next_part = search_for_next_part(peptides, last_five, current_seq)
    all_attempts_results[f"last_5_{last_five}"] = (len(matching_seqs), next_part)
    second_attempts_results[f"last_5_{last_five}"] = (len(matching_seqs), second_next_part)
    
    # 计算匹配肽段数量和能推导出后续序列的匹配肽段数量
    search_seq = last_five
    total_matches = len(matching_seqs)
    count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) + len(search_seq) < len(pep)])
    
    # 如果总匹配数量达到或超过最小要求，且能推断出后续序列，就接受结果
    # 否则继续尝试其他方法
    if total_matches >= min_results and next_part:
        if total_matches > min_results:
            logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，超过最小要求")
        else:
            logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，达到最小要求")
        # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
        if len(next_part) > iteration_increment:
            next_part = next_part[:iteration_increment]
            logger.info(f"迭代 {iteration_num}: 下一部分长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
        if len(second_next_part) > iteration_increment:
            second_next_part = second_next_part[:iteration_increment]
        return matching_seqs, next_part, all_attempts_results, None, second_next_part
    
    # 尝试使用最后四位
    last_four = current_seq[-4:]
    logger.info(f"迭代 {iteration_num}: 结果不足，尝试搜索包含 '{last_four}' 的序列...")
    matching_seqs, next_part, second_next_part = search_for_next_part(peptides, last_four, current_seq)
    all_attempts_results[f"last_4_{last_four}"] = (len(matching_seqs), next_part)
    second_attempts_results[f"last_4_{last_four}"] = (len(matching_seqs), second_next_part)
    
    # 计算匹配肽段数量和能推导出后续序列的匹配肽段数量
    search_seq = last_four
    total_matches = len(matching_seqs)
    count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) + len(search_seq) < len(pep)])
    
    # 如果总匹配数量达到或超过最小要求，且能推断出后续序列，就接受结果
    # 否则继续尝试其他方法
    if total_matches >= min_results and next_part:
        if total_matches > min_results:
            logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，超过最小要求")
        else:
            logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，达到最小要求")
        # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
        if len(next_part) > iteration_increment:
            next_part = next_part[:iteration_increment]
            logger.info(f"迭代 {iteration_num}: 下一部分长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
        if len(second_next_part) > iteration_increment:
            second_next_part = second_next_part[:iteration_increment]
        return matching_seqs, next_part, all_attempts_results, None, second_next_part
    
    # 开始尝试更换最后两位
    logger.info(f"迭代 {iteration_num}: 结果仍然不足，尝试更换最后两位...")
    base_seq = current_seq[:-2]  # 去掉最后两位
    last_two = current_seq[-2:]  # 当前最后两位
    
    # 查找所有包含base_seq的序列，收集可能的后两位
    possible_last_two = []
    pattern = re.compile(f"^{re.escape(base_seq)}(..)")
    
    for peptide in peptides:
        match = pattern.match(peptide)
        if match:
            possible_last_two.append(match.group(1))
    
    # 统计可能的后两位
    last_two_counter = Counter(possible_last_two)
    logger.info(f"迭代 {iteration_num}: 找到 {len(last_two_counter)} 种可能的后两位组合")
    
    # 按出现次数排序，排除当前的最后两位
    sorted_last_two = [seq for seq, _ in last_two_counter.most_common() if seq != last_two]
    
    # 最多尝试指定次数
    attempts = 0
    for new_last_two in sorted_last_two[:max_attempts]:
        attempts += 1
        new_seq = base_seq + new_last_two
        logger.info(f"迭代 {iteration_num}: 尝试 {attempts}/{max_attempts}: 使用序列 '{new_seq}'")
        
        # 使用新序列的最后五位进行搜索
        new_last_five = new_seq[-5:]
        matching_seqs, next_part, second_next_part = search_for_next_part(peptides, new_last_five, new_seq)
        all_attempts_results[f"attempt_{attempts}_seq_{new_seq}"] = (len(matching_seqs), next_part)
        second_attempts_results[f"attempt_{attempts}_seq_{new_seq}"] = (len(matching_seqs), second_next_part)
        
        # 计算匹配肽段数量和能推导出后续序列的匹配肽段数量
        search_seq = new_last_five
        total_matches = len(matching_seqs)
        count_able_to_extend = len([pep for pep in matching_seqs if isinstance(pep, str) and pep.find(search_seq) != -1 and pep.find(search_seq) + len(search_seq) < len(pep)])
        
        # 如果总匹配数量达到或超过最小要求，且能推断出后续序列，就接受结果
        # 否则继续尝试其他方法
        if total_matches >= min_results and next_part:
            if total_matches > min_results:
                logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，超过最小要求")
            else:
                logger.info(f"迭代 {iteration_num}: 找到 {total_matches} 个匹配序列，达到最小要求")
            # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
            if len(next_part) > iteration_increment:
                next_part = next_part[:iteration_increment]
                logger.info(f"迭代 {iteration_num}: 下一部分长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
            if len(second_next_part) > iteration_increment:
                second_next_part = second_next_part[:iteration_increment]
            return matching_seqs, next_part, all_attempts_results, new_seq, second_next_part
    
    # 二次延伸搜索：当所有常规尝试都不足时，执行向前推定
    logger.warning(f"迭代 {iteration_num}: 所有 {attempts} 次常规尝试都未达到 {min_results} 个结果的要求")
    logger.info(f"迭代 {iteration_num}: 执行二次延伸搜索：向前推定并检查序列吻合度")
    
    # 搜索所有包含当前序列的肽段
    potential_forward_matches = []
    for peptide in peptides:
        if isinstance(peptide, str) and len(peptide) > len(current_seq):
            # 检查肽段的前len(current_seq)个字符是否与current_seq匹配
            if peptide.startswith(current_seq):
                potential_forward_matches.append(peptide)
    
    if potential_forward_matches:
        logger.info(f"迭代 {iteration_num}: 找到 {len(potential_forward_matches)} 个与当前序列开头吻合的肽段")
        
        # 筛选出长度足够的肽段，并提取后续序列
        extended_candidates = []
        for peptide in potential_forward_matches:
            if len(peptide) > len(current_seq):
                extended_part = peptide[len(current_seq):]
                extended_candidates.append((peptide, extended_part))
        
        # 选择最长的后续序列作为最可能的延伸
        if extended_candidates:
            # 按肽段长度排序，选择最长的
            extended_candidates.sort(key=lambda x: len(x[1]), reverse=True)
            best_candidate, best_extended_part = extended_candidates[0]
            
            # 添加断点日志信息
            logger.info(f"迭代 {iteration_num}: 二次延伸成功 - 断点1")
            logger.info(f"迭代 {iteration_num}: 断点前序列: {current_seq}")
            logger.info(f"迭代 {iteration_num}: 断点后序列: {best_candidate}")
            
            # 将二次延伸的结果添加到尝试记录中
            all_attempts_results["secondary_extension"] = (len(potential_forward_matches), best_extended_part)
            # 二次延伸没有第二顺位，使用空字符串
            second_attempts_results["secondary_extension"] = (len(potential_forward_matches), "")
            
            # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
            if len(best_extended_part) > iteration_increment:
                best_extended_part = best_extended_part[:iteration_increment]
                logger.info(f"迭代 {iteration_num}: 二次延伸结果长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
            return potential_forward_matches, best_extended_part, all_attempts_results, None, ""
    
    # 如果二次延伸也失败，检查是否启用了强检索模式
    logger.warning(f"迭代 {iteration_num}: 二次延伸搜索结果不足")
    
    # 根据min_results和当前匹配情况决定是否启用强检索方法
    if strong_search:
        logger.info(f"迭代 {iteration_num}: 启用强检索方法")
        
        # 尝试使用最后三位进行搜索，且第一位为空（即搜索最后两位加上一个空字符）
        # 例如，对于序列ABCDEFGH，搜索FGH在序列开头的序列
        last_three = current_seq[-3:]
        logger.info(f"迭代 {iteration_num}: 强检索 - 尝试搜索以 '{last_three}' 开头的序列...")
        
        # 搜索以last_three开头的肽段
        strong_matching_peptides = []
        pattern = re.compile(f"^{re.escape(last_three)}")
        for peptide in peptides:
            if isinstance(peptide, str) and pattern.match(peptide):
                strong_matching_peptides.append(peptide)
        
        logger.info(f"迭代 {iteration_num}: 强检索 - 找到 {len(strong_matching_peptides)} 个以 '{last_three}' 开头的肽段")
        
        if strong_matching_peptides:
            # 提取后续序列并统计出现次数
            next_parts = []
            for peptide in strong_matching_peptides:
                if len(peptide) > len(last_three):
                    next_parts.append(peptide[len(last_three):])
            
            # 选择出现次数最多的后续序列和第二常见的后续序列
            if next_parts:
                part_counter = Counter(next_parts)
                most_common_items = part_counter.most_common(2)  # 获取出现次数最多的两个
                
                most_common_part = most_common_items[0][0]
                part_count = most_common_items[0][1]
                
                # 如果有至少两个不同的后续序列，获取第二顺位
                second_most_common_part = most_common_items[1][0] if len(most_common_items) > 1 else ""
                
                logger.info(f"迭代 {iteration_num}: 强检索成功 - 找到最常见的后续序列: '{most_common_part}'，出现次数: {part_count}")
                if second_most_common_part:
                    logger.info(f"迭代 {iteration_num}: 强检索 - 第二常见的后续序列: '{second_most_common_part}'，出现次数: {most_common_items[1][1]}")
                logger.info(f"迭代 {iteration_num}: 强检索 - 总共有 {len(next_parts)} 个后续序列")
                
                # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
                if len(most_common_part) > iteration_increment:
                    most_common_part = most_common_part[:iteration_increment]
                    logger.info(f"迭代 {iteration_num}: 强检索结果长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
                if len(second_most_common_part) > iteration_increment:
                    second_most_common_part = second_most_common_part[:iteration_increment]
                # 将强检索结果添加到尝试记录中
                all_attempts_results["strong_search"] = (len(strong_matching_peptides), most_common_part)
                second_attempts_results["strong_search"] = (len(strong_matching_peptides), second_most_common_part)
                
                return strong_matching_peptides, most_common_part, all_attempts_results, None, second_most_common_part
            else:
                logger.warning(f"迭代 {iteration_num}: 强检索 - 没有足够长度的肽段来提取后续序列")
        else:
            logger.warning(f"迭代 {iteration_num}: 强检索 - 没有找到以 '{last_three}' 开头的肽段")
    
    # 如果强检索也失败或未启用，选择之前结果最好的
    best_attempt = max(all_attempts_results.items(), key=lambda x: x[1][0])
    logger.info(f"迭代 {iteration_num}: 选择结果最好的尝试: {best_attempt[0]}，找到 {best_attempt[1][0]} 个匹配序列")
    
    # 获取对应的匹配序列
    best_seq_part = best_attempt[0].split('_')[-1]
    best_matching_seqs, best_next_part, best_second_next_part = search_for_next_part(peptides, best_seq_part[-5:], current_seq)
    
    # 应用迭代增量限制：如果下一部分长度超过迭代增量，只截取迭代增量长度
    if len(best_next_part) > iteration_increment:
        best_next_part = best_next_part[:iteration_increment]
        logger.info(f"迭代 {iteration_num}: 最佳尝试结果长度超过迭代增量，已截取到 {iteration_increment} 个氨基酸")
    if len(best_second_next_part) > iteration_increment:
        best_second_next_part = best_second_next_part[:iteration_increment]
    
    return best_matching_seqs, best_next_part, all_attempts_results, None, best_second_next_part

# 从test_search_function导入优化后的search_for_next_part函数
from test_search_function import search_for_next_part as test_search_for_next_part

# 重新定义search_for_next_part函数，直接调用test_search_function中的实现
def search_for_next_part(peptides, search_seq, current_sequence=None, max_extend=8, min_extend=3):
    """
    搜索包含特定序列的肽段，并根据结果向后推3-8位
    
    注：此函数已更新为使用test_search_function中的优化实现
    """
    # 直接调用test_search_function中的search_for_next_part函数
    return test_search_for_next_part(peptides, search_seq, current_sequence, max_extend, min_extend)

def main():
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='迭代序列搜索工具')
    parser.add_argument('--file_path', '-f', type=str, 
                        help='肽段数据源文件路径 (可选，不提供则使用默认文件)')
    parser.add_argument('--sequence_type', '-t', choices=['MLC', 'RbLC', 'VHH', 'RbHC', 'MHC', 'custom'], 
                        help='序列类型: MLC, RbLC, VHH, RbHC, MHC 或 custom (当为custom时，需要提供custom_sequence)')
    parser.add_argument('--min_results', '-m', type=int, default=5, 
                        help='每次迭代期望的最小结果数 (默认: 5)')
    parser.add_argument('--max_attempts', '-a', type=int, default=5, 
                        help='每次迭代更换最后两位的最大尝试次数 (默认: 5)')
    parser.add_argument('--num_iterations', '-n', type=int, default=120, 
                        help='迭代次数 (默认: 120)')
    parser.add_argument('--strong_search', '-s', action='store_true', default=True, 
                        help='启用强检索方法: 当5个和4个字符都检索不出时，进行3个字符的检索')
    parser.add_argument('--custom_sequence', type=str, 
                        help='自定义初始序列 (可选，不提供则根据序列类型查找)')
    parser.add_argument('--iteration_increment', '-i', type=int, default=30, 
                        help='迭代增量: 向后推断的氨基酸数量超过此值时，仅截取该长度的氨基酸加入后续序列 (默认: 30)')
    
    args = parser.parse_args()
    
    # 设置参数
    min_results = args.min_results
    max_attempts_per_iteration = args.max_attempts
    num_iterations = args.num_iterations
    iteration_increment = args.iteration_increment
    
    # 确定要处理的序列类型
    sequence_types = []
    custom_configs = {}
    
    if args.sequence_type:
        sequence_types = [args.sequence_type]
        
        # 当sequence_type为custom时，必须提供custom_sequence
        if args.sequence_type == 'custom':
            if not args.custom_sequence:
                parser.error("当sequence_type为'custom'时，必须提供custom_sequence参数")
    else:
        # 默认按 VHH, RbLC, MLC, RbHC, MHC 的顺序尝试
        sequence_types = ['VHH', 'RbLC', 'MLC', 'RbHC', 'MHC']
    
    # 对于自定义序列，创建一个特殊的序列类型处理
    if args.custom_sequence:
        # 如果指定了sequence_type，则使用该类型的名称作为标识符
        if args.sequence_type and args.sequence_type != 'custom':
            custom_seq_id = args.sequence_type
            base_config = get_sequence_config(args.sequence_type)
        else:
            # 否则为自定义序列创建一个唯一的标识符
            custom_seq_id = f"custom_sequence_{args.custom_sequence[:10]}"
            base_config = get_sequence_config('VHH')  # 使用VHH配置
        
        custom_config = base_config.copy()
        custom_config['log_file'] = os.path.join('logs', f"{custom_seq_id}_iterative_log.txt")
        
        # 如果用户指定了文件路径，则使用用户指定的路径
        if args.file_path:
            custom_config['file_path'] = args.file_path
            
        # 当提供--custom_sequence参数时，只处理自定义序列，不处理其他序列类型
        sequence_types = [custom_seq_id]
        # 保存自定义序列配置
        custom_configs = {custom_seq_id: custom_config}
    
    # 处理每个序列类型
    all_results = {}
    success = False
    for sequence_type in sequence_types:
        try:
            # 获取配置，如果是自定义序列则使用特殊配置
            if sequence_type in custom_configs:
                config = custom_configs[sequence_type]
            elif args.file_path:
                # 使用用户指定的文件路径
                config = get_custom_file_config(args.file_path, sequence_type)
            else:
                # 使用默认配置
                config = get_sequence_config(sequence_type)
                print(f"\n开始{sequence_type}序列迭代搜索...")
                print(f"配置信息:")
                print(f"- 数据源文件: {config['file_path']}")
                print(f"- 期望最小结果数: {min_results}")
                print(f"- 最大尝试次数: {max_attempts_per_iteration}")
                print(f"- 迭代次数: {num_iterations}")
            
            # 提取肽段
            peptides = extract_peptides(config['file_path'])
            
            # 使用自定义初始序列（如果提供）
            if args.custom_sequence:
                initial_sequence = args.custom_sequence
                print(f"使用自定义初始序列: {initial_sequence}")
            else:
                # 查找符合指定模式的初始序列
                initial_sequence = find_initial_sequence(peptides, config['pattern'], sequence_type)
                
                # 如果没有找到符合模式的序列，报告无法继续并跳过当前序列类型
                if not initial_sequence:
                    logger.warning(f"未找到符合{sequence_type}模式的序列，无法继续进行迭代")
                    continue  # 跳过当前序列类型，尝试下一个（如果有）
            
            # 初始化当前序列
            current_sequence = initial_sequence
            
            # 记录每次迭代的结果
            iteration_results = []
            
            # 记录最后一个有效的序列（匹配数量充足的迭代结果）
            last_valid_sequence = current_sequence
            last_valid_iteration = 0
            
            # 执行指定次数的迭代
            for i in range(1, num_iterations + 1):
                # 标记是否是最后一次迭代
                is_last_iteration = i == num_iterations
                # 搜索下一部分序列
                matching_seqs, next_part, all_attempts, modified_seq, second_next_part = find_next_sequences(
                    peptides, 
                    current_sequence, 
                    i, 
                    min_results, 
                    max_attempts_per_iteration,
                    args.strong_search,  # 传入强检索模式参数
                    iteration_increment  # 传入迭代增量参数
                )
                
                # 记录结果
                iteration_result = {
                    'iteration': i,
                    'current_sequence': current_sequence,
                    'next_part': next_part,
                    'second_next_part': second_next_part,
                    'total_length': len(current_sequence) + len(next_part),
                    'matching_count': len(matching_seqs),
                    'attempts': all_attempts,
                    'modified_sequence': modified_seq
                }
                iteration_results.append(iteration_result)
                
                # 更新当前序列
                if next_part:
                    current_sequence += next_part
                    
                    # 检查是否执行了二次延伸搜索（断点1）
                    if 'secondary_extension' in all_attempts:
                        logger.info(f"迭代 {i}: 断点后继续迭代 - 使用最后五位 '{current_sequence[-5:]}' 进行下一次搜索")
                elif modified_seq:
                    # 如果没有推导出新的部分，但是使用了修改后的序列，继续使用修改后的序列
                    current_sequence = modified_seq
                
                print(f"\n迭代 {i} 结果:")
                print(f"当前序列: {iteration_result['current_sequence']}")
                print(f"推导的下一部分(第一顺位): {next_part}")
                print(f"推导的下一部分(第二顺位): {second_next_part}")
                print(f"更新后的序列: {current_sequence}")
                print(f"总序列长度: {iteration_result['total_length']}")
                print(f"匹配的肽段数量: {iteration_result['matching_count']}")
                
                # 检查是否达到了最小结果数要求，如果达到则更新最后有效序列
                if len(matching_seqs) >= min_results:
                    last_valid_sequence = current_sequence
                    last_valid_iteration = i
                else:
                    # 如果未达到最小结果数要求，检查是否是连续两次未达标
                    if i > 1 and (i-2) < len(iteration_results) and iteration_results[i-2]['matching_count'] < min_results:
                        logger.warning(f"迭代 {i} 和迭代 {i-1} 连续两次匹配数量不足，提前终止迭代")
                        break
                
                # 将第二顺位序列使用逻辑移出else块，确保在任何时候只要没有找到新序列都能触发
                # 如果单次迭代失败（没有找到新的序列部分）且启用了序列类型参数，尝试使用之前的第二顺位序列
                if args.sequence_type and not next_part:
                    logger.info(f"迭代 {i}: 单次迭代失败，尝试查找之前的第二顺位序列...")
                    # 查找上一次有第二顺位序列的迭代
                    found_second_option = False
                    for j in range(len(iteration_results)-1, -1, -1):
                        prev_result = iteration_results[j]
                        if prev_result['second_next_part']:
                            # 计算当前迭代与找到的迭代之间的差值
                            iteration_diff = i - prev_result['iteration']
                            if iteration_diff > 10:
                                logger.warning(f"找到第{prev_result['iteration']}次迭代有第二顺位序列，但与当前迭代相差{iteration_diff}次，超过10次阈值，不再切换")
                                continue
                            
                            logger.info(f"找到第{prev_result['iteration']}次迭代有第二顺位序列: {prev_result['second_next_part']}")
                            logger.info(f"将从序列: {prev_result['current_sequence']} 开始使用第二顺位序列继续组装")
                            # 使用第二顺位序列
                            current_sequence = prev_result['current_sequence'] + prev_result['second_next_part']
                            last_valid_sequence = current_sequence
                            last_valid_iteration = prev_result['iteration']
                            found_second_option = True
                            # 重置迭代计数，从找到的迭代+1重新开始
                            i = prev_result['iteration']
                            # 清空之前的迭代结果，只保留到找到的迭代
                            iteration_results = iteration_results[:j+1]
                            break
                    if found_second_option:
                        logger.info(f"已切换到第二顺位序列: {current_sequence}")
                    else:
                        logger.warning(f"没有找到可用的第二顺位序列")
            
            # 输出最后一步迭代的详细信息报告
            if iteration_results:
                last_iteration = iteration_results[-1]
                print(f"\n\n{sequence_type}序列最后一步迭代详细信息报告:")
                print(f"迭代轮次: {last_iteration['iteration']}")
                print(f"搜索序列: {last_iteration['current_sequence']}")
                print(f"匹配的肽段数量: {last_iteration['matching_count']}")
                print(f"推导的下一部分(第一顺位): {last_iteration['next_part']}")
                print(f"推导的下一部分(第二顺位): {last_iteration.get('second_next_part', '')}")
                print(f"更新后的序列: {current_sequence}")
                print(f"总序列长度: {last_iteration['total_length']}")
                
                # 打印尝试结果详情
                print("\n详细尝试结果:")
                for attempt, (count, part) in last_iteration['attempts'].items():
                    print(f"  {attempt}: 匹配数量={count}, 推断序列={part}")
            
            # 输出最终结果
            print(f"\n\n{sequence_type}序列最终结果:")
            print(f"初始序列: {initial_sequence}")
            print(f"迭代 {last_valid_iteration} 次后的有效完整序列: {last_valid_sequence}")
            print(f"有效序列长度: {len(last_valid_sequence)}")
            print(f"预计长度: {config['expected_length']}")
            
            if last_valid_iteration < num_iterations:
                print(f"\n注意: 由于后续迭代结果不足，最终确定的开头序列为迭代 {last_valid_iteration} 的结果")
            
            # 当序列与文件均被指定的情况下，检查长度是否高于预计
            if args.sequence_type :
                if len(last_valid_sequence) < config['expected_length']:
                    # 尝试使用第二顺位序列继续组装
                    improved_sequence = continue_with_second_option(
                        peptides, 
                        iteration_results, 
                        sequence_type, 
                        config, 
                        min_results, 
                        max_attempts_per_iteration,
                        iteration_increment  # 传入迭代增量参数
                    )
                    # 如果得到了更长的序列，更新最终结果
                    if improved_sequence:
                        last_valid_sequence = improved_sequence
            
            # 保存日志
            with open(config['log_file'], "w", encoding="utf-8") as f:
                f.write(f"初始序列: {initial_sequence}\n")
                f.write(f"计划迭代次数: {num_iterations}\n")
                f.write(f"实际迭代次数: {len(iteration_results)}\n")
                f.write(f"最后有效迭代: {last_valid_iteration}\n")
                f.write(f"最终确定的开头序列: {last_valid_sequence}\n")
                f.write(f"有效序列长度: {len(last_valid_sequence)}\n\n")
            
            # 保存第一与第二顺位序列到logs文件夹
            first_second_sequences = []
            for result in iteration_results:
                if result['second_next_part']:  # 只记录有第二顺位的迭代
                    # 获取当前序列的最后5位作为搜索序列
                    search_seq = result['current_sequence'][-5:] if len(result['current_sequence']) >= 5 else result['current_sequence']
                    first_second_sequences.append({
                        'iteration': result['iteration'],
                        'search_sequence': search_seq,
                        'first_sequence': result['next_part'],
                        'second_sequence': result['second_next_part']
                    })
            
            # 如果有记录，保存到logs文件夹
            if first_second_sequences:
                # 使用项目根目录下的logs文件夹
                logs_file = os.path.join(logs_dir, f"{sequence_type}_first_second_sequences.tsv")
                
                with open(logs_file, "w", encoding="utf-8") as f:
                    f.write(f"序列类型: {sequence_type}\n")
                    f.write(f"初始序列: {initial_sequence}\n")
                    f.write(f"\n迭代\t搜索序列\t第一顺位\t第二顺位\n")
                    for item in first_second_sequences:
                        f.write(f"{item['iteration']}\t{item['search_sequence']}\t{item['first_sequence']}\t{item['second_sequence']}\n")
                logger.info(f"已将第一与第二顺位序列保存到: {logs_file}")
            
            # 正确关闭前面的文件后，再写入详细迭代结果到主日志文件
            with open(config['log_file'], "a", encoding="utf-8") as f:
                for result in iteration_results:
                    f.write(f"\n迭代 {result['iteration']} 结果:\n")
                    f.write(f"当前序列: {result['current_sequence']}\n")
                    f.write(f"推导的下一部分(第一顺位): {result['next_part']}\n")
                    f.write(f"推导的下一部分(第二顺位): {result.get('second_next_part', '')}\n")
                    f.write(f"总序列长度: {result['total_length']}\n")
                    f.write(f"匹配的肽段数量: {result['matching_count']}\n")
                    
                    if result.get('modified_sequence'):
                        f.write(f"使用修改后的序列: {result['modified_sequence']}\n")
                    
                    # 检查是否有二次延伸的信息
                    if 'secondary_extension' in result['attempts']:
                        f.write("断点信息:\n")
                        f.write("  断点1: 执行了二次延伸搜索\n")
                        f.write(f"  断点前序列: {result['current_sequence']}\n")
                        # 在日志中记录断点后的序列信息
                        f.write(f"  断点后序列: {result['current_sequence'] + result['next_part']}\n")
                        f.write("  断点后将继续使用最后五位进行迭代搜索\n")
                    
                    f.write("尝试结果:\n")
                    for attempt, (count, part) in result['attempts'].items():
                        f.write(f"  {attempt}: 匹配数量={count}, 推断序列={part}\n")
            
            # 记录结果
            all_results[sequence_type] = {
                'initial_sequence': initial_sequence,
                'final_sequence': last_valid_sequence,
                'final_length': len(last_valid_sequence),
                'last_valid_iteration': last_valid_iteration,
                'log_file': config['log_file']
            }
            
            success = True
            
            # 如果是指定了单个类型，完成后直接退出
            if len(sequence_types) == 1:
                break
            
        except Exception as e:
            logger.error(f"处理{sequence_type}序列类型时出错: {str(e)}")
            if len(sequence_types) == 1:
                # 如果是指定了单个类型但处理失败，抛出异常
                raise
    
    # 如果处理了多个类型，汇总结果
    if len(sequence_types) > 1 and success:
        print(f"\n\n所有序列类型处理完成，结果汇总:")
        for seq_type, result in all_results.items():
            print(f"\n{seq_type}:")
            print(f"  初始序列: {result['initial_sequence']}")
            print(f"  最终有效序列: {result['final_sequence']}")
            print(f"  序列长度: {result['final_length']}")
            print(f"  最后有效迭代: {result['last_valid_iteration']}")
            print(f"  日志文件: {result['log_file']}")

if __name__ == "__main__":
    main()