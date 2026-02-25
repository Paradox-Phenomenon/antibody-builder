import logging
from collections import Counter
import sys
import logging

# 配置日志
logging.basicConfig(level=logging.DEBUG, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


def determine_x_position(current_sequence, peptide, search_sequence):
    """
    按照用户指定的方法确定X位置
    
    参数:
        current_sequence: 当前序列
        peptide: 待检索序列
        search_sequence: 检索序列
    
    返回:
        tuple: (是否找到X, X位置信息字典)
    """
    # 添加template_sequence参数并设置为等于current_sequence
    template_sequence = current_sequence
    
    # 检查检索序列是否在模板序列和待检索序列中
    if search_sequence not in template_sequence or search_sequence not in peptide:
        # logger.warning(f"检索序列'{search_sequence}'未在模板序列或待检索序列中找到")
        return False, None
    
    # 找到检索序列在模板序列和待检索序列中的位置
    template_search_pos = template_sequence.index(search_sequence)
    peptide_search_pos = peptide.index(search_sequence)
    
    # 从检索序列的前一位开始向前比较
    # 例如，检索序列是JKLMN，那么从J前的I开始比较
    template_pos = template_search_pos - 1
    peptide_pos = peptide_search_pos - 1
    
    # 向前比较，直到序列开始或遇到不匹配
    while template_pos >= 0 and peptide_pos >= 0:
        template_aa = template_sequence[template_pos]
        peptide_aa = peptide[peptide_pos]
        
        if template_aa == peptide_aa:
            template_pos -= 1
            peptide_pos -= 1
        else:
            # 遇到不匹配，该位置即为X
            x_position_info = {
                'x_peptide_prev_pos': peptide_pos,  # X的前一个位置在肽段中的索引
                'x_peptide_position': peptide_pos + 1,  # X在肽段中的实际位置（从1开始计数）
                'x_template_pos': template_pos,  # X对应的模板序列位置
                'x_amino_acid': peptide_aa,    # X位置的氨基酸
                # 计算倒数位置
                'x_reverse_pos': len(peptide[:peptide_search_pos]) - peptide_pos,
                # 获取X两边的序列
                'surrounding_sequence': get_surrounding_sequence(peptide, peptide_pos)
            }
            
            # logger.debug(f"找到X位置: 肽段位置={peptide_pos+1}, 倒数第{x_position_info['x_reverse_pos']}位, 氨基酸='{peptide_aa}', 周围序列='{x_position_info['surrounding_sequence']}'")
            return True, x_position_info
    
    # 如果所有比较都匹配，没有找到X
    # logger.debug("未找到不匹配的X位置")
    return False, None

def get_surrounding_sequence(peptide, x_pos):
    """
    获取X位置周围的序列
    尝试获取X位置及左右各一个氨基酸
    """
    # 确定周围序列的起始和结束位置
    start = max(0, x_pos - 1)
    end = min(len(peptide), x_pos + 2)  # 包括X位置和后两位
    
    # 提取周围序列
    surrounding = peptide[start:end]
    return surrounding

def search_for_next_part(peptides, search_seq, current_sequence=None, max_extend=8, min_extend=3):
    """
    搜索包含特定序列的肽段，并根据结果向后推3-8位
    根据用户要求：如果80%的肽段长度不足以推到3位，减少推导位数1位；如果还不够，则减少两位
    新增规则：搜索5个氨基酸时，查验肽段前面序列与之前推断序列的匹配程度，错误量超过一半或3个的不优先选择
    """
    # 添加template_sequence参数并设置为等于current_sequence
    template_sequence = current_sequence
    
    # 初始化计数器和示例列表
    mismatch_count = 0
    length_insufficient_count = 0
    consensus_insufficient_count = 0
    mismatch_examples = []
    length_insufficient_examples = []
    consensus_insufficient_details = []
    
    # 找到所有包含search_seq的肽段
    matching_peptides = []
    for peptide in peptides:
        if isinstance(peptide, str) and search_seq in peptide:
            matching_peptides.append(peptide)
    
    # 应用新规则：检查肽段前面序列与模板序列的匹配程度
    if template_sequence and len(search_seq) == 5:  # 仅在搜索5个氨基酸时应用此规则
        # logger.info(f"应用新规则：检查肽段前面序列与模板序列的匹配程度")
        filtered_peptides = []
        
        for peptide in matching_peptides:
            pos = peptide.find(search_seq)
            if pos > 0 and template_sequence:  # 肽段前面还有序列
                # 提取肽段前面的序列
                peptide_prefix = peptide[:pos]
                
                # 找到search_seq在template_sequence中的位置
                search_pos_in_template = template_sequence.find(search_seq)
                
                # 确定需要比较的长度：以模板序列中search_seq前面的长度为准
                compare_length = search_pos_in_template if search_pos_in_template != -1 else 0
                
                # 如果模板序列中找不到search_seq，使用模板序列的总长度
                if compare_length == 0:
                    compare_length = len(template_sequence)
                
                # 只比对肽段前缀中与模板序列对应长度的部分（从后往前取）
                peptide_compare_part = peptide_prefix[-compare_length:] if len(peptide_prefix) >= compare_length else peptide_prefix
                
                # 从模板序列中提取对应的部分
                if search_pos_in_template != -1:
                    template_compare_part = template_sequence[:search_pos_in_template]
                else:
                    template_compare_part = template_sequence
                
                # 确保比较的两部分长度一致
                actual_compare_length = min(len(peptide_compare_part), len(template_compare_part))
                peptide_compare_part = peptide_compare_part[-actual_compare_length:]
                template_compare_part = template_compare_part[-actual_compare_length:]
                
                # 计算不匹配数
                mismatches = sum(1 for a, b in zip(peptide_compare_part, template_compare_part) if a != b)
                
                # 确保不匹配数不会超过比较的长度
                mismatches = min(mismatches, actual_compare_length)
                
                # 通用的反转处理：对于连续且仅连续两位的氨基酸出错，尝试调换顺序
                if mismatches == 2 and actual_compare_length >= 2:
                    # 检查是否有连续两位氨基酸的反转
                    for i in range(actual_compare_length - 1):
                        if peptide_compare_part[i:i+2] == template_compare_part[i+1] + template_compare_part[i]:
                            # 找到反转，减少1个不匹配数
                            mismatches -= 1
                            # logger.debug(f"检测到反转：肽段第{i+1}-{i+2}位 '{peptide_compare_part[i:i+2]}' 与模板序列反转匹配，不匹配数调整为: {mismatches}")
                            break
                
                # 使用用户指定的X位置确定方法
                # 不再检查mismatches >= 3，直接尝试确定X位置并进行处理
                search_seq_length = min(5, len(template_compare_part) // 2)
                search_sequence = template_compare_part[-search_seq_length:]
                
                # 确保search_sequence在peptide_compare_part中
                if search_sequence in peptide_compare_part:
                    found, x_info = determine_x_position(template_compare_part, peptide_compare_part, search_sequence)
                    
                    if found:
                        # logger.debug(f"X位置信息: {x_info}")
                        
                        # 直接使用x_peptide_position向前推两个氨基酸
                        x_peptide_position = x_info['x_peptide_position']
                        
                        # logger.debug(f"X在肽段中的位置: {x_peptide_position}, template_compare_part长度 = {len(template_compare_part)}")
                        
                        # 确保能够执行第二步和第三步
                        # logger.debug(f"执行第二步和第三步")
                        
                        # 计算向前推两个位置的索引（注意：x_peptide_position是从1开始的位置，需要转换为0-based索引）
                        # 向前推1位的位置（X的前一个位置）
                        prev_pos_1 = x_peptide_position - 2  # 转换为0-based索引
                        # 向前推2位的位置
                        prev_pos_2 = x_peptide_position - 3  # 转换为0-based索引
                        
                        # 检查位置是否有效
                        if 0 <= prev_pos_1 < len(peptide_compare_part):
                            aa_prev_1 = peptide_compare_part[prev_pos_1]
                        else:
                            aa_prev_1 = '?'
                            # logger.debug(f"向前推1位的位置无效: {prev_pos_1}")
                        
                        if 0 <= prev_pos_2 < len(peptide_compare_part):
                            aa_prev_2 = peptide_compare_part[prev_pos_2]
                        else:
                            aa_prev_2 = '?'
                            # logger.debug(f"向前推2位的位置无效: {prev_pos_2}")
                        
                        # logger.debug(f"X前1位氨基酸: '{aa_prev_1}', X前2位氨基酸: '{aa_prev_2}'")
                        
                        # 不再检查这两个氨基酸是否连续，直接执行第二步和第三步
                        # logger.info(f"准备执行第二步和第三步: X位置={x_info['x_peptide_position']}, 氨基酸={x_info['x_amino_acid']}, 肽段={peptide}")
                        
                        # 第二步和第三步：尝试增添"-"或删去X，确定缺失/增添类型
                        # 方案1：删去X（增添情况）- 模板序列比较部分减少一位
                        modified_peptide_delete = peptide_compare_part[:x_info['x_peptide_position']-1] + peptide_compare_part[x_info['x_peptide_position']:]
                        # 为增添情况准备缩短1位的模板序列
                        if len(template_compare_part) > 1:
                            template_compare_part_delete = template_compare_part[1:]
                        else:
                            template_compare_part_delete = template_compare_part
                        
                        # 方案2：在X位置向肽段添加"-"（缺失情况）- 模板序列比较部分增加一位
                        modified_peptide_insert = peptide_compare_part[:x_info['x_peptide_position']] + '-' + peptide_compare_part[x_info['x_peptide_position']:]
                        # 为缺失情况准备扩展1位的模板序列
                        # 找到template_compare_part在原始模板序列中的位置
                        if search_pos_in_template != -1:
                            # 尝试从模板序列中获取更多一位
                            extended_start = max(0, search_pos_in_template - len(template_compare_part) - 1)
                            extended_template = template_sequence[extended_start:search_pos_in_template]
                            if len(extended_template) > len(template_compare_part):
                                template_compare_part_insert = extended_template
                            else:
                                template_compare_part_insert = template_compare_part
                        else:
                            template_compare_part_insert = template_compare_part
                        
                        # 增加详细日志
                        # logger.info(f"原始肽段比较部分: {peptide_compare_part}")
                        # logger.info(f"原始模板序列比较部分(增添情况): {template_compare_part_delete}")
                        # logger.info(f"原始模板序列比较部分(缺失情况): {template_compare_part_insert}")
                        # logger.info(f"方案1（删去X后）: {modified_peptide_delete}")
                        # logger.info(f"方案2（添加'-'后）: {modified_peptide_insert}")
                        
                        # 处理方案1：删去X后，计算与模板序列的匹配度（子序列匹配）
                        # 子序列匹配算法：寻找最长连续匹配的子序列
                        max_match_length_delete = 0
                        current_match_delete = 0
                        i = j = 0
                        while i < len(modified_peptide_delete) and j < len(template_compare_part_delete):
                            if modified_peptide_delete[i] == template_compare_part_delete[j]:
                                current_match_delete += 1
                                max_match_length_delete = max(max_match_length_delete, current_match_delete)
                                i += 1
                                j += 1
                            else:
                                # 如果不匹配，将其中一个指针向前移动
                                i += 1
                                # 如果当前匹配长度为0，也移动j指针
                                if current_match_delete == 0:
                                    j += 1
                                else:
                                    current_match_delete = 0
                        
                        # 计算子序列匹配的匹配度
                        max_possible_delete = min(len(modified_peptide_delete), len(template_compare_part_delete))
                        match_ratio_delete = max_match_length_delete / max_possible_delete if max_possible_delete > 0 else 0
                        
                        # 处理方案2：添加'-'后，计算与模板序列的匹配度（考虑'-'作为通配符）
                        max_match_length_insert = 0
                        # 使用通配符匹配算法
                        
                        # 方法1：将'-'视为通配符，计算精确匹配数
                        exact_matches = 0
                        min_len = min(len(modified_peptide_insert), len(template_compare_part_insert))
                        
                        for p, t in zip(modified_peptide_insert[:min_len], template_compare_part_insert[:min_len]):
                            if p == t or p == '-':  # 将'-'视为通配符，可以匹配任何字符
                                exact_matches += 1
                        
                        # 分母是肽段去掉'-'后的长度和模板长度的较小值
                        peptide_without_gaps = modified_peptide_insert.replace('-', '')
                        max_possible_insert = min(len(peptide_without_gaps), len(template_compare_part_insert))
                        max_possible_insert = max(max_possible_insert, 1)  # 确保分母不为零
                        
                        # 计算通配符匹配度
                        wildcard_match_ratio = exact_matches / max_possible_insert
                        
                        # 方法2：检查去掉'-'后肽段是否与模板完全匹配
                        full_match = peptide_without_gaps == template_compare_part_insert
                        
                        # 综合两种方法，取最优结果
                        if full_match:
                            match_ratio_insert = 1.0
                        else:
                            # 同时考虑通配符匹配和连续子序列匹配
                            # 计算最长连续匹配子序列
                            max_match_length = 0
                            current_match = 0
                            i = j = 0
                            while i < len(modified_peptide_insert) and j < len(template_compare_part_insert):
                                if modified_peptide_insert[i] == template_compare_part_insert[j] or modified_peptide_insert[i] == '-':
                                    current_match += 1
                                    max_match_length = max(max_match_length, current_match)
                                    i += 1
                                    j += 1
                                else:
                                    i += 1
                                    if current_match == 0:
                                        j += 1
                                    else:
                                        current_match = 0
                            
                            # 结合通配符匹配度和最长连续匹配，确保结果在0-1范围内
                            sequence_match_ratio = max_match_length / len(template_compare_part_insert) if len(template_compare_part_insert) > 0 else 0
                            match_ratio_insert = max(wildcard_match_ratio, sequence_match_ratio)
                            match_ratio_insert = min(match_ratio_insert, 1.0)  # 确保匹配度不超过1.0
                        
                        # logger.info(f"方案1（删去X）匹配度: {match_ratio_delete:.2f} - 肽段: {peptide}")
                        # logger.info(f"方案2（添加'-'）匹配度: {match_ratio_insert:.2f} - 肽段: {peptide}")
                        
                        # 第三步：确定缺失/增添类型并计算不匹配数
                        type_result = "缺失" if match_ratio_insert >= match_ratio_delete else "增添"
                        mismatches = 1
                        
                        # if match_ratio_delete > match_ratio_insert:
                            # 更可能是增添
                            # logger.info(f"确定为增添：肽段第{x_info['x_peptide_position']}位多了一个氨基酸'{x_info['x_amino_acid']}'，X位置: 倒数第{x_info['x_reverse_pos']}位，周围序列: '{x_info['surrounding_sequence']}'，不匹配数调整为: {mismatches}")
                        # else:
                            # 更可能是缺失
                            # if x_info['x_template_pos'] < len(template_compare_part):
                                # missing_aa = template_compare_part[x_info['x_template_pos']]
                            # else:
                                # missing_aa = '?'
                            # logger.info(f"确定为缺失：肽段缺少模板序列第{x_info['x_template_pos']+1}位的氨基酸'{missing_aa}'，X位置: 倒数第{x_info['x_reverse_pos']}位，周围序列: '{x_info['surrounding_sequence']}'，不匹配数调整为: {mismatches}")
                        
                        # 特殊验证用户提到的例子
                
                # 确保不匹配数至少为0
                mismatches = max(0, mismatches)
                
                # 计算匹配度
                match_percentage = ((actual_compare_length - mismatches) / actual_compare_length * 100) if actual_compare_length > 0 else 0
                
                # 确定错误阈值
                error_threshold = min(3, actual_compare_length // 2)
                
                # 打印详细信息用于调试
                # logger.debug(f"肽段: {peptide}, 前缀: {peptide_prefix}, 比较部分: {peptide_compare_part}, 不匹配数: {mismatches}/{actual_compare_length}, 匹配度: {match_percentage:.1f}%")
                
                if mismatches <= error_threshold and match_percentage >= 70:
                    # 匹配程度符合要求，保留该肽段
                    filtered_peptides.append(peptide)
                    # logger.debug(f"保留肽段: {peptide}，不匹配数: {mismatches}/{actual_compare_length} ({match_percentage:.1f}%匹配)")
                else:
                    # 匹配程度不符合要求，不优先选择
                    mismatches += 1
                    if len(mismatch_examples) < 3:  # 只保存前3个示例
                        mismatch_examples.append(f"{peptide} (不匹配数: {mismatches}/{actual_compare_length}，匹配度: {match_percentage:.1f}%，阈值: 错误≤{error_threshold}且匹配度≥70%)")
                    # logger.debug(f"过滤肽段: {peptide}，不匹配数: {mismatches}/{actual_compare_length} ({match_percentage:.1f}%匹配) (未达阈值要求)")
            else:
                # 肽段前面没有序列，或者没有模板序列可比较，直接保留
                filtered_peptides.append(peptide)
                # logger.debug(f"保留肽段: {peptide}，前面无序列或无需比较")
        
        # 使用过滤后的肽段列表
        # logger.info(f"肽段过滤结果: 原始{len(matching_peptides)}个，过滤后{len(filtered_peptides)}个")
        if filtered_peptides:  # 如果过滤后还有肽段，使用过滤后的列表
            matching_peptides = filtered_peptides
        # else:  # 如果过滤后没有肽段，保留原始列表
            # logger.warning("过滤后没有符合条件的肽段，使用原始列表")
    
    # 找到search_seq在每个肽段中的位置，并提取后续的氨基酸
    next_parts = []
    for peptide in matching_peptides:
        pos = peptide.find(search_seq)
        if pos != -1:
            end_pos = pos + len(search_seq)
            # 提取后续的氨基酸，最多提取到肽段末尾
            if end_pos < len(peptide):
                # 提取后续所有可能的氨基酸
                next_parts.append(peptide[end_pos:])
            else:
                # 肽段长度不足以提取后续氨基酸
                if len(length_insufficient_examples) < 3:
                    length_insufficient_examples.append(peptide)
                length_insufficient_count += 1
    
    # 确定向后推多少位
    if not next_parts:
        # 输出过滤统计信息
        # logger.info(f"肽段过滤统计:")
        # logger.info(f"- 匹配度不足的肽段: {mismatch_count}个")
        # if mismatch_examples:
        #     logger.info(f"  示例: {', '.join(mismatch_examples)}")
        # logger.info(f"- 长度不足以提取后续氨基酸的肽段: {length_insufficient_count}个")
        # if length_insufficient_examples:
            #     logger.info(f"  示例: {', '.join(length_insufficient_examples)}")
        return matching_peptides, "", ""
    
    # 分析肽段长度分布，动态调整min_extend
    total_parts = len(next_parts)
    if total_parts > 0:
        # 计算有多少肽段的长度至少可以推导到3位、2位、1位
        enough_for_3 = sum(1 for part in next_parts if len(part) >= 3)
        enough_for_2 = sum(1 for part in next_parts if len(part) >= 2)
        enough_for_1 = sum(1 for part in next_parts if len(part) >= 1)
        
        # 计算百分比
        percent_for_3 = enough_for_3 / total_parts
        percent_for_2 = enough_for_2 / total_parts
        
        # 根据80%阈值动态调整min_extend
        if percent_for_3 < 0.8:
            length_insufficient_count += total_parts - enough_for_3
            # logger.info(f"肽段长度分析: 只有{percent_for_3*100:.1f}%的肽段长度足够推导3位，减少推导位数")
            if percent_for_2 < 0.8:
                # logger.info(f"肽段长度分析: 只有{percent_for_2*100:.1f}%的肽段长度足够推导2位，进一步减少推导位数")
                adjusted_min_extend = 1  # 减少两位
            else:
                adjusted_min_extend = 2  # 减少一位
        else:
            adjusted_min_extend = min_extend
        
        # logger.info(f"调整后最小推导位数: {adjusted_min_extend}")
    else:
        adjusted_min_extend = min_extend
    
    # 检查每一位的一致性
    consensus_part = ""
    second_consensus_part = ""
    
    # 检查是否存在第二顺位（先进行简单检查）
    has_second_consensus = False
    if next_parts:
        # 检查前几个位置是否有第二常见的氨基酸
        for i in range(min(3, max_extend)):  # 检查前3个位置
            position_amino_acids = []
            for part in next_parts:
                if i < len(part):
                    position_amino_acids.append(part[i])
            
            if position_amino_acids:
                amino_acid_counts = Counter(position_amino_acids)
                common_aas = amino_acid_counts.most_common(2)
                if len(common_aas) > 1:
                    has_second_consensus = True
                    break
    
    # 新策略：以5个氨基酸为基本单位获取，只在有第二顺位时采用
    if has_second_consensus:
        logger.info("检测到第二顺位存在，采用多氨基酸单位获取策略")
        
        # 尝试以5、4、3、2、1个氨基酸为单位获取
        for unit_length in range(5, 0, -1):
            logger.info(f"尝试以{unit_length}个氨基酸为单位获取序列")
            
            # 收集所有可能的连续unit_length个氨基酸片段
            unit_candidates = []
            for part in next_parts:
                if len(part) >= unit_length:
                    unit_candidates.append(part[:unit_length])
            
            # 如果有足够的候选片段
            if len(unit_candidates) >= 2:  # 至少需要2个肽段才能确定第二顺位
                # 统计每个片段的出现次数
                unit_counts = Counter(unit_candidates)
                
                # 获取最常见的两种片段
                common_units = unit_counts.most_common(2)
                
                # 确保有两种不同的片段
                if len(common_units) > 1 and common_units[0][0] != common_units[1][0]:
                    most_common_unit, most_common_count = common_units[0]
                    second_common_unit = common_units[1][0]
                    
                    # 计算百分比
                    percentage = most_common_count / len(unit_candidates)
                    
                    # 如果第一顺位的一致性足够高，或者是最后尝试的单位长度（1）
                    if percentage >= 0.5 or unit_length == 1:
                        consensus_part = most_common_unit
                        second_consensus_part = second_common_unit
                        logger.info(f"成功获取{unit_length}个氨基酸单位的序列：第一顺位='{consensus_part}'，第二顺位='{second_consensus_part}'")
                        break
            
        # 如果所有单位长度都尝试失败，回退到原始方法
        if not consensus_part:
            logger.warning("多氨基酸单位获取失败，回退到原始方法")
    
    # 原始方法：逐位检查氨基酸的一致性
    if not consensus_part:  # 如果新方法未成功
        for i in range(max_extend):
            # 收集第i位的所有氨基酸
            position_amino_acids = []
            for part in next_parts:
                if i < len(part):
                    position_amino_acids.append(part[i])
            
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
            if i < adjusted_min_extend or percentage >= 0.7:
                consensus_part += most_common_aa
                second_consensus_part += second_common_aa
            else:
                # 一致性不足70%，停止扩展
                consensus_insufficient_count += 1
                consensus_insufficient_details.append(f"第{i+1}位，一致性: {percentage*100:.1f}% < 70%")
                break
    
    # 输出过滤统计信息
    # logger.info(f"肽段过滤统计:")
    # logger.info(f"- 匹配度不足的肽段: {mismatch_count}个")
    # if mismatch_examples:
    #     logger.info(f"  示例: {', '.join(mismatch_examples)}")
    # logger.info(f"- 长度不足以支持可靠推导的肽段: {length_insufficient_count}个")
    # if length_insufficient_examples:
    #     logger.info(f"  示例: {', '.join(length_insufficient_examples)}")
    # logger.info(f"- 氨基酸一致性未达70%的位置: {consensus_insufficient_count}个")
    # if consensus_insufficient_details:
    #     logger.info(f"  详情: {', '.join(consensus_insufficient_details)}")
    
    return matching_peptides, consensus_part, second_consensus_part

def run_tests():
    # 测试用例5：用户提供的测试数据
    logger.info("\n=== 测试用例5: 用户提供的测试数据 ===")
    peptides = ["AAABCDEFGHIJKLMNOPQ","EFGHIJKLMNOPQ","BCDFEGHIJKLMNOPQ","BCDEGHIJKLMNOPQ","BCDEYFGHIJKLMNOPQ"]
    search_seq = "JKLMN"  # 使用5个字符的搜索序列
    current_sequence = "ABCDEFGHIJKLMN"
    result = search_for_next_part(peptides, search_seq, current_sequence)
    logger.info(f"结果: {result}")

if __name__ == "__main__":
    run_tests()