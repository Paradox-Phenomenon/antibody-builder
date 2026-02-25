import streamlit as st
import os
import json
import subprocess
import tempfile
from datetime import datetime

# 导入CSV预处理类
from csv_preprocessor import CSVPreprocessor

# 设置页面标题和布局
st.set_page_config(
    page_title="序列组装工具",
    page_icon="🧬",
    layout="wide"
)

# 页面标题
st.title("🧬 序列组装工具")

# 创建日志目录
os.makedirs('logs', exist_ok=True)

# 初始化会话状态
if 'run_result' not in st.session_state:
    st.session_state.run_result = None
if 'selected_sequences' not in st.session_state:
    st.session_state.selected_sequences = set()
if 'expanded_expanders' not in st.session_state:
    st.session_state.expanded_expanders = set()

# 文件上传部分
st.header("1. 上传肽段数据源文件")
uploaded_file = st.file_uploader("请上传CSV格式的肽段数据源文件", type="csv")

if uploaded_file is not None:
    # 保存上传的文件到临时目录
    temp_dir = tempfile.mkdtemp()
    file_path = os.path.join(temp_dir, uploaded_file.name)
    with open(file_path, "wb") as f:
        f.write(uploaded_file.getbuffer())
    st.success(f"文件已上传: {uploaded_file.name}")
    
    # 序列来源选择
    st.header("2. 选择序列来源")
    sequence_source = st.radio(
        "请选择序列来源",
        ("预定义序列类型", "自定义序列")
    )
    
    config = {
        "sequence_source": "selected" if sequence_source == "预定义序列类型" else "custom",
        "file_path": file_path
    }
    
    # 预定义序列类型
    if sequence_source == "预定义序列类型":
        sequence_type = st.selectbox(
            "请选择序列类型",
            ("VHH", "MLC", "RbLC", "RbHC", "MHC")
        )
        config["sequence_type"] = sequence_type
    
    # 自定义序列
    else:
        custom_sequence = st.text_input(
            "请输入自定义序列",
            placeholder="例如: ESGGG"
        )
        if custom_sequence:
            config["custom_sequence"] = custom_sequence
    
    # 数据预处理选项
    st.header("3. 数据预处理选项")
    enable_preprocessing = st.checkbox(
        "启用数据预处理",
        value=True,  # 默认勾选
        help="移除肽段中的括号内容，并筛选包含过多G的行"
    )
    
    # 参数设置
    st.header("4. 参数设置")
    col1, col2 = st.columns(2)
    
    with col1:
        # 设置VHH类型的默认期望长度为150
        default_expected_length = 150 if sequence_source == "预定义序列类型" and sequence_type == "VHH" else 10
        expected_length = st.number_input(
            "期望序列长度 (可选)",
            min_value=10,
            max_value=1000,
            step=1,
            value=default_expected_length
        )
        if expected_length > 0:
            config["expected_length"] = expected_length
    
    with col2:
        # 设置VHH类型的默认迭代次数为15
        default_iterations = 15 if sequence_source == "预定义序列类型" and sequence_type == "VHH" else 1
        iterations = st.number_input(
            "迭代次数 (可选)",
            min_value=1,
            max_value=100,
            step=1,
            value=default_iterations
        )
        if iterations > 0:
            config["iterations"] = iterations
    
    # 迭代增量设置
    st.subheader("4.2 迭代增量设置")
    iteration_increment = st.number_input(
        "迭代增量",
        min_value=1,
        max_value=100,
        step=1,
        value=30,
        help="向后推断的氨基酸数量超过此值时，仅截取该长度的氨基酸加入后续序列"
    )
    config["iteration_increment"] = iteration_increment
    
    # 高级参数已移除，反向迭代次数现在由系统自动控制
    
    # 运行按钮
    st.header("5. 运行序列组装")
    if st.button("开始组装", type="primary", use_container_width=True):
        try:
            # 验证配置
            if sequence_source == "自定义序列" and "custom_sequence" not in config:
                st.error("请输入自定义序列")
            elif "expected_length" not in config and "iterations" not in config:
                st.error("请设置期望序列长度或迭代次数")
            else:
                # 数据预处理
                processed_file_path = file_path  # 默认使用原始文件
                if enable_preprocessing:
                    with st.spinner("正在进行数据预处理..."):
                        preprocessor = CSVPreprocessor()
                        processed_file_path = os.path.join(temp_dir, f"processed_{uploaded_file.name}")
                        preprocessor.process_csv(file_path, processed_file_path)
                    st.success("数据预处理完成")
                    # 更新配置中的文件路径为预处理后的文件
                    config["file_path"] = processed_file_path
                
                # 保存配置到临时文件
                config_file = os.path.join(temp_dir, "config.json")
                with open(config_file, "w", encoding="utf-8") as f:
                    json.dump(config, f, indent=2)
                
                # 显示运行状态
                with st.spinner("正在运行序列组装..."):
                    # 调用webui_sequence_assembly.py
                    cmd = ["python", "webui_sequence_assembly.py", "--config", config_file]
                    # 使用字节模式运行，避免解码错误导致的线程崩溃
                    result = subprocess.run(
                        cmd,
                        capture_output=True,
                        text=False,  # 使用字节模式
                        cwd=os.getcwd()
                    )
                    
                    # 手动解码输出，处理可能的编码错误
                    # 尝试多种编码，解决中文乱码问题
                    def decode_with_fallback(bytes_content):
                        if not bytes_content:
                            return ""
                        try:
                            # 尝试UTF-8编码
                            return bytes_content.decode('utf-8')
                        except UnicodeDecodeError:
                            try:
                                # 尝试GBK编码（Windows常见编码）
                                return bytes_content.decode('gbk')
                            except UnicodeDecodeError:
                                # 尝试系统默认编码
                                import locale
                                default_encoding = locale.getpreferredencoding(False)
                                try:
                                    return bytes_content.decode(default_encoding)
                                except UnicodeDecodeError:
                                    # 最后使用replace模式
                                    return bytes_content.decode('utf-8', errors='replace')
                    
                    stdout_content = decode_with_fallback(result.stdout)
                    stderr_content = decode_with_fallback(result.stderr)
                    
                    # 更新result对象，模拟text=True的行为
                    result.stdout = stdout_content
                    result.stderr = stderr_content
                
                if result.returncode == 0:
                    # 从临时文件中读取结果
                    result_temp_file = "webui_result_temp.txt"
                    if os.path.exists(result_temp_file):
                        with open(result_temp_file, "r", encoding="utf-8") as f:
                            stdout_content = f.read()
                        output_lines = stdout_content.splitlines()
                    elif result.stdout is not None:
                        output_lines = result.stdout.splitlines()
                    else:
                        output_lines = []
                    
                    # 提取关键结果
                    initial_sequence = None
                    forward_sequence = None
                    reverse_sequence = None
                    combined_sequence = None
                    combined_length = None
                    
                    # 提取备选序列信息
                    alternative_sequences = {
                        'matched': [],
                        'unmatched': []
                    }
                    
                    # 状态标记
                    in_matched_section = False
                    in_unmatched_section = False
                    current_sequence = None
                    
                    for i, line in enumerate(output_lines):
                        if "找到符合VHH模式的初始序列:" in line:
                            initial_sequence = line.split(": ")[-1]
                        elif "正向推断后序列:" in line:
                            forward_sequence = line.split(": ")[-1]
                        elif "反向推断后序列:" in line:
                            reverse_sequence = line.split(": ")[-1]
                        elif "组合后序列:" in line:
                            combined_sequence = line.split(": ")[-1]
                        elif "组合序列长度:" in line:
                            combined_length = line.split(": ")[-1]
                        
                        # 备选序列信息解析
                        elif "备选序列信息:" in line:
                            # 保存当前序列（如果有的话）
                            if current_sequence:
                                if in_matched_section:
                                    alternative_sequences['matched'].append(current_sequence)
                                else:
                                    alternative_sequences['unmatched'].append(current_sequence)
                            in_matched_section = False
                            in_unmatched_section = False
                            current_sequence = None
                        elif "匹配成功序列数量:" in line:
                            pass  # 只是计数，暂时不需要
                        elif "未匹配序列数量:" in line:
                            pass  # 只是计数，暂时不需要
                        elif "匹配成功的备选序列:" in line:
                            # 保存当前序列（如果有的话）
                            if current_sequence:
                                if in_matched_section:
                                    alternative_sequences['matched'].append(current_sequence)
                                else:
                                    alternative_sequences['unmatched'].append(current_sequence)
                            in_matched_section = True
                            in_unmatched_section = False
                            current_sequence = None
                        elif "未匹配的备选序列:" in line:
                            # 保存当前序列（如果有的话）
                            if current_sequence:
                                if in_matched_section:
                                    alternative_sequences['matched'].append(current_sequence)
                                else:
                                    alternative_sequences['unmatched'].append(current_sequence)
                            in_matched_section = False
                            in_unmatched_section = True
                            current_sequence = None
                        elif line.startswith("备选序列 ") and (in_matched_section or in_unmatched_section):
                            # 开始一个新的备选序列
                            if current_sequence:
                                # 保存上一个序列
                                if in_matched_section:
                                    alternative_sequences['matched'].append(current_sequence)
                                else:
                                    alternative_sequences['unmatched'].append(current_sequence)
                            # 初始化新序列
                            current_sequence = {
                                'id': line.split(" ")[1].rstrip(":")
                            }
                        elif current_sequence:
                            # 解析序列属性
                            if line.strip().startswith("迭代:"):
                                current_sequence['iteration'] = line.split(": ")[-1]
                            elif line.strip().startswith("搜索序列:"):
                                current_sequence['search_sequence'] = line.split(": ")[-1]
                            elif line.strip().startswith("第一顺位:"):
                                current_sequence['first_sequence'] = line.split(": ")[-1]
                            elif line.strip().startswith("第二顺位:"):
                                current_sequence['second_sequence'] = line.split(": ")[-1]
                            elif line.strip().startswith("第一顺位扩展:"):
                                current_sequence['first_extended'] = line.split(": ")[-1]
                            elif line.strip().startswith("第二顺位扩展:"):
                                current_sequence['second_extended'] = line.split(": ")[-1]
                            elif line.strip().startswith("匹配位置:"):
                                current_sequence['match_position'] = line.split(": ")[-1]
                            elif line.strip().startswith("匹配子序列:"):
                                current_sequence['match_subsequence'] = line.split(": ")[-1]
                            elif line.strip().startswith("替换位置:"):
                                current_sequence['replacement_position'] = line.split(": ")[-1]
                            elif line.strip().startswith("长度检查:"):
                                current_sequence['length_check'] = line.split(": ")[-1]
                    
                    # 保存最后一个序列
                    if current_sequence:
                        if in_matched_section:
                            alternative_sequences['matched'].append(current_sequence)
                        else:
                            alternative_sequences['unmatched'].append(current_sequence)
                    
                    # 保存结果到会话状态
                    st.session_state.run_result = {
                        'initial_sequence': initial_sequence,
                        'forward_sequence': forward_sequence,
                        'reverse_sequence': reverse_sequence,
                        'combined_sequence': combined_sequence,
                        'combined_length': combined_length,
                        'alternative_sequences': alternative_sequences,
                        'stdout': result.stdout
                    }
                else:
                    st.error("❌ 运行出错")
                    st.text(result.stderr)
        except Exception as e:
            st.error(f"❌ 发生错误: {str(e)}")

    # 显示结果（无论是否点击了按钮，只要会话状态中有结果，就会显示）
    if st.session_state.run_result is not None:
        # 显示结果
        st.header("6. 组装结果")
        
        # 从会话状态中获取结果
        initial_sequence = st.session_state.run_result['initial_sequence']
        forward_sequence = st.session_state.run_result['forward_sequence']
        reverse_sequence = st.session_state.run_result['reverse_sequence']
        combined_sequence = st.session_state.run_result['combined_sequence']
        combined_length = st.session_state.run_result['combined_length']
        alternative_sequences = st.session_state.run_result['alternative_sequences']
        stdout = st.session_state.run_result['stdout']
        
        # 显示结果表格
        col1, col2, col3 = st.columns(3)
        
        with col1:
            st.subheader("初始序列")
            if initial_sequence:
                st.code(initial_sequence)
            else:
                st.write("无")
        
        with col2:
            st.subheader("正向推断序列")
            if forward_sequence and forward_sequence != "失败":
                st.code(forward_sequence)
            else:
                st.write("失败")
        
        with col3:
            st.subheader("反向推断序列")
            if reverse_sequence and reverse_sequence != "失败" and reverse_sequence != "未执行":
                st.code(reverse_sequence)
            elif reverse_sequence == "未执行":
                st.write("未执行")
            else:
                st.write("失败")
        
        # 组合结果
        st.subheader("组合结果")
        if combined_sequence and combined_sequence != "无法组合":
            st.success(f"✅ 序列组装成功！")
            st.code(combined_sequence, language="")
            if combined_length:
                st.info(f"组合序列长度: {combined_length}")
            
            # 提供下载功能
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            result_file = f"sequence_result_{timestamp}.txt"
            
            # 确保logs目录存在
            logs_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs")
            os.makedirs(logs_dir, exist_ok=True)
            
            # 将结果文件保存到logs目录
            result_file_path = os.path.join(logs_dir, result_file)
            with open(result_file_path, "w", encoding="utf-8") as f:
                f.write(f"初始序列: {initial_sequence or 'N/A'}\n")
                f.write(f"正向推断序列: {forward_sequence or '失败'}\n")
                f.write(f"反向推断序列: {reverse_sequence or '失败'}\n")
                f.write(f"组合序列: {combined_sequence or '无法组合'}\n")
                if combined_length:
                    f.write(f"组合序列长度: {combined_length}\n")
            
            with open(result_file_path, "rb") as f:
                st.download_button(
                    label="下载结果",
                    data=f,
                    file_name=result_file,
                    mime="text/plain"
                )
            
            # 显示备选序列信息
            if alternative_sequences['matched'] or alternative_sequences['unmatched']:
                st.header("7. 备选序列分析")
                
                # 匹配成功的备选序列
                if alternative_sequences['matched']:
                    st.subheader("✅ 匹配成功的备选序列")
                    
                    for seq in alternative_sequences['matched']:
                        expander_key = f"expander_{seq['id']}"
                        with st.expander(f"备选序列 {seq['id']}", expanded=expander_key in st.session_state.expanded_expanders):
                            # 跟踪expander展开状态（当expander展开时，内部组件会被渲染）
                            st.session_state.expanded_expanders.add(expander_key)
                            col1, col2 = st.columns(2)
                            with col1:
                                st.markdown(f"**迭代:** {seq['iteration']}")
                                st.markdown(f"**搜索序列:** {seq['search_sequence']}")
                                st.markdown(f"**第一顺位:** {seq['first_sequence']}")
                                st.markdown(f"**第二顺位:** {seq['second_sequence']}")
                            with col2:
                                st.markdown(f"**匹配位置:** {seq['match_position']}")
                                st.markdown(f"**匹配子序列:** {seq['match_subsequence']}")
                                st.markdown(f"**替换位置:** {seq['replacement_position']}")
                                st.markdown(f"**长度检查:** {seq['length_check']}")
                            
                            st.markdown("**第一顺位扩展序列:**")
                            st.code(seq['first_extended'])
                            st.markdown("**第二顺位扩展序列:**")
                            st.code(seq['second_extended'])
                            
                            # 勾选框
                            selected = st.checkbox(
                                "选择此备选序列",
                                key=f"seq_{seq['id']}",
                                value=f"seq_{seq['id']}" in st.session_state.selected_sequences
                            )
                            
                            # 更新会话状态
                            if selected:
                                st.session_state.selected_sequences.add(f"seq_{seq['id']}")
                            else:
                                st.session_state.selected_sequences.discard(f"seq_{seq['id']}")
                
                # 未匹配的备选序列
                if alternative_sequences['unmatched']:
                    st.subheader("⚠️ 未匹配的备选序列")
                    for seq in alternative_sequences['unmatched']:
                        expander_key = f"expander_unmatched_{seq['id']}"
                        with st.expander(f"备选序列 {seq['id']}", expanded=expander_key in st.session_state.expanded_expanders):
                            # 跟踪expander展开状态（当expander展开时，内部组件会被渲染）
                            st.session_state.expanded_expanders.add(expander_key)
                            col1, col2 = st.columns(2)
                            with col1:
                                st.markdown(f"**迭代:** {seq['iteration']}")
                                st.markdown(f"**搜索序列:** {seq['search_sequence']}")
                                st.markdown(f"**第一顺位:** {seq['first_sequence']}")
                                st.markdown(f"**第二顺位:** {seq['second_sequence']}")
                            with col2:
                                st.markdown(f"**匹配位置:** {seq['match_position']}")
                                st.markdown(f"**长度检查:** {seq['length_check']}")
                            
                            st.markdown("**第一顺位扩展序列:**")
                            st.code(seq['first_extended'])
                            st.markdown("**第二顺位扩展序列:**")
                            st.code(seq['second_extended'])
                            
                            # 勾选框
                            selected = st.checkbox(
                                "选择此备选序列",
                                key=f"seq_unmatched_{seq['id']}",
                                value=f"seq_unmatched_{seq['id']}" in st.session_state.selected_sequences
                            )
                            
                            # 更新会话状态
                            if selected:
                                st.session_state.selected_sequences.add(f"seq_unmatched_{seq['id']}")
                            else:
                                st.session_state.selected_sequences.discard(f"seq_unmatched_{seq['id']}")
                
                # 下载选中的备选序列
                if st.session_state.selected_sequences:
                    st.subheader("下载选中的备选序列")
                    
                    # 准备下载内容
                    download_content = ""
                    download_content += "选中的备选序列\n"
                    download_content += "=" * 50 + "\n\n"
                    
                    # 收集所有选中的序列
                    selected_seq_list = []
                    
                    # 收集匹配的选中序列
                    for seq in alternative_sequences['matched']:
                        if f"seq_{seq['id']}" in st.session_state.selected_sequences:
                            selected_seq_list.append((seq, 'matched'))
                    
                    # 收集未匹配的选中序列
                    for seq in alternative_sequences['unmatched']:
                        if f"seq_unmatched_{seq['id']}" in st.session_state.selected_sequences:
                            selected_seq_list.append((seq, 'unmatched'))
                    
                    for seq, seq_type in selected_seq_list:
                        download_content += f"备选序列 {seq['id']} ({'匹配' if seq_type == 'matched' else '未匹配'})\n"
                        download_content += f"迭代: {seq['iteration']}\n"
                        download_content += f"搜索序列: {seq['search_sequence']}\n"
                        download_content += f"第一顺位: {seq['first_sequence']}\n"
                        download_content += f"第二顺位: {seq['second_sequence']}\n"
                        download_content += f"匹配位置: {seq['match_position']}\n"
                        if seq_type == 'matched':
                            download_content += f"匹配子序列: {seq['match_subsequence']}\n"
                            download_content += f"替换位置: {seq['replacement_position']}\n"
                        download_content += f"长度检查: {seq['length_check']}\n"
                        download_content += f"第一顺位扩展序列: {seq['first_extended']}\n"
                        download_content += f"第二顺位扩展序列: {seq['second_extended']}\n"
                        download_content += "-" * 50 + "\n\n"
                    
                    # 创建下载按钮
                    download_file = f"selected_alternative_sequences_{timestamp}.txt"
                    
                    # 将下载文件保存到logs目录
                    download_file_path = os.path.join(logs_dir, download_file)
                    with open(download_file_path, "w", encoding="utf-8") as f:
                        f.write(download_content)
                    
                    with open(download_file_path, "rb") as f:
                        st.download_button(
                            label="下载选中的备选序列",
                            data=f,
                            file_name=download_file,
                            mime="text/plain"
                        )
            
            # 显示完整日志
            with st.expander("查看完整日志"):
                st.text(stdout)
        else:
            st.error("❌ 序列组装失败，无法生成组合序列")
