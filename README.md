# 序列检测工具集

这是一套备选序列检测工具，包含多个核心脚本，用于蛋白质序列分析、备选序列检测和双向序列推断。

## 核心脚本关系图
```
iterative_sequence_strong_search.py (迭代序列强搜索工具)
    └── test_search_function.py (序列搜索核心)

alternative_sequence_detector.py (备选序列检测器核心)
    └── test_search_function.py (序列搜索核心)

run_alternative_sequence_detection.py (备选序列检测运行脚本)
    └── alternative_sequence_detector.py (备选序列检测器核心)

webui_sequence_assembly.py (双向序列推断工具)
    ├── iterative_sequence_strong_search.py (迭代序列强搜索工具)
    └── reverse_sequence_search.py (反向序列搜索工具)
        └── test_search_function.py (序列搜索核心)
```

## 各脚本作用说明

### 1. test_search_function.py
- **作用**：序列搜索核心功能
- **功能**：
  - 查找包含特定序列的肽段
  - 确定序列匹配位置(X位置)
  - 向后推导3-8位氨基酸
  - 支持第一/第二顺位序列检测

### 2. iterative_sequence_strong_search.py
- **作用**：迭代序列强搜索工具
- **功能**：
  - 从CSV文件提取肽段序列
  - 根据序列类型查找初始序列
  - 执行迭代序列搜索扩展序列
  - 生成第一/第二顺位序列TSV文件
  - 支持自定义序列参数

### 3. alternative_sequence_detector.py
- **作用**：备选序列检测器核心
- **功能**：
  - 从CSV文件提取肽段序列
  - 读取第一/第二顺位序列日志
  - 执行迭代搜索扩展序列
  - 检测并保存备选序列

### 4. run_alternative_sequence_detection.py
- **作用**：备选序列检测运行脚本
- **功能**：
  - 提供备选序列检测的命令行接口
  - 配置环境检查
  - 调用备选序列检测器核心功能
  - 管理日志输出

### 5. reverse_sequence_search.py
- **作用**：反向序列搜索工具
- **功能**：
  - 从CSV文件提取肽段序列
  - 根据初始序列反向推导序列
  - 支持迭代搜索扩展序列
  - 生成反向序列推断日志

### 6. webui_sequence_assembly.py
- **作用**：双向序列推断工具
- **功能**：
  - 整合正向和反向序列推断功能
  - 支持自定义序列和特定序列类型的自动检测
  - 自动查找VHH序列的初始模式
  - 生成组合后的完整序列
  - 提供JSON配置文件接口

## 使用流程

### 第一步：生成序列分析TSV文件
```bash
python iterative_sequence_strong_search.py --file_path your_peptide_file.csv --sequence_type VHH
```

**参数说明：**
- `--file_path`：肽段数据源CSV文件路径
- `--sequence_type`：序列类型，可选值：MLC, RbLC, VHH, RbHC, MHC
- `--num_iterations`：迭代次数，默认120
- `--custom_sequence`：可选，自定义初始序列，用于从特定序列开始搜索
- `--strong_search`：可选，启用强搜索模式

**输出：**
- 生成 `logs/{sequence_type}_first_second_sequences.tsv` 文件
- 生成序列迭代搜索日志

### 第二步：检测备选序列
```bash
python run_alternative_sequence_detection.py --csv_file your_peptide_file.csv
```

**参数说明：**
- `--csv_file`：肽段数据源CSV文件路径
- `--tsv_file`：可选，指定TSV文件路径。如不指定，会自动在logs目录查找

**输出：**
- 在 `logs` 目录下生成：
  - 匹配成功的备选序列文件：`alternative_sequences_matched_{timestamp}.txt`
  - 未匹配的备选序列文件：`alternative_sequences_unmatched_{timestamp}.txt`
  - 备选序列检测日志：`run_alternative_sequence_detection.log`

### 第三步：执行双向序列推断

#### 创建配置文件
首先，创建一个JSON格式的配置文件（例如：`config.json`）：
```json
{
  "sequence_source": "custom",
  "custom_sequence": "ESGGG",
  "file_path": "Test_input/DB search psm_VHH.csv",
  "expected_length": 150,
  "iterations": 5
}
```

**配置参数说明：**
- `sequence_source`：序列来源，可选值：`selected`（自动选择）或 `custom`（自定义）
- `sequence_type`：当`sequence_source`为`selected`时，指定序列类型，可选值：MLC, RbLC, VHH, RbHC, MHC
- `custom_sequence`：当`sequence_source`为`custom`时，指定自定义初始序列
- `file_path`：肽段数据源CSV文件路径
- `expected_length`：期望的序列长度
- `iterations`：迭代次数

#### 运行双向序列推断
```bash
python webui_sequence_assembly.py --config config.json
```

**参数说明：**
- `--config`：JSON配置文件路径
- `--fallback_reverse_iterations`：可选，当使用ESGGG作为备选时，反向推断的迭代次数，默认值：1

**输出：**
- 在 `logs` 目录下生成：
  - 组合结果文件：`webui_combined_result_{timestamp}.txt`
  - 正向推断日志：`vhh_forward_log_{timestamp}.txt`
  - 反向推断日志：`vhh_reverse_log_{timestamp}.txt`
  - 其他相关序列推断日志文件

## 依赖项

- Python 3.6+
- **pandas**：用于数据处理和CSV文件操作
- **streamlit**：用于Web用户界面
- 其他依赖项（如re, collections, logging等）均为Python标准库

## 安装

```bash
pip install pandas streamlit
```

### 一键安装（Windows）

可以使用提供的批处理脚本自动安装依赖并启动应用：

```bash
run_app_simple.bat
```

## 目录结构

```
.
├── test_search_function.py                  # 序列搜索核心功能
├── iterative_sequence_strong_search.py      # 迭代序列强搜索工具
├── alternative_sequence_detector.py         # 备选序列检测器核心
├── run_alternative_sequence_detection.py    # 备选序列检测运行脚本
├── reverse_sequence_search.py               # 反向序列搜索工具
├── webui_sequence_assembly.py               # 双向序列推断工具
├── minimal_test_search_function.py          # 简化版序列搜索核心
├── minimal_iterative_sequence_strong_search.py  # 简化版迭代序列强搜索工具
├── minimal_alternative_sequence_detector.py     # 简化版备选序列检测器
├── logs/                                    # 自动创建，用于存储日志文件
│   ├── {sequence_type}_first_second_sequences.tsv  # 第一/第二顺位序列文件
│   ├── alternative_sequences_matched_{timestamp}.txt  # 匹配成功的备选序列
│   ├── alternative_sequences_unmatched_{timestamp}.txt  # 未匹配的备选序列
│   ├── run_alternative_sequence_detection.log  # 备选序列检测日志
│   ├── alternative_sequence_detector.log    # 备选序列检测器日志
│   ├── webui_combined_result_{timestamp}.txt  # 双向序列推断组合结果
│   ├── vhh_forward_log_{timestamp}.txt      # VHH正向推断日志
│   ├── vhh_reverse_log_{timestamp}.txt      # VHH反向推断日志
│   └── {sequence_type}_{file_name}_iterative_log.txt  # 序列推断日志文件
├── Test_input/                              # 测试输入文件目录
└── README.md                                # 项目说明文档
```

## 注意事项

1. 所有脚本必须放在同一目录下
2. 首次运行时会自动创建 `logs` 目录
3. 支持的序列类型及默认配置已内置
4. 脚本使用相对路径，可在任何目录下运行
5. 详细的使用说明和参数解释请查看各脚本的帮助信息