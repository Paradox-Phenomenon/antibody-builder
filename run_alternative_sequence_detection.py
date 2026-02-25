#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
备选序列检测运行脚本

这个脚本提供了一个简单的接口来运行备选序列检测功能。
使用方法：python run_alternative_sequence_detection.py --csv_file /path/to/your/peptide_file.csv
"""

import os
import sys
import argparse
import logging

# 确保logs文件夹存在
os.makedirs('logs', exist_ok=True)

# 设置日志
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(os.path.join('logs', 'run_alternative_sequence_detection.log')),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)

def check_environment():
    """检查运行环境"""
    logger.info("检查运行环境...")
    
    # 获取脚本所在目录
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # 添加脚本目录到Python路径
    import sys
    sys.path.append(script_dir)
    
    # 检查必要的文件是否存在
    required_files = [
        'alternative_sequence_detector.py',
        'test_search_function.py'
    ]
    
    for file in required_files:
        file_path = os.path.join(script_dir, file)
        if not os.path.exists(file_path):
            logger.error(f"必要文件不存在: {file_path}")
            return False
    
    logger.info("环境检查通过")
    return True

def run_detection(csv_file, tsv_file=None):
    """运行备选序列检测"""
    try:
        # 导入备选序列检测器
        from alternative_sequence_detector import AlternativeSequenceDetector
        
            # 创建检测器实例
        detector = AlternativeSequenceDetector()
        
        # 运行检测
        logger.info(f"开始运行备选序列检测，CSV文件: {csv_file}")
        if tsv_file:
            logger.info(f"使用TSV文件: {tsv_file}")
        detector.detect_alternative_sequences(csv_file, tsv_file)
        
        logger.info("备选序列检测完成！")
        logger.info(f"检测到的备选序列数量: {len(detector.alternative_sequences)}")
        
        return True
    except Exception as e:
        logger.error(f"运行检测时出错: {str(e)}")
        return False

def main():
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='运行备选序列检测')
    parser.add_argument('--csv_file', '-f', type=str, required=True,
                        help='肽段数据源CSV文件路径')
    parser.add_argument('--tsv_file', '-t', type=str, default=None,
                        help='指定要处理的第一第二顺位序列TSV文件路径（可选）')
    
    args = parser.parse_args()
    
    # 检查CSV文件是否存在
    if not os.path.exists(args.csv_file):
        logger.error(f"CSV文件不存在: {args.csv_file}")
        sys.exit(1)
    
    # 检查环境
    if not check_environment():
        logger.error("环境检查失败，无法继续")
        sys.exit(1)
    
    # 运行检测
    success = run_detection(args.csv_file, args.tsv_file)
    
    if success:
        logger.info("备选序列检测成功完成！")
        logger.info("请查看logs文件夹中的结果文件和日志")
        sys.exit(0)
    else:
        logger.error("备选序列检测失败")
        sys.exit(1)

if __name__ == "__main__":
    main()