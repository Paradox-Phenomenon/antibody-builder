import os
import subprocess
import sys

# 设置环境变量跳过邮箱提示
os.environ['STREAMLIT_BROWSER_GATHER_USAGE_STATS'] = 'false'
os.environ['STREAMLIT_SERVER_HEADLESS'] = 'false'

# 启动Streamlit应用
subprocess.run([sys.executable, '-m', 'streamlit', 'run', 'app.py'])
