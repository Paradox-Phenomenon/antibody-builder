@echo off
echo Starting Sequence Assembly Tool...
echo.

python -m pip install --upgrade pip
python -m pip install streamlit pandas

if errorlevel 1 (
    echo ERROR: Failed to install dependencies
    pause
    exit /b 1
)

echo.
echo Starting application...
echo Access URL: http://localhost:8502
echo.

python -m streamlit run app.py

pause