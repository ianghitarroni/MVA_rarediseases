$ErrorActionPreference = "Stop"
Set-Location -LiteralPath $PSScriptRoot
python -m streamlit run explorer_app.py --server.address 127.0.0.1 --server.port 8501
