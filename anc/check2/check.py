"""Run the two-screen union and both direct methods, including this directory."""
from pathlib import Path
import sys,subprocess
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'team'/'verify.py'
    subprocess.run([sys.executable,'-IB',str(p),'--middle-only',*sys.argv[1:]],check=True)
