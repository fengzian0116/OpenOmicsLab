"""Run three independent quick labs / 依次运行三节快速实验。"""
import subprocess
import sys
from pathlib import Path
from time import perf_counter

from common import parser

if __name__ == "__main__":
    args = parser(__doc__).parse_args()
    for name in ("md", "similarity", "h2"):
        start = perf_counter()
        script = Path(__file__).with_name(name + ".py")
        subprocess.run([sys.executable, script, "--out", args.out], check=True)
        print(f"{name}  {perf_counter() - start:.2f} s", flush=True)
