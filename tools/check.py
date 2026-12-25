"""Run the release geometry matrix; stream one JSON record per invocation."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--rust", type=Path, default=ROOT / "target/release/autoremesher")
    args = parser.parse_args()
    cmd = [sys.executable, "-B", str(ROOT / "tools/compare.py"),
           "--reference", str(args.reference.resolve()), "--rust", str(args.rust.resolve())]

    def run(*flags, workers=1):
        subprocess.run([*cmd, *flags], check=True, cwd=ROOT,
                       env=dict(os.environ, RAYON_NUM_THREADS=str(workers)))

    run()
    run("--target", "1024", "--only", "sphere", "torus")
    for flags in [
        ["--edge-scaling", "2"],
        ["--sharp-edge", "150"],
        ["--smooth-normal", "90"],
        ["--adaptivity", "0"],
        ["--anisotropy", "0"],
        ["--adaptivity", "0.5", "--anisotropy", "0.5", "--smooth-normal", "30",
         "--edge-scaling", "1.25"],
    ]:
        run("--target", "256", "--only", "sphere", "cube", "torus", *flags)
    run("--target", "8192", "--only", "many_islands", workers=4)


if __name__ == "__main__":
    main()
