"""Linux CLI wall time, peak RSS and output quality. Requires GNU time."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from compare import ROOT
from metrics import Mesh

CASES = (("cube", 128), ("sphere", 1024), ("torus", 1024),
         ("dense_patch", 128), ("many_islands", 8192))


def measure(binary, cpus, name, target, repetitions):
    source = ROOT / "fixtures" / f"{name}.obj"
    times, rss, hashes, stages = [], [], set(), {}
    affinity = ",".join(map(str, cpus))
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", RAYON_NUM_THREADS=str(len(cpus)))
    with TemporaryDirectory() as temp:
        for i in range(repetitions + 1):
            prefix = Path(temp) / str(i)
            output, report = prefix.with_suffix(".obj"), prefix.with_suffix(".txt")
            cmd = ["taskset", "-c", affinity, "time", "-f", "%M", "-o", prefix, binary,
                   "--input", source, "--output", output, "--report", report,
                   "--target-quads", str(target)]
            start = perf_counter()
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
            elapsed = 1000 * (perf_counter() - start)
            if proc.returncode:
                return dict(exit=proc.returncode, error=proc.stderr[-300:])
            if i:
                times.append(round(elapsed, 3))
                rss.append(int(prefix.read_text()))
                hashes.add(hashlib.sha256(output.read_bytes()).hexdigest())
                last_report = report.read_text()
                for line in last_report.splitlines():
                    if line.endswith(" ms") or line.endswith(" seconds"):
                        label, value = line.strip().split(": ", 1)
                        number, unit = value.split()[-2:]
                        duration = float(number) * (1000 if unit == "seconds" else 1)
                        stages.setdefault(label, []).append(duration)
        stats = Mesh(output).stats()
    return dict(median_ms=median(times), wall_ms=times, peak_kib=max(rss),
                distinct_outputs=len(hashes), last_report=last_report, last_mesh=stats,
                median_stage_ms={k: median(v) for k, v in stages.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--cpus", type=int, nargs="+", default=[1, 4])
    args = parser.parse_args()
    available = sorted(os.sched_getaffinity(0))
    if args.repetitions < 1 or not 1 <= min(args.cpus) <= max(args.cpus) <= len(available):
        parser.error("invalid repetition or CPU count")
    failed = False
    for name, target in CASES:
        for n in args.cpus:
            result = measure(args.binary, available[:n], name, target, args.repetitions)
            result.update(name=name, target=target, cpus=available[:n])
            print(json.dumps(result, sort_keys=True), flush=True)
            failed |= "error" in result
    raise SystemExit(int(failed))
