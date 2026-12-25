"""Run the reference and Rust CLIs; print one JSON result per fixture."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from metrics import Mesh

ROOT = Path(__file__).resolve().parents[1]
VALID = ("grid", "cube", "sphere", "torus", "shells", "point_touch", "dense_patch")
REJECT = ("malformed", "degenerate", "non_manifold")

# Fixed after three identical reference meshes per valid fixture, before Rust runs.
AREA_REL = 0.01
QUAD_ABS = 0.01
MAX_DISTANCE = 0.01


OPTIONS = {
    "edge-scaling": ("Edge scaling", 1),
    "sharp-edge": ("Sharp edge degrees", 90),
    "smooth-normal": ("Smooth normal degrees", 0),
    "adaptivity": ("Adaptivity", 1),
    "anisotropy": ("Anisotropy", 1),
}


def check_report(path, source, output, stats, summary, target, options):
    fields = dict(line.strip().split(": ", 1) for line in path.read_text().splitlines()
                  if ": " in line)
    quads = stats["polygons"].get(4, 0)
    counts = {"Vertices": stats["vertices"], "Quads": quads,
              "Non-quads": sum(stats["polygons"].values()) - quads}
    expected = {"Target quads": target, **counts}
    for key, (label, default) in OPTIONS.items():
        expected[label] = options.get(key, default)
    for label, value in expected.items():
        if float(fields[label]) != value:
            raise ValueError(f"{label}: expected {value}, got {fields[label]}")
    if fields["Input file"] != str(source) or fields["Output file"] != str(output):
        raise ValueError("incorrect report paths")
    lines = set(summary.splitlines())
    for label, value in counts.items():
        if f"{label}: {value}" not in lines:
            raise ValueError(f"incorrect summary {label}")
    seconds, unit = fields["Total time"].split()
    if unit != "seconds" or not math.isfinite(float(seconds)) or float(seconds) < 0:
        raise ValueError("invalid timing")
    return float(seconds)


def run(binary, source, prefix, timeout, target, options):
    output, report = prefix.with_suffix(".obj"), prefix.with_suffix(".txt")
    cmd = [binary, "--input", source, "--output", output, "--report", report,
           "--target-quads", str(target)]
    for key, value in options.items():
        cmd.extend(["--" + key, str(value)])
    try:
        proc = subprocess.run(cmd, env=dict(os.environ, QT_QPA_PLATFORM="offscreen"),
                              timeout=timeout, capture_output=True, text=True, errors="replace")
    except subprocess.TimeoutExpired:
        return {"error": "timeout"}, None
    result = {"exit": proc.returncode}
    if proc.returncode:
        result.update(error=proc.stderr[-300:], wrote_files=output.exists() or report.exists())
        return result, None
    mesh = None
    try:
        mesh = Mesh(output)
        result.update(mesh.stats())
        result["seconds"] = check_report(report, source, output, result, proc.stdout, target, options)
    except (OSError, ValueError, KeyError) as error:
        result["error"] = str(error)
    return result, mesh


def compare(reference, rust, diagonal):
    left, right = reference.stats(), rust.stats()
    different = [key for key in left if key not in ("area", "quad_fraction")
                 and left[key] != right[key]]
    delta = {"area_relative": abs(right["area"] / left["area"] - 1),
             "quad_absolute": abs(right["quad_fraction"] - left["quad_fraction"]),
             "reference_to_rust": reference.directed(rust, diagonal),
             "rust_to_reference": rust.directed(reference, diagonal)}
    if delta["area_relative"] > AREA_REL:
        different.append("area")
    if delta["quad_absolute"] > QUAD_ABS:
        different.append("quad_fraction")
    if max(delta["reference_to_rust"], delta["rust_to_reference"]) > MAX_DISTANCE:
        different.append("distance")
    return delta, different


def evaluate(name, args, directory):
    source = ROOT / "fixtures" / f"{name}.obj"
    record = dict(name=name, target=args.target, sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    options = {key: vars(args)[key] for key in OPTIONS if vars(args)[key] is not None}
    record["options"] = options
    if args.reference:
        ref, reference = run(args.reference, source, directory / "reference", args.timeout, args.target, options)
        record["reference"] = ref
    stats, rust = run(args.rust, source, directory / "rust", args.timeout, args.target, options)
    record["rust"] = stats
    if name in REJECT:
        rejected = (0 < stats.get("exit", 0) < 128 and stats["exit"] != 101
                    and stats["error"].strip() and not stats["wrote_files"])
        record["failures"] = [] if rejected else ["expected clean rejection"]
        return record
    failures = []
    if "error" in stats:
        failures.append("Rust run or report")
    if rust:
        for key in ("nonmanifold_edges", "winding_errors", "bad_boundary_vertices", "degenerate_faces"):
            if stats[key]:
                failures.append(key)
        if not 0 < stats["area"] < math.inf:
            failures.append("invalid area")
    if args.reference:
        if "error" in ref or not ref["area"] > 0:
            failures.append("reference run or report")
        elif rust:
            record["delta"], different = compare(reference, rust, Mesh(source).diagonal)
            failures.extend(different)
    record["failures"] = sorted(set(failures))
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rust", type=Path, default=ROOT / "target/release/autoremesher")
    parser.add_argument("--reference", type=Path, help="omit to check Rust alone (not parity)")
    parser.add_argument("--timeout", type=float, default=20)
    parser.add_argument("--target", type=int, default=128)
    for key in OPTIONS:
        parser.add_argument("--" + key, dest=key, type=float)
    parser.add_argument("--artifacts", type=Path, help="new directory for OBJ files and reports")
    parser.add_argument("--only", choices=VALID + REJECT + ("many_islands",), nargs="+")
    args = parser.parse_args()
    if args.artifacts:
        args.artifacts.mkdir(parents=True)
    failed = False
    for name in args.only or VALID + REJECT:
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            if args.artifacts:
                directory = args.artifacts / name
                directory.mkdir()
            result = evaluate(name, args, directory)
            print(json.dumps(result, sort_keys=True), flush=True)
            failed |= bool(result["failures"])
    raise SystemExit(int(failed))
