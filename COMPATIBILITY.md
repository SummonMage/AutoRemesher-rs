# Compatibility evidence

The acceptance criterion is agreement with the unmodified CLI, **not** agreement
with the requested quad count. See [REFERENCE.md](REFERENCE.md) for the release
build, compiler, commit, machine setup and intermediate C++ captures.

## Reproduce

From the workspace root on Linux, with `REF` set to the reference executable:

```sh
python3 -B tools/test_metrics.py
cargo build --release --locked
python3 -B tools/check.py --reference "$REF"  # complete matrix
# Individual runs:
export RAYON_NUM_THREADS=1
taskset -c 0 python3 -B tools/compare.py --reference "$REF" \
  --artifacts /tmp/arm-results --only grid cube sphere torus shells point_touch dense_patch
taskset -c 0 python3 -B tools/compare.py --only malformed degenerate non_manifold
taskset -c 0 python3 -B tools/compare.py --reference "$REF" --target 1024 --only sphere torus
```

`--artifacts` takes a **new** directory to keep each OBJ and human report;
otherwise files are temporary. JSON lines on stdout give the input SHA-256,
exit status, observed metrics, timing and differences. Any failed case returns
status 1. Without `--reference`, checks cover Rust alone, not C++ compatibility.
The baseline uses CLI defaults except the target count. The comparator sets Qt
offscreen, uses an independent OBJ reader, and checks defaults, paths, counts
and time format in the report and counts in the console summary.
`python3 tools/fixtures.py` regenerates the synthetic input OBJs.

## Baseline and gates

Three independent C++ runs per input at target 128 on CPU 0 produced identical
output OBJ hashes within each valid case. The reference-vs-itself comparator
passed all seven. The following gates were set before the first Rust run:

- Require finite vertices, valid 1-based indices, nonempty faces, positive
  area, no zero-area faces, no inconsistent edge winding, no oversubscribed
  edges, and boundary degree two wherever a boundary exists.
- Exact vertex count, polygon-size and vertex-valence histograms, edge-connected
  face component count, boundary-loop count and Euler characteristic. Report
  quad fraction separately with a one-percentage-point limit.
- Allow 1% relative area error and 1% of the input bounding-box diagonal in
  **each** directed sampled surface distance. These are engineering allowances
  for geometry drift, not observed reference variability. Fan-triangulate each
  polygon, sample at most 128 vertices and 128 triangle centroids by uniform
  index stride, then take the maximum nearest point-to-triangle distance against
  the entire other output. This is not a certified Hausdorff bound or a
  self-intersection test. OBJ order and bytes are not acceptance conditions.

Reference metrics (T/Q = triangles/quads, C = components, χ = Euler characteristic,
valences shown as degree:count). All had zero boundary loops, winding errors,
degenerate faces and non-manifold edges. In particular C++ **closed** both
open inputs; Rust reproduced this behavior and the structural counts below.

| Fixture | Vertices | T/Q | C | χ | Area | Valences |
|---|---:|---:|---:|---:|---:|---|
| grid | 120 | 4/116 | 1 | 2 | 0.63783 | 3:9 4:107 5:3 6:1 |
| cube | 107 | 2/104 | 1 | 2 | 4.92437 | 3:6 4:101 |
| sphere | 98 | 0/96 | 1 | 2 | 11.54063 | 3:8 4:90 |
| torus | 80 | 0/80 | 1 | 0 | 62.24325 | 4:80 |
| shells | 126 | 0/122 | 2 | 4 | 7.07141 | 3:16 4:110 |
| point_touch | 176 | 0/172 | 2 | 4 | 9.70603 | 3:16 4:160 |
| dense_patch | 130 | 2/127 | 1 | 2 | 0.61859 | 2:1 3:7 4:119 5:3 |

Invalid-input cases use a separate safety gate: reject with an ordinary nonzero
status, diagnostic on stderr, no panic, timeout, report or output. Do not emulate
unsafe reference behavior. In all three reference trials `malformed` exceeded
the 20 s limit, `degenerate` returned success with an empty mesh, and
`non_manifold` returned success with 22 vertices, 19 quads and 2 triangles.

## Release results

All 31 checks passed on Linux x86-64: 28 geometry comparisons and three
rejections. The largest relative area error was 1.655 × 10⁻⁶ (rounded);
the largest normalized distances were 2.831 × 10⁻⁶ from C++ to Rust and
2.919 × 10⁻⁶ in reverse. Quad fractions matched exactly.

- At target 1024 both builds produced 808 sphere and 844 torus quads.
- At target 256 the sphere, cube and torus each passed six settings:
  edge scaling 2, sharp edge 150°, smooth normal 90°, adaptivity 0,
  anisotropy 0, and a combined run with adaptivity and anisotropy 0.5,
  smooth normal 30° and edge scaling 1.25.
- At target 8192 the 64-island case produced 6,218 vertices, 6,009 quads,
  66 triangles and 32 pentagons. Rust OBJ files from one and four workers
  were byte-identical.

Outside the matrix, the default 50,000-target sphere produced 31,385 vertices
in both builds. C++ wrote 31,384 quads, including one repeated four-edge hole
cap. Rust deliberately emits the cap once: 31,383 quads with no other indexed
face differences. Implicit and explicit Rust defaults produced identical files.
Rust also rejects ambiguous directed edges and reports output and report write
failures instead of treating them as success.

The Linux Xvfb/Mesa smoke test rendered all five desktop views. The GUI export
of the cube at target 1000 matched the CLI OBJ byte for byte. A separate offline
build from just the Rust workspace manifests, crates and fixtures succeeded;
the CLI ran without a display. Windows and macOS have not been runtime-tested.

## Benchmark protocol

```sh
python3 -B tools/benchmark.py "$REF"
python3 -B tools/benchmark.py target/release/autoremesher
```

AMD Ryzen 9 5900X, Linux x86-64. Use GNU `time` and `taskset`, one warm-up
and three fresh measured processes per case on logical CPU 0 and CPUs 0–3.
Set `RAYON_NUM_THREADS` to match affinity. CPU pinning does not restrict
the number of threads C++ creates. Report median wall time (including startup,
wrappers and I/O), maximum peak RSS, and median internal report timings
separately. C++ launches Qt, so wall time alone cannot establish a faster
remeshing kernel. The machine is shared, not isolated for benchmarking.
The many-island stress input is 64 separated cubes.

Release measurements below are median wall milliseconds / maximum RSS in KiB.
Every set of three repetitions produced one distinct OBJ per implementation.

| Input (target) | C++ 1 CPU | Rust 1 CPU | C++ 4 CPUs | Rust 4 CPUs |
|---|---:|---:|---:|---:|
| cube (128) | 218.39 / 119648 | 18.03 / 6676 | 219.78 / 119372 | 19.23 / 6524 |
| sphere (1024) | 313.38 / 128416 | 111.39 / 15456 | 318.53 / 128480 | 108.51 / 15164 |
| torus (1024) | 333.78 / 128484 | 114.75 / 16764 | 332.19 / 128788 | 114.08 / 16536 |
| dense_patch (128) | 241.46 / 121492 | 30.07 / 7164 | 233.12 / 121376 | 27.79 / 6900 |
| many_islands (8192) | 1272.47 / 163124 | 776.98 / 9836 | 556.54 / 167244 | 230.24 / 16484 |

The separate default sphere run reported 29.463 s in C++ and 31.330 s in
Rust. These single internal timings are not wall-time medians.
