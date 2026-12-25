# C++ reference and stage captures

`../autoremesher` at `1068b15b6297fe530ff4f86a403e1b1365be322e` was clean before and
after the build. NixOS 26.05, x86_64, GCC 15.3.0, qmake 3.1, Qt 6.11.2, oneTBB 2022.3.0.
Release build (`-O3 -flto`, 10 build jobs). The CLI ran offscreen on one logical CPU.
Affinity is not a thread limit: `strace -f -e clone,clone3` on the instrumented shells
run recorded 12 successful thread creations in addition to the initial thread.

## Build and run

From the Rust root, use a fresh directory. `$d/autoremesher` is the unmodified
application used by `tools/check.py`. Substitute an allowed CPU for 0 if needed.

```sh
export SRC=$(realpath ../autoremesher)
root=$PWD
d=$(mktemp -d /tmp/arm-ref.XXXX)
(cd "$d" && nix-shell -p qt6.qtbase qt6.qmake onetbb zlib libGL \
  --run 'qmake "$SRC/autoremesher.pro" CONFIG+=release && make -j10')
run() {
  mkdir "$d/$1" && (cd "$d/$1" && QT_QPA_PLATFORM=offscreen taskset -c 0 \
    "$2" -i "$root/fixtures/$3.obj" -o out.obj --report report.txt \
    --target-quads 128 >run.log 2>&1)
}
for f in grid sphere shells; do run "plain-$f" "$d/autoremesher" "$f"; done
```

Apply the development-only [capture patch](tools/stages.patch) to an archive,
not the upstream checkout. Use a fresh directory for each run: some files append.

```sh
mkdir "$d/instrumented" "$d/stage-build"
git -C "$SRC" archive 1068b15b6297fe530ff4f86a403e1b1365be322e | tar -x -C "$d/instrumented"
patch -d "$d/instrumented" -p1 < "$root/tools/stages.patch"
(cd "$d/stage-build" && nix-shell -p qt6.qtbase qt6.qmake onetbb zlib libGL \
  --run 'qmake ../instrumented/autoremesher.pro CONFIG+=release && make -j10')
for f in grid sphere shells; do
  for i in 1 2; do
    run "$f-$i" "$d/stage-build/autoremesher" "$f"
    cmp "$d/plain-$f/out.obj" "$d/$f-$i/out.obj"
  done
  diff -qr -x report.txt -x run.log "$d/$f-1" "$d/$f-2"
done
```

## Evidence

Both captures per input matched byte for byte except for reports and logs. All six
output OBJs matched their uninstrumented counterpart. This checks instrumentation,
not a byte-level acceptance criterion for Rust.

```text
Input SHA-256
69b2baf4ed1c3ad72d3db5cedb5c5f51d55f02584bfa46f983f711b0da6e676a  grid.obj
50159f0bbd041169f49bbd33e3ba4a96eaaa4c86fc6c193ff85c2934d42fc228  sphere.obj
6c95a5df9fd68c1c35c76946c9507935d3477c3c0fa1a4e7a21654458778844f  shells.obj
```

| Input | Mapped vertices | Resampled V/F | Systems | Corners | Connections | Final Q/other |
|---|---:|---:|---:|---:|---:|---:|
| grid | 81 | 166/298 | 8 | 894 | 1220 | 116/4 |
| sphere | 266 | 126/248 | 8 | 744 | 1023 | 96/0 |
| shells | 16 | 183/358 | 16 | 1074 | 1362 | 122/0 |

Read `grid-1/` first. Indices are zero-based except OBJ. `maps.txt` gives island,
local and input vertex IDs. `targets.txt` groups local vertex lengths by island
and base length. `resampled-*.obj` stores each island before parameterization.
`systems.txt` records each solve as `system variables energies constraints`, then
`E` or `C`, RHS, weight and column/coefficient pairs. `rotations.txt` records corner,
rotation, seam and face field XYZ in solve order. `uv-*.txt` lists original and
processed UVs in triangle corner order. `connections-*.txt` gives both XYZ endpoints.

## Rust captures

```sh
cargo build --locked --release --example stages
target/release/examples/stages grid 128 "$d/rust-grid"
```

Use a new output directory. At target 128, all nine islands across the seven
baseline inputs matched exactly for sorted map records, numeric resampled OBJ
vertices and triangle indices, both UV sheets and directed connection endpoint
multisets. Compare `uv` with C++ `processed`, and `original` with `original`.
Rust's trailing `singular` section contains vertex IDs, not UV pairs. These
matched the interior vertices whose incident corner rotations in the reference
sum to a nonzero value modulo four.
