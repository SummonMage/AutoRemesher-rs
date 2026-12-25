# AutoRemesher for Rust

Convert a triangle mesh to a quad-dominant polygon mesh. The native Rust engine
resamples the surface, computes a frame field and UV parameterization, then
extracts and cleans up polygons. The CLI and desktop app share the engine and
OBJ reader/writer. Neither application needs the C++ checkout, Qt or TBB.

## Build and run

Use a current stable Rust toolchain with edition 2024 support. From the workspace root:

```sh
cargo build --locked --release                 # headless CLI only
cargo build --locked --release --workspace     # also build the desktop app

target/release/autoremesher \
  --input fixtures/sphere.obj --output remeshed.obj \
  --target-quads 128 --report remesh-report.txt
```

`-i`, `-o`, `-t` and `-r` are the short forms. The report is optional.
Progress goes to stderr, the summary to stdout. Invalid arguments, unusable
input and write failures return nonzero. A report failure can leave a valid OBJ.

| Option | Default | Accepted values |
|---|---:|---|
| `--target-quads` | 50000 | Positive integer whose double fits in `usize` |
| `--edge-scaling` | 1 | 1–4 |
| `--sharp-edge` | 90 | 30–180 degrees |
| `--smooth-normal` | 0 | 0–180 degrees |
| `--adaptivity` | 1 | 0–1 |
| `--anisotropy` | 1 | 0–1 |

**The target controls sizing, not the final face count.** Residual triangles
and other polygons are retained. Open patches can be closed during extraction.
The OBJ reader triangulates polygons and reads positions at single precision
like the reference. The engine works in double precision and exports positions
and polygon indices, not the original materials or texture attributes.

## Desktop

```sh
target/release/autoremesher-desktop fixtures/cube.obj
```

The input path is optional. Open or drop an OBJ, adjust the settings, regenerate
and save the result. Generation runs in the background. The app prompts before
discarding unsaved work. Switch between Source, Decimated, Isotropic, Param and
Remeshed to inspect intermediate geometry, UVs, singularities and connections.
Drag to orbit, right-drag or Shift-drag to pan, scroll to zoom and double-click
to reset. Linux requires OpenGL and X11 or Wayland; enable a desktop file-picker
portal for native dialogs.

## Library

Use `crates/autoremesher` and, for OBJ files, `crates/obj` as path dependencies.

```rust
use autoremesher::{Options, remesh};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let input = autoremesher_obj::load("input.obj")?;
    let options = Options { target_quads: 1000, workers: 1, ..Options::default() };
    let result = remesh(&input, &options, &mut |fraction: f64, stage: &str| {
        eprintln!("{:.0}% {stage}", fraction * 100.0);
    })?;
    for island in &result.islands {
        if let Some(error) = &island.error {
            eprintln!("Skipped island: {error}");
        }
    }
    autoremesher_obj::save("output.obj", &result.mesh)?;
    Ok(())
}
```

Pass `&mut ()` for silent operation. Progress callbacks run on the caller's
thread. `workers: 0` selects automatic parallelism (or `RAYON_NUM_THREADS`).
Successful islands merge in input order; inspect `result.islands` for source
indices, output ranges and partial failures. Set `previews: true` to retain
intermediate meshes and parameterization data. If no island succeeds, `remesh`
returns an error.

## Verification

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --locked
cargo test --workspace --release --locked
python3 -B -m unittest discover -s tools -p 'test*.py'
# To run just the Rust example above and compare its OBJ with the CLI:
python3 -B -m unittest tools.test_readme
# With X11 and OpenGL (or Xvfb and Mesa):
cargo test --locked -p autoremesher-desktop linux_smoke -- --ignored --nocapture
```

See [Compatibility](COMPATIBILITY.md) for measurements, safety differences and
platform coverage, and [Reference](REFERENCE.md) to reproduce C++ comparisons.

## Licensing

See [LICENSE](LICENSE) for MIT terms and upstream notices. The engine also
includes Eigen-derived code under [MPL 2.0](crates/autoremesher/COPYING.MPL2);
see the source notices in `solver/ordering.rs` and `field/tensor.rs`.
