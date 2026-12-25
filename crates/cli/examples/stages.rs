//! Dump per-island previews to compare numerical stages to an instrumented build.
use autoremesher::{Options, TriMesh, remesh};
use std::{
    env, fs,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

fn save_triangles(path: &Path, mesh: &TriMesh) -> std::io::Result<()> {
    let mut out = BufWriter::new(File::create(path)?);
    for v in &mesh.vertices {
        writeln!(out, "v {} {} {}", v.x, v.y, v.z)?;
    }
    for [a, b, c] in &mesh.triangles {
        writeln!(out, "f {} {} {}", a + 1, b + 1, c + 1)?;
    }
    out.flush()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    let [_, name, target, dest, extra @ ..] = args.as_slice() else {
        return Err("usage: stages FIXTURE_NAME TARGET DIRECTORY [--option VALUE ...]".into());
    };
    let input = autoremesher_obj::load(format!("fixtures/{name}.obj"))?;
    let mut opts = Options {
        previews: true,
        target_quads: target.parse()?,
        workers: 1,
        ..Options::default()
    };
    for pair in extra.chunks(2) {
        let [key, value] = pair else {
            return Err("missing option value".into());
        };
        let field = match key.as_str() {
            "--edge-scaling" => &mut opts.edge_scaling,
            "--sharp-edge" => &mut opts.sharp_edge,
            "--smooth-normal" => &mut opts.smooth_normal,
            "--adaptivity" => &mut opts.adaptivity,
            "--anisotropy" => &mut opts.anisotropy,
            _ => return Err(format!("unknown option {key}").into()),
        };
        *field = value.parse()?;
    }
    let result = remesh(&input, &opts, &mut ())?;
    let dir = Path::new(dest);
    fs::create_dir(dir)?;
    autoremesher_obj::save(dir.join("out.obj"), &result.mesh)?;
    let mut maps = BufWriter::new(File::create(dir.join("maps.txt"))?);
    for (i, island) in result.islands.iter().enumerate() {
        for (local, global) in island.source_vertices.iter().enumerate() {
            writeln!(maps, "{i} {local} {global}")?;
        }
        if let Some(err) = &island.error {
            eprintln!("Island {i}: {err}");
        }
        let p = island.preview.as_ref().ok_or("missing preview")?;
        save_triangles(&dir.join(format!("decimated-{i}.obj")), &p.decimated)?;
        save_triangles(&dir.join(format!("resampled-{i}.obj")), &p.isotropic)?;
        let mut out = BufWriter::new(File::create(dir.join(format!("uv-{i}.txt")))?);
        for (label, values) in [("uv", &p.param.uvs), ("original", &p.param.original_uvs)] {
            writeln!(out, "{label} {}", values.len())?;
            for uv in values.iter().flatten() {
                writeln!(out, "{} {}", uv.x, uv.y)?;
            }
        }
        writeln!(out, "singular {}", p.param.singular.len())?;
        for v in &p.param.singular {
            writeln!(out, "{v}")?;
        }
        out.flush()?;
        let mut out = BufWriter::new(File::create(dir.join(format!("connections-{i}.txt")))?);
        for (a, b, k) in &p.connections {
            writeln!(out, "{k} {} {} {} {} {} {}", a.x, a.y, a.z, b.x, b.y, b.z)?;
        }
        out.flush()?;
    }
    maps.flush()?;
    Ok(())
}
