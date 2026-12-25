//! Command line interface for AutoRemesher.
use autoremesher::{Options, Output};
use clap::Parser;
use std::fmt::Write;
use std::io::{self, Write as _};
use std::path::PathBuf;
use std::process::ExitCode;

#[derive(Parser)]
#[command(
    name = "autoremesher",
    version,
    about = "Automatic quad remeshing of OBJ surfaces"
)]
struct Args {
    /// Input OBJ file
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,
    /// Output OBJ file
    #[arg(short, long, value_name = "FILE")]
    output: PathBuf,
    /// Write a text report
    #[arg(short, long, value_name = "FILE")]
    report: Option<PathBuf>,
    /// Target number of quads
    #[arg(short, long, default_value_t = Options::default().target_quads)]
    target_quads: usize,
    /// Edge scaling factor (1.0-4.0)
    #[arg(long, default_value_t = Options::default().edge_scaling)]
    edge_scaling: f64,
    /// Sharp edge threshold in degrees (30-180)
    #[arg(long, default_value_t = Options::default().sharp_edge)]
    sharp_edge: f64,
    /// Smooth normal threshold in degrees (0-180)
    #[arg(long, default_value_t = Options::default().smooth_normal)]
    smooth_normal: f64,
    /// Curvature adaptivity strength (0-1)
    #[arg(long, default_value_t = Options::default().adaptivity)]
    adaptivity: f64,
    /// Curvature anisotropy strength (0-1)
    #[arg(long, default_value_t = Options::default().anisotropy)]
    anisotropy: f64,
}

impl Args {
    fn options(&self) -> Options {
        Options {
            target_quads: self.target_quads,
            edge_scaling: self.edge_scaling,
            sharp_edge: self.sharp_edge,
            smooth_normal: self.smooth_normal,
            adaptivity: self.adaptivity,
            anisotropy: self.anisotropy,
            ..Options::default()
        }
    }

    fn report(&self, result: &Output, triangles: usize, summary: &str) -> String {
        let mut text = format!(
            "AutoRemesher Report\n===================\n\
             Input file: {}\nOutput file: {}\n\n\
             Target quads: {}\nEdge scaling: {}\nSharp edge degrees: {}\n\
             Smooth normal degrees: {}\nAdaptivity: {}\nAnisotropy: {}\n\n\
             {summary}\nPhase breakdown:\n  Islands: {}, input triangles: {triangles}\n",
            self.input.display(),
            self.output.display(),
            self.target_quads,
            self.edge_scaling,
            self.sharp_edge,
            self.smooth_normal,
            self.adaptivity,
            self.anisotropy,
            result.islands.len(),
        );
        let stats = &result.stats;
        for (name, us) in &stats.stages {
            if name == "Decimation" {
                text.push_str("  Mesh simplifier: ");
                if stats.decimated_islands == 0 {
                    text.push_str("SKIPPED (no island above 8x target triangle count), ");
                } else {
                    write!(
                        text,
                        "RAN on {} of {} islands, {} -> {} triangles, ",
                        stats.decimated_islands,
                        result.islands.len(),
                        stats.decimated_before,
                        stats.decimated_after
                    )
                    .unwrap();
                }
            } else {
                write!(text, "  {name}: ").unwrap();
            }
            writeln!(text, "{:.1} ms", *us as f64 / 1000.).unwrap();
        }
        writeln!(
            text,
            "  Total remesh: {:.1} ms",
            stats.elapsed_us as f64 / 1000.
        )
        .unwrap();
        text
    }
}

fn run(args: Args) -> Result<(), String> {
    let options = args.options();
    options.validate().map_err(|e| e.to_string())?;
    if args
        .report
        .as_ref()
        .is_some_and(|r| r == &args.output || r == &args.input)
    {
        return Err("Report must be distinct from the OBJ files".into());
    }
    let input = autoremesher_obj::load(&args.input)
        .map_err(|e| format!("Failed to load {}: {e}", args.input.display()))?;
    let mut last = None;
    let mut progress = |fraction: f64, _: &str| {
        let percent = (fraction * 100.) as u32;
        if last != Some(percent) {
            eprintln!("Progress: {percent}%");
            last = Some(percent);
        }
    };
    let result = autoremesher::remesh(&input, &options, &mut progress)
        .map_err(|e| format!("Remeshing failed: {e}"))?;
    for (i, island) in result.islands.iter().enumerate() {
        if let Some(error) = &island.error {
            eprintln!("Warning: skipped island {i}: {error}");
        }
    }
    autoremesher_obj::save(&args.output, &result.mesh)
        .map_err(|e| format!("Failed to write {}: {e}", args.output.display()))?;
    let quads = result.mesh.faces.iter().filter(|f| f.len() == 4).count();
    let summary = format!(
        "Vertices: {}\nQuads: {quads}\nNon-quads: {}\nTotal time: {:.3} seconds\n",
        result.mesh.vertices.len(),
        result.mesh.faces.len() - quads,
        result.stats.elapsed_us as f64 / 1e6,
    );
    if let Some(path) = &args.report {
        std::fs::write(path, args.report(&result, input.triangles.len(), &summary))
            .map_err(|e| format!("Failed to write report {}: {e}", path.display()))?;
    }
    io::stdout()
        .write_all(summary.as_bytes())
        .map_err(|e| e.to_string())
}

fn main() -> ExitCode {
    match run(Args::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}
