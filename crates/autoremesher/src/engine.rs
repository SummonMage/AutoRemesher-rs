use crate::{
    Error, Island, Observer, Options, Output, PolyMesh, Preview, Progress, Stats, TriMesh,
};
use crate::{assembly, cleanup, parameter, resample, topology, trace};
use rayon::prelude::*;
use std::{sync::mpsc, time::Instant};

const BEGIN: f64 = 0.03;
const MERGE: f64 = 0.95;
const RESAMPLED: f64 = BEGIN + (MERGE - BEGIN) * 0.17;
// Within the second parallel phase the parameterizer occupies 17%..50%
// and extraction takes the remaining half of the island budget.
const PARAMETERIZED: f64 = (0.50 - 0.17) / (1. - 0.17);

impl Stats {
    fn record(&mut self, name: &str, us: u64) {
        if let Some((_, total)) = self.stages.iter_mut().find(|(n, _)| n == name) {
            *total += us;
        } else {
            self.stages.push((name.to_owned(), us));
        }
    }
    fn elapsed(&mut self, name: &str, start: Instant) {
        self.record(name, start.elapsed().as_micros() as u64);
    }
    fn accumulate(&mut self, local: Self) {
        self.decimated_islands += local.decimated_islands;
        self.decimated_before += local.decimated_before;
        self.decimated_after += local.decimated_after;
        for (name, time) in local.stages {
            self.record(&name, time);
        }
    }
}

impl TriMesh {
    /// Validate indices and geometry, returning the unsigned surface area.
    pub fn area(&self) -> Result<f64, Error> {
        if self.vertices.iter().any(|p| !p.is_finite()) {
            return Err(Error::Mesh("non-finite vertex".into()));
        }
        let mut area = 0.;
        for (i, tri) in self.triangles.iter().enumerate() {
            if tri.iter().any(|&v| v >= self.vertices.len()) {
                return Err(Error::Mesh(format!("triangle {i} has an invalid index")));
            }
            let [a, b, c] = tri.map(|v| self.vertices[v]);
            let twice = (b - a).cross(c - a).length();
            if twice == 0. || !twice.is_finite() {
                return Err(Error::Mesh(format!("triangle {i} is degenerate")));
            }
            area += 0.5 * twice;
        }
        if area == 0. || !area.is_finite() {
            return Err(Error::Mesh("empty or invalid surface area".into()));
        }
        Ok(area)
    }
}

impl PolyMesh {
    pub fn validate(&self) -> Result<(), Error> {
        if self.faces.is_empty() {
            return Err(Error::Stage("No polygons extracted".into()));
        }
        if self.vertices.iter().any(|p| !p.is_finite()) {
            return Err(Error::Stage("Non-finite output position".into()));
        }
        for (i, f) in self.faces.iter().enumerate() {
            if f.len() < 3
                || f.iter()
                    .enumerate()
                    .any(|(j, v)| *v >= self.vertices.len() || f[..j].contains(v))
            {
                return Err(Error::Stage(format!("Invalid polygon {i}")));
            }
        }
        Ok(())
    }
    fn append(&mut self, mut other: Self) {
        let offset = self.vertices.len();
        for i in other.faces.iter_mut().flatten() {
            *i += offset;
        }
        self.vertices.append(&mut other.vertices);
        self.faces.append(&mut other.faces);
    }
}

struct Work {
    surface: TriMesh,
    polygons: PolyMesh,
    detail: Island,
    stats: Stats,
}

impl Work {
    fn extract(&mut self, options: &Options, progress: &mut Progress<'_>) -> Result<(), Error> {
        let source = &self.surface;
        let start = Instant::now();
        let param =
            parameter::parameterize(source, options, &mut |p, s| progress(PARAMETERIZED * p, s))?;
        self.stats.elapsed("Parameterization", start);
        let start = Instant::now();
        let mut report = |p: f64, s: &str| progress(PARAMETERIZED + (1. - PARAMETERIZED) * p, s);
        let graph = trace::trace(source, &param, self.detail.preview.as_mut(), &mut report)?;
        if let Some(preview) = &mut self.detail.preview {
            preview.param = param;
        }
        let mut result = assembly::assemble(source, graph, &mut report)?;
        cleanup::finish(&mut result, source, &mut report);
        self.stats.elapsed("Quad extraction", start);
        result.validate()?;
        self.polygons = result;
        Ok(())
    }
}

/// Route worker events through one receiver. Observers need not be thread-safe
/// and always run on the calling thread. The bounded queue also limits memory
/// when a slow GUI receives progress from many small components.
fn phase(
    pool: &rayon::ThreadPool,
    jobs: &mut [Work],
    weights: &[f64],
    range: (f64, f64),
    observer: &mut impl Observer,
    run: impl Fn(&mut Work, &mut Progress<'_>) -> Result<(), Error> + Sync,
) {
    let (tx, rx) = mpsc::sync_channel(128);
    let mut state = vec![(0.0_f64, String::new()); jobs.len()];
    let run = &run;
    std::thread::scope(|scope| {
        scope.spawn(move || {
            pool.install(|| {
                jobs.par_iter_mut().enumerate().for_each(|(i, work)| {
                    if work.detail.error.is_none() {
                        let mut local = Stats::default();
                        let mut current = String::new();
                        let mut start = Instant::now();
                        let result = run(work, &mut |p, name| {
                            if !current.is_empty() {
                                local.elapsed(&current, start);
                            }
                            start = Instant::now();
                            name.clone_into(&mut current);
                            let _ = tx.send((i, p.clamp(0., 1.), current.clone()));
                        });
                        if !current.is_empty() {
                            local.elapsed(&current, start);
                        }
                        // Explicit aggregate measurements take precedence over callbacks.
                        for (name, us) in local.stages {
                            if !work.stats.stages.iter().any(|(n, _)| n == &name) {
                                work.stats.record(&name, us);
                            }
                        }
                        if let Err(e) = result {
                            work.detail.error = Some(e.to_string());
                        }
                    }
                    let _ = tx.send((i, 1., String::new()));
                });
            })
        });
        let mut fraction = 0.;
        let mut last = (usize::MAX, String::new());
        // Only active jobs can be the least advanced worker. Re-scanning
        // every completed component here makes many-island jobs quadratic.
        let mut active = std::collections::BTreeSet::new();
        for (i, p, name) in rx {
            let previous = state[i].0;
            if !p.is_finite() || p < previous {
                continue;
            }
            fraction += (p - previous) * weights[i];
            state[i].0 = p;
            if !name.is_empty() {
                state[i].1 = name;
                active.insert(i);
            }
            if p >= 1. {
                active.remove(&i);
            }
            let overall = (range.0 + (range.1 - range.0) * fraction).min(range.1);
            let permille = (overall * 1000.) as usize;
            let label = active
                .iter()
                .map(|&index| &state[index])
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map_or(state[i].1.as_str(), |(_, s)| s.as_str());
            if permille != last.0 || label != last.1 {
                observer.progress(overall, label);
                last = (permille, label.to_owned());
            }
        }
    });
}

/// Remesh independent components. Successful islands are merged in input order;
/// diagnostics for skipped islands are retained in `Output::islands`.
pub fn remesh(
    mesh: &TriMesh,
    options: &Options,
    observer: &mut impl Observer,
) -> Result<Output, Error> {
    run(mesh, options, observer, false)
}

/// Preserve whole source islands when extraction fails, fragments a surface,
/// changes its topology, or loses substantial area. Unlike `remesh`, this can
/// return all triangles. Invalid input is still rejected before solving.
pub fn remesh_preserving(
    mesh: &TriMesh,
    options: &Options,
    observer: &mut impl Observer,
) -> Result<Output, Error> {
    run(mesh, options, observer, true)
}

fn run(
    mesh: &TriMesh,
    options: &Options,
    observer: &mut impl Observer,
    preserve: bool,
) -> Result<Output, Error> {
    let total = Instant::now();
    options.validate()?;
    let mut output = Output::default();
    observer.progress(0., "Computing voxel size");
    let area = mesh.area()?;
    let length = (area / (options.target_quads * 2) as f64 / (0.86602540378 * 0.5)).sqrt();
    if length == 0. || !length.is_finite() {
        return Err(Error::Mesh("invalid target length".into()));
    }
    output.stats.elapsed("Compute voxel size", total);
    observer.progress(0.01, "Splitting mesh into islands");
    let start = Instant::now();
    let parts = topology::components(mesh)?;
    output.stats.elapsed("Split into islands", start);
    observer.progress(0.02, "Building island contexts");
    let start = Instant::now();
    let weights: Vec<_> = parts
        .iter()
        .map(|p| p.len() as f64 / mesh.triangles.len() as f64)
        .collect();
    let mut jobs: Vec<_> = parts
        .into_iter()
        .map(|faces| {
            let mut source_vertices = vec![];
            let surface = topology::compact_mapped(mesh, &faces, Some(&mut source_vertices));
            Work {
                surface,
                polygons: PolyMesh::default(),
                detail: Island {
                    source_vertices,
                    source_triangles: faces,
                    preview: options.previews.then(Preview::default),
                    ..Island::default()
                },
                stats: Stats::default(),
            }
        })
        .collect();
    output.stats.elapsed("Build island contexts", start);
    observer.progress(BEGIN, "Remeshing uniformly");
    let workers = if options.workers == 0 {
        std::env::var("RAYON_NUM_THREADS")
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
            .filter(|&n| n > 0)
            .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
    } else {
        options.workers
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(workers.min(jobs.len()))
        .build()
        .map_err(|e| Error::Stage(e.to_string()))?;
    let parallel = Instant::now();
    phase(
        &pool,
        &mut jobs,
        &weights,
        (BEGIN, RESAMPLED),
        observer,
        |w, progress| {
            resample::resample(
                &mut w.surface,
                options,
                length,
                &mut w.stats,
                w.detail.preview.as_mut(),
                progress,
            )?;
            if let Some(p) = &mut w.detail.preview {
                p.isotropic = w.surface.clone();
            }
            w.surface.area()?;
            Ok(())
        },
    );
    output.stats.elapsed("Isotropic phase wall clock", parallel);
    let start = Instant::now();
    phase(
        &pool,
        &mut jobs,
        &weights,
        (RESAMPLED, MERGE),
        observer,
        |w, p| w.extract(options, p),
    );
    output.stats.elapsed("Parameterize phase wall clock", start);
    output.stats.elapsed("Parallel phase wall clock", parallel);
    observer.progress(MERGE, "Merging mesh islands");
    let start = Instant::now();
    for mut job in jobs {
        output.stats.accumulate(job.stats);
        if preserve {
            crate::preserve::check_island(mesh, &mut job.detail, &mut job.polygons);
        }
        let v = output.mesh.vertices.len();
        let f = output.mesh.faces.len();
        output.mesh.append(job.polygons);
        job.detail.vertices = v..output.mesh.vertices.len();
        job.detail.faces = f..output.mesh.faces.len();
        output.islands.push(job.detail);
    }
    output.stats.elapsed("Merge islands", start);
    if output.mesh.faces.is_empty() {
        return Err(Error::AllFailed(
            output.islands.into_iter().filter_map(|i| i.error).collect(),
        ));
    }
    output.stats.elapsed_us = total.elapsed().as_micros() as u64;
    observer.progress(1., "Done");
    Ok(output)
}
