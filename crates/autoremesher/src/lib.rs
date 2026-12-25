//! Quad-dominant surface remeshing.
mod assembly;
mod cleanup;
mod edges;
mod engine;
mod fans;
mod field;
mod isotropic;
mod parameter;
mod polygons;
mod preserve;
mod recombine;
mod resample;
mod solver;
mod topology;
mod trace;
mod valence;
pub use engine::{remesh, remesh_preserving};
pub use glam::{DVec2 as Vec2, DVec3 as Vec3};
pub use recombine::recombine;
pub type Triangle = [usize; 3];
pub type Uvs = [Vec2; 3];
pub type Progress<'a> = dyn FnMut(f64, &str) + 'a;

#[derive(Clone, Debug, Default)]
pub struct TriMesh {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<Triangle>,
}
#[derive(Clone, Debug, Default)]
pub struct PolyMesh {
    pub vertices: Vec<Vec3>,
    pub faces: Vec<Vec<usize>>,
}
#[derive(Clone, Debug)]
pub struct Options {
    pub target_quads: usize,
    pub edge_scaling: f64,
    pub sharp_edge: f64,
    pub smooth_normal: f64,
    pub adaptivity: f64,
    pub anisotropy: f64,
    pub previews: bool,
    /// Zero selects automatic parallelism.
    pub workers: usize,
}
impl Options {
    pub fn validate(&self) -> Result<(), Error> {
        if self.target_quads == 0 || self.target_quads.checked_mul(2).is_none() {
            return Err(Error::Options(
                "target quads must be positive and allow a doubled triangle budget".into(),
            ));
        }
        for (name, value, min, max) in [
            ("edge scaling", self.edge_scaling, 1., 4.),
            ("sharp edge", self.sharp_edge, 30., 180.),
            ("smooth normal", self.smooth_normal, 0., 180.),
            ("adaptivity", self.adaptivity, 0., 1.),
            ("anisotropy", self.anisotropy, 0., 1.),
        ] {
            if !(min..=max).contains(&value) {
                return Err(Error::Options(format!(
                    "{name} must be between {min} and {max}"
                )));
            }
        }
        Ok(())
    }
}
impl Default for Options {
    fn default() -> Self {
        Self {
            target_quads: 50000,
            edge_scaling: 1.,
            sharp_edge: 90.,
            smooth_normal: 0.,
            adaptivity: 1.,
            anisotropy: 1.,
            previews: false,
            workers: 0,
        }
    }
}
#[derive(Debug, Default, Clone)]
pub struct Param {
    pub uvs: Vec<Uvs>,
    pub original_uvs: Vec<Uvs>,
    pub singular: Vec<usize>,
}
#[derive(Debug, Default, Clone)]
pub struct Preview {
    pub decimated: TriMesh,
    pub isotropic: TriMesh,
    pub param: Param,
    pub connections: Vec<(Vec3, Vec3, u8)>,
}
#[derive(Debug, Default, Clone)]
pub struct Stats {
    pub stages: Vec<(String, u64)>, // microseconds
    pub decimated_islands: usize,
    pub decimated_before: usize,
    pub decimated_after: usize,
    pub elapsed_us: u64,
}
#[derive(Debug, Default, Clone)]
pub struct Island {
    /// Original vertex IDs, indexed by the local vertex ID before resampling.
    pub source_vertices: Vec<usize>,
    /// Original triangle IDs in island traversal order.
    pub source_triangles: Vec<usize>,
    /// Ranges in the merged mesh. With `remesh_preserving`, failed islands
    /// contain their original triangles and `error` explains the fallback.
    pub vertices: std::ops::Range<usize>,
    pub faces: std::ops::Range<usize>,
    pub error: Option<String>,
    pub preview: Option<Preview>,
}
#[derive(Debug, Default, Clone)]
pub struct Output {
    pub mesh: PolyMesh,
    pub stats: Stats,
    pub islands: Vec<Island>,
}
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("Invalid mesh: {0}")]
    Mesh(String),
    #[error("Invalid options: {0}")]
    Options(String),
    #[error("{0}")]
    Stage(String),
    #[error("No usable islands: {0:?}")]
    AllFailed(Vec<String>),
}
pub trait Observer {
    fn progress(&mut self, fraction: f64, stage: &str);
}
impl<F: FnMut(f64, &str)> Observer for F {
    fn progress(&mut self, fraction: f64, stage: &str) {
        self(fraction, stage);
    }
}
impl Observer for () {
    fn progress(&mut self, _: f64, _: &str) {}
}
