use autoremesher::{Options, Output, TriMesh};
use std::{
    path::PathBuf,
    sync::{
        Arc,
        mpsc::{self, Receiver, TryRecvError},
    },
};

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub enum View {
    #[default]
    Source,
    Decimated,
    Isotropic,
    Param,
    Remeshed,
}

impl View {
    pub const ALL: [Self; 5] = [
        Self::Source,
        Self::Decimated,
        Self::Isotropic,
        Self::Param,
        Self::Remeshed,
    ];
}

pub enum Job {
    Open(PathBuf),
    Regenerate,
    Save(PathBuf),
}

enum Event {
    Loaded(PathBuf, Arc<TriMesh>),
    Progress(f32, String),
    Generated(Arc<Output>),
    Saved(PathBuf),
    Failed(String),
}

#[derive(Default)]
pub struct Session {
    pub path: PathBuf,
    pub options: Options,
    pub source: Option<Arc<TriMesh>>,
    pub result: Option<Arc<Output>>,
    pub view: View,
    pub revision: u64,
    pub unsaved: bool,
    pub progress: f32,
    pub status: String,
    pub error: Option<String>,
    worker: Option<Receiver<Event>>,
}

impl Session {
    pub fn busy(&self) -> bool {
        self.worker.is_some()
    }

    pub fn available(&self, view: View) -> bool {
        if view == View::Source {
            return self.source.is_some();
        }
        let Some(out) = &self.result else {
            return false;
        };
        if view == View::Remeshed {
            return !out.mesh.faces.is_empty();
        }
        out.islands
            .iter()
            .filter_map(|i| i.preview.as_ref())
            .any(|p| match view {
                View::Decimated => !p.decimated.triangles.is_empty(),
                View::Isotropic => !p.isotropic.triangles.is_empty(),
                View::Param => {
                    !p.param.uvs.is_empty() && p.param.uvs.len() == p.isotropic.triangles.len()
                }
                _ => false,
            })
    }

    pub fn start(&mut self, job: Job) {
        if self.busy() {
            return;
        }
        let mut options = self.options.clone();
        options.previews = true;
        self.status = match &job {
            Job::Save(_) if self.result.is_some() => "Saving",
            Job::Open(_) => "Opening",
            Job::Regenerate if self.source.is_some() => "Regenerating",
            _ => return,
        }
        .into();
        let source = self.source.clone();
        let result = self.result.clone();
        self.progress = 0.;
        self.error = None;
        let (tx, rx) = mpsc::sync_channel(32);
        self.worker = Some(rx);
        std::thread::spawn(move || {
            let run = || -> Result<Event, String> {
                let mesh = match job {
                    Job::Save(path) => {
                        autoremesher_obj::save(&path, &result.unwrap().mesh)
                            .map_err(|e| e.to_string())?;
                        return Ok(Event::Saved(path));
                    }
                    Job::Regenerate => source.unwrap(),
                    Job::Open(path) => {
                        let mesh =
                            Arc::new(autoremesher_obj::load(&path).map_err(|e| e.to_string())?);
                        tx.send(Event::Loaded(path, mesh.clone()))
                            .map_err(|e| e.to_string())?;
                        mesh
                    }
                };
                options.validate().map_err(|e| e.to_string())?;
                let out =
                    autoremesher::remesh(&mesh, &options, &mut |fraction: f64, stage: &str| {
                        // Intermediate updates may be dropped; never stall geometry on painting.
                        let _ = tx.try_send(Event::Progress(fraction as f32, stage.into()));
                    })
                    .map_err(|e| e.to_string())?;
                Ok(Event::Generated(Arc::new(out)))
            };
            let _ = tx.send(run().unwrap_or_else(Event::Failed));
        });
    }

    pub fn poll(&mut self) {
        while let Some(rx) = &self.worker {
            let event = match rx.try_recv() {
                Ok(event) => event,
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    Event::Failed("Background worker stopped unexpectedly".into())
                }
            };
            match event {
                Event::Loaded(path, source) => {
                    self.path = path;
                    self.source = Some(source);
                    self.result = None;
                    self.unsaved = false;
                    self.view = View::Source;
                    self.revision += 1;
                    continue;
                }
                Event::Progress(fraction, stage) => {
                    self.progress = fraction.clamp(0., 1.);
                    self.status = stage;
                    continue;
                }
                Event::Generated(out) => {
                    self.status =
                        format!("Completed in {:.2} s", out.stats.elapsed_us as f64 / 1e6);
                    let skipped = out.islands.iter().filter(|i| i.error.is_some()).count();
                    if skipped > 0 {
                        self.status
                            .push_str(&format!("; skipped {skipped} failed island(s)"));
                    }
                    self.result = Some(out);
                    self.unsaved = true;
                    self.view = View::Remeshed;
                    self.revision += 1;
                }
                Event::Saved(path) => {
                    self.status = format!("Saved {}", path.display());
                    self.unsaved = false;
                }
                Event::Failed(message) => {
                    self.error = Some(message);
                    self.status.clear();
                }
            }
            self.worker = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use autoremesher::{Island, Preview};

    #[test]
    fn partial_success_view_availability_and_worker_lifecycle() {
        let mut session = Session::default();
        assert!(View::ALL.iter().all(|v| !session.available(*v)));
        let (tx, rx) = mpsc::channel();
        session.worker = Some(rx);
        tx.send(Event::Loaded("a.obj".into(), Arc::default()))
            .unwrap();
        tx.send(Event::Progress(0.5, "Solving".into())).unwrap();
        session.poll();
        assert!(session.busy() && session.available(View::Source));
        assert_eq!(session.progress, 0.5);
        let mut preview = Preview::default();
        preview.isotropic.triangles.push([0, 1, 2]);
        preview.param.uvs.push(Default::default());
        let mut output = Output::default();
        output.islands.push(Island::default());
        output.islands.push(Island {
            preview: Some(preview),
            ..Island::default()
        });
        output.mesh.faces.push(vec![0, 1, 2, 3]);
        tx.send(Event::Generated(Arc::new(output))).unwrap();
        session.poll();
        assert!(session.unsaved && !session.busy());
        assert_eq!(session.view, View::Remeshed);
        assert!(session.available(View::Isotropic) && session.available(View::Param));
        assert!(!session.available(View::Decimated));
        session.worker = Some(rx_for(Event::Failed("Write error".into())));
        session.poll();
        assert!(session.unsaved && session.error.is_some());
        session.worker = Some(rx_for(Event::Saved("out.obj".into())));
        session.poll();
        assert!(!session.unsaved);
    }

    fn rx_for(event: Event) -> Receiver<Event> {
        let (tx, rx) = mpsc::channel();
        tx.send(event).unwrap();
        rx
    }
}
