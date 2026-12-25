use crate::{
    render::Viewport,
    session::{Job, Session, View},
};
use eframe::egui::{self, Key, Ui, ViewportCommand};
use std::{path::PathBuf, time::Duration};

enum Action {
    Open(PathBuf),
    Regenerate,
    Quit,
}

#[cfg(all(test, target_os = "linux"))]
mod smoke;

pub struct App {
    session: Session,
    viewport: Viewport,
    confirm: Option<Action>,
    quitting: bool,
    about: bool,
    debug: bool,
}

fn dialog() -> rfd::FileDialog {
    rfd::FileDialog::new().add_filter("Wavefront OBJ", &["obj"])
}

fn settings(ui: &mut Ui, options: &mut autoremesher::Options) {
    ui.horizontal(|ui| {
        ui.heading("Remeshing");
        if ui.small_button("Defaults").clicked() {
            *options = Default::default();
        }
    });
    ui.spacing_mut().slider_width = 156.;
    ui.label("Target Quads");
    ui.add(egui::Slider::new(&mut options.target_quads, 1000..=1_000_000).logarithmic(true))
        .on_hover_text("Desired number of faces in the output");
    for (label, value, range, hint) in [
        (
            "Edge Scaling",
            &mut options.edge_scaling,
            1.0..=4.0,
            "Increase for longer, coarser edges",
        ),
        (
            "Sharp Edge",
            &mut options.sharp_edge,
            30.0..=180.0,
            "Preserve edges with a larger dihedral angle (degrees)",
        ),
        (
            "Smooth Normal",
            &mut options.smooth_normal,
            0.0..=180.0,
            "Normal smoothing angle in degrees; zero keeps facets",
        ),
        (
            "Adaptivity",
            &mut options.adaptivity,
            0.0..=1.0,
            "Concentrate smaller faces in high-curvature regions",
        ),
        (
            "Anisotropy",
            &mut options.anisotropy,
            0.0..=1.0,
            "Allow stretching along principal curvature directions",
        ),
    ] {
        ui.label(label);
        ui.add(egui::Slider::new(value, range).max_decimals(2))
            .on_hover_text(hint);
    }
}

impl App {
    pub fn new(cc: &eframe::CreationContext<'_>, input: Option<PathBuf>) -> Result<Self, String> {
        cc.egui_ctx.set_visuals(egui::Visuals::dark());
        let viewport = Viewport::new(cc.gl.as_ref().ok_or("OpenGL context unavailable")?)?;
        let mut session = Session::default();
        if let Some(path) = input {
            session.start(Job::Open(path));
        }
        Ok(Self {
            session,
            viewport,
            confirm: None,
            quitting: false,
            about: false,
            debug: false,
        })
    }

    fn request(&mut self, action: Action, ctx: &egui::Context) {
        if self.session.unsaved {
            self.confirm = Some(action);
        } else {
            self.execute(action, ctx);
        }
    }

    fn execute(&mut self, action: Action, ctx: &egui::Context) {
        match action {
            Action::Open(path) => self.session.start(Job::Open(path)),
            Action::Regenerate => self.session.start(Job::Regenerate),
            Action::Quit => {
                self.quitting = true;
                ctx.send_viewport_cmd(ViewportCommand::Close);
            }
        }
    }

    fn open(&mut self, ctx: &egui::Context) {
        if let Some(path) = dialog().pick_file() {
            self.request(Action::Open(path), ctx);
        }
    }

    fn save(&mut self) {
        let path = &self.session.path;
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let mut picker = dialog().set_file_name(format!("{stem}_remeshed.obj"));
        if let Some(parent) = path.parent() {
            picker = picker.set_directory(parent);
        }
        if let Some(mut output) = picker.save_file() {
            if output.extension().is_none() {
                output.set_extension("obj");
            }
            self.session.start(Job::Save(output));
        }
    }

    fn toolbar(&mut self, ui: &mut Ui) {
        let ready = !self.session.busy();
        ui.horizontal(|ui| {
            if ui
                .add_enabled(ready, egui::Button::new("Open"))
                .on_hover_text("Ctrl+O")
                .clicked()
            {
                self.open(ui.ctx());
            }
            if ui
                .add_enabled(
                    ready && self.session.result.is_some(),
                    egui::Button::new("Save"),
                )
                .on_hover_text("Ctrl+S")
                .clicked()
            {
                self.save();
            }
            ui.separator();
            for view in View::ALL {
                ui.add_enabled_ui(self.session.available(view), |ui| {
                    ui.selectable_value(&mut self.session.view, view, format!("{view:?}"));
                });
            }
            ui.separator();
            ui.add_enabled_ui(self.session.view != View::Param, |ui| {
                ui.checkbox(&mut self.viewport.wire, "Wireframe")
                    .on_hover_text("W");
            });
            if ui
                .button("Fit")
                .on_hover_text("F or double click")
                .clicked()
            {
                self.viewport.camera = Default::default();
            }
            ui.menu_button("Help", |ui| {
                if ui.button("About").clicked() {
                    self.about = true;
                    ui.close_menu();
                }
                if ui.button("Debug").clicked() {
                    self.debug = true;
                    ui.close_menu();
                }
                ui.hyperlink_to("Homepage", "https://autoremesher.dust3d.org/");
                ui.hyperlink_to(
                    "Source repository",
                    "https://github.com/huxingyi/autoremesher",
                );
                ui.hyperlink_to(
                    "Report an issue",
                    "https://github.com/huxingyi/autoremesher/issues",
                );
            });
        });
    }

    fn sidebar(&mut self, ui: &mut Ui) {
        let ready = !self.session.busy();
        ui.add_enabled_ui(ready, |ui| {
            settings(ui, &mut self.session.options);
            ui.add_space(12.);
            if ui
                .add_enabled(
                    self.session.source.is_some(),
                    egui::Button::new("Regenerate").min_size(egui::vec2(ui.available_width(), 32.)),
                )
                .clicked()
            {
                self.request(Action::Regenerate, ui.ctx());
            }
        });
        ui.separator();
        if let Some(source) = &self.session.source {
            ui.strong(
                self.session
                    .path
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy(),
            );
            ui.label(format!("Source: {} triangles", source.triangles.len()));
        }
        if let Some(output) = &self.session.result {
            let faces = &output.mesh.faces;
            let quads = faces.iter().filter(|f| f.len() == 4).count();
            ui.label(format!("Output: {} vertices", output.mesh.vertices.len()));
            ui.label(format!(
                "{} faces · {quads} quads ({:.1}%)",
                faces.len(),
                100. * quads as f64 / faces.len().max(1) as f64
            ));
            let stats = &output.stats;
            ui.label(format!(
                "{} islands · {} decimated",
                output.islands.len(),
                stats.decimated_islands
            ));
            if stats.decimated_islands > 0 {
                ui.label(format!(
                    "{} → {} triangles",
                    stats.decimated_before, stats.decimated_after
                ));
            }
            for (i, island) in output.islands.iter().enumerate() {
                if let Some(err) = &island.error {
                    ui.colored_label(
                        ui.visuals().warn_fg_color,
                        format!("Island {}: {err}", i + 1),
                    );
                }
            }
        }
        if !ready {
            ui.add(
                egui::ProgressBar::new(self.session.progress)
                    .show_percentage()
                    .animate(true),
            );
        }
        ui.label(&self.session.status);
        if let Some(message) = &self.session.error {
            ui.colored_label(ui.visuals().error_fg_color, message);
        }
    }

    fn dialogs(&mut self, ctx: &egui::Context) {
        if self.confirm.is_some() {
            let modal = egui::Modal::new("Discard".into()).show(ctx, |ui| {
                ui.heading("Discard unsaved mesh?");
                ui.label("Save the remeshed OBJ before continuing if you want to keep it.");
                ui.horizontal(|ui| {
                    if ui.button("Cancel").clicked() {
                        self.confirm = None;
                    }
                    if ui.button("Discard").clicked() {
                        let action = self.confirm.take().unwrap();
                        self.execute(action, ctx);
                    }
                });
            });
            if modal.should_close() {
                self.confirm = None;
            }
        }
        egui::Window::new("About").open(&mut self.about).show(ctx, |ui| {
            ui.heading(concat!("AutoRemesher ",env!("CARGO_PKG_VERSION")));
            ui.label("Automatic quadrilateral remeshing · Rust edition");
            ui.label("Open or drop an OBJ to start. Change settings and regenerate to try another resolution.");
            ui.label("Drag to rotate · Right drag or Shift+drag to pan · Scroll to zoom · Double click to fit");
            ui.label("Param: green UV grid, red corrected triangles, white singularity markers.");
        });
        egui::Window::new("Debug")
            .open(&mut self.debug)
            .vscroll(true)
            .show(ctx, |ui| {
                ui.monospace(format!("{:#?}", self.session.options));
                if let Some(out) = &self.session.result {
                    ui.monospace(format!("{:#?}", out.stats));
                }
                if let Some(error) = &self.session.error {
                    ui.monospace(error);
                }
            });
    }

    fn input(&mut self, ctx: &egui::Context) {
        if !self.quitting
            && ctx.input(|i| i.viewport().close_requested())
            && (self.session.busy() || self.session.unsaved)
        {
            ctx.send_viewport_cmd(ViewportCommand::CancelClose);
            if !self.session.busy() {
                self.confirm = Some(Action::Quit);
            }
            return;
        }
        if self.confirm.is_some() || self.session.busy() {
            return;
        }
        if let Some(path) = ctx.input(|i| i.raw.dropped_files.iter().find_map(|f| f.path.clone())) {
            self.request(Action::Open(path), ctx);
        } else if !ctx.wants_keyboard_input() {
            if ctx.input(|i| i.modifiers.command && i.key_pressed(Key::O)) {
                self.open(ctx);
            } else if self.session.result.is_some()
                && ctx.input(|i| i.modifiers.command && i.key_pressed(Key::S))
            {
                self.save();
            } else if ctx.input(|i| i.modifiers.is_none() && i.key_pressed(Key::F)) {
                self.viewport.camera = Default::default();
            } else if ctx.input(|i| i.modifiers.is_none() && i.key_pressed(Key::W)) {
                self.viewport.wire = !self.viewport.wire;
            }
        }
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _: &mut eframe::Frame) {
        let revision = self.session.revision;
        self.session.poll();
        if revision != self.session.revision && self.session.view == View::Source {
            self.viewport.camera = Default::default();
        }
        self.input(ctx);
        let title = format!(
            "AutoRemesher {} {}{}",
            env!("CARGO_PKG_VERSION"),
            self.session.path.display(),
            if self.session.unsaved { " *" } else { "" }
        );
        ctx.send_viewport_cmd(ViewportCommand::Title(title));
        egui::TopBottomPanel::top("toolbar").show(ctx, |ui| self.toolbar(ui));
        egui::SidePanel::left("settings")
            .exact_width(250.)
            .show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| self.sidebar(ui));
            });
        egui::TopBottomPanel::bottom("status").show(ctx,|ui|{
            ui.small("Drag to rotate    ·    Right drag to pan    ·    Scroll to zoom    ·    Double click to fit");
        });
        egui::CentralPanel::default().show(ctx, |ui| {
            if self.session.source.is_some() {
                self.viewport.draw(ui, &self.session);
            } else {
                ui.centered_and_justified(|ui| {
                    if self.session.busy() {
                        ui.spinner();
                    } else {
                        ui.heading("Open or drop a Wavefront OBJ");
                    }
                });
            }
        });
        self.dialogs(ctx);
        if self.session.busy() {
            ctx.request_repaint_after(Duration::from_millis(33));
        }
    }

    fn on_exit(&mut self, gl: Option<&eframe::glow::Context>) {
        if let Some(gl) = gl {
            self.viewport.destroy(gl);
        }
    }
}
