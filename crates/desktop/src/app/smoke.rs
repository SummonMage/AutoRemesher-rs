//! Run with xvfb-run -a cargo test -p autoremesher-desktop linux_smoke -- --ignored
use super::*;
use std::time::Instant;
use winit::platform::x11::EventLoopBuilderExtX11;

struct Smoke {
    app: App,
    start: Instant,
    next_view: usize,
    capturing: bool,
    path: PathBuf,
}

impl eframe::App for Smoke {
    fn update(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        if self.app.quitting {
            return;
        }
        assert!(
            self.start.elapsed() < Duration::from_secs(90),
            "desktop smoke timed out"
        );
        self.app.update(ctx, frame);
        ctx.request_repaint();
        let session = &mut self.app.session;
        if session.busy() {
            return;
        }
        assert!(session.error.is_none(), "{:?}", session.error);
        if self.capturing {
            let Some(image) = ctx.input(|i| {
                i.events.iter().find_map(|event| {
                    if let egui::Event::Screenshot { image, .. } = event {
                        Some(image.clone())
                    } else {
                        None
                    }
                })
            }) else {
                return;
            };
            // Check the viewport only, not menus or labels. A blank or failed
            // GL callback should not count as a successful view switch.
            let [width, height] = image.size;
            let bright = image
                .pixels
                .chunks(width)
                .skip(height / 4)
                .take(height / 2)
                .flat_map(|row| &row[width / 3..width * 9 / 10])
                .filter(|pixel| pixel.g() > 80)
                .count();
            eprintln!("{:?}: {bright} lit pixels", session.view);
            assert!(bright > 1000);
            self.capturing = false;
            self.next_view += 1;
        }
        if let Some(&view) = View::ALL.get(self.next_view) {
            assert!(session.available(view), "missing {view:?}");
            if session.view != view {
                session.view = view;
                return;
            }
            ctx.send_viewport_cmd(ViewportCommand::Screenshot(Default::default()));
            self.capturing = true;
        } else if self.next_view == View::ALL.len() {
            self.app.request(Action::Regenerate, ctx);
            assert!(matches!(self.app.confirm.take(), Some(Action::Regenerate)));
            self.app.execute(Action::Regenerate, ctx);
            self.next_view += 1;
        } else if session.unsaved {
            session.start(Job::Save(self.path.clone()));
        } else {
            assert!(
                !autoremesher_obj::load(&self.path)
                    .unwrap()
                    .triangles
                    .is_empty()
            );
            std::fs::remove_file(&self.path).unwrap();
            self.app.execute(Action::Quit, ctx);
        }
    }

    fn on_exit(&mut self, gl: Option<&eframe::glow::Context>) {
        self.app.on_exit(gl);
    }
}

#[test]
#[ignore = "requires X11 and OpenGL (e.g. Xvfb + Mesa)"]
fn linux_smoke() {
    let options = eframe::NativeOptions {
        depth_buffer: 24,
        viewport: egui::ViewportBuilder::default().with_inner_size([1150., 760.]),
        event_loop_builder: Some(Box::new(|b| {
            b.with_x11().with_any_thread(true);
        })),
        ..Default::default()
    };
    eframe::run_native(
        "Desktop smoke",
        options,
        Box::new(|cc| {
            let mut app = App::new(cc, None)?;
            app.session.options.target_quads = 1000;
            app.session.start(Job::Open(
                PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/cube.obj"),
            ));
            Ok(Box::new(Smoke {
                app,
                start: Instant::now(),
                next_view: 0,
                capturing: false,
                path: std::env::temp_dir()
                    .join(format!("autoremesher-smoke-{}.obj", std::process::id())),
            }))
        }),
    )
    .unwrap();
}
