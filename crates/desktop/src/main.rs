#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod app;
mod render;
mod session;

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_inner_size([1150., 760.])
            .with_min_inner_size([720., 460.]),
        depth_buffer: 24,
        ..Default::default()
    };
    eframe::run_native(
        "AutoRemesher",
        options,
        Box::new(|cc| {
            Ok(Box::new(app::App::new(
                cc,
                std::env::args_os().nth(1).map(Into::into),
            )?))
        }),
    )
}
