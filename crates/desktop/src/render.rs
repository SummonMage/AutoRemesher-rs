//! The GL callback owns one immutable mesh upload until the selected view changes.
use crate::session::{Session, View};
use autoremesher::{Preview, TriMesh};
use eframe::{
    egui, egui_glow,
    glow::{self, HasContext},
};
use glam::{DVec3, Mat4, Vec2, Vec3};
use std::sync::{Arc, Mutex};

#[derive(Clone, Copy)]
pub struct Camera {
    angles: Vec2,
    pan: Vec2,
    zoom: f32,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            angles: Vec2::new(30_f32.to_radians(), -45_f32.to_radians()),
            pan: Vec2::ZERO,
            zoom: 1.,
        }
    }
}

impl Camera {
    fn interact(&mut self, response: &egui::Response) {
        if response.double_clicked() {
            *self = Self::default();
        }
        let delta = response.drag_delta();
        if response.dragged_by(egui::PointerButton::Secondary)
            || response.ctx.input(|i| i.modifiers.shift)
        {
            self.pan += Vec2::new(delta.x, -delta.y) * 2. / response.rect.height();
        } else {
            self.angles += Vec2::new(delta.y, delta.x) * 0.009;
        }
        if response.hovered() {
            let scale = response
                .ctx
                .input(|i| i.zoom_delta() * (i.smooth_scroll_delta.y * 0.004).exp());
            self.zoom = (self.zoom * scale).clamp(0.05, 100.);
        }
    }
}

// xyz, normal, uv, mode: surface / wire / UV / corrected UV / links / marker
type Vertex = [f32; 9];
fn vertex(p: Vec3, n: Vec3, uv: Vec2, mode: f32) -> Vertex {
    [p.x, p.y, p.z, n.x, n.y, n.z, uv.x, uv.y, mode]
}

#[derive(Default)]
struct Geometry {
    surface: Vec<Vertex>,
    edges: Vec<Vertex>,
    links: Vec<Vertex>,
    markers: Vec<Vertex>,
    center: DVec3,
    scale: f64,
}

impl Geometry {
    fn build(session: &Session) -> Self {
        let source = session.source.as_ref().unwrap();
        let mut min = DVec3::splat(f64::INFINITY);
        let mut max = -min;
        for &p in &source.vertices {
            min = min.min(p);
            max = max.max(p);
        }
        let mut g = Geometry {
            center: (min + max) * 0.5,
            scale: 1.55 / (max - min).max_element().max(f64::MIN_POSITIVE),
            ..Default::default()
        };
        if session.view == View::Source {
            g.triangles(source, None);
            return g;
        }
        let output = session.result.as_ref().unwrap();
        if session.view == View::Remeshed {
            let points = g.positions(&output.mesh.vertices);
            for face in &output.mesh.faces {
                for i in 2..face.len() {
                    let tri = [face[0], face[i - 1], face[i]].map(|j| points[j]);
                    g.triangle(tri, [Vec2::ZERO; 3], 0.);
                }
                g.outline(&points, face);
            }
        } else {
            for preview in output.islands.iter().filter_map(|i| i.preview.as_ref()) {
                match session.view {
                    View::Decimated => g.triangles(&preview.decimated, None),
                    View::Isotropic => g.triangles(&preview.isotropic, None),
                    View::Param => g.triangles(&preview.isotropic, Some(preview)),
                    _ => unreachable!(),
                }
            }
        }
        g
    }

    fn position(&self, p: DVec3) -> Vec3 {
        ((p - self.center) * self.scale).as_vec3()
    }

    fn positions(&self, vertices: &[DVec3]) -> Vec<Vec3> {
        vertices.iter().map(|&p| self.position(p)).collect()
    }

    fn outline(&mut self, points: &[Vec3], face: &[usize]) {
        for i in 0..face.len() {
            for j in [face[i], face[(i + 1) % face.len()]] {
                self.edges
                    .push(vertex(points[j], Vec3::ZERO, Vec2::ZERO, 1.));
            }
        }
    }

    fn triangle(&mut self, p: [Vec3; 3], uv: [Vec2; 3], mode: f32) {
        let n = (p[1] - p[0]).cross(p[2] - p[0]).normalize_or_zero();
        for j in 0..3 {
            self.surface.push(vertex(p[j], n, uv[j], mode));
        }
    }

    fn triangles(&mut self, mesh: &TriMesh, preview: Option<&Preview>) {
        let points = self.positions(&mesh.vertices);
        for (i, face) in mesh.triangles.iter().enumerate() {
            let p = face.map(|j| points[j]);
            if let Some(preview) = preview {
                let Some(uv) = preview.param.uvs.get(i) else {
                    continue;
                };
                let changed = preview
                    .param
                    .original_uvs
                    .get(i)
                    .is_some_and(|old| old != uv);
                self.triangle(p, uv.map(|v| v.as_vec2()), if changed { 3. } else { 2. });
            } else {
                self.triangle(p, [Vec2::ZERO; 3], 0.);
            }
            self.outline(&points, face);
        }
        if let Some(preview) = preview {
            for &(a, b, flag) in &preview.connections {
                for p in [a, b] {
                    self.links.push(vertex(
                        self.position(p),
                        Vec3::ZERO,
                        Vec2::ZERO,
                        4. + flag as f32,
                    ));
                }
            }
            for &i in &preview.param.singular {
                if let Some(&p) = points.get(i) {
                    self.markers.push(vertex(p, Vec3::ZERO, Vec2::ZERO, 7.));
                }
            }
        }
    }
}

const VERTEX: &str = r#"
layout(location=0) in vec3 position;
layout(location=1) in vec3 normal;
layout(location=2) in vec2 uv;
layout(location=3) in float mode;
uniform mat4 rotation;
uniform mat4 projection;
out vec3 N;
out vec2 UV;
flat out float kind;
void main() {
    N = mat3(rotation) * normal;
    UV = uv;
    kind = mode;
    gl_Position = projection * rotation * vec4(position, 1.);
    gl_PointSize = 9.;
}
"#;
const FRAGMENT: &str = r#"
in vec3 N;
in vec2 UV;
flat in float kind;
out vec4 color;
void main() {
    vec3 base = vec3(.75,.83,.91);
    float light = .5 + .5*abs(dot(N,normalize(vec3(-.35,.6,1.))));
    if (kind == 2. || kind == 3.) {
        vec2 dist = abs(fract(UV+.5)-.5) / max(fwidth(UV),vec2(.00001));
        base = mix(vec3(.04,.91,.21),kind == 3. ? vec3(.95,.4,.4) : vec3(1.,.99,.87),
                   smoothstep(.25,1.35,min(dist.x,dist.y)));
    }
    color = vec4(base*light,1.);
    if (kind == 1.) color = vec4(.13,.17,.22,1.);
    if (kind == 4.) color = vec4(1.);
    if (kind == 5.) color = vec4(.95,.1,.1,1.);
    if (kind == 6.) color = vec4(1.,.55,.05,1.);
    if (kind == 7.) {
        float r = length(gl_PointCoord-.5);
        if (r > .5) discard;
        color = vec4(vec3(1.-r*r*2.),1.);
    }
}
"#;

struct Renderer {
    program: glow::Program,
    vao: glow::VertexArray,
    buffers: [(glow::Buffer, i32); 4],
    embedded: bool,
}

impl Renderer {
    fn new(gl: &glow::Context) -> Result<Self, String> {
        // SAFETY: created and later painted/destroyed only on eframe's current GL context.
        unsafe {
            let embedded = gl.version().is_embedded;
            let version = if embedded {
                "#version 300 es\nprecision highp float;\n"
            } else {
                "#version 330 core\n"
            };
            let program = gl.create_program()?;
            for (kind, src) in [
                (glow::VERTEX_SHADER, VERTEX),
                (glow::FRAGMENT_SHADER, FRAGMENT),
            ] {
                let shader = gl.create_shader(kind)?;
                gl.shader_source(shader, &format!("{version}{src}"));
                gl.compile_shader(shader);
                if !gl.get_shader_compile_status(shader) {
                    return Err(gl.get_shader_info_log(shader));
                }
                gl.attach_shader(program, shader);
                gl.delete_shader(shader);
            }
            gl.link_program(program);
            if !gl.get_program_link_status(program) {
                return Err(gl.get_program_info_log(program));
            }
            let buffer = || gl.create_buffer().map(|b| (b, 0));
            Ok(Self {
                program,
                vao: gl.create_vertex_array()?,
                buffers: [buffer()?, buffer()?, buffer()?, buffer()?],
                embedded,
            })
        }
    }

    fn paint(
        &mut self,
        gl: &glow::Context,
        geometry: Option<&Geometry>,
        camera: Camera,
        aspect: f32,
        wire: bool,
    ) {
        let rotation =
            Mat4::from_rotation_x(camera.angles.x) * Mat4::from_rotation_y(camera.angles.y);
        let scale = camera.zoom * aspect.min(1.);
        let projection = Mat4::from_scale(Vec3::new(1. / aspect, 1., 1.))
            * Mat4::from_translation(camera.pan.extend(0.))
            * Mat4::from_scale(Vec3::new(scale, scale, -0.5));
        // SAFETY: the stride and offsets below match Vertex, draw counts match the
        // uploaded slices, and all handles belong to this callback's GL context.
        unsafe {
            gl.enable(glow::DEPTH_TEST);
            gl.depth_mask(true);
            gl.clear(glow::DEPTH_BUFFER_BIT);
            gl.depth_func(glow::LEQUAL);
            gl.use_program(Some(self.program));
            gl.bind_vertex_array(Some(self.vao));
            for (name, matrix) in [("rotation", rotation), ("projection", projection)] {
                gl.uniform_matrix_4_f32_slice(
                    gl.get_uniform_location(self.program, name).as_ref(),
                    false,
                    &matrix.to_cols_array(),
                );
            }
            if !self.embedded {
                gl.enable(glow::PROGRAM_POINT_SIZE);
            }
            gl.enable(glow::POLYGON_OFFSET_FILL);
            gl.polygon_offset(1., 1.);
            for (index, (buffer, count)) in self.buffers.iter_mut().enumerate() {
                gl.bind_buffer(glow::ARRAY_BUFFER, Some(*buffer));
                if let Some(g) = geometry {
                    let vertices = [&g.surface, &g.edges, &g.links, &g.markers][index];
                    *count = vertices.len() as i32;
                    gl.buffer_data_u8_slice(
                        glow::ARRAY_BUFFER,
                        bytemuck::cast_slice(vertices),
                        glow::STATIC_DRAW,
                    );
                }
                if *count == 0 || (index == 1 && !wire) {
                    continue;
                }
                for (loc, size, offset) in [(0, 3, 0), (1, 3, 12), (2, 2, 24), (3, 1, 32)] {
                    gl.enable_vertex_attrib_array(loc);
                    gl.vertex_attrib_pointer_f32(loc, size, glow::FLOAT, false, 36, offset);
                }
                gl.draw_arrays(
                    [glow::TRIANGLES, glow::LINES, glow::LINES, glow::POINTS][index],
                    0,
                    *count,
                );
            }
            gl.disable(glow::POLYGON_OFFSET_FILL);
            if !self.embedded {
                gl.disable(glow::PROGRAM_POINT_SIZE);
            }
            gl.disable(glow::DEPTH_TEST);
            gl.bind_vertex_array(None);
            gl.bind_buffer(glow::ARRAY_BUFFER, None);
            gl.use_program(None);
        }
    }
}

pub struct Viewport {
    renderer: Arc<Mutex<Renderer>>,
    uploaded: Option<(u64, View)>,
    pub camera: Camera,
    pub wire: bool,
}

impl Viewport {
    pub fn new(gl: &glow::Context) -> Result<Self, String> {
        Ok(Self {
            renderer: Arc::new(Mutex::new(Renderer::new(gl)?)),
            uploaded: None,
            camera: Camera::default(),
            wire: true,
        })
    }

    pub fn draw(&mut self, ui: &mut egui::Ui, session: &Session) {
        let (rect, response) =
            ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        self.camera.interact(&response);
        let camera = self.camera;
        let key = (session.revision, session.view);
        let geometry = (self.uploaded != Some(key)).then(|| Geometry::build(session));
        self.uploaded = Some(key);
        let wire = self.wire && session.view != View::Param;
        let renderer = self.renderer.clone();
        ui.painter().add(egui::PaintCallback {
            rect,
            callback: Arc::new(egui_glow::CallbackFn::new(move |_, painter| {
                renderer.lock().unwrap().paint(
                    painter.gl(),
                    geometry.as_ref(),
                    camera,
                    rect.aspect_ratio(),
                    wire,
                );
            })),
        });
    }

    pub fn destroy(&self, gl: &glow::Context) {
        let r = self.renderer.lock().unwrap();
        // SAFETY: eframe calls on_exit once, while the owning context is current.
        unsafe {
            gl.delete_program(r.program);
            gl.delete_vertex_array(r.vao);
            for (b, _) in r.buffers {
                gl.delete_buffer(b);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use autoremesher::{Island, Output, PolyMesh};

    #[test]
    fn quad_diagonal_hidden_and_preview_overlays_preserved() {
        let mesh = TriMesh {
            vertices: vec![DVec3::ZERO, DVec3::X, DVec3::ONE, DVec3::Y],
            triangles: vec![[0, 1, 2], [0, 2, 3]],
        };
        let mut preview = Preview {
            isotropic: mesh.clone(),
            ..Default::default()
        };
        preview.param.uvs = vec![Default::default(); 2];
        preview.param.singular.push(0);
        preview.connections.push((DVec3::ZERO, DVec3::X, 2));
        let mut out = Output {
            mesh: PolyMesh {
                vertices: mesh.vertices.clone(),
                faces: vec![vec![0, 1, 2, 3]],
            },
            ..Default::default()
        };
        out.islands.push(Island {
            preview: Some(preview),
            ..Default::default()
        });
        let mut s = Session::default();
        s.source = Some(Arc::new(mesh));
        s.result = Some(Arc::new(out));
        s.view = View::Remeshed;
        let quad = Geometry::build(&s);
        assert_eq!((quad.surface.len(), quad.edges.len()), (6, 8));
        s.view = View::Param;
        let param = Geometry::build(&s);
        assert_eq!(param.markers.len(), 1);
        assert_eq!(param.links[1][8], 6.);
        assert_eq!(param.surface[0][8], 2.);
    }
}
