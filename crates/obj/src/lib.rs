//! Wavefront OBJ mesh I/O.
use autoremesher::{PolyMesh, TriMesh, Triangle, Vec2, Vec3};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error(transparent)]
    Io(#[from] io::Error),
    #[error("OBJ line {line}: {reason}")]
    Syntax { line: usize, reason: &'static str },
    #[error("OBJ contains no faces")]
    Empty,
    #[error("invalid output mesh: {0}")]
    InvalidOutput(&'static str),
}

/// Read positions and faces across all objects and groups. Texture coordinates,
/// normals and material assignments are not used by the remesher. Input
/// coordinates are rounded to single precision to match tinyobjloader.
pub fn load(path: impl AsRef<Path>) -> Result<TriMesh, Error> {
    parse(BufReader::new(File::open(path)?))
}

fn parse(reader: impl BufRead) -> Result<TriMesh, Error> {
    let mut mesh = TriMesh::default();
    let mut face = Vec::new();
    for (index, line) in reader.lines().enumerate() {
        let line = line?;
        let mut words = line.split('#').next().unwrap().split_whitespace();
        let syntax = |reason| Error::Syntax {
            line: index + 1,
            reason,
        };
        match words.next() {
            Some("v") => {
                let mut position = Vec3::ZERO;
                for coordinate in position.as_mut() {
                    *coordinate = words
                        .next()
                        // Match tinyobjloader's default real_t conversion once
                        // at the OBJ boundary. Engine coordinates remain f64.
                        .and_then(|s| s.parse::<f32>().ok().map(f64::from))
                        .ok_or_else(|| syntax("expected three vertex coordinates"))?;
                }
                if !position.is_finite() {
                    return Err(syntax("non-finite vertex"));
                }
                mesh.vertices.push(position);
            }
            Some("f") => {
                face.clear();
                for word in words {
                    let raw = word
                        .split('/')
                        .next()
                        .unwrap()
                        .parse::<isize>()
                        .map_err(|_| syntax("invalid vertex index"))?;
                    let count = mesh.vertices.len();
                    let vertex = if raw < 0 {
                        count.checked_add_signed(raw)
                    } else {
                        (raw as usize).checked_sub(1)
                    };
                    face.push(
                        vertex
                            .filter(|&i| i < count)
                            .ok_or_else(|| syntax("vertex index out of range"))?,
                    );
                }
                triangulate(&mesh.vertices, &mut face, &mut mesh.triangles).map_err(syntax)?;
            }
            _ => {}
        }
    }
    if mesh.triangles.is_empty() {
        return Err(Error::Empty);
    }
    Ok(mesh)
}

fn triangulate(
    vertices: &[Vec3],
    face: &mut Vec<usize>,
    out: &mut Vec<Triangle>,
) -> Result<(), &'static str> {
    if face.len() < 3 {
        return Err("expected at least three vertices per face");
    }
    let origin = vertices[face[0]];
    let normal = face[1..]
        .windows(2)
        .map(|pair| (vertices[pair[0]] - origin).cross(vertices[pair[1]] - origin))
        .sum::<Vec3>();
    if !normal.is_finite() || normal == Vec3::ZERO {
        return Err("degenerate face");
    }
    if face.len() == 3 {
        out.push([face[0], face[1], face[2]]);
        return Ok(());
    }

    // Project onto the plane with greatest signed area. Clip ears in input
    // order rather than using a fan, which can overlap outside a concavity.
    let axis = normal.abs().max_position();
    let sign = normal[axis].signum();
    let project = |i: usize| {
        let p = vertices[i] - origin;
        Vec2::new(p[(axis + 1) % 3], p[(axis + 2) % 3])
    };
    let turn = |a: Vec2, b: Vec2, c: Vec2| sign * (b - a).perp_dot(c - a);
    while face.len() >= 3 {
        let n = face.len();
        let mut clipped = false;
        for i in 0..n {
            let ear = [face[i], face[(i + 1) % n], face[(i + 2) % n]];
            let [a, b, c] = ear.map(project);
            if turn(a, b, c) <= 0.0 {
                continue;
            }
            if face.iter().any(|&v| {
                let p = project(v);
                !ear.contains(&v)
                    && turn(a, b, p) >= 0.0
                    && turn(b, c, p) >= 0.0
                    && turn(c, a, p) >= 0.0
            }) {
                continue;
            }
            out.push(ear);
            face.remove((i + 1) % n);
            clipped = true;
            break;
        }
        if !clipped {
            return Err("cannot triangulate polygon");
        }
    }
    Ok(())
}

/// Write one-based polygon faces without triangulating or reordering them.
pub fn save(path: impl AsRef<Path>, mesh: &PolyMesh) -> Result<(), Error> {
    if mesh.faces.is_empty() {
        return Err(Error::Empty);
    }
    if mesh.vertices.iter().any(|p| !p.is_finite()) {
        return Err(Error::InvalidOutput("non-finite vertex"));
    }
    for face in &mesh.faces {
        if face.len() < 3 || face.iter().any(|&v| v >= mesh.vertices.len()) {
            return Err(Error::InvalidOutput("invalid polygon indices"));
        }
    }
    let mut writer = BufWriter::new(File::create(path)?);
    for p in &mesh.vertices {
        writeln!(writer, "v {} {} {}", p.x, p.y, p.z)?;
    }
    for face in &mesh.faces {
        write!(writer, "f")?;
        for v in face {
            write!(writer, " {}", v + 1)?;
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indices_are_global_but_negative_indices_are_relative_to_each_face() {
        let text = "o A\nv 0 0 0\nv 1 0 0\nv 0 1 0\nvn 0 0 1\n\
                    f -3//1 -2//1 -1//1 # normal\no B\nv 0 0 1\ng C\n\
                    vt 0 0\nf 1/1/1 2/1/1 -1/1/1\n";
        let mesh = parse(text.as_bytes()).unwrap();
        assert_eq!(mesh.triangles, [[0, 1, 2], [0, 1, 3]]);
    }

    #[test]
    fn invalid_output_does_not_truncate_existing_file() {
        let path = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(path.path(), "existing").unwrap();
        let mesh = PolyMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            faces: vec![vec![0, 1, 3]],
        };
        assert!(matches!(
            save(path.path(), &mesh),
            Err(Error::InvalidOutput(_))
        ));
        assert_eq!(std::fs::read_to_string(path.path()).unwrap(), "existing");
    }

    #[test]
    fn round_trip_concave_polygon_and_triangle() {
        let path = tempfile::NamedTempFile::new().unwrap();
        let mesh = PolyMesh {
            vertices: [(0., 0.), (0., 2.), (1., 0.5), (2., 2.), (2., 0.)]
                .map(|(y, z)| Vec3::new(0.123456789012345, y, z))
                .to_vec(),
            faces: vec![vec![0, 1, 2, 3, 4], vec![3, 2, 1]],
        };
        save(path.path(), &mesh).unwrap();
        assert!(
            std::fs::read_to_string(path.path())
                .unwrap()
                .ends_with("f 1 2 3 4 5\nf 4 3 2\n")
        );
        let decoded = load(path.path()).unwrap();
        let rounded: Vec<_> = mesh
            .vertices
            .iter()
            .map(|v| v.as_vec3().as_dvec3())
            .collect();
        assert_eq!(decoded.vertices, rounded);
        assert!(
            std::fs::read_to_string(path.path())
                .unwrap()
                .contains("0.123456789012345")
        );
        assert_eq!(decoded.triangles.len(), 4);
        let areas: Vec<_> = decoded
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| mesh.vertices[v]);
                (b - a).cross(c - a).x / 2.
            })
            .collect();
        assert!(areas[..3].iter().all(|&a| a < 0.));
        assert_eq!(areas[..3].iter().sum::<f64>(), -2.5);
        assert_eq!(decoded.triangles[3], [3, 2, 1]);
    }

    #[test]
    fn rejects_malformed_geometry() {
        for line in [
            "v NaN 0 0",
            "v 0 0",
            "f 0 1 2",
            "f -4 1 2",
            "f 1 2 4",
            "f a 1 2",
            "f 1 2",
            "f 1 1 2",
        ] {
            let text = format!("v 0 0 0\nv 1 0 0\nv 0 1 0\n{line}");
            assert!(
                matches!(parse(text.as_bytes()), Err(Error::Syntax { line: 4, .. })),
                "{line}"
            );
        }
        assert!(matches!(parse(&b""[..]), Err(Error::Empty)));
    }
}
