use std::path::{Path, PathBuf};
use std::process::Command;

fn command(input: &str, output: &Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_autoremesher"));
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures");
    cmd.arg("-i")
        .arg(fixtures.join(input))
        .arg("-o")
        .arg(output);
    cmd
}

#[test]
fn rejects_invalid_arguments_and_files_before_saving() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("out.obj");
    for (input, args) in [
        ("grid.obj", &["-t", "0"][..]),
        ("grid.obj", &["--sharp-edge", "29"]),
        ("grid.obj", &["--edge-scaling", "NaN"]),
        ("grid.obj", &["--adaptivity", "oops"]),
        ("grid.obj", &["--anisotropy", "1.1"]),
        ("grid.obj", &["--smooth-normal", "181"]),
        ("missing.obj", &[]),
        ("malformed.obj", &[]),
        ("degenerate.obj", &[]),
    ] {
        let result = command(input, &output).args(args).output().unwrap();
        assert!(!result.status.success(), "{input} {args:?}");
        assert!(!result.stderr.is_empty());
        assert!(!output.exists());
    }
}

#[test]
fn failures_to_write_output_or_report_are_errors() {
    let directory = tempfile::tempdir().unwrap();
    // A directory in place of a file fails even when running as root.
    let out = command("grid.obj", directory.path())
        .args(["-t", "128"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Failed to write"));
    let output = directory.path().join("out.obj");
    let out = command("grid.obj", &output)
        .args(["-t", "128", "--report"])
        .arg(directory.path())
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Failed to write report"));
    assert!(output.is_file());
}

#[test]
fn produces_obj_summary_and_report() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("out.obj");
    let report = directory.path().join("report.txt");
    let result = command("grid.obj", &output)
        .args([
            "-t",
            "128",
            "--smooth-normal",
            "15",
            "--anisotropy",
            "0.5",
            "-r",
        ])
        .arg(&report)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let obj = std::fs::read_to_string(output).unwrap();
    let vertices = obj.lines().filter(|l| l.starts_with("v ")).count();
    let faces: Vec<_> = obj.lines().filter(|l| l.starts_with("f ")).collect();
    let quads = faces
        .iter()
        .filter(|l| l.split_whitespace().count() == 5)
        .count();
    assert!(vertices > 0 && quads > 0);
    let summary = String::from_utf8(result.stdout).unwrap();
    assert!(String::from_utf8_lossy(&result.stderr).contains("Progress: 100%"));
    assert!(summary.starts_with(&format!(
        "Vertices: {vertices}\nQuads: {quads}\nNon-quads: {}\nTotal time: ",
        faces.len() - quads,
    )));
    let text = std::fs::read_to_string(report).unwrap();
    assert!(text.contains(&summary));
    for field in [
        "Target quads: 128",
        "Smooth normal degrees: 15",
        "Anisotropy: 0.5",
        "Phase breakdown:",
        "Islands: 1, input triangles:",
        "Mesh simplifier:",
        "Total remesh:",
    ] {
        assert!(text.contains(field), "{text}");
    }
}
