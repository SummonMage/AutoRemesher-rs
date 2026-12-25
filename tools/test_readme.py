"""Run the README's Rust example against this checkout, even after cargo check."""
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ReadmeTest(unittest.TestCase):
    def test_rust_example_matches_cli(self):
        source, = re.findall(r"^```rust\n(.*?)^```$", (ROOT / "README.md").read_text(),
                             re.MULTILINE | re.DOTALL)
        build = subprocess.check_output(
            ["cargo", "build", "--locked", "--release", "--message-format=json-render-diagnostics",
             "-p", "autoremesher", "-p", "autoremesher-obj", "-p", "autoremesher-cli"],
            cwd=ROOT, text=True,
        )
        # Nightly Cargo can give each dependency its own output directory.
        # Its .rlib may contain only a metadata stub, so pass the matching
        # .rmeta from the same build to rustc as well as the linked code.
        libraries = {}
        directories = set()
        cli = None
        for artifact in map(json.loads, build.splitlines()):
            if artifact["reason"] != "compiler-artifact":
                continue
            name = artifact["target"]["name"]
            if name == "autoremesher" and artifact["executable"]:
                cli = artifact["executable"]
            for path in map(Path, artifact["filenames"]):
                if path.suffix in (".rlib", ".so", ".dylib", ".dll"):
                    directories.add(path.parent)
                if path.suffix == ".rlib":
                    libraries[name] = [path]
                    metadata = path.with_suffix(".rmeta")
                    if str(metadata) in artifact["filenames"]:
                        libraries[name].append(metadata)

        self.assertIsNotNone(cli)
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            example = work / "example"
            command = ["rustc", "--edition=2024", "--crate-name=readme_example", "-", "-o", example]
            for directory in sorted(directories):
                command.extend(["-L", f"dependency={directory}"])
            for name in ("autoremesher", "autoremesher_obj"):
                for path in libraries[name]:
                    command.extend(["--extern", f"{name}={path}"])
            subprocess.run(command, cwd=ROOT, input=source, text=True, check=True)
            shutil.copyfile(ROOT / "fixtures/cube.obj", work / "input.obj")
            subprocess.run([example], cwd=work, check=True)
            subprocess.run([cli, "-i", "input.obj", "-t", "1000", "-o", "cli.obj"],
                           cwd=work, check=True, capture_output=True)
            output = (work / "output.obj").read_bytes()
            self.assertIn(b"\nf ", output)
            self.assertTrue(output == (work / "cli.obj").read_bytes(), "OBJ differs from CLI")
