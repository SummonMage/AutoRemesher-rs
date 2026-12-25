import tempfile
import unittest
from pathlib import Path

from compare import ROOT, check_report, compare
from metrics import Mesh, triangle2


class MetricsTests(unittest.TestCase):
    def test_distances(self):
        tri = (0, 0, 0), (1, 0, 0), (0, 1, 0)
        self.assertAlmostEqual(9, triangle2((0.1, 0.1, 3), *tri))
        self.assertAlmostEqual(0.5, triangle2((1, 1, 0), *tri))
        self.assertAlmostEqual(2, triangle2((-1, -1, 0), *tri))
        self.assertAlmostEqual(1, triangle2((1, 1, 0), tri[0], tri[1], tri[1]))

    def test_corpus(self):
        def stats(name):
            return Mesh(ROOT / "fixtures" / f"{name}.obj").stats()

        self.assertEqual(1, stats("grid")["boundary_loops"])
        self.assertEqual(2, stats("point_touch")["components"])
        self.assertEqual(0, stats("torus")["euler"])
        self.assertEqual(1, stats("non_manifold")["nonmanifold_edges"])
        self.assertEqual(1, stats("degenerate")["degenerate_faces"])
        with self.assertRaises(ValueError):
            stats("malformed")

    def test_comparison(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "mesh.obj"
            vertices = "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\n"
            path.write_text(vertices + "f 1 2 3 4\n")
            quad = Mesh(path)
            self.assertEqual(1, quad.stats()["area"])
            self.assertEqual([], compare(quad, quad, quad.diagonal)[1])
            path.write_text(vertices + "f 1 2 3\nf 3 1 4\n")
            bad = Mesh(path)
            self.assertEqual(1, bad.stats()["winding_errors"])
            self.assertIn("quad_fraction", compare(quad, bad, quad.diagonal)[1])
            path.write_text(vertices + "f 1 2 3\n")
            delta, failures = compare(quad, Mesh(path), quad.diagonal)
            self.assertAlmostEqual(0.5, delta["reference_to_rust"])
            self.assertAlmostEqual(0, delta["rust_to_reference"])
            self.assertIn("distance", failures)
            self.assertIn("area", failures)
            for bad in ["v nan 0 0", "f 0 1 2", "f 1 2 1", "f 1 2"]:
                path.write_text(vertices + bad)
                with self.assertRaises(ValueError):
                    Mesh(path)

    def test_report(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "report.txt"
            summary = "Vertices: 8\nQuads: 0\nNon-quads: 12\n"
            path.write_text("Input file: in.obj\nOutput file: out.obj\nTarget quads: 128\n"
                            "Edge scaling: 1\nSharp edge degrees: 90\nSmooth normal degrees: 0\n"
                            "Adaptivity: 1\nAnisotropy: 1\nTotal time: 0.001 seconds\n" + summary)
            values = (path, "in.obj", "out.obj", Mesh(ROOT / "fixtures/cube.obj").stats())
            self.assertEqual(0.001, check_report(*values, summary, 128, {}))
            with self.assertRaises(ValueError):
                check_report(*values, "", 128, {})
            with self.assertRaises(ValueError):
                check_report(*values, summary, 129, {})
            with self.assertRaises(ValueError):
                check_report(*values, summary, 128, {"edge-scaling": 2})


if __name__ == "__main__":
    unittest.main()
