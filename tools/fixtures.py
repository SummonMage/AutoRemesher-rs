"""Regenerate the synthetic OBJ corpus. No downloaded models or dependencies."""

from math import cos, pi, sin, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "fixtures"


def write(name, vertices, faces):
    lines = ["v " + " ".join(f"{x:.10g}" for x in v) for v in vertices]
    lines.extend("f " + " ".join(str(i + 1) for i in f) for f in faces)
    (ROOT / f"{name}.obj").write_text("\n".join(lines) + "\n", encoding="ascii")


def split(quads):
    for a, b, c, d in quads:
        yield a, b, c
        yield c, d, a


def patch(n, curved):
    points = []
    quads = []
    for j in range(n + 1):
        for i in range(n + 1):
            x, y = i / n, j / n
            z = 0.15 * sin(tau * x) * sin(pi * y) if curved else 0
            k = len(points)
            points.append((x, y, z))
            if i < n and j < n:
                quads.append((k, k + 1, k + n + 2, k + n + 1))
    return points, split(quads)


def boxes(origins):
    indices = {}
    quads = []
    for x, y, z, size in origins:
        box = []
        for dx, dy, dz in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                           (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]:
            p = x + size * dx, y + size * dy, z + size * dz
            box.append(indices.setdefault(p, len(indices)))
        for face in [(3, 2, 1, 0), (4, 5, 6, 7), (0, 1, 5, 4),
                     (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]:
            quads.append(tuple(box[i] for i in face))
    return indices.keys(), split(quads)


def revolution(torus, n=24, m=12):
    points, faces = [], []
    rows = m if torus else m - 1
    for j in range(rows):
        v = tau * j / m if torus else pi * ((j + 1) / m - 0.5)
        r, z = (2 + cos(v), sin(v)) if torus else (cos(v), sin(v))
        for i in range(n):
            u = tau * i / n
            points.append((r * cos(u), r * sin(u), z))
            if torus or j < rows - 1:
                a, b = j * n + i, j * n + (i + 1) % n
                faces.extend(split([(a, b, (b + n) % (rows * n), (a + n) % (rows * n))]))
    if not torus:
        k = len(points)
        points.extend([(0, 0, -1), (0, 0, 1)])
        for a in range(n):
            b = (a + 1) % n
            faces.extend([(k, b, a), (k + 1, k - n + a, k - n + b)])
    return points, faces


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True)
    unit = (0, 0, 0, 1)
    write("grid", *patch(8, False))
    write("cube", *boxes([unit]))
    write("sphere", *revolution(False))
    write("torus", *revolution(True))
    write("shells", *boxes([unit, (2, 0, 0, 0.75)]))
    write("point_touch", *boxes([unit, (1, 1, 1, 1)]))
    write("dense_patch", *patch(48, True))
    write("many_islands", *boxes([(2 * i, 2 * j, 0, 1) for i in range(8) for j in range(8)]))
    write("malformed", [(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 9)])
    write("degenerate", [(0, 0, 0), (1, 0, 0), (2, 0, 0)], [(0, 1, 2)])
    write("non_manifold", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1)],
          [(0, 1, 2), (1, 0, 3), (0, 1, 4)])
