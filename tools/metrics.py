"""Independent checks for exported OBJ polygon meshes (Python standard library)."""

from collections import Counter, defaultdict
from itertools import islice
from math import hypot, isfinite, sqrt


def sub(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def segment2(p, a, b):
    u, v = sub(p, a), sub(b, a)
    t = min(1, max(0, dot(u, v) / dot(v, v))) if dot(v, v) else 0
    d = (u[0] - t * v[0], u[1] - t * v[1], u[2] - t * v[2])
    return dot(d, d)


def triangle2(p, a, b, c):
    """Squared distance to a closed triangle, including degenerate edges."""
    ab, ac, ap = sub(b, a), sub(c, a), sub(p, a)
    n = cross(ab, ac)
    area2 = dot(n, n)
    v, w = dot(cross(ap, ac), n), dot(cross(ab, ap), n)
    if area2 and v >= 0 and w >= 0 and v + w <= area2:
        return dot(ap, n) ** 2 / area2
    return min(segment2(p, a, b), segment2(p, b, c), segment2(p, c, a))


def components(graph):
    unseen = set(graph)
    while unseen:
        group = set()
        stack = [unseen.pop()]
        while stack:
            i = stack.pop()
            group.add(i)
            new = unseen.intersection(graph[i])
            unseen.difference_update(new)
            stack.extend(new)
        yield group


class Mesh:
    def __init__(self, path):
        self.xyz, self.faces = [], []
        for line in path.read_text().splitlines():
            fields = line.partition("#")[0].split()
            if not fields:
                continue
            if fields[0] == "v":
                p = tuple(map(float, fields[1:4]))
                if len(p) != 3 or not all(map(isfinite, p)):
                    raise ValueError(f"invalid vertex: {line}")
                self.xyz.append(p)
            elif fields[0] == "f":
                face = [int(f.split("/")[0]) for f in fields[1:]]
                if (len(face) < 3 or len(set(face)) != len(face)
                        or min(face) < 1 or max(face) > len(self.xyz)):
                    raise ValueError(f"invalid output face: {line}")
                self.faces.append([i - 1 for i in face])
        if not self.faces:
            raise ValueError("empty mesh")
        self.triangles = [(self.xyz[f[0]], self.xyz[b], self.xyz[c])
                          for f in self.faces for b, c in zip(f[1:], f[2:])]
        self.diagonal = hypot(*(max(axis) - min(axis) for axis in zip(*self.xyz)))

    def stats(self):
        edges = defaultdict(list)
        for i, face in enumerate(self.faces):
            for a, b in zip(face, face[1:] + face[:1]):
                edges[min(a, b), max(a, b)].append((i, a < b))
        boundary, neighbors = defaultdict(list), defaultdict(list)
        degrees = [0] * len(self.xyz)
        invalid = reversed_edges = 0
        for (a, b), incident in edges.items():
            degrees[a] += 1
            degrees[b] += 1
            if len(incident) == 1:
                boundary[a].append(b)
                boundary[b].append(a)
            elif len(incident) > 2:
                invalid += 1
            elif incident[0][1] == incident[1][1]:
                reversed_edges += 1
            first = incident[0][0]
            for i, _ in incident:
                neighbors[first].append(i)
                neighbors[i].append(first)
        polygons = Counter(map(len, self.faces))
        triangle_areas = (hypot(*cross(sub(b, a), sub(c, a))) / 2 for a, b, c in self.triangles)
        areas = [sum(islice(triangle_areas, len(face) - 2)) for face in self.faces]
        return dict(vertices=len(self.xyz), polygons=dict(polygons),
                    degenerate_faces=areas.count(0),
                    quad_fraction=polygons[4] / len(self.faces), valences=dict(Counter(degrees)),
                    components=sum(1 for _ in components(neighbors)),
                    boundary_loops=sum(all(len(boundary[i]) == 2 for i in loop)
                                       for loop in components(boundary)),
                    bad_boundary_vertices=sum(len(v) != 2 for v in boundary.values()),
                    nonmanifold_edges=invalid, winding_errors=reversed_edges,
                    euler=len(self.xyz) - len(edges) + len(self.faces), area=sum(areas))

    def directed(self, other, diagonal):
        """Sample vertices and fan triangle centroids against the entire other surface."""
        centers = [tuple(sum(axis) / 3 for axis in zip(*t)) for t in self.triangles]
        samples = [p for points in [self.xyz, centers]
                   for p in points[::max(1, (len(points) + 127) // 128)]]
        return sqrt(max(min(triangle2(p, *t) for t in other.triangles) for p in samples)) / diagonal
