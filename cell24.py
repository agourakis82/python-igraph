"""Build the 24-cell graph with python-igraph and draw a 3D Schlegel diagram."""
from collections import Counter
from itertools import combinations, product
from math import sqrt
from pathlib import Path

import igraph as ig
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Line3DCollection

OUTPUT = Path(__file__).resolve().parent


def make_24_cell():
    # Twice the Hurwitz units so the adjacency calculation is exact.
    axis_units = [
        tuple(2 * sign if j == axis else 0 for j in range(4))
        for axis in range(4)
        for sign in (-1, 1)
    ]
    twice_vertices = axis_units + list(product((-1, 1), repeat=4))
    assert len(set(twice_vertices)) == 24
    assert all(sum(x * x for x in p) == 4 for p in twice_vertices)

    edges = [
        (u, v)
        for u, v in combinations(range(len(twice_vertices)), 2)
        if sum((x - y) ** 2 for x, y in zip(twice_vertices[u], twice_vertices[v])) == 4
    ]
    graph = ig.Graph(n=len(twice_vertices), edges=edges, directed=False)
    graph.vs["quaternion"] = [tuple(x / 2 for x in p) for p in twice_vertices]
    assert graph.is_simple() and graph.is_connected()
    assert graph.vcount() == 24 and graph.ecount() == 96
    assert graph.degree() == [8] * graph.vcount()

    # The 24 supporting planes each contain an octahedral cell.
    incidences = Counter()
    for i, j in combinations(range(4), 2):
        for a, b in product((-1, 1), repeat=2):
            levels = [a * p[i] + b * p[j] for p in twice_vertices]
            assert max(levels) == 2
            cell = {v for v, level in enumerate(levels) if level == 2}
            cell_edges = [(u, v) for u, v in edges if u in cell and v in cell]
            assert len(cell) == 6 and len(cell_edges) == 12
            assert Counter(v for edge in cell_edges for v in edge) == dict.fromkeys(cell, 4)
            incidences.update(cell_edges)
    assert incidences == dict.fromkeys(edges, 3)
    return graph


def schlegel_layout(graph):
    # Project from (0.9, 0.9, 0, 0) onto the outer cell's plane w + x = 1.
    # The three output coordinates use an orthonormal frame in that plane.
    scale = sqrt(2)
    projected, outer = [], set()
    for v, (w, x, y, z) in enumerate(graph.vs["quaternion"]):
        ray = 0.8 / (1.8 - w - x)
        point = tuple(ray * component / scale for component in (w - x, y + z, y - z))
        projected.append(point)
        radius = sum(abs(c) for c in point)
        if w + x == 1:
            outer.add(v)
            assert abs(radius - 1 / scale) < 1e-12
        else:
            assert radius < 1 / scale
    assert len(set(projected)) == graph.vcount()
    assert len(outer) == 6
    return ig.Layout(projected, dim=3), outer


def draw(graph, layout, outer):
    fig = plt.figure(figsize=(8.6, 8.2), facecolor="#fbfaf7")
    ax = fig.add_axes([0.07, 0.10, 0.86, 0.77], projection="3d", facecolor="#fbfaf7")
    ax.set_proj_type("ortho")
    ax.set_box_aspect((1, 1, 1), zoom=1.46)
    ax.view_init(elev=17, azim=-31)
    ax.set(xlim=(-0.74, 0.74), ylim=(-0.74, 0.74), zlim=(-0.74, 0.74))
    ax.set_axis_off()

    cell_color, inner_color = "#ad531f", "#226582"
    groups = ([], [])
    for u, v in graph.get_edgelist():
        groups[int(u in outer and v in outer)].append([layout[u], layout[v]])
    assert [len(group) for group in groups] == [84, 12]
    for segments, color, width, opacity in (
        (groups[0], inner_color, 1.1, 0.55),
        (groups[1], cell_color, 2.0, 0.90),
    ):
        ax.add_collection3d(
            Line3DCollection(segments, colors=color, linewidths=width, alpha=opacity)
        )
    for ids, color, size in (
        ([v for v in range(graph.vcount()) if v not in outer], inner_color, 38),
        (sorted(outer), cell_color, 66),
    ):
        ax.scatter(*zip(*(layout[v] for v in ids)), s=size, c=color,
                   edgecolors="#fbfaf7", linewidths=0.85, depthshade=False)

    fig.text(0.075, 0.945, "The 24-cell", fontsize=32, weight="bold", color="#152c38")
    fig.text(0.076, 0.902, "3D Schlegel diagram of the Hurwitz units", fontsize=15, color="#3f5660")
    fig.text(0.076, 0.865, "24 vertices  ·  96 edges  ·  degree 8", fontsize=12, color="#3f5660")
    fig.legend(
        handles=[
            Line2D([], [], color=cell_color, marker="o", lw=2, label="Outer octahedral cell"),
            Line2D([], [], color=inner_color, marker="o", lw=1.1, label="Other vertices and edges"),
        ],
        loc="lower center", bbox_to_anchor=(0.5, 0.075), ncol=2, frameon=False, fontsize=10.5,
    )
    fig.text(0.5, 0.042, "All edges have length 1 in 4D. The projection changes lengths.",
             ha="center", fontsize=10.5, color="#3f5660")
    fig.savefig(OUTPUT / "24-cell-schlegel.png", dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    graph = make_24_cell()
    layout, outer = schlegel_layout(graph)
    draw(graph, layout, outer)
    print(f"python-igraph {ig.__version__} | C core {ig.__igraph_version__}")
    print("24 vertices, 96 unit edges in 4D, degree 8, 24 octahedral cells")
    print("3D Schlegel projection: 24 distinct points, 6 on the outer cell")
