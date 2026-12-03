"""Boundary bases and class comparisons used in Supplement S6.6, over F2."""
import sys
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/focal_topology/focus_topology"))
from topology_core import E, EI, REG, basis, boundaries, contains, cycles, names


def alternate_boundaries(graph, digons=False):
    edges = {edge for i, edge in enumerate(E) if graph >> i & 1}
    triangles = []
    for u, v in edges:
        for x, w in edges:
            if x != v:
                continue
            path = (1 << EI[u, v]) ^ (1 << EI[v, w])
            if (u, w) in edges:
                triangles.append(path ^ (1 << EI[u, w]))
            elif u == w and digons:
                triangles.append(path)
    return basis(triangles)


def project(chain, symmetrize=False):
    result = 0
    for j, (u, v) in enumerate(E):
        if chain >> j & 1:
            if symmetrize:
                result |= (1 << j) | (1 << EI[v, u])
            else:
                result ^= 1 << EI[tuple(sorted((u, v)))]
    return result


def compare(graph, z, alternative):
    sym = project(graph, symmetrize=True)
    undirected = sum(1 << EI[u, v] for u, v in combinations(range(10), 2) if sym >> EI[u, v] & 1)
    for kind, g, boundary in (
        ("GLMY", graph, basis(boundaries(graph))),
        ("directed flag", graph, alternate_boundaries(graph)),
        ("directed flag + digons", graph, alternate_boundaries(graph, digons=True)),
        ("undirected clique", undirected, alternate_boundaries(undirected)),
        ("symmetrized GLMY", sym, basis(boundaries(sym))),
    ):
        first, second = (project(z), project(alternative)) if kind == "undirected clique" else (z, alternative)
        feasible = [s for s, mask in enumerate(REG) if
                    contains(basis([*boundary.values(), *cycles(g & mask)]), first)]
        required = (1 << 10) - 1
        for mask in feasible:
            required &= mask
        yield kind, len(cycles(g)) - len(boundary), contains(boundary, first ^ second), len(feasible), names(required)
