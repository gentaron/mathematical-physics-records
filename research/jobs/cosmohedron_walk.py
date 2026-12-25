"""Cosmohedron face counts by visiting every dissection, split over many machines.

This is method 1 (``walk``) of research/positive_geometry/higher.py, compiled and
distributed with the RELAY fabric (gentaron/project-ant). It shares no code with
method 2 (``transfer``); tests/test_distributed.py compares the two.

One run covers every polygon from 3 to n vertices, so the recurrence only uses
counts that were walked in the same run:

    V_n(t) = 1 + t * sum over non-empty dissections of prod over cells of V_|cell|(t)

Dissections are counted by cell shape. The number per shape also has a closed
form, (n+k-2)! / ((n-1)! prod m_i!) for k cells, which catches a lost, repeated
or damaged unit. Counts are integers throughout.
"""

import ctypes
import subprocess
from functools import lru_cache
from math import factorial
from pathlib import Path

LOW, HIGH = 5, 20
SIDE = 21  # MAXN + 1 in the C file
GROWTH = 1.14  # measured: a subtree grows by about this factor per remaining chord
PAPER = {3: [1], 4: [1, 2], 5: [1, 10, 10], 6: [1, 44, 114, 72], 7: [1, 196, 952, 1400, 644]}


def prepare(workdir):
    subprocess.run(["cc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(Path(workdir) / "walk.so"),
                    str(Path(__file__).with_suffix(".c"))], check=True, timeout=120)


@lru_cache(maxsize=None)
def shapes(n):
    """Cell shapes as partitions of n-2 (a cell with s sides counts s-2); index 0 is undivided."""
    def parts(total, top):
        if not total:
            yield ()
        for first in range(min(total, top), 0, -1):
            for rest in parts(total - first, first):
                yield (first, *rest)
    return tuple(parts(n - 2, n - 2))


@lru_cache(maxsize=None)
def table(n):
    """Shape after cutting a cell: [shape][sides of the cell][sides of one part]."""
    kinds = shapes(n)
    index = {k: i for i, k in enumerate(kinds)}
    out = (ctypes.c_int16 * (len(kinds) * SIDE * SIDE))(*[-1] * (len(kinds) * SIDE * SIDE))
    for i, kind in enumerate(kinds):
        for size in set(kind):
            for part in range(1, size):
                rest = list(kind)
                rest.remove(size)
                new = tuple(sorted([*rest, part, size - part], reverse=True))
                out[(i * SIDE + size + 2) * SIDE + part + 2] = index[new]
    return out


def later_chords(n):
    """For each chord, the later ones that do not cross it."""
    c = [(a, b) for a in range(n) for b in range(a + 2, n) if a or b != n - 1]

    def clear(p, q):
        (a, b), (x, y) = p, q
        return not (a < x < b < y or x < a < y < b)

    return [frozenset(j for j in range(i + 1, len(c)) if clear(c[i], c[j])) for i in range(len(c))]


def units(n):
    """"9:3.17" is every chord set of the 9-gon starting with chords 3 and 17; "9:3.17=" is that set alone."""
    if type(n) is not int or not LOW <= n <= HIGH:
        raise ValueError(f"size must be {LOW}..{HIGH}")
    later = {k: later_chords(k) for k in range(3, n + 1)}

    def weight(k, left):
        # One level of look-ahead; the number of remaining chords alone misjudges heavy subtrees.
        return 1.0 + sum(GROWTH ** len(left & later[k][j]) for j in left)

    todo = [(k, (i,), later[k][i], weight(k, later[k][i])) for k in later for i in range(len(later[k]))]
    cut = max(200.0, sum(w for *_, w in todo) / 1000)  # the floor keeps small runs from splitting to dust
    out = [{"id": f"{k}:=", "cost": 1.0} for k in later]
    while todo:
        k, prefix, left, w = todo.pop()
        name = f"{k}:" + ".".join(map(str, prefix))
        if w <= cut or not left:
            out.append({"id": name, "cost": round(w, 3)})
            continue
        out.append({"id": name + "=", "cost": 1.0})
        for j in sorted(left):
            rest = left & later[k][j]
            todo.append((k, (*prefix, j), rest, weight(k, rest)))
    return out


def run(unit, n, workdir):
    k, _, name = unit.partition(":")
    k = int(k)
    lib = ctypes.CDLL(str(Path(workdir) / "walk.so"))
    count = (ctypes.c_uint64 * len(shapes(k)))()
    prefix = [int(x) for x in name.rstrip("=").split(".") if x]
    limit = len(prefix) if name.endswith("=") else k - 3
    if lib.polygon_walk(k, (ctypes.c_int * max(1, len(prefix)))(*prefix), len(prefix), limit, table(k), count):
        raise RuntimeError(f"unit {unit} rejected")
    return {str(i): v for i, v in enumerate(count) if v}


def closed_form(n, kind):
    out = factorial(n + len(kind) - 2) // factorial(n - 1)
    for size in set(kind):
        out //= factorial(kind.count(size))
    return out


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def merge(results, n):
    totals = {k: [0] * len(shapes(k)) for k in range(3, n + 1)}
    for unit, counts in results.items():
        k = int(unit.partition(":")[0])
        for i, v in counts.items():
            totals[k][int(i)] += v
    vectors, rows = {}, []
    for k, total in totals.items():
        vector = [1] + [0] * (k - 3)
        for number, kind in zip(total[1:], shapes(k)[1:], strict=True):
            term = [number]
            for size in kind:
                term = times(term, vectors[size + 2])
            for i, v in enumerate(term):
                vector[i + 1] += v
        vectors[k] = vector
        euler = sum((-1) ** (k - 3 - c) * f for c, f in enumerate(vector))
        rows.append({"polygon_vertices": k, "polytope_dimension": k - 3, "codimension_vector": vector,
                     "dissections": sum(total) - 1, "euler_characteristic": euler,
                     "ok": euler == 1 and PAPER.get(k, vector) == vector
                     and all(t == closed_form(k, s) for t, s in zip(total, shapes(k), strict=True))})
    return {"ok": all(r["ok"] for r in rows), "rows": rows}
