import json
import shutil
from pathlib import Path

import pytest

from research.jobs import cosmohedron_walk as job
from research.positive_geometry.higher import euler_characteristic, transfer_vector

REPORT = Path(__file__).parents[1] / "docs/distributed-cosmohedron.json"


def test_published_walk_agrees_with_the_independent_method():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    rows = report["answer"]["rows"]
    assert report["ok"] and [r["polygon_vertices"] for r in rows] == list(range(3, 21))
    for r in rows:
        n = r["polygon_vertices"]
        assert tuple(r["codimension_vector"]) == transfer_vector(n)[: n - 2]
        assert euler_characteristic(tuple(r["codimension_vector"])) == 1


@pytest.mark.skipif(shutil.which("cc") is None, reason="needs a C compiler")
def test_small_walk_and_a_lost_unit(tmp_path):
    job.prepare(tmp_path)
    results = {u["id"]: job.run(u["id"], 11, tmp_path) for u in job.units(11)}
    report = job.merge(results, 11)
    assert report["ok"]
    for r in report["rows"]:
        n = r["polygon_vertices"]
        assert tuple(r["codimension_vector"]) == transfer_vector(n)[: n - 2]
    results.pop(next(u for u in results if not u.endswith("=")))
    assert not job.merge(results, 11)["ok"]
