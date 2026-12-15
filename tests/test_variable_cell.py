"""实跑统一搜索接口，独立从结构复核洁净表面、化学势、跨晶胞排名与成本。"""

import csv
import json
from pathlib import Path

import numpy as np
import pytest
from ase.calculators.emt import EMT
from ase.io import read

from examples.verify_emt import verify
from src.algorithms import ALGORITHMS
from src.config import load_config
from src.search import run_search
from src.surface import NoInitialPool, Surface

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_all_optimizers_share_starts_and_compare_grand_potentials(tmp_path):
    root = tmp_path / "cells"
    cfg = load_config(
        EXAMPLES / "variable_cell.yaml", out=root, algorithms=list(ALGORITHMS), max_relaxations=1
    )
    cfg["output"]["plot"] = False
    results = run_search(cfg)
    verify(root)
    table = rows(root / "cells.csv")
    mu = json.loads((root / "run.json").read_text())["chemical_potentials_eV"]
    assert len(table) == 2 * len(ALGORITHMS)
    assert len(rows(root / "summary.csv")) == len(ALGORITHMS)
    assert len(list((root / "cells").glob("*/clean.traj"))) == 2
    calc = EMT()
    # 每个组成仅有一份初始池。每个算法的第 0 轮都应取同一个最低能。
    for directory in {row["directory"] for row in table}:
        path = root / directory
        clean = read(path.parent / "clean.traj")
        assert clean.get_potential_energy() == pytest.approx(calc.get_potential_energy(clean))
        initial = read(path / "initial_relaxed.traj", ":")
        assert len(initial) == cfg["search"]["population"]
        baseline = min(a.get_potential_energy() for a in initial)
        for name in ALGORITHMS:
            assert float(rows(path / name / "history.csv")[0]["best_eV"]) == baseline

    for row in table:
        path = root / row["directory"]
        atoms = read(path / row["algorithm"] / "best.traj")
        clean = read(path.parent / "clean.traj")
        area = np.linalg.norm(np.cross(atoms.cell[0], atoms.cell[1]))
        active = atoms[len(clean) :].get_chemical_symbols()
        reference = clean.get_potential_energy() + sum(mu[s] for s in active)
        gamma = (calc.get_potential_energy(atoms) - reference) / area
        assert float(row["gamma_eV_A2"]) == pytest.approx(gamma, abs=1e-10)
        assert float(row["gamma_J_m2"]) == pytest.approx(gamma * 16.02176634)
        assert float(row["excess_eV_per_1x1"]) == pytest.approx(
            gamma * area / int(row["area_ratio"])
        )
        assert int(row["relaxations"]) <= 1
        assert float(row["best_fmax"]) <= cfg["relax"]["fmax"]

    for winner in results:
        name = winner["algorithm"]
        both = [r for r in table if r["algorithm"] == name]
        assert winner["completed_states"] == 2
        assert winner["total_relaxations"] == sum(int(r["relaxations"]) for r in both)
        assert winner["total_steps"] == sum(int(r["steps"]) for r in both)
        atoms = read(root / name / "best.traj")
        assert atoms.info["gamma_eV_A2"] == min(float(r["gamma_eV_A2"]) for r in both)
        assert atoms.get_potential_energy() == winner["best_eV"]
    projected = rows(root / "coverage.csv")
    assert len(projected) == 2
    for r in projected:
        same = [x for x in table if x["coverage"] == r["coverage"]]
        assert float(r["gamma_eV_A2"]) == min(float(x["gamma_eV_A2"]) for x in same)


def test_replay_keeps_selected_compositions_and_positions(tmp_path, monkeypatch):
    original, replay = tmp_path / "original", tmp_path / "replay"
    cfg = load_config(
        EXAMPLES / "variable_cell.yaml",
        out=original,
        algorithms=["HS"],
        population=5,
        max_relaxations=1,
    )
    cfg["output"]["plot"] = False
    cfg["variable_cell"].update(counts={"Au": [1, 2], "Pt": [1, 1]}, top_k=1)
    run_search(cfg)
    cfg["search"].update(algorithms=["GWO"], seed=327)
    cfg["output"]["directory"] = str(replay)
    monkeypatch.setattr(
        "src.variable_cell.select_compositions", lambda *a: pytest.fail("重放不再选点")
    )
    run_search(cfg, initial=original)
    expected = {row["directory"] for row in rows(original / "cells.csv")}
    assert len(expected) == 3
    assert {row["directory"] for row in rows(replay / "cells.csv")} == expected
    for subdir in expected:
        a = read(original / subdir / "initial.traj", ":")
        b = read(replay / subdir / "initial.traj", ":")
        for first, second in zip(a, b, strict=True):
            np.testing.assert_array_equal(first.positions, second.positions)
    cfg["output"]["directory"] = str(tmp_path / "missing")
    cfg["variable_cell"]["top_k"] = None
    with pytest.raises(ValueError, match="组起点"):
        run_search(cfg, initial=original)
    assert not Path(cfg["output"]["directory"]).exists()


def test_only_missing_start_pools_may_be_skipped(tmp_path, monkeypatch):
    root = tmp_path / "run"
    cfg = load_config(
        EXAMPLES / "variable_cell.yaml",
        out=root,
        algorithms=["HS"],
        population=5,
        max_relaxations=1,
    )
    cfg["output"]["plot"] = False
    generate = Surface.random_candidate

    def skip_small_cell(surface):
        if len(surface.slab) == 12:
            raise NoInitialPool("起点不足")
        return generate(surface)

    monkeypatch.setattr(Surface, "random_candidate", skip_small_cell)
    result = run_search(cfg)
    assert result[0]["area_ratio"] == 5 and result[0]["completed_states"] == 1
    assert rows(root / "skipped.csv")[0]["reason"] == "起点不足"
    cfg["output"]["directory"] = str(tmp_path / "broken")
    cfg["calculator"] = dict(name="nep", model_path=str(tmp_path / "absent.txt"))
    with pytest.raises(FileNotFoundError, match="NEP"):
        run_search(cfg)
    assert not (tmp_path / "broken").exists()
