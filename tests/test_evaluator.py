"""使用真实 EMT 检查力收敛、快照、缓存和 BFGS 计数。"""

import numpy as np
import pytest
from ase.calculators.singlepoint import SinglePointCalculator

from src.calculators import get_calculator
from src.evaluator import Evaluation, Evaluator
from src.results import RunLog
from src.search import PENALTY, SurfaceProblem
from src.surface import Surface


def test_strict_convergence_and_saved_forces(cfg):
    surface = Surface(cfg["surface"], 42)
    start = surface.random_candidate()
    x = surface.encode(start)
    evaluator = Evaluator(surface, cfg)
    trial = evaluator.relax(start, x)
    atoms = trial.atoms
    assert isinstance(atoms.calc, SinglePointCalculator)
    assert start.calc is None
    assert trial.fmax == pytest.approx(np.linalg.norm(atoms.get_forces(), axis=1).max())
    assert trial.fmax <= cfg["relax"]["fmax"]
    np.testing.assert_array_equal(atoms.positions[:16], start.positions[:16])
    assert np.linalg.norm(atoms.get_forces()[:16]) == 0
    assert np.linalg.norm(atoms.get_forces(apply_constraint=False)[:16]) > 0
    np.testing.assert_allclose(
        surface.decode(np.array(atoms.info["proposal"])).positions, start.positions
    )

    evaluator.steps = 1
    failed = evaluator.relax(start, x)
    assert failed.status == "not_converged" and failed.atoms is None and failed.steps == 1
    assert atoms.get_potential_energy() == trial.energy


def test_budget_excludes_cached_and_rejected_geometry(cfg, tmp_path, monkeypatch):
    surface = Surface(cfg["surface"], 42)
    evaluator = Evaluator(surface, cfg)
    first = surface.random_candidate()
    initial = [evaluator.relax(first, surface.encode(first)).atoms]
    log = RunLog(tmp_path, "GA", initial)
    problem = SurfaceProblem(evaluator, initial, log, limit=1)
    start = problem.starts[0]
    assert problem.obj_func(start) == initial[0].get_potential_energy()
    assert problem.obj_func(np.zeros_like(start)) == PENALTY
    assert problem.obj_func(np.full_like(start, np.nan)) == PENALTY
    assert log.relaxations == log.accepted == 0 and log.rejected == 2

    # 给出一个能量更低却没有收敛的结构，仍需消耗预算，且不能取代最优结构。
    failure = Evaluation("not_converged", steps=5, energy=-100, fmax=2.5)
    monkeypatch.setattr(evaluator, "relax", lambda *args: failure)
    assert problem.obj_func(start * 0.8) == PENALTY
    assert problem.exhausted and log.relaxations == 1
    monkeypatch.setattr(evaluator, "relax", lambda *args: pytest.fail("超出预算"))
    assert problem.obj_func(start * 0.9) == PENALTY
    assert log.best is initial[0] and log.rejected == 3
    assert not (log.path / "candidates.traj").exists()
    assert "1e+30" not in (log.path / "evaluations.csv").read_text()


def test_unknown_potential_and_absent_mace_weights_fail_clearly(cfg):
    surface = Surface(cfg["surface"], 0)
    with pytest.raises(ValueError, match="calculator.name"):
        get_calculator({"name": "unknown"}, surface)
    with pytest.raises(ValueError, match="model_path"):
        get_calculator({"name": "mace", "model_path": None}, surface)
    cfg["surface"]["adsorbates"] = ["Si", "Si"]
    with pytest.raises(ValueError, match="EMT"):
        Evaluator(Surface(cfg["surface"], 0), cfg)
