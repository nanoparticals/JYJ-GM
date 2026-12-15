"""评价器使用真实 ASE EMT 势能，检查收敛策略、快照和无效提案。"""

import numpy as np
import pytest
from ase.calculators.singlepoint import SinglePointCalculator
from ase_ga import get_raw_score

from evaluator import Evaluator, get_calculator
from struct_gen import Surface
from utils.history import SearchHistory


def test_strict_convergence_and_saved_forces(cfg):
    cfg["relax"].update(max_step=1, fmax=1e-8)
    surface = Surface(cfg)
    first = surface.random_candidate()
    evaluator = Evaluator(surface, cfg)
    x = surface.encode(first)
    strict = evaluator.evaluate(first, x, "test", "init")
    assert strict.candidate is None and strict.status == "not_converged"
    assert strict.steps == 1 and not strict.converged
    assert first.calc is None

    cfg["relax"]["require_converged"] = False
    trial = evaluator.evaluate(first, x, "test", "init")
    assert trial.candidate is not None and trial.converged is False
    atoms = trial.candidate.atoms
    assert isinstance(atoms.calc, SinglePointCalculator)
    assert atoms.get_potential_energy() == -get_raw_score(atoms)
    np.testing.assert_array_equal(atoms.positions[:16], first.positions[:16])
    assert np.linalg.norm(atoms.get_forces()[:16]) == 0
    assert np.linalg.norm(atoms.get_forces(apply_constraint=False)[:16]) > 0
    assert trial.fmax == pytest.approx(np.linalg.norm(atoms.get_forces(), axis=1).max())
    other = surface.random_candidate()
    evaluator.evaluate(other, surface.encode(other), "next", "init")
    assert atoms.get_potential_energy() == trial.energy


def test_rejected_or_cached_proposal_does_not_launch_bfgs(cfg, monkeypatch):
    surface = Surface(cfg)
    evaluator = Evaluator(surface, cfg)
    a = surface.random_candidate()
    initial = evaluator.evaluate(a, surface.encode(a), "init", "init").candidate
    history = SearchHistory("HS", evaluator, [initial])
    monkeypatch.setattr("evaluator.relax_one", lambda *args: pytest.fail("重复弛豫"))
    assert history.evaluate(initial.x, "same") is initial
    assert history.evaluate(np.zeros(12), "collision") is None
    assert history.evaluate(np.full(12, np.nan), "bad") is None
    assert history.evaluate(None, "failed") is None
    row = history.finish_epoch()
    assert (row["proposals"], row["cached"], row["rejected"], row["relaxations"]) == (4, 1, 3, 0)
    assert len(history.candidates) == 1
    assert row["best_E"] == initial.energy


def test_unknown_potential_and_absent_mace_weights_fail_clearly(cfg):
    with pytest.raises(ValueError, match="计算器"):
        get_calculator({"name": "unknown"})
    with pytest.raises(FileNotFoundError, match="model_path"):
        get_calculator({"name": "mace"})
    cfg["adsorb"]["species"] = [14, 14]
    with pytest.raises(ValueError, match="EMT"):
        Evaluator(Surface(cfg), cfg)
