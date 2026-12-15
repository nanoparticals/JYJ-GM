"""端到端检查，用 EMT 真正跑完十个策略，回读轨迹并复算。"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml
from ase.calculators.emt import EMT
from ase.io import read
from ase_ga import get_raw_score

from ga_evolution import run_ga_evolution, run_search
from main import main
from src.algorithms import ALGORITHMS
from struct_gen import generate_initial_population


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_list_algorithms_without_project_on_pythonpath(tmp_path):
    """从仓库外启动脚本，确认算法导入不依赖 pytest 的搜索路径或本地环境变量。"""
    script = Path(__file__).resolve().parents[1] / "main.py"
    result = subprocess.run(
        [sys.executable, "-E", str(script), "--list-algorithms"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    listed = dict(line.split() for line in result.stdout.splitlines())
    assert listed == {name: cls.__name__ for name, cls in ALGORITHMS.items()}
    assert not list(tmp_path.iterdir())


def test_all_algorithms_on_emt(cfg, tmp_path):
    cfg["search"].update(algorithms=list(ALGORITHMS), epochs=4, max_relaxations=2)
    cfg["ga"]["offspring_per_epoch"] = 2
    cfg["acor"]["samples"] = 5
    cfg["hs"]["memory_rate"] = 0.6
    cfg["io"]["plot"] = True
    root = Path(cfg["io"]["outdir"])
    results = run_search(cfg)
    assert len(results) == len(rows(root / "summary.csv")) == 10
    assert (root / "convergence.png").stat().st_size > 1000
    initial = read(root / "initial_relaxed.traj", index=":")
    assert len(initial) == cfg["search"]["population_size"]
    assert sum(r["status"] == "accepted" for r in rows(root / "initial_evaluations.csv")) == len(
        initial
    )
    baseline = min(a.get_potential_energy() for a in initial)
    history = rows(root / "curves.csv")
    cost = rows(root / "relaxations.csv")
    for result in results:
        name = result["algorithm"]
        folder = root / name
        stats = rows(folder / "evaluations.csv")
        assert result["proposals"] == len(stats)
        assert result["accepted"] + result["rejected"] + result["cached"] == len(stats)
        assert result["relaxations"] == sum(bool(r["converged"]) for r in stats) == 2
        assert result["steps"] == sum(int(r["steps"] or 0) for r in stats)
        for table, key in [(history, "gen"), (cost, "relaxations")]:
            values = [r for r in table if r["algorithm"] == name]
            assert [int(r[key]) for r in values] == list(range(result[key] + 1))
            assert float(values[0]["best_E"]) == baseline
            assert float(values[-1]["best_E"]) == result["best_E"]
            assert np.all(np.diff([float(r["best_E"]) for r in values]) <= 0)

        best = read(folder / "best.traj")
        extxyz = read(folder / "best.extxyz")
        assert best.get_potential_energy() == extxyz.get_potential_energy() == result["best_E"]
        candidates = read(folder / "all_candidates.traj", index=":")
        assert len(candidates) == result["accepted"] + len(initial)
        assert candidates[0] == best
        assert np.all(np.diff([a.get_potential_energy() for a in candidates]) >= 0)
        assert len(rows(folder / "energy.log")) == result["gen"] + 1
        assert len(read(folder / "opt_000.traj", index=":")) <= len(initial)
        for atoms in candidates:
            assert atoms.info["converged"]
            assert np.array_equal(atoms.numbers, initial[0].numbers)
            np.testing.assert_array_equal(atoms.constraints[0].get_indices(), np.arange(16))
            np.testing.assert_array_equal(atoms.positions[:16], initial[0].positions[:16])
            saved_energy = atoms.get_potential_energy()
            saved_forces = atoms.get_forces()
            assert saved_energy == -get_raw_score(atoms)
            assert np.linalg.norm(saved_forces, axis=1).max() <= cfg["relax"]["fmax"]
            atoms.calc = EMT()
            assert atoms.get_potential_energy() == pytest.approx(saved_energy, abs=1e-9)
            np.testing.assert_allclose(atoms.get_forces(), saved_forces, atol=1e-9)


def test_reuse_and_algorithm_order_independence(cfg, tmp_path):
    cfg["search"].update(algorithms=["GA", "PSO"], population_size=3, epochs=1)
    cfg["io"]["save_generations"] = False
    first_dir = Path(cfg["io"]["outdir"])
    first = run_search(cfg)
    original = (first_dir / "pop_init.traj").read_bytes()
    second_dir = tmp_path / "replay"
    cfg["io"]["outdir"] = str(second_dir)
    cfg["search"]["algorithms"].reverse()
    second = run_search(cfg, initial_path=first_dir / "pop_init.traj")
    assert first == second[::-1]
    assert original == (first_dir / "pop_init.traj").read_bytes()
    for name in ["PSO", "GA"]:
        assert not list((second_dir / name).glob("gen_*.traj"))
        assert rows(first_dir / name / "evaluations.csv") == rows(
            second_dir / name / "evaluations.csv"
        )
    with pytest.raises(FileExistsError):
        run_search(cfg)
    assert (second_dir / "summary.csv").is_file()


def test_original_two_stage_api_and_legacy_yaml(cfg):
    del cfg["search"]
    cfg["ga"] = {
        "population_size": 3,
        "n_to_test": 2,
        "ratio_covalent": 0.7,
        "mutation_probability": 1.0,
        "n_top": 4,
    }
    cfg["relax"] = {"max_step": 5, "fmax": 0.05}
    slab = generate_initial_population(cfg)
    assert len(slab) == 32
    summary = run_ga_evolution(cfg)
    root = Path(cfg["io"]["outdir"])
    assert summary[0]["proposals"] == 2
    assert not summary[0]["best_converged"]
    assert list(rows(root / "energy.log")[0]) == ["gen", "best_E", "e_offspring"]
    assert (root / "opt_002.traj").is_file()
    assert (root / "all_candidates.traj").is_file()


def test_cli_selection_overrides_yaml_and_zero_epochs(cfg, tmp_path):
    cfg_path = tmp_path / "cfg.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    folder = tmp_path / "cli"
    main(
        [
            "--config",
            str(cfg_path),
            "--algorithms",
            "woa",
            "HS",
            "--out",
            str(folder),
            "--population",
            "2",
            "--epochs",
            "0",
            "--seed",
            "99",
        ]
    )
    settings = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert settings["config"]["search"]["seed"] == 99
    assert [r["algorithm"] for r in rows(folder / "summary.csv")] == ["WOA", "HS"]
    assert len(read(folder / "pop_init.traj", index=":")) == 2
    assert not Path(cfg["io"]["pop_init_traj"]).exists()


def test_empty_qualified_pool_fails_without_fabricating_energy(cfg):
    cfg["relax"].update(max_step=1, fmax=1e-12)
    cfg["search"]["population_size"] = 2
    root = Path(cfg["io"]["outdir"])
    with pytest.raises(RuntimeError, match="起点合格"):
        run_search(cfg)
    assert not (root / "best.traj").exists()
    records = rows(root / "initial_evaluations.csv")
    assert len(records) == 6 and all(r["status"] == "not_converged" for r in records)


def test_two_stage_replaces_rejected_frames_but_fixed_input_does_not(cfg, tmp_path, monkeypatch):
    """模拟第一个结构未收敛，确认两步入口的补采和显式 --initial 的处理不同。"""
    from evaluator import Evaluation, Evaluator

    root = Path(cfg["io"]["outdir"])
    path = root / "pop_init.traj"
    cfg["io"]["pop_init_traj"] = str(path)
    cfg["search"].update(population_size=2, epochs=0)
    generate_initial_population(cfg)
    original = path.read_bytes()
    rejected = read(path, index=0)
    real_evaluate = Evaluator.evaluate

    def reject_first(self, atoms, x, confid, operator):
        if np.array_equal(rejected.positions, atoms.positions):
            return Evaluation("not_converged", converged=False)
        return real_evaluate(self, atoms, x, confid, operator)

    monkeypatch.setattr(Evaluator, "evaluate", reject_first)
    run_ga_evolution(cfg)
    assert path.read_bytes() == original
    assert len(rows(root / "initial_evaluations.csv")) == 3
    accepted = read(root / "accepted_init.traj", index=":")
    assert [a.info["confid"] for a in accepted] == ["init_0000", "init_0001"]
    assert all(not np.array_equal(a.positions, rejected.positions) for a in accepted)
    cfg["io"]["outdir"] = str(tmp_path / "fixed")
    with pytest.raises(RuntimeError, match="1/2"):
        run_search(cfg, initial_path=path)
    assert path.read_bytes() == original


def test_encoded_proposal_reconstructs_start_and_zero_budget_check(cfg):
    from struct_gen import Surface

    cfg["search"].update(population_size=2, epochs=0)
    run_search(cfg)
    root = Path(cfg["io"]["outdir"])
    raw = read(root / "pop_init.traj", index=":")
    relaxed = read(root / "initial_relaxed.traj", index=":")
    surface = Surface(cfg)
    for start, final in zip(raw, relaxed, strict=True):
        assert start.info["confid"] == final.info["confid"]
        rebuilt = surface.decode(np.asarray(final.info["proposal"]))
        np.testing.assert_allclose(start.positions, rebuilt.positions, atol=1e-12)
    assert rows(root / "summary.csv")[0]["relaxations"] == "0"
