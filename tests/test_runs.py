"""在临时目录实跑搜索，并用独立的 EMT 计算器回读复核。"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from ase.io import read

from examples.verify_emt import verify
from main import main
from src.algorithms import ALGORITHMS, HASGO_COMMIT
from src.config import load_config
from src.search import run_search
from src.surface import Surface

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_list_algorithms_from_another_directory(tmp_path):
    result = subprocess.run(
        [sys.executable, "-E", str(ROOT / "main.py"), "--list-algorithms"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    assert dict(line.split() for line in result.stdout.splitlines()) == {
        name: spec.optimizer.__name__ for name, spec in ALGORITHMS.items()
    }
    assert not list(tmp_path.iterdir())


def test_all_algorithms_on_emt(cfg):
    cfg["search"].update(algorithms=list(ALGORITHMS), epochs=4, max_relaxations=2)
    cfg["output"]["plot"] = True
    root = Path(cfg["output"]["directory"])
    results = run_search(cfg)
    assert len(results) == len(rows(root / "summary.csv")) == 10
    assert (root / "convergence.png").stat().st_size > 1000
    metadata = json.loads((root / "run.json").read_text())
    assert metadata["hasgo_commit"] == HASGO_COMMIT
    assert metadata["versions"]["mealpy"] == "3.0.3"
    assert metadata["optimizers"] == {k: v.optimizer.__name__ for k, v in ALGORITHMS.items()}
    initial = read(root / "initial_relaxed.traj", index=":")
    raw = read(root / "initial.traj", index=":")
    assert len(initial) == len(raw) == cfg["search"]["population"]
    surface = Surface(cfg["surface"], cfg["search"]["seed"])
    for start, relaxed in zip(raw, initial, strict=True):
        rebuilt = surface.decode(np.array(relaxed.info["proposal"]))
        np.testing.assert_allclose(rebuilt.positions, start.positions, atol=1e-12)
    baseline = min(a.get_potential_energy() for a in initial)
    for result in results:
        folder = root / result["algorithm"]
        stats = rows(folder / "evaluations.csv")
        assert result["accepted"] + result["rejected"] == len(stats)
        assert result["relaxations"] == sum(r["steps"] != "" for r in stats) <= 2
        assert result["steps"] == sum(int(r["steps"] or 0) for r in stats)
        assert result["epoch"] == 4 or result["relaxations"] == 2
        history = rows(folder / "history.csv")
        assert [int(r["epoch"]) for r in history] == list(range(result["epoch"] + 1))
        assert float(history[0]["best_eV"]) == baseline
        assert float(history[-1]["best_eV"]) == result["best_eV"]
        assert np.all(np.diff([float(r["best_eV"]) for r in history]) <= 0)
        assert read(folder / "best.extxyz").get_potential_energy() == result["best_eV"]
    verify(root)


def test_reuse_and_order_independence(tmp_path):
    cfg = load_config(
        ROOT / "examples/ase_tutorial.yaml",
        out=tmp_path / "pair",
        algorithms=["GA", "PSO"],
        epochs=2,
        max_relaxations=4,
    )
    cfg["output"]["plot"] = False
    first = run_search(cfg)
    initial = tmp_path / "pair" / "initial.traj"
    raw = initial.read_bytes()
    cfg["output"]["directory"] = str(tmp_path / "replay")
    cfg["search"]["algorithms"].reverse()
    second = run_search(cfg, initial=initial)
    assert first == second[::-1]
    assert raw == initial.read_bytes()
    for name in ["GA", "PSO"]:
        assert rows(tmp_path / "pair" / name / "evaluations.csv") == rows(
            tmp_path / "replay" / name / "evaluations.csv"
        )
    with pytest.raises(FileExistsError):
        run_search(cfg)


def test_cli_overrides_and_uniform_layout(tmp_path):
    folder = tmp_path / "quick"
    main(
        [
            "--config",
            str(ROOT / "examples/compare.yaml"),
            "--algorithms",
            "hs",
            "--population",
            "5",
            "--epochs",
            "2",
            "--out",
            str(folder),
            "--seed",
            "100",
        ]
    )
    settings = json.loads((folder / "run.json").read_text())["config"]
    assert settings["search"]["algorithms"] == ["HS"]
    assert settings["search"]["seed"] == 100
    assert len(read(folder / "initial.traj", index=":")) == 5
    assert (folder / "HS" / "best.traj").is_file()
    assert len(rows(folder / "HS" / "history.csv")) == 3
    verify(folder)


def test_bad_optimizer_fails_before_any_calculation(cfg):
    cfg["search"].update(algorithms=["HS", "GA"], population=7)
    with pytest.raises(ValueError, match="GA"):
        run_search(cfg)
    assert not Path(cfg["output"]["directory"]).exists()


def test_no_converged_initial_pool_fails_without_fabricating_energy(cfg):
    cfg["relax"].update(steps=1, fmax=1e-12)
    cfg["search"]["population"] = 5
    root = Path(cfg["output"]["directory"])
    with pytest.raises(RuntimeError, match="起点合格"):
        run_search(cfg)
    assert not (root / "summary.csv").exists()
    records = rows(root / "initial.csv")
    assert len(records) == 15 and all(r["status"] == "not_converged" for r in records)


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_cached_only_epoch_keeps_the_shared_best(tmp_path):
    """MVO 只跑一轮时虫洞步长为零，提案全部落回最佳起点。"""
    cfg = load_config(
        ROOT / "examples/ase_tutorial.yaml",
        out=tmp_path / "cached",
        algorithms=["MVO"],
        population=5,
        epochs=1,
    )
    cfg["output"]["plot"] = False
    row = run_search(cfg)[0]
    assert row["relaxations"] == row["steps"] == row["accepted"] == row["rejected"] == 0
    assert row["delta_eV"] == 0 and row["epoch"] == 1
    verify(tmp_path / "cached")
