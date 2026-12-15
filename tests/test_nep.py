"""检查本地权重的选择，并用真实 UNEP-v1 复算十种算法保存的能量和力。"""

import json
import sys
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pytest
from ase.io import read

from examples import download_nep
from src import __version__
from src.algorithms import ALGORITHMS
from src.calculators import get_calculator
from src.config import load_config
from src.search import run_search
from src.surface import Surface

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/nep.yaml"


@pytest.mark.parametrize("value", [None, "", "  ", 1, [], "absent.txt", "."])
def test_bad_model_path_fails_before_output(cfg, value, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cfg["calculator"] = {"name": "nep", "model_path": value}
    with pytest.raises((ValueError, FileNotFoundError), match="calculator.model_path"):
        run_search(cfg)
    assert not Path(cfg["output"]["directory"]).exists()


def test_dependency_is_optional(cfg, tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "calorine.calculators", None)
    surface = Surface(cfg["surface"], 0)
    assert get_calculator({"name": "emt"}, surface).name == "emt"
    path = tmp_path / "weights.txt"
    path.touch()
    with pytest.raises(ImportError, match="requirements-nep.txt"):
        get_calculator({"name": "nep", "model_path": str(path)}, surface)


def test_download_preserves_user_model(tmp_path, monkeypatch):
    model = tmp_path / "nep.txt"
    model.write_bytes(b"local model")
    monkeypatch.setattr(download_nep, "MODEL", model)
    with pytest.raises(SystemExit, match="已保留"):
        download_nep.main()
    assert model.read_bytes() == b"local model"


@pytest.mark.parametrize(
    "content",
    [
        "unrecognized format\n",
        # 文件头完整，网络参数缺失。
        "nep4 1 Au\ncutoff 6 5 200 134\nn_max 4 4\nbasis_size 8 8\nl_max 4 2 1\nANN 80 0\n",
    ],
)
def test_invalid_model(cfg, tmp_path, content):
    pytest.importorskip("calorine.calculators")
    path = tmp_path / "invalid.txt"
    path.write_text(content)
    cfg["calculator"] = {"name": "nep", "model_path": str(path)}
    with pytest.raises(ValueError, match="无法加载 NEP"):
        run_search(cfg)
    assert not Path(cfg["output"]["directory"]).exists()


@pytest.fixture
def unep():
    """只复核已校验的公开算例，测试不联网，也不运行用户自己的权重。"""
    calculators = pytest.importorskip("calorine.calculators")
    model = download_nep.MODEL
    if not model.is_file() or sha256(model.read_bytes()).hexdigest() != download_nep.SHA256:
        pytest.skip("用 python examples/download_nep.py 准备 UNEP-v1 算例")
    return calculators.CPUNEP(str(model))


def test_elements_and_local_path(cfg, tmp_path, monkeypatch, unep):
    monkeypatch.chdir(tmp_path)
    path = Path("自定义模型.txt")
    path.write_bytes(download_nep.MODEL.read_bytes())
    settings = {"name": "nep", "model_path": str(path)}
    calc = get_calculator(settings, Surface(cfg["surface"], 0))
    assert Path(calc.model_filename) == path.resolve()
    cfg["surface"].update(element="Rh", adsorbates=["Au", "O"])
    with pytest.raises(ValueError, match="NEP.*O, Rh"):
        get_calculator(settings, Surface(cfg["surface"], 0))


def test_nep_forces_match_energy_gradient(cfg, unep):
    """用中心差分核对吸附物各坐标上的力，F = -dE/dx。"""
    surface = Surface(cfg["surface"], cfg["search"]["seed"])
    start = surface.random_candidate()
    forces = unep.get_forces(start)
    step = 1e-5
    for atom in range(-surface.n, 0):
        for axis in range(3):
            plus, minus = start.copy(), start.copy()
            plus.positions[atom, axis] += step
            minus.positions[atom, axis] -= step
            delta = unep.get_potential_energy(plus) - unep.get_potential_energy(minus)
            assert forces[atom, axis] == pytest.approx(-delta / (2 * step), abs=2e-6)


def test_ten_optimizers_with_nep(tmp_path, monkeypatch, unep):
    monkeypatch.chdir(EXAMPLE.parents[1])
    root = tmp_path / "nep"
    cfg = load_config(EXAMPLE, out=root, algorithms=list(ALGORITHMS), epochs=3, max_relaxations=2)
    cfg["output"]["plot"] = False
    results = run_search(cfg)
    meta = json.loads((root / "run.json").read_text(encoding="utf-8"))
    assert meta["versions"]["JYJ-GM"] == __version__
    assert meta["versions"]["calorine"] == version("calorine")
    assert meta["model_sha256"] == download_nep.SHA256
    assert [row["algorithm"] for row in results] == list(ALGORITHMS)
    start = read(root / "initial.traj", index=0)
    fixed = start.constraints[0].get_indices()
    for row in results:
        atoms = read(root / row["algorithm"] / "best.traj")
        assert 0 < row["relaxations"] <= 2
        assert atoms.info["fmax"] <= cfg["relax"]["fmax"]
        np.testing.assert_array_equal(atoms.positions[fixed], start.positions[fixed])
        assert atoms.get_potential_energy() == row["best_eV"]
        assert unep.get_potential_energy(atoms) == pytest.approx(row["best_eV"], abs=1e-9)
        np.testing.assert_allclose(
            unep.get_forces(atoms), atoms.get_forces(apply_constraint=False), atol=1e-9, rtol=0
        )


def test_nep89_variable_cells(tmp_path):
    """用与 Pd(100) 算例相同的 NEP89 权重复算两个不同面积的超胞。"""
    calculators = pytest.importorskip("calorine.calculators")
    model = download_nep.MODEL.with_name("nep89.txt")
    if not model.is_file() or sha256(model.read_bytes()).hexdigest() != download_nep.NEP89_SHA256:
        pytest.skip("用 python examples/download_nep.py --nep89 准备 Pd–O 算例")
    root = tmp_path / "pd-o"
    cfg = load_config(
        EXAMPLE.with_name("variable_cell_pd_o_small.yaml"),
        out=root,
        population=5,
        epochs=2,
        max_relaxations=1,
    )
    cfg["calculator"]["model_path"] = str(model)
    cfg["variable_cell"]["counts"] = {"Pd": [1, 1], "O": [1, 1]}
    (winner,) = run_search(cfg)
    meta = json.loads((root / "run.json").read_text())
    assert meta["model_sha256"] == download_nep.NEP89_SHA256
    assert meta["initial"] == "SiteGenerator"
    assert winner["completed_states"] == 2
    mu = meta["chemical_potentials_eV"]
    calc = calculators.CPUNEP(str(model))
    scores = []
    for clean_path in (root / "cells").glob("*/clean.traj"):
        clean = read(clean_path)
        atoms = read(clean_path.parent / "Pd1O1/HS/best.traj")
        for system in (atoms, clean):
            assert system.get_potential_energy() == pytest.approx(
                calc.get_potential_energy(system), abs=1e-9
            )
            np.testing.assert_allclose(
                system.get_forces(apply_constraint=False),
                calc.get_forces(system),
                atol=1e-9,
                rtol=0,
            )
        excess = atoms.get_potential_energy() - clean.get_potential_energy() - mu["Pd"] - mu["O"]
        scores.append(excess / np.linalg.norm(np.cross(atoms.cell[0], atoms.cell[1])))
    assert len(scores) == 2
    assert winner["gamma_eV_A2"] == pytest.approx(min(scores), abs=1e-10)
