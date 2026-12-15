"""验证用户配置、几何变换、周期镜像与外部轨迹校验。"""

import numpy as np
import pytest
import yaml
from ase.io import write

from src.config import load_config
from src.surface import Surface


def test_partial_yaml_and_cli(tmp_path):
    path = tmp_path / "settings.yaml"
    path.write_text("search: {algorithms: [GA], epochs: 6}\nparameters: {GA: {pm: 0.2}}")
    cfg = load_config(path, epochs=2)
    assert cfg["search"]["epochs"] == 2
    assert cfg["search"]["algorithms"] == ["GA"]
    assert cfg["parameters"]["GA"] == {"pm": 0.2, "pc": 0.95}
    assert load_config()["parameters"]["GA"]["pm"] == 0.025


@pytest.mark.parametrize(
    "invalid",
    [
        {"search": {"algorithms": ["ABC", "ABC"]}},
        {"search": {"algorithms": ["XX"]}},
        {"search": {"population": True}},
        {"search": {"seed": -1}},
        {"search": {"epochs": 1.5}},
        {"search": {"max_relaxations": 0}},
        {"parameters": {"GWO": {"pm": 0.3}}},
        {"parameters": {"PSO": {"max_flag": 3.5}}},
        {"parameters": {"HS": {"fw_damp": 1.5}}},
        {"parameters": {"IGWO": {"a_min": 1.3, "a_max": 1.1}}},
        {"parameters": {"ABC": {"limti": 4}}},
        {"surface": {"size": [4, 3, 1]}},
        {"surface": {"fixed_layers": [3]}},
        {"surface": {"height": [2, 12]}},
        {"surface": {"scale": [1.2, 0.8]}},
        {"surface": {"adsorbates": ["Au", "NoSuchElement"]}},
        {"relax": {"fmax": float("nan")}},
        {"output": {"plot": "false"}},
        {"unknown": {}},
    ],
)
def test_invalid_config(tmp_path, invalid):
    path = tmp_path / "invalid.yaml"
    path.write_text(yaml.safe_dump(invalid))
    with pytest.raises(ValueError):
        load_config(path)


@pytest.mark.parametrize("orthogonal", [False, True])
def test_surface_roundtrip_preserves_user_order_and_slab(cfg, orthogonal):
    cfg["surface"].update(orthogonal=orthogonal, adsorbates=["Au", "Pt", "Au", "Pt"])
    surface = Surface(cfg["surface"], 42)
    atoms = surface.random_candidate()
    assert len(surface.slab) == 32 and len(atoms) == 36
    assert list(atoms.numbers[-4:]) == [79, 78, 79, 78]
    assert list(atoms.pbc) == [True, True, False]
    assert np.array_equal(atoms.constraints[0].get_indices(), np.arange(16))
    x = surface.encode(atoms)
    assert x.shape == (12,) and np.all((x >= 0) & (x <= 1))
    restored = surface.decode(x)
    np.testing.assert_allclose(restored.positions, atoms.positions, atol=1e-12)
    np.testing.assert_array_equal(restored.get_tags(), atoms.get_tags())
    assert surface.invalid_reason(restored) is None
    np.testing.assert_array_equal(
        Surface(cfg["surface"], 42).random_candidate().positions, atoms.positions
    )


def test_periodic_collision_and_boundary_repair(cfg):
    surface = Surface(cfg["surface"], 0)
    x = np.array([[0.01, 0.5, 0.4], [0.99, 0.5, 0.4], [0.2, 0, 0.2], [0.8, 0, 0.2]])
    assert surface.invalid_reason(surface.decode(x)) == "too_close"
    trial = np.tile([1.3, -1.2, 1.1], 4)
    np.testing.assert_allclose(surface.bound(trial), np.tile([0.3, 0.8, 0.9], 4))
    cfg["surface"]["scale"][0] = 0.8
    np.testing.assert_allclose(Surface(cfg["surface"], 0).bound(trial), np.tile([0.7, 0.8, 0.9], 4))


def test_all_supplied_frames_checked_before_relaxing(cfg, tmp_path):
    surface = Surface(cfg["surface"], 0)
    first = surface.random_candidate()
    bad = first.copy()
    bad.positions[0, 0] += 1
    path = tmp_path / "external.traj"
    write(path, [first, bad])
    with pytest.raises(ValueError, match="population"):
        next(surface.initial_candidates(3, path))
    with pytest.raises(ValueError, match="基底"):
        next(surface.initial_candidates(2, path))
    bad = first.copy()
    bad.positions[-1, 2] += 8
    write(path, [first, bad])
    with pytest.raises(ValueError, match="放置盒"):
        next(surface.initial_candidates(2, path))
