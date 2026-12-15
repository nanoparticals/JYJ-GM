"""几何、元素顺序、周期边界与旧配置迁移。"""

from copy import deepcopy

import numpy as np
import pytest

from struct_gen import Surface
from utils.settings import normalize_config


def test_old_keys_are_migrated_without_modifying_input(cfg):
    cfg.pop("search")
    cfg["ga"] = dict(
        population_size=4, mutation_probability=0.5, n_to_test=7, ratio_covalent=0.8, n_top=4
    )
    cfg["relax"] = {"max_step": 100, "fmax": 0.05}
    original = deepcopy(cfg)
    result = normalize_config(cfg)
    assert result["search"]["epochs"] == 7
    assert result["search"]["population_size"] == 4
    assert result["search"]["ratio_covalent"] == 0.8
    assert not result["relax"]["require_converged"]
    assert cfg == original
    assert normalize_config(result) == result


@pytest.mark.parametrize(
    ("group", "key", "value"),
    [
        ("search", "algorithms", ["ABC", "abc"]),
        ("search", "algorithms", ["not_an_algorithm"]),
        ("search", "population_size", 1),
        ("search", "seed", -1),
        ("search", "epochs", 1.5),
        ("search", "max_relaxations", 0),
        ("search", "ratio_covalent", float("inf")),
        ("ga", "n_top", 3),
        ("ga", "n_to_test", 20),
        ("ga", "mutation_probability", -0.1),
        ("slab", "size", [4, 3, 1]),
        ("slab", "fix_tag_list", [3]),
        ("placement_box", "v3_height", 10),
        ("placement_box", "v2_scale", 1.2),
        ("adsorb", "species", ["Au", "NoSuchElement"]),
        ("relax", "fmax", float("nan")),
        ("relax", "require_converged", "false"),
        ("calculator", "name", "emt_typo"),
        ("abc", "limti", 2),
    ],
)
def test_bad_input_fails_before_calculation(cfg, group, key, value):
    cfg[group][key] = value
    with pytest.raises(ValueError):
        normalize_config(cfg)


@pytest.mark.parametrize("orthogonal", [False, True])
def test_surface_roundtrip_preserves_tags_cell_and_user_order(cfg, orthogonal):
    cfg["slab"]["orthogonal"] = orthogonal
    cfg["adsorb"]["species"] = ["Au", "Pt", "Au", "Pt"]
    surface = Surface(normalize_config(cfg))
    atoms = surface.random_candidate()
    assert len(surface.slab) == 32 and len(atoms) == 36
    assert list(atoms.numbers[-4:]) == [79, 78, 79, 78]
    assert np.array_equal(atoms.constraints[0].get_indices(), np.arange(16))
    assert list(atoms.pbc) == [True, True, False]
    x = surface.encode(atoms)
    assert x.shape == (12,) and np.all((x >= 0) & (x <= 1))
    restored = surface.decode(x)
    np.testing.assert_allclose(restored.positions, atoms.positions, atol=1e-12)
    np.testing.assert_allclose(restored.cell, atoms.cell)
    np.testing.assert_array_equal(restored.get_tags(), atoms.get_tags())
    assert surface.invalid_reason(restored) is None
    np.testing.assert_allclose(surface.encode(surface.check_initial(atoms)), x)


def test_seed_reproducible_and_does_not_use_global_rng(cfg):
    np.random.seed(145)
    expected = np.random.RandomState(145).random()
    first = Surface(cfg).random_candidate()
    second = Surface(cfg).random_candidate()
    np.testing.assert_array_equal(first.positions, second.positions)
    assert np.random.random() == expected


def test_periodic_collision_and_boundary_repair(cfg):
    surface = Surface(cfg)
    x = np.array([[0.01, 0.5, 0.4], [0.99, 0.5, 0.4], [0.2, 0, 0.2], [0.8, 0, 0.2]])
    assert surface.invalid_reason(surface.decode(x)) == "too_close"
    trial = np.tile([1.3, -1.2, 1.1], 4)
    np.testing.assert_allclose(surface.bound(trial), np.tile([0.3, 0.8, 0.9], 4))
    cfg["placement_box"]["v1_scale"] = 0.8
    np.testing.assert_allclose(Surface(cfg).bound(trial), np.tile([0.7, 0.8, 0.9], 4))


def test_generation_and_external_frame_errors(cfg, monkeypatch):
    surface = Surface(cfg)
    atoms = surface.random_candidate()
    with pytest.raises(ValueError, match="原子数"):
        surface.check_initial(atoms[:-1])
    atoms.positions[0, 0] += 1
    with pytest.raises(ValueError, match="基底"):
        surface.check_initial(atoms)
    monkeypatch.setattr(surface.generator, "get_new_candidate", lambda maxiter: None)
    with pytest.raises(RuntimeError, match="放置盒"):
        surface.random_candidate()


@pytest.mark.parametrize("orthogonal", [False, True])
def test_alignment_is_invariant_to_permutation_and_periodic_images(cfg, orthogonal):
    cfg["slab"]["orthogonal"] = orthogonal
    surface = Surface(cfg)
    ref = surface.encode(surface.random_candidate()).reshape(-1, 3)
    equivalent = ref[[1, 0, 3, 2]].copy()
    equivalent[0, 0] -= 1
    equivalent[1, 1] += 1
    aligned = surface.align(equivalent.ravel(), ref.ravel())
    np.testing.assert_allclose(aligned, ref.ravel(), atol=1e-12)
    mixed = ref[[2, 1, 0, 3]]
    assert not np.allclose(surface.align(mixed.ravel(), ref.ravel()), ref.ravel())


def test_alignment_does_not_wrap_a_truncated_box(cfg):
    cfg["placement_box"]["v1_scale"] = 0.8
    cfg["adsorb"]["species"] = [79, 78]
    surface = Surface(cfg)
    ref = np.array([0.01, 0.02, 0.2, 0.8, 0.8, 0.8])
    other = np.array([0.99, 0.98, 0.2, 0.8, 0.8, 0.8])
    aligned = surface.align(other, ref)
    np.testing.assert_allclose(aligned[:3], [0.99, -0.02, 0.2], atol=1e-12)
