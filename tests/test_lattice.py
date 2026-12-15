"""核对晶胞矩阵、覆盖度预算、周期吸附位和距离修正。"""

from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
import pytest
import yaml

from main import main
from src.composition import compositions, select_compositions
from src.config import load_config
from src.lattice import FACETS, area_ratio, build_slab, cell_matrices
from src.sites import adsorption_sites
from src.surface import Surface
from src.variable_cell import plan_cells

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/variable_cell_pd_o.yaml"


def test_palladium_plan_matches_table_s1():
    plan = plan_cells(load_config(EXAMPLE))
    assert Counter(c.ratio for c in plan) == {
        4: 4,
        5: 2,
        6: 4,
        7: 1,
        8: 7,
        9: 4,
        10: 6,
        11: 3,
        12: 11,
        16: 1,
        25: 1,
    }
    assert len({c.name for c in plan}) == 44
    assert plan[0].matrix == [[1, 3], [-1, 1]]
    assert plan[-1].matrix == [[5, 0], [0, 5]]
    budgets = Counter()
    for cell in plan:
        assert cell.n_states == (16 if cell.ratio == 4 else 15)
        assert len(cell.grid) == cell.ratio**2
        budgets[cell.search["population"], cell.search["epochs"]] += cell.n_states
    assert budgets == {(20, 10): 154, (20, 20): 180, (50, 20): 300, (50, 100): 15, (50, 200): 15}
    assert sum(budgets.values()) == 664
    assert sum(p * e * n for (p, e), n in budgets.items()) == 627800


def test_preview_needs_no_weights_and_honors_overrides(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    main(["--config", str(EXAMPLE), "--plan", "--all", "--population", "10", "--epochs", "2"])
    output = capsys.readouterr().out
    assert "44 个晶胞" in output and "10 种算法" in output and "13,280" in output
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("facet", list(FACETS))
def test_transformed_surface_and_periodic_sites(cfg, facet):
    settings = cfg["surface"]
    settings.update(facet=facet, size=[1, 1, 3], fixed_layers=[3], initialization="delaunay")
    primitive = build_slab(dict(settings, matrix=[[1, 0], [0, 1]]))
    # 自动生成的形状与用户指定的旋转超胞合并，相同矩阵只保留一次。
    cfg["variable_cell"].update(matrices=[[[2, 1], [-1, 2]]] * 2)
    matrices = cell_matrices(cfg)
    assert matrices.count([[2, 1], [-1, 2]]) == 1
    for matrix in matrices:
        ratio = area_ratio(matrix)
        surface = Surface(dict(settings, matrix=matrix), 42)
        slab = surface.slab
        assert len(slab) == 3 * ratio
        assert list(slab.pbc) == [True, True, False]
        np.testing.assert_allclose(slab.cell[:2], matrix @ primitive.cell[:2], atol=1e-12)
        np.testing.assert_allclose(slab.cell[2], primitive.cell[2])
        fixed = slab.constraints[0].get_indices()
        np.testing.assert_array_equal(fixed, np.flatnonzero(slab.get_tags() == 3))
        assert len(fixed) == ratio
        sites = adsorption_sites(slab, surface.basis)
        assert len(sites) == ratio * (6 if facet == "fcc111" else 4)
        start = surface.random_candidate()
        assert surface.invalid_reason(start) is None
        np.testing.assert_allclose(
            surface.decode(surface.encode(start)).positions, start.positions, atol=1e-12
        )


def test_dense_oxide_and_periodic_contacts():
    cfg = load_config(EXAMPLE)
    settings = dict(cfg["surface"], matrix=[[5, 0], [0, 5]], adsorbates=["Pd", "O"] * 20)
    surface = Surface(settings, 12345)
    for _ in range(5):
        atoms = surface.random_candidate()
        assert surface.invalid_reason(atoms) is None
        assert atoms[-40:].get_chemical_symbols() == settings["adsorbates"]
    pair = Surface(dict(settings, adsorbates=["Pd", "Pd"]), 42)
    for x in ([0, 0.25, 0.4, 0, 0.25, 0.4], [0.01, 0.25, 0.4, 0.99, 0.25, 0.4]):
        assert pair.invalid_reason(pair.decode(np.array(x))) == "too_close"
        corrected = pair.correct(np.array(x))
        assert pair.invalid_reason(pair.decode(corrected)) is None
        np.testing.assert_allclose(pair.correct(corrected), corrected)


def test_composition_selection_matches_asop_and_respects_budget(cfg):
    cfg["variable_cell"]["counts"] = {"Au": [0, 1], "Pt": [0, None]}
    assert compositions(cfg, 2) == [(0, 1), (0, 2), (1, 0), (1, 1), (1, 2)]
    grid = list(product(range(1, 9), repeat=2))
    history = {(0.25, 0.25): -0.01, (0.25, 0.5): -0.20, (0.5, 0.25): -0.11, (0.5, 0.5): -0.16}
    assert select_compositions(grid, 8, 3, history) == [(8, 8), (7, 8), (8, 7)]
    assert select_compositions(grid, 8, 3, history, 1.0) == [(8, 8), (7, 8), (1, 8)]
    assert select_compositions(grid, 8, None, history) == grid
    assert len(set(select_compositions(grid, 8, 3, {}))) == 3
    assert len(select_compositions(grid, 8, 3, {(0.25, 0.25): 0.5})) == 3


@pytest.mark.parametrize(
    "options",
    [
        {"area_range": [5, 3]},
        {"area_range": None},
        {"matrices": [[[1, 2], [2, 4]]]},
        {"matrices": [[[1, 2], [3, 4]]]},
        {"matrices": [[[True, 0], [0, 1]]]},
        {"matrices": [[[2, 0, 0], [0, 2, 0]]]},
        {"counts": {"Au": [3, 2]}},
        {"counts": {"XX": [1, None]}},
        {"chemical_potentials": {"Au": "bulk"}},
        {"chemical_potentials": {"Au": "bulk", "Pt": float("nan")}},
        {"top_k": False},
        {"exploration": -1},
        {"exploration": 1},
    ],
)
def test_reject_bad_cell_settings(tmp_path, options):
    path = tmp_path / "invalid.yaml"
    path.write_text(yaml.safe_dump({"variable_cell": {"enabled": True, **options}}))
    with pytest.raises(ValueError):
        load_config(path)
