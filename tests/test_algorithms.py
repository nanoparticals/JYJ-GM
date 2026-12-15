"""十种算法必须使用指定的上游类，并遵守同一套构造和求解接口。"""

import hashlib
import inspect
from pathlib import Path

import numpy as np
import pytest
from mealpy import ABC, ACOR, BBO, GA, GWO, MVO, PSO, WOA, FloatVar

from src.algorithms import ALGORITHMS, build_optimizer
from src.algorithms.hasgo.HS import DevHS
from src.config import load_config

UPSTREAM = {
    "HS": DevHS,
    "BBO": BBO.DevBBO,
    "GA": GA.BaseGA,
    "GWO": GWO.OriginalGWO,
    "WOA": WOA.OriginalWOA,
    "IGWO": GWO.IGWO,
    "PSO": PSO.CL_PSO,
    "MVO": MVO.OriginalMVO,
    "ABC": ABC.OriginalABC,
    "ACOR": ACOR.OriginalACOR,
}


def test_hasgo_source_matches_upstream():
    source = Path(inspect.getfile(DevHS)).read_bytes()
    expected = "78e765e688f4a3fbeb0829b7adf53e8d1d8bc6f7d4b4563e3a32e16e381e9fe7"
    assert hashlib.sha256(source).hexdigest() == expected
    assert set(ALGORITHMS) == set(UPSTREAM)


def test_config_examples_cover_all_algorithms():
    """检查单算法配置和批量算例共用同一套参数，并分别保存结果。"""
    examples = Path(__file__).resolve().parents[1] / "examples"
    batch = load_config(examples / "compare.yaml")
    assert set(batch["search"]["algorithms"]) == set(ALGORITHMS)
    outputs = {batch["output"]["directory"]}
    for name, spec in ALGORITHMS.items():
        cfg = load_config(examples / "configs" / f"{name}.yaml")
        assert cfg["search"] == batch["search"] | {"algorithms": [name]}
        options = cfg["parameters"][name]
        assert options == batch["parameters"][name]
        model = build_optimizer(
            name,
            epochs=cfg["search"]["epochs"],
            population=cfg["search"]["population"],
            parameters=options,
        )
        assert type(model) is spec.optimizer
        assert cfg["output"]["directory"] not in outputs
        outputs.add(cfg["output"]["directory"])


@pytest.mark.parametrize("name", UPSTREAM)
def test_native_solver_and_parameters(name):
    """相同种子、初始种群及球函数下，注册入口与直接实例化上游类的演化结果相同。"""
    options = ALGORITHMS[name].defaults
    model = build_optimizer(name, epochs=4, population=10, parameters={})
    direct = UPSTREAM[name](epoch=4, pop_size=10, **options)
    assert type(model) is UPSTREAM[name]
    assert options.keys() <= inspect.signature(type(model)).parameters.keys()
    for key, value in options.items():
        assert getattr(model, key) == value
    start = np.random.default_rng(42).random((10, 6))
    for solver in (model, direct):
        solver.solve(
            {
                "bounds": FloatVar(lb=np.zeros(6), ub=np.ones(6)),
                "obj_func": lambda x: np.sum((x - 0.5) ** 2),
                "minmax": "min",
                "log_to": None,
            },
            starting_solutions=start.copy(),
            seed=12,
        )
    assert len(model.history.list_global_best_fit) == 4
    np.testing.assert_array_equal(
        model.history.list_global_best_fit, direct.history.list_global_best_fit
    )
    np.testing.assert_array_equal([a.solution for a in model.pop], [a.solution for a in direct.pop])


@pytest.mark.parametrize(
    ("name", "population", "options"),
    [
        ("GA", 8, {}),
        ("GA", 11, {}),
        ("HS", 4, {}),
        ("GA", 10, {"pm": 1.2}),
        ("BBO", 10, {"n_elites": 6}),
        ("GWO", 10, {"pc": 0.2}),
        ("HS", 10, {"epoch": 2}),
    ],
)
def test_invalid_algorithm_options(name, population, options):
    with pytest.raises(ValueError, match=name):
        build_optimizer(name, epochs=5, population=population, parameters=options)
