"""从 YAML 读取计算参数，命令行只覆盖用户明确给出的选项。"""

from math import isfinite
from pathlib import Path

import yaml
from ase.data import atomic_numbers

from .algorithms import ALGORITHMS
from .lattice import FACETS, validate_matrix

DEFAULT_CONFIG = Path(__file__).resolve().parents[1] / "config.yaml"


def load_config(path=None, *, out=None, **overrides) -> dict:
    """按默认配置、算例文件、命令行的顺序合并，检查拼写和数值类型。"""
    cfg = yaml.safe_load(DEFAULT_CONFIG.read_text(encoding="utf-8"))
    defaults = {name: spec.defaults.copy() for name, spec in ALGORITHMS.items()}
    _merge(defaults, cfg.get("parameters", {}), "parameters.")
    cfg["parameters"] = defaults
    if path:
        _merge(cfg, yaml.safe_load(Path(path).read_text(encoding="utf-8")))
    _merge(cfg["search"], {k: v for k, v in overrides.items() if v is not None}, "search.")
    if out is not None:
        cfg["output"]["directory"] = str(out)
    validate(cfg)
    return cfg


def _merge(target, values, prefix=""):
    """按字段合并局部配置。例如只覆盖 GA.pm 时保留 GA.pc。"""
    if not isinstance(values, dict):
        raise ValueError(f"{prefix or '配置'}需要键值对")
    for key, value in values.items():
        if key not in target:
            raise ValueError(f"未知配置项 {prefix}{key}")
        if isinstance(target[key], dict):
            _merge(target[key], value, f"{prefix}{key}.")
        else:
            target[key] = value


def positive(x):
    return type(x) in (float, int) and isfinite(x) and x > 0


def validate(cfg: dict) -> None:
    search, surface = cfg["search"], cfg["surface"]
    variable = cfg["variable_cell"]
    if type(variable["enabled"]) is not bool:
        raise ValueError("variable_cell.enabled 需要布尔值")
    names = search["algorithms"]
    if (
        not isinstance(names, list)
        or not names
        or any(not isinstance(n, str) or n not in ALGORITHMS for n in names)
        or len(set(names)) != len(names)
    ):
        raise ValueError(f"search.algorithms 需要不重复的算法名列表，可选 {', '.join(ALGORITHMS)}")
    for key, value in (
        ("population", search["population"]),
        ("epochs", search["epochs"]),
        ("steps", cfg["relax"]["steps"]),
    ):
        if variable["enabled"] and key in ("population", "epochs") and value == "auto":
            continue
        if type(value) is not int or value < 1:
            raise ValueError(f"{key} 应为正整数")
    limit = search["max_relaxations"]
    if limit is not None and (type(limit) is not int or limit < 1):
        raise ValueError("max_relaxations 应为正整数或 null")
    if type(search["seed"]) is not int or not 0 <= search["seed"] < 2**32:
        raise ValueError("seed 应为 [0, 2**32) 范围内的整数")
    if not positive(cfg["relax"]["fmax"]):
        raise ValueError("relax.fmax 应为有限正数")

    # 部分上游类会把小数截成整数，读取时先拒绝这种输入。
    for name, values in cfg["parameters"].items():
        for key, value in values.items():
            default = ALGORITHMS[name].defaults[key]
            if not positive(value) or (type(default) is int and type(value) is not int):
                raise ValueError(f"请检查 parameters.{name}.{key} 的类型和取值")
    if cfg["parameters"]["HS"]["fw_damp"] > 1:
        raise ValueError("HS.fw_damp 不得大于 1")
    igwo = cfg["parameters"]["IGWO"]
    if igwo["a_min"] > igwo["a_max"]:
        raise ValueError("IGWO.a_min 不得大于 a_max")

    size, layers = surface["size"], surface["fixed_layers"]
    if (
        not isinstance(size, list)
        or len(size) != 3
        or any(type(n) is not int or n < 1 for n in size)
    ):
        raise ValueError("surface.size 应包含三个正整数")
    if not isinstance(surface["facet"], str) or surface["facet"] not in FACETS:
        raise ValueError(f"surface.facet 可选 {', '.join(FACETS)}")
    if surface["initialization"] not in ("random", "delaunay"):
        raise ValueError("surface.initialization 可选 random 或 delaunay")
    if type(surface["repair_contacts"]) is not bool:
        raise ValueError("surface.repair_contacts 需要布尔值")
    if surface["matrix"] is not None:
        validate_matrix(surface["matrix"])
        if variable["enabled"]:
            raise ValueError(
                "可变晶胞请将矩阵写入 variable_cell.matrices，保留 surface.matrix 为 null"
            )
    fixed_111 = (
        surface["facet"] == "fcc111" and surface["matrix"] is None and not variable["enabled"]
    )
    if type(surface["orthogonal"]) is not bool or (
        fixed_111 and surface["orthogonal"] and size[1] % 2
    ):
        raise ValueError("orthogonal 应为布尔值，正交 fcc111 表面要求第二个尺寸为偶数")
    if not isinstance(layers, list) or any(
        type(i) is not int or not 1 <= i <= size[2] for i in layers
    ):
        raise ValueError("fixed_layers 应只包含实际存在的层号")
    symbols = surface["adsorbates"]
    if (
        not isinstance(symbols, list)
        or (not symbols and not (variable["enabled"] and variable["counts"]))
        or any(
            not isinstance(s, str) or not atomic_numbers.get(s)
            for s in [surface["element"], *symbols]
        )
    ):
        raise ValueError("element 和 adsorbates 需要有效的元素符号")
    if variable["enabled"]:
        _validate_cells(variable, symbols)
    if not positive(surface["distance_ratio"]) or not positive(surface["vacuum"]):
        raise ValueError("distance_ratio 和 vacuum 应为有限正数")
    for key in ("height", "scale"):
        pair = surface[key]
        if not isinstance(pair, list) or len(pair) != 2 or not all(map(positive, pair)):
            raise ValueError(f"surface.{key} 需要两个有限正数")
    low, high = surface["height"]
    floor = surface["relaxed_min_height"]
    if type(floor) not in (int, float) or not isfinite(floor) or floor > low:
        raise ValueError("surface.relaxed_min_height 需要不高于起始高度下界的有限数")
    if not low < high <= surface["vacuum"] or max(surface["scale"]) > 1:
        raise ValueError("放置盒超出晶胞，请核对 height、scale 和 vacuum")
    directory = cfg["output"]["directory"]
    if (
        not isinstance(directory, str)
        or not directory.strip()
        or type(cfg["output"]["plot"]) is not bool
    ):
        raise ValueError("output.directory 需要非空路径，plot 需要布尔值")


def _validate_cells(options: dict, symbols: list) -> None:
    """检查矩阵、组成和化学势。null 上界在各个晶胞内按面积倍率展开。"""
    limits, matrices = options["area_range"], options["matrices"]
    if limits is not None and (
        not isinstance(limits, list)
        or len(limits) != 2
        or any(type(n) is not int for n in limits)
        or not 1 <= limits[0] <= limits[1]
    ):
        raise ValueError("variable_cell.area_range 需要递增的正整数区间或 null")
    if not isinstance(matrices, list) or (limits is None and not matrices):
        raise ValueError("variable_cell.matrices 需要矩阵列表，须指定矩阵或面积范围")
    for matrix in matrices:
        validate_matrix(matrix)

    counts = options["counts"]
    if counts is not None:
        if not isinstance(counts, dict) or not counts:
            raise ValueError("variable_cell.counts 需要按元素指定原子数范围")
        for element, bounds in counts.items():
            if (
                not atomic_numbers.get(element)
                or not isinstance(bounds, list)
                or len(bounds) != 2
                or type(bounds[0]) is not int
                or bounds[0] < 0
                or (
                    bounds[1] is not None
                    and (type(bounds[1]) is not int or bounds[1] < max(1, bounds[0]))
                )
            ):
                raise ValueError(f"请检查 variable_cell.counts.{element} 的元素和数量范围")
    potentials = options["chemical_potentials"]
    if potentials is not None and (
        not isinstance(potentials, dict)
        or set(potentials) != set(counts or symbols)
        or any(
            mu != "bulk" and (type(mu) not in (float, int) or not isfinite(mu))
            for mu in potentials.values()
        )
    ):
        raise ValueError("variable_cell.chemical_potentials 应为每种活性元素指定 eV 数值或 bulk")

    k, weight = options["top_k"], options["exploration"]
    if k is not None and (type(k) is not int or k < 1):
        raise ValueError("variable_cell.top_k 需要正整数或 null")
    if type(weight) not in (int, float) or not isfinite(weight) or weight < 0 or (weight and not k):
        raise ValueError("exploration 应为非负有限数，启用时请同时设置 top_k")
