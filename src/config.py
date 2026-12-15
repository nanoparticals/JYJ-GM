"""从 YAML 读取计算参数，命令行只覆盖用户明确给出的选项。"""

from math import isfinite
from pathlib import Path

import yaml
from ase.data import atomic_numbers

from .algorithms import ALGORITHMS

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
    if type(surface["orthogonal"]) is not bool or (surface["orthogonal"] and size[1] % 2):
        raise ValueError("orthogonal 应为布尔值，正交 fcc111 表面要求第二个尺寸为偶数")
    if not isinstance(layers, list) or any(
        type(i) is not int or not 1 <= i <= size[2] for i in layers
    ):
        raise ValueError("fixed_layers 应只包含实际存在的层号")
    symbols = surface["adsorbates"]
    if (
        not isinstance(symbols, list)
        or not symbols
        or any(
            not isinstance(s, str) or not atomic_numbers.get(s)
            for s in [surface["element"], *symbols]
        )
    ):
        raise ValueError("element 和 adsorbates 需要有效的元素符号")
    if not positive(surface["distance_ratio"]) or not positive(surface["vacuum"]):
        raise ValueError("distance_ratio 和 vacuum 应为有限正数")
    for key in ("height", "scale"):
        pair = surface[key]
        if not isinstance(pair, list) or len(pair) != 2 or not all(map(positive, pair)):
            raise ValueError(f"surface.{key} 需要两个有限正数")
    low, high = surface["height"]
    if not low < high <= surface["vacuum"] or max(surface["scale"]) > 1:
        raise ValueError("放置盒超出晶胞，请核对 height、scale 和 vacuum")
    directory = cfg["output"]["directory"]
    if (
        not isinstance(directory, str)
        or not directory.strip()
        or type(cfg["output"]["plot"]) is not bool
    ):
        raise ValueError("output.directory 需要非空路径，plot 需要布尔值")
