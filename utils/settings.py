"""读取 YAML，先把旧 GA 字段迁移到公共搜索配置，再统一校验。"""

from copy import deepcopy
from math import isfinite
from pathlib import Path

import yaml
from ase.data import atomic_numbers, chemical_symbols

# 旧项目只需提供建模参数。算法默认值集中在这里，避免各模块自行猜测。
DEFAULTS = {
    "search": dict(
        algorithms=["GA"],
        seed=12345,
        population_size=20,
        epochs=20,
        ratio_covalent=0.7,
        max_init_attempts=10000,
        max_relaxations=None,
    ),
    "ga": dict(mutation_probability=0.3, offspring_per_epoch=1),
    "hs": dict(memory_rate=0.95, pitch_rate=0.05, bandwidth=0.05, damping=0.999),
    "bbo": dict(mutation_probability=0.01, elites=2),
    "igwo": dict(a_min=0.02, a_max=2.2),
    "pso": dict(inertia_min=0.4, inertia_max=0.9, learning=1.2, refresh=7),
    "mvo": dict(wep_min=0.2, wep_max=1.0),
    "abc": dict(limit=25),
    "acor": dict(samples=25, q=0.5, zeta=1.0),
    "relax": dict(fmax=0.05, max_step=500, require_converged=True),
    "comparator": dict(pair_cor_cum_diff=0.015, pair_cor_max=0.7, dE=0.02, mic=True),
    "io": dict(outdir="./out", pop_init_traj="pop_init.traj", save_generations=True, plot=True),
    "calculator": dict(name="emt", model_path=None, device="cpu", default_dtype="float64"),
}
REQUIRED = {
    "slab": {"element", "size", "vacuum", "orthogonal", "fix_tag_list"},
    "adsorb": {"species"},
    "placement_box": {"z_offset", "v1_scale", "v2_scale", "v3_height"},
}


def load_config(path="config.yaml", *, search_overrides=None) -> dict:
    """读取 YAML，用调用方显式传入的搜索参数覆盖同名设置，再校验配置。"""
    with Path(path).open(encoding="utf-8") as stream:
        return normalize_config(yaml.safe_load(stream), search_overrides=search_overrides)


def normalize_config(raw: dict, *, search_overrides=None) -> dict:
    """也接受直接由 yaml.safe_load 得到的原项目字典，不原地修改调用方的数据。"""
    if not isinstance(raw, dict) or not all(isinstance(v, dict) for v in raw.values()):
        raise ValueError("YAML 顶层应为分组配置，每组包含若干键值对")
    cfg = deepcopy(raw)
    search, ga = cfg.setdefault("search", {}), cfg.setdefault("ga", {})
    if "n_to_test" in ga:
        # 老版按步数截断后仍参与排序。新配置默认严格收敛，旧版可显式开启。
        cfg.setdefault("relax", {}).setdefault("require_converged", False)
    for old, new in [
        ("n_to_test", "epochs"),
        ("population_size", "population_size"),
        ("ratio_covalent", "ratio_covalent"),
    ]:
        if old in ga:
            if new in search and search[new] != ga[old]:
                raise ValueError(f"ga.{old} 与 search.{new} 冲突，请只保留一个")
            search[new] = ga.pop(old)
    n_top = ga.pop("n_top", None)
    search.update(search_overrides or {})

    unknown = set(cfg) - DEFAULTS.keys() - REQUIRED.keys()
    if unknown:
        raise ValueError(f"无法识别的配置分组 {unknown}")
    for group, keys in REQUIRED.items():
        if set(cfg.get(group, {})) != keys:
            raise ValueError(f"{group} 需要且只接受以下字段 {sorted(keys)}")
    for group, defaults in DEFAULTS.items():
        extra = set(cfg.get(group, {})) - defaults.keys()
        if extra:
            raise ValueError(f"{group} 中无法识别的字段 {extra}")
        cfg[group] = deepcopy(defaults) | cfg.get(group, {})

    species = cfg["adsorb"]["species"]
    if not isinstance(species, list) or not species:
        raise ValueError("adsorb.species 需要非空的元素符号或原子序数列表")
    numbers = [atomic_numbers.get(s, 0) if isinstance(s, str) else s for s in species]
    if any(type(z) is not int or not 1 <= z < len(chemical_symbols) for z in numbers):
        raise ValueError(f"adsorb.species 存在无效元素 {species}")
    cfg["adsorb"]["species"] = numbers
    if n_top is not None and n_top != len(numbers):
        raise ValueError("ga.n_top 必须等于 adsorb.species 的长度，建议删除 n_top")
    names = cfg["search"]["algorithms"]
    if isinstance(names, str):
        names = [names]
    if not isinstance(names, list) or not all(isinstance(n, str) for n in names):
        raise ValueError("search.algorithms 应为算法名称列表")
    cfg["search"]["algorithms"] = [n.upper() for n in names]
    validate_config(cfg)
    return cfg


def validate_config(cfg: dict) -> None:
    from src.algorithms import ALGORITHMS

    search = cfg["search"]
    names = search["algorithms"]
    if not names or len(set(names)) != len(names) or set(names) - ALGORITHMS.keys():
        raise ValueError(
            f"请检查 search.algorithms 中的空值、重复或未知算法名，可选 {', '.join(ALGORITHMS)}"
        )
    _check_parameters(cfg)
    _check_surface(cfg)
    _check_calculator_and_paths(cfg)


def _check_parameters(cfg: dict) -> None:
    """在昂贵的结构生成和弛豫之前检查搜索与数值参数。"""
    search = cfg["search"]
    names = search["algorithms"]

    def integer(key, minimum=1):
        group, field = key.split(".")
        n = cfg[group][field]
        if type(n) is not int or n < minimum:
            raise ValueError(f"{key} 必须是至少为 {minimum} 的整数")

    def number(key, *, probability=False):
        group, field = key.split(".")
        x = cfg[group][field]
        if type(x) in (int, float) and isfinite(x) and (0 <= x <= 1 if probability else x > 0):
            return
        raise ValueError(f"{key} 应为" + (" 0 到 1 之间的数" if probability else "有限正数"))

    integer("search.seed", 0)
    if search["seed"] >= 2**32:
        raise ValueError("search.seed 应小于 2**32")
    integer("search.epochs", 0)
    if search["max_relaxations"] is not None:
        integer("search.max_relaxations")
    integer("search.population_size", 3 if set(names) & {"PSO", "GWO", "IGWO"} else 2)
    for key in (
        "search.max_init_attempts",
        "ga.offspring_per_epoch",
        "relax.max_step",
        "pso.refresh",
        "abc.limit",
        "acor.samples",
        "bbo.elites",
    ):
        integer(key)
    for key in (
        "slab.vacuum",
        "placement_box.z_offset",
        "placement_box.v1_scale",
        "placement_box.v2_scale",
        "placement_box.v3_height",
        "search.ratio_covalent",
        "relax.fmax",
        "comparator.pair_cor_cum_diff",
        "comparator.pair_cor_max",
        "comparator.dE",
        "hs.bandwidth",
        "igwo.a_min",
        "igwo.a_max",
        "pso.learning",
        "pso.inertia_min",
        "pso.inertia_max",
        "acor.q",
        "acor.zeta",
    ):
        number(key)
    for key in (
        "ga.mutation_probability",
        "bbo.mutation_probability",
        "hs.pitch_rate",
        "hs.memory_rate",
        "hs.damping",
        "mvo.wep_min",
        "mvo.wep_max",
    ):
        number(key, probability=True)
    for key in (
        "slab.orthogonal",
        "comparator.mic",
        "relax.require_converged",
        "io.save_generations",
        "io.plot",
    ):
        group, field = key.split(".")
        if type(cfg[group][field]) is not bool:
            raise ValueError(f"{key} 必须是 true 或 false")
    for group, prefix in (("igwo", "a"), ("pso", "inertia"), ("mvo", "wep")):
        if cfg[group][prefix + "_min"] > cfg[group][prefix + "_max"]:
            raise ValueError(f"{group}.{prefix}_min 不应大于上限")
    if "BBO" in names and cfg["bbo"]["elites"] >= search["population_size"]:
        raise ValueError("bbo.elites 必须小于种群大小")
    if "GA" in names and len(cfg["adsorb"]["species"]) < 2:
        raise ValueError("GA 切割拼接需要至少两个吸附原子，单原子可使用其他算法")


def _check_surface(cfg: dict) -> None:
    slab, box = cfg["slab"], cfg["placement_box"]
    size, tags = slab["size"], slab["fix_tag_list"]
    if (
        not isinstance(size, list)
        or len(size) != 3
        or any(type(i) is not int or i < 1 for i in size)
    ):
        raise ValueError("slab.size 应包含三个正整数")
    if slab["orthogonal"] and size[1] % 2:
        raise ValueError("正交 fcc111 表面要求 slab.size 的第二个数为偶数")
    if not isinstance(tags, list) or any(
        type(t) is not int or t not in range(1, size[2] + 1) for t in tags
    ):
        raise ValueError("slab.fix_tag_list 应只包含实际存在的层号")
    if slab["element"] not in chemical_symbols[1:]:
        raise ValueError("slab.element 必须是有效的元素符号")
    if max(box["v1_scale"], box["v2_scale"]) > 1:
        raise ValueError("面内放置盒不能超出晶胞，v1_scale 和 v2_scale 应在 (0, 1] 内")
    if box["z_offset"] + box["v3_height"] > slab["vacuum"]:
        raise ValueError("放置盒超出上方真空层，请增加 slab.vacuum")


def _check_calculator_and_paths(cfg: dict) -> None:
    if str(cfg["calculator"]["name"]).lower() not in {"emt", "mace"}:
        raise ValueError("calculator.name 应为 emt 或 mace")
    if cfg["calculator"]["name"].lower() == "mace":
        for key in ("device", "model_path"):
            if not isinstance(cfg["calculator"][key], str) or not cfg["calculator"][key].strip():
                raise ValueError(f"使用 MACE 必须指定 calculator.{key}")
    if cfg["calculator"]["default_dtype"] not in ("float32", "float64"):
        raise ValueError("calculator.default_dtype 应为 float32 或 float64")
    for key in ("pop_init_traj", "outdir"):
        if not isinstance(cfg["io"][key], str) or not cfg["io"][key].strip():
            raise ValueError(f"io.{key} 应为非空路径")
