"""按覆盖度筛选组成，用同一势能模型的干净基底和化学势比较不同晶胞。"""

from collections import Counter
from itertools import product

import numpy as np
from ase.build import bulk
from scipy.interpolate import Rbf


def elements(cfg: dict) -> tuple[str, ...]:
    """所有覆盖度向量都按配置中的元素顺序排列。"""
    return tuple(dict.fromkeys(cfg["variable_cell"]["counts"] or cfg["surface"]["adsorbates"]))


def compositions(cfg: dict, ratio: int) -> list[tuple[int, ...]]:
    limits = cfg["variable_cell"]["counts"]
    if limits is None:
        return [tuple(Counter(cfg["surface"]["adsorbates"]).values())]
    ranges = [range(low, (ratio if high is None else high) + 1) for low, high in limits.values()]
    grid = [counts for counts in product(*ranges) if any(counts)]
    if not grid:
        raise ValueError(f"面积倍率 {ratio} 下没有有效组成，请检查 variable_cell.counts")
    return grid


def chemical_potentials(cfg: dict, calc) -> dict[str, float]:
    """化学势以每个活性原子的 eV 计。金属可用同一计算器求体相每原子能量。"""
    values = cfg["variable_cell"]["chemical_potentials"] or {}
    mu = {}
    for symbol in elements(cfg):
        value = values.get(symbol, "bulk")
        if value == "bulk":
            try:
                atoms = bulk(symbol)
            except ValueError as exc:
                raise ValueError(
                    f"请在 variable_cell.chemical_potentials 中指定 {symbol} 的化学势"
                ) from exc
            atoms.calc = calc
            value = atoms.get_potential_energy() / len(atoms)
        if not np.isfinite(value):
            raise ValueError(f"{symbol} 的化学势应为有限数")
        mu[symbol] = float(value)
    return mu


def coverage(counts, ratio):
    return tuple(n / ratio for n in counts)


def _predict(points, values, target):
    """与 ASOP 公开实现一致，使用多二次径向基函数拟合最低表面巨势。"""
    if len(points) == 1:
        return np.full(len(target), values[0])
    interpolator = Rbf(*points.T, values, function="multiquadric", smooth=0.01)
    return interpolator(*target.T)


def select_compositions(grid, ratio, k, history, exploration=0.0):
    """所有算法共享同一批组成。预测只用于选点，排名始终来自实际计算。"""
    if k is None or len(grid) <= k:
        return grid
    if not history:
        # 小晶胞均未产生合格起点时，均匀抽取 k 个组成，维持预览中的预算。
        return [grid[i] for i in np.linspace(0, len(grid) - 1, k, dtype=int)]
    # 优先拟合相对干净表面有利的点，尚未找到此类点时用已完成的全部评价。
    favorable = {x: y for x, y in history.items() if y < 0}
    data = favorable if len(favorable) >= 2 else history
    points = np.asarray(list(data))
    values = np.asarray(list(data.values()))
    target = np.asarray(grid) / ratio
    score = _predict(points, values, target)
    if exploration and len(points) >= 3:
        # 可选扩展。轮流留出一组已知点，用各次预测的标准差衡量不确定度。
        predictions = []
        folds = min(len(points), 5)
        for i in range(folds):
            keep = np.arange(len(points)) % folds != i
            predictions.append(_predict(points[keep], values[keep], target))
        score -= exploration * np.std(predictions, axis=0)
    return [grid[i] for i in np.argsort(score, kind="stable")[:k]]
