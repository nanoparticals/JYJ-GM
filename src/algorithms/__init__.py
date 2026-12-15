"""十种算法只在这里注册。结构、能量和输出由公共搜索流程处理。"""

from dataclasses import dataclass

from mealpy import ABC, ACOR, BBO, GA, GWO, MVO, PSO, WOA
from mealpy.optimizer import Optimizer

from .hasgo.HS import DevHS

HASGO_COMMIT = "5ba3522dd0f90725a2b005188e21721b6360f0e4"


@dataclass(frozen=True)
class Algorithm:
    """注册一项算法只需给出上游类和允许调整的参数及其默认值。"""

    optimizer: type[Optimizer]
    defaults: dict[str, float | int]


# 沿用 HASGO 的选择方式，HS 使用其定制类，其他算法直接导入 MEALPY。
ALGORITHMS = {
    "HS": Algorithm(DevHS, dict(c_r=0.95, pa_r=0.05, fw_para=0.05, fw_damp=0.999)),
    "BBO": Algorithm(BBO.DevBBO, dict(p_m=0.01, n_elites=2)),
    "GA": Algorithm(GA.BaseGA, dict(pc=0.95, pm=0.025)),
    "GWO": Algorithm(GWO.OriginalGWO, {}),
    "WOA": Algorithm(WOA.OriginalWOA, {}),
    "IGWO": Algorithm(GWO.IGWO, dict(a_min=0.02, a_max=2.2)),
    "PSO": Algorithm(PSO.CL_PSO, dict(c_local=1.2, w_min=0.4, w_max=0.9, max_flag=7)),
    "MVO": Algorithm(MVO.OriginalMVO, dict(wep_min=0.2, wep_max=1.0)),
    "ABC": Algorithm(ABC.OriginalABC, dict(n_limits=25)),
    "ACOR": Algorithm(ACOR.OriginalACOR, dict(sample_count=25, intent_factor=0.5, zeta=1.0)),
}


def build_optimizer(name: str, *, epochs: int, population: int, parameters: dict) -> Optimizer:
    """统一转换公共参数，禁止通过上游的 **kwargs 静默传入拼错的键。"""
    spec = ALGORITHMS[name]
    unknown = parameters.keys() - spec.defaults.keys()
    if unknown:
        raise ValueError(f"parameters.{name} 含未知参数 {unknown}")
    # BaseGA 用 20% 的个体选双亲，每轮成对生成子代。
    if name == "GA" and (population < 10 or population % 2):
        raise ValueError("GA 需要至少 10 个个体，且 population 须为偶数")
    options = spec.defaults | parameters
    try:
        return spec.optimizer(epoch=epochs, pop_size=population, **options)
    except ValueError as exc:
        raise ValueError(f"{name} 参数有误，{exc}") from exc


def build_optimizers(cfg: dict) -> dict[str, Optimizer]:
    """每个晶胞和组成独立创建优化器，共用注册表、参数名和预算定义。"""
    search = cfg["search"]
    return {
        name: build_optimizer(
            name,
            epochs=search["epochs"],
            population=search["population"],
            parameters=cfg["parameters"][name],
        )
        for name in search["algorithms"]
    }
