"""保留原工程分两步运行 GA 的接口。实际交叉、变异和去重见 algorithms/ga.py。"""

from evaluator import relax_one
from evolution import run_search
from settings import normalize_config

__all__ = ["relax_one", "run_ga_evolution"]


def run_ga_evolution(cfg: dict):
    cfg = normalize_config(cfg)
    cfg["search"]["algorithms"] = ["GA"]
    return run_search(cfg, initial_path=cfg["io"]["pop_init_traj"], refill_initial=True)
