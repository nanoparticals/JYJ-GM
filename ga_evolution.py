"""表面结构演化主流程。GA 和其他算法共用初始弛豫、计算预算和结果记录。"""

from dataclasses import asdict
from pathlib import Path

from threadpoolctl import threadpool_limits

from evaluator import Candidate, Evaluator, relax_one
from src.algorithms import ALGORITHMS
from struct_gen import Surface
from utils import output
from utils.history import SearchHistory, Trial
from utils.settings import normalize_config

# 保留原项目从 ga_evolution 导入 relax_one 和 run_ga_evolution 的写法。
__all__ = ["relax_one", "run_ga_evolution", "run_search"]


def run_search(cfg: dict, initial_path=None, *, refill_initial=False) -> list[dict]:
    """为各算法准备同一批起点，按 search.algorithms 的顺序返回汇总表各行。

    initial_path 为空时随机生成起点，指定时读取未弛豫的 ASE 轨迹。
    默认严格复用整批输入。旧版两步调用开启 refill_initial，允许补采不合格起点。
    """
    cfg = normalize_config(cfg)
    names = cfg["search"]["algorithms"]
    root = output.check_output_dir(cfg, initial_path)
    evaluator = Evaluator(Surface(cfg), cfg)
    output.save_metadata(root, cfg, initial_path)
    if not cfg["relax"]["require_converged"]:
        print("当前配置允许未收敛的有限能量参与搜索。正式计算建议启用 require_converged。")

    # BFGS 反复分解小矩阵。局部限制 BLAS 线程，不改变系统环境变量。
    with threadpool_limits(limits=1, user_api="blas"):
        # 第一步，生成或读入起点。所有算法共用同一批弛豫结果。
        initial = prepare_initial(cfg, evaluator, root, initial_path, refill_initial)

        # 第二步，每种算法独立演化。单算法沿用原有输出路径，多算法分目录保存。
        curves, costs = [], []
        for name in names:
            outdir = root if len(names) == 1 else root / name
            epochs, relaxations = run_algorithm(name, cfg, evaluator, initial, outdir)
            curves.append(epochs)
            costs.append(relaxations)

    output.save_comparison(root, curves, costs, cfg["io"]["plot"])
    return [curve[-1] for curve in curves]


def run_ga_evolution(cfg: dict) -> list[dict]:
    """原项目的第二步，读取 generate_initial_population 写出的未弛豫轨迹并运行 GA。"""
    cfg = normalize_config(cfg, search_overrides={"algorithms": ["GA"]})
    return run_search(cfg, initial_path=cfg["io"]["pop_init_traj"], refill_initial=True)


def prepare_initial(
    cfg, evaluator: Evaluator, root: Path, initial_path=None, refill=False
) -> list[Candidate]:
    """弛豫并筛选共享起点，保留每一次尝试的诊断信息。"""
    surface = evaluator.surface
    size = cfg["search"]["population_size"]
    raw, initial = [], []
    candidates = surface.initial_candidates(size, initial_path, refill=refill)
    for i, atoms in enumerate(candidates):
        # 以合格者的顺序编号，保证即使发生过补采，回读 pop_init 后的亲本编号仍一致。
        confid = f"init_{len(initial):04d}"
        result = evaluator.evaluate(atoms, surface.encode(atoms), confid, "initial")
        record = Trial.from_result(0, f"attempt_{i:04d}", "initial", result)
        output.write_csv(root / "initial_evaluations.csv", [asdict(record)], append=True)
        if result.candidate is not None:
            initial.append(result.candidate)
            atoms.info["confid"] = confid
            raw.append(atoms)
        print(f"[初始种群 {len(initial)}/{size}] {record.confid} {result.status}", flush=True)
        if len(initial) == size:
            break
    if len(initial) != size:
        raise RuntimeError(
            f"只有 {len(initial)}/{size} 个起点合格。请查看 {root / 'initial_evaluations.csv'}，"
            "核对原子间距或增加 relax.max_step"
        )
    output.save_initial(root, cfg, raw, initial, initial_path)
    return initial


def run_algorithm(name, cfg, evaluator, initial, outdir: Path) -> tuple[list[dict], list[dict]]:
    """独立演化一种算法，返回逐轮和逐次新增弛豫的两条记录。"""
    outdir.mkdir(parents=True, exist_ok=True)
    strategy = ALGORITHMS[name](initial, evaluator.surface, cfg)
    history = SearchHistory(name, evaluator, initial, limit=cfg["search"]["max_relaxations"])
    snapshots = cfg["io"]["save_generations"]
    # 第 0 轮只记录共享起点，后续轮次才消耗当前算法的弛豫预算。
    for epoch in range(cfg["search"]["epochs"] + 1):
        history.start_epoch(epoch)
        if epoch > 0:
            strategy.evolve(epoch, history.evaluate)
        history.finish_epoch()
        output.save_epoch(outdir, history, strategy.population, snapshots)
        if history.budget_used:
            break
    output.save_final(outdir, history)
    return history.curve, history.cost_curve
