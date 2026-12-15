"""统一入口。共享初始种群，分别运行不同的全局搜索并比较结果。"""

from dataclasses import asdict
from pathlib import Path

from ase.io import read, write
from threadpoolctl import threadpool_limits

from algorithms import ALGORITHMS
from evaluator import Candidate, Evaluator
from history import SearchHistory, Trial
from output import save_comparison, save_epoch, save_final, save_metadata, write_csv
from settings import normalize_config
from struct_gen import Surface


def prepare_initial(
    cfg, evaluator: Evaluator, root: Path, initial_path=None, refill=False
) -> list[Candidate]:
    """初始弛豫只执行一次。显式 --initial 固定起点，原版两步入口允许补采。"""
    surface = evaluator.surface
    size = cfg["search"]["population_size"]
    supplied = []
    if initial_path is not None:
        supplied = read(initial_path, index=":", format="traj")
        if len(supplied) != size:
            raise ValueError(f"初始轨迹含 {len(supplied)} 帧，与 population_size={size} 不同")
        supplied = [surface.check_initial(a) for a in supplied]

    raw, initial = [], []
    attempts = size if supplied and not refill else 3 * size
    original_positions = {a.positions.tobytes() for a in supplied}
    for i in range(attempts):
        if i < len(supplied):
            atoms = supplied[i]
        else:
            atoms = surface.random_candidate()
            # 分两步运行时，随机数流重头开始。跳过已在文件中的起点，避免重复弛豫。
            if atoms.positions.tobytes() in original_positions:
                continue
        # 以合格者的顺序编号，保证即使发生过补采，回读 pop_init 后的亲本编号仍一致。
        confid = f"init_{len(initial):04d}"
        result = evaluator.evaluate(atoms, surface.encode(atoms), confid, "initial")
        record = Trial.from_result(0, f"attempt_{i:04d}", "initial", result)
        write_csv(root / "initial_evaluations.csv", [asdict(record)], append=True)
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
    target = root / "pop_init.traj"
    if initial_path is not None and Path(initial_path).resolve() == target.resolve():
        # 输入轨迹恰好在结果目录里时也不覆盖用户原文件。
        target = root / "accepted_init.traj"
    write(target, raw)
    write(root / "initial_relaxed.traj", [c.atoms for c in initial])
    if initial_path is None:
        original_path = Path(cfg["io"]["pop_init_traj"])
        if original_path.resolve() != (root / "pop_init.traj").resolve():
            original_path.parent.mkdir(parents=True, exist_ok=True)
            write(original_path, raw, format="traj")
    return initial


def run_algorithm(name, cfg, evaluator, initial, outdir: Path) -> tuple[list[dict], list[dict]]:
    """每个策略单独管理自己的种群与随机源，算法执行次序不影响结果。"""
    outdir.mkdir(parents=True, exist_ok=True)
    strategy = ALGORITHMS[name](initial, evaluator.surface, cfg)
    history = SearchHistory(name, evaluator, initial, limit=cfg["search"]["max_relaxations"])
    snapshots = cfg["io"]["save_generations"]
    for epoch in range(cfg["search"]["epochs"] + 1):
        history.start_epoch(epoch)
        if epoch > 0:
            strategy.evolve(epoch, history.evaluate)
        history.finish_epoch()
        save_epoch(outdir, history, strategy.population, snapshots)
        if history.budget_used:
            break
    save_final(outdir, history)
    return history.curve, history.cost_curve


def run_search(cfg: dict, initial_path=None, *, refill_initial=False) -> list[dict]:
    """返回各算法的最终统计行。路径与原脚本一样相对于运行命令的工作目录。"""
    cfg = normalize_config(cfg)
    names = cfg["search"]["algorithms"]
    root = Path(cfg["io"]["outdir"])
    if root.exists() and not root.is_dir():
        raise NotADirectoryError(f"结果路径 {root} 需要是目录")
    existing = set(root.iterdir()) if root.exists() else set()
    if (
        initial_path is not None
        and Path(initial_path).resolve() == (root / "pop_init.traj").resolve()
    ):
        existing.discard(root / "pop_init.traj")
    if existing:
        raise FileExistsError(f"结果目录 {root} 非空，请用 --out 指定新目录以免混入旧结果")
    if initial_path is not None and not Path(initial_path).is_file():
        raise FileNotFoundError(f"找不到初始轨迹 {initial_path}")
    if initial_path is None and Path(cfg["io"]["pop_init_traj"]).exists():
        raise FileExistsError("初始轨迹已存在，请用 --initial 复用，或用 --out 指定新目录")
    surface = Surface(cfg)
    evaluator = Evaluator(surface, cfg)
    root.mkdir(parents=True, exist_ok=True)
    save_metadata(root, cfg, initial_path)

    # BFGS 反复对小矩阵做特征分解，限制 BLAS 线程可减少开销，不改系统环境变量。
    curves, costs = [], []
    if not cfg["relax"]["require_converged"]:
        print("注意：当前配置允许未收敛的有限能量参与搜索。正式计算建议启用 require_converged。")
    with threadpool_limits(limits=1, user_api="blas"):
        initial = prepare_initial(cfg, evaluator, root, initial_path, refill=refill_initial)
        for name in names:
            outdir = root if len(names) == 1 else root / name
            epochs, relaxations = run_algorithm(name, cfg, evaluator, initial, outdir)
            curves.append(epochs)
            costs.append(relaxations)
    save_comparison(root, curves, costs, cfg["io"]["plot"])
    return [curve[-1] for curve in curves]
