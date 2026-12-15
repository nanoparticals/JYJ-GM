"""用同一批起点比较表面吸附结构搜索算法。"""

import argparse
from pathlib import Path

import yaml

from src.algorithms import ALGORITHMS
from src.config import load_config
from src.search import run_search


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, help="覆盖 config.yaml 中的指定字段")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--algorithms",
        nargs="+",
        type=str.upper,
        choices=ALGORITHMS,
        metavar="NAME",
        help="一个或多个算法，如 HS GA PSO",
    )
    group.add_argument("--all", action="store_true", help="依次运行全部十种算法")
    parser.add_argument("--list-algorithms", action="store_true", help="列出算法名和上游类名")
    parser.add_argument("--population", type=int, help="各算法的种群大小")
    parser.add_argument("--epochs", type=int, help="演化轮数")
    parser.add_argument("--max-relaxations", type=int, help="每种算法的新增弛豫预算")
    parser.add_argument("--seed", type=int, help="起点生成和演化的随机种子")
    parser.add_argument("--initial", type=Path, help="复用未弛豫的 initial.traj")
    parser.add_argument("--out", type=Path, help="结果目录")
    args = parser.parse_args(argv)
    if args.list_algorithms:
        for name, spec in ALGORITHMS.items():
            print(f"{name:5} {spec.optimizer.__name__}")
        return

    try:
        cfg = load_config(
            args.config,
            out=args.out,
            algorithms=list(ALGORITHMS) if args.all else args.algorithms,
            population=args.population,
            epochs=args.epochs,
            seed=args.seed,
            max_relaxations=args.max_relaxations,
        )
        results = run_search(cfg, args.initial)
    except (OSError, ValueError, RuntimeError, ImportError, yaml.YAMLError) as exc:
        parser.error(str(exc))

    for row in results:
        print(
            f"{row['algorithm']:5} 最低总能量 {row['best_eV']:.6f} eV，"
            f"较初始最低值变化 {row['delta_eV']:+.6f} eV"
        )
    print(f"结果目录 {Path(cfg['output']['directory']).resolve()}")


if __name__ == "__main__":
    main()
