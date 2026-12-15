"""结果输出只记录真实的 ASE 评价，优化器内部的罚值不会写入能量列。"""

import csv
import json
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path

from ase.io import Trajectory, write

from . import __version__
from .algorithms import ALGORITHMS, HASGO_COMMIT
from .evaluator import Evaluation


def append_row(path: Path, row: dict):
    """随计算追加，长任务运行中也能查看已经完成的部分。"""
    with path.open("a", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=row.keys())
        if stream.tell() == 0:
            writer.writeheader()
        writer.writerow(row)


def run_metadata(cfg):
    """一次搜索只读取一次版本号和权重摘要，供各晶胞与组成共用。"""
    packages = ["ase", "ase-ga", "mealpy", "numpy", "scipy", "PyYAML"]
    calculator = cfg["calculator"]
    if calculator["name"] == "mace":
        packages += ["mace-torch", "torch"]
    elif calculator["name"] == "nep":
        packages.append("calorine")
    data = {
        "optimizers": {k: ALGORITHMS[k].optimizer.__name__ for k in cfg["search"]["algorithms"]},
        "hasgo_commit": HASGO_COMMIT,
        "versions": {"JYJ-GM": __version__, **{name: version(name) for name in packages}},
    }
    # 同名 nep.txt 可能对应不同训练结果，记录权重摘要便于复算。
    if calculator["name"] == "nep":
        with Path(calculator["model_path"]).expanduser().open("rb") as stream:
            data["model_sha256"] = file_digest(stream, "sha256").hexdigest()
    return data


def save_run(root, cfg, initial, metadata, *, chemical_potentials=None):
    source = "SiteGenerator" if cfg["surface"]["initialization"] == "delaunay" else "StartGenerator"
    data = dict(metadata, config=cfg, initial=str(initial) if initial else source)
    if chemical_potentials is not None:
        data["chemical_potentials_eV"] = chemical_potentials
    (root / "run.json").write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def measurements(result: Evaluation) -> dict:
    return dict(status=result.status, energy_eV=result.energy, fmax=result.fmax, steps=result.steps)


class RunLog:
    """每种算法独立统计新增计算量和所有已评价结构中的最低能量。"""

    def __init__(self, root: Path, name: str, initial: list):
        self.name = name
        self.path = root / name
        self.path.mkdir()
        self.best = min(initial, key=lambda a: a.get_potential_energy())
        self.baseline = self.best.get_potential_energy()
        self.relaxations = self.steps = self.accepted = self.rejected = 0
        self.history = []
        self.energies = [self.baseline]
        self.checkpoint(0)

    def record(self, result: Evaluation):
        if result.atoms is not None:
            self.accepted += 1
            # ASE 的二进制轨迹需要在追加时回写文件头中的帧索引。
            with Trajectory(self.path / "candidates.traj", mode="a") as trajectory:
                trajectory.write(result.atoms)
            if result.energy < self.best.get_potential_energy():
                self.best = result.atoms
        else:
            self.rejected += 1
        best = self.best.get_potential_energy()
        if result.steps is not None:
            self.relaxations += 1
            self.steps += result.steps
            self.energies.append(best)
        append_row(
            self.path / "evaluations.csv",
            {
                "epoch": len(self.history),
                **measurements(result),
                "relaxations": self.relaxations,
                "best_eV": best,
            },
        )

    def checkpoint(self, epoch: int):
        best = self.best.get_potential_energy()
        row = dict(
            algorithm=self.name,
            epoch=epoch,
            best_eV=best,
            delta_eV=best - self.baseline,
            best_fmax=self.best.info["fmax"],
            relaxations=self.relaxations,
            steps=self.steps,
            accepted=self.accepted,
            rejected=self.rejected,
        )
        if not self.history or best < self.history[-1]["best_eV"]:
            write(self.path / "best.traj", self.best)
            write(self.path / "best.extxyz", self.best)
        self.history.append(row)
        append_row(self.path / "history.csv", row)
        print(
            f"[{self.name} 第 {epoch} 轮] 最低 {best:.6f} eV，累计新增 {self.relaxations} 次弛豫",
            flush=True,
        )


def plot_curves(path: Path, runs: list[RunLog]):
    """同一批结果分别按轮次和实际启动的 BFGS 次数对齐。"""
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    fig = Figure(figsize=(11, 4.5), layout="constrained")
    left, right = fig.subplots(1, 2, sharey=True)
    for i, run in enumerate(runs):
        # 图例列出每条曲线的终值，便于区分重叠的轨迹。
        style = dict(
            label=f"{run.name:<5} {run.energies[-1]:.5f}",
            linestyle=("-", "--", "-.", ":")[i % 4],
            marker="o",
            markevery=[-1],
            markersize=3.5,
        )
        left.step(
            range(len(run.history)), [r["delta_eV"] for r in run.history], where="post", **style
        )
        right.step(
            range(len(run.energies)),
            [e - run.baseline for e in run.energies],
            where="post",
            **style,
        )
    for ax, label in [(left, "Epoch"), (right, "New BFGS runs")]:
        ax.set_xlabel(label)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(axis="y", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    left.set_ylabel("Change in best energy (eV)")
    right.legend(
        title="Best energy (eV)",
        loc="center left",
        bbox_to_anchor=(1, 0.5),
        prop={"family": "monospace", "size": 9},
        frameon=False,
    )
    fig.suptitle(f"Surface search   /   Initial minimum {runs[0].baseline:.6f} eV")
    fig.savefig(path, dpi=160)
