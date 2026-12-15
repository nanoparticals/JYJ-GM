# JYJ-GM · 表面吸附结构全局搜索

[![Tests](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-276749.svg)](LICENSE)

**从同一批吸附构型出发，比较十种全局搜索算法能找到多低的能量、需要多少次局部弛豫。** JYJ-GM 用 ASE 构建周期性金属表面，用 BFGS 弛豫候选结构，记录每次尝试的能量、力和计算步数。

默认算例为 **Au₂Pt₂ / Au(111)**。全局算法搜索四个吸附原子的位置，局部弛豫允许它们和金表层一起移动，底层固定。默认 EMT 在 CPU 上运行，无需模型权重。也可接入本地 MACE 模型。

[从 ASE-GA 教程读代码](docs/walkthrough.md) · [十种算法与参数](docs/algorithms.md) · [输出文件与 MACE 配置](docs/results.md) · [实验与验证记录](docs/validation.md)

## 快速开始

推荐 Python 3.12。以下命令用 6 个共享起点分别运行两轮遗传算法和粒子群搜索，每种算法最多新增 6 次 BFGS 弛豫。

```bash
git clone https://github.com/nanoparticals/JYJ-GM.git
cd JYJ-GM
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python main.py --algorithms GA PSO --population 6 --epochs 2 --max-relaxations 6 --out runs/quick
```

Windows PowerShell 用 `.venv\Scripts\Activate.ps1` 激活环境。其余命令在仓库根目录执行。

先打开 `runs/quick/summary.csv` 查看两种算法的最低总能量和弛豫次数，再看 `runs/quick/convergence.png`。各自的最低能量结构在 `GA/best.traj` 和 `PSO/best.traj`。用 ASE 可以直接读出已经保存的能量、最大力与收敛状态。

```python
from ase.io import read

for name in ("GA", "PSO"):
    atoms = read(f"runs/quick/{name}/best.traj")
    print(name, atoms.get_potential_energy(), atoms.info["fmax"], atoms.info["converged"])
```

重复运行时用 `--out` 指向新目录。程序会保护已有结果。只想先看一份完整实验，可以直接浏览仓库中的 [汇总表](runs/verified/summary.csv) 和 [GA 最低结构](runs/verified/GA/best.extxyz)。

## 怎样比较十种算法

```bash
python main.py --config examples/compare.yaml --out runs/compare
python examples/verify_emt.py runs/compare
```

[对比配置](examples/compare.yaml)固定随机种子 12345，十种算法共用 8 个已弛豫的起点。每种算法最多新增 30 次 BFGS 或运行 20 轮，先达到的条件生效。第二条命令用独立的 EMT 计算器逐帧复算能量和力，不改写结果。

![十种算法搜索 Au₂Pt₂ / Au(111) 的能量变化，左图按轮数，右图按新增 BFGS 次数](runs/verified/convergence.png)

图中 ΔE 是截至当前找到的最低总能量减去共享起点的最低总能量。在[这次计算](runs/verified/)中，起点最低值为 9.219951 eV，ACOR 找到 8.925862 eV，降低了 0.294089 eV。十种算法都用了 30 次新增弛豫，其中 GA 用了 1,140 步，ACOR 用了 4,084 步。评估计算成本时也要看 `steps`。

**如何解读**　总能量包含基底与吸附物，计算吸附能还需要一致的参考态。一次固定种子的有限搜索无法证明全局最优或算法的普遍优劣。另有[等轮数实验](runs/extended/convergence.png)、[十帧最低结构](runs/extended/best_by_algorithm.traj)和[复现步骤](docs/validation.md)可供对照。

## 切换算法和体系

| 命令名 | 方法 | 命令名 | 方法 |
| --- | --- | --- | --- |
| [GA](algorithms/ga.py) | ASE-GA 结构遗传算法 | [PSO](algorithms/pso.py) | 综合学习粒子群 |
| [HS](algorithms/hs.py) | 和声搜索 | [BBO](algorithms/bbo.py) | 生物地理学优化 |
| [GWO](algorithms/gwo.py) | 灰狼优化 | [IGWO](algorithms/gwo.py) | 改进灰狼优化 |
| [WOA](algorithms/woa.py) | 鲸鱼优化 | [MVO](algorithms/mvo.py) | 多宇宙优化 |
| [ABC](algorithms/abc.py) | 人工蜂群 | [ACOR](algorithms/acor.py) | 连续蚁群优化 |

不带参数运行 `python main.py` 会读取 [config.yaml](config.yaml)，使用 20 个起点运行 20 轮 GA，每轮尝试一个子代，结果写入 `out/`。编辑 `slab`、`adsorb.species` 和 `placement_box` 可以更换基底、吸附元素和初始放置范围。计算器须支持所选元素。命令行参数优先于 YAML。

| 目的 | 在仓库根目录执行 |
| --- | --- |
| 查看命令行选项或算法名 | `python main.py --help` 或 `python main.py --list-algorithms` |
| 对照 ASE-GA 教程的 Ag₂Au₂ 单层金表面 | `python main.py --config examples/ase_tutorial.yaml` |
| 单独运行和声搜索 | `python main.py --algorithm HS --epochs 5 --out runs/hs` |
| 快速检查全部算法 | `python main.py --all --population 6 --epochs 2 --max-relaxations 6 --out runs/ten` |
| 只生成并弛豫 20 个起点 | `python main.py --epochs 0 --out runs/start` |
| 复用上一条命令的未弛豫起点 | `python main.py --initial runs/start/pop_init.traj --algorithms GA ACOR --out runs/replay` |

`--initial` 读取与当前种群大小、元素顺序、基底和放置盒匹配的起点，并用当前计算器重新弛豫。它不会恢复此前的搜索历史。旧版 GA 配置与可选的 MACE 安装说明见[配置指南](docs/results.md)。

## 阅读代码与测试

- [main.py](main.py) 和 [settings.py](settings.py) 负责命令行、配置合并和参数检查。
- [struct_gen.py](struct_gen.py) 处理建模、周期边界和碰撞检查，[evaluator.py](evaluator.py) 负责计算器、局部优化和收敛判断。
- [evolution.py](evolution.py) 准备共享种群并调度[搜索策略](algorithms/)。[history.py](history.py) 记录提案、缓存与计算量，[output.py](output.py) 和 [plotting.py](plotting.py) 输出轨迹及曲线。

```bash
python -m pip install pytest
python -m pytest -q
python examples/verify_emt.py runs/verified
```

最后一条命令复核仓库内的 347 帧短测轨迹。在 Python 3.12 的新环境中使用 `python -m pip install -r requirements.txt -c constraints-verified.txt` 可以安装[归档实验所用的数值库版本](constraints-verified.txt)。不同版本和硬件可能改变后续搜索轨迹。

## 参考与许可

结构生成、交叉和变异参考 [ASE-GA 官方教程](https://dtu-energy.github.io/ase-ga/tutorials/ga_optimize.html)。算法选择参考 [hasgo-design](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/config.py)。GA 使用 ASE-GA 结构算子，其余九种在本项目中用 NumPy 实现。具体变体、边界处理及如何增加新算法见[算法说明](docs/algorithms.md)。

本项目采用 [MIT 许可证](LICENSE)。第三方依赖及外部模型适用各自的许可。仓库不包含 MACE 权重。
