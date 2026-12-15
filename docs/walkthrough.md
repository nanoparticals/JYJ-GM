# 从 ASE-GA 教程到 JYJ-GM

## 1. 先分清两个优化问题

同一种 Au₂Pt₂ 排列，从空位、桥位或其他位置出发，弛豫后可能停在不同的局部极小值。**全局搜索负责选择从哪里出发，局部优化负责把每个起点沿势能面降下来。** 本项目给两者约定同一评价方式，比较 BFGS 弛豫后的体系总能量。

一帧原子结构在程序中经过以下步骤。

```text
初始生成器或搜索算法产生吸附原子坐标
    ↓
在同一干净基底上构造 Atoms，保留 FixAtoms
    ↓
检查原子间距和高度 ── 未通过 ──→ 只记录拒绝原因
    ↓
EMT / MACE 计算力和能量，BFGS 对自由原子做局部弛豫
    ↓
检查结果、最大力和收敛状态 ── 未通过 ──→ 保留诊断行
    ↓
冻结能量和受力快照，更新历史最优
    ↓
算法决定谁进入下一轮种群
```

每次调用 `evolve()` 是一轮全局搜索。它可能调用多次 `evaluate()`。每个新提案最多触发一次 BFGS，而一次 BFGS 可以迭代很多步。日志里这三个层次对应 `gen`、`relaxations` 和 `steps`。

## 2. ASE-GA 示例按什么顺序工作

[官方教程](https://dtu-energy.github.io/ase-ga/tutorials/ga_optimize.html)用固定的单层 Au(111) 支撑 Ag₂Au₂。先生成起点，再把未弛豫的候选放入数据库。优化阶段从数据库提取结构，弛豫、打分，初始化种群并开始配对。新版 ASE 已把遗传优化拆成[独立的 ase-ga 软件包](https://dtu-energy.github.io/ase-ga/)，本项目安装名是 `ase-ga`，Python 里用 `ase_ga` 导入。

| 教程组件 | 它解决的问题 | 这里的实现 |
| --- | --- | --- |
| `fcc111`、`FixAtoms` | 建立周期表面，确定哪些层不动 | [build_slab](../struct_gen.py)，用层标签生成固定掩码 |
| `StartGenerator`、`blmin` | 生成满足组分和最近距离的随机起点 | [Surface.random_candidate](../struct_gen.py)，有次数上限，恢复元素次序 |
| `PrepareDB`、`DataConnection` | 持久化待弛豫和已弛豫候选 | [prepare_initial](../ga_evolution.py) 和 [output.py](../utils/output.py)，沿用原项目的 ASE 轨迹和日志 |
| BFGS、`raw_score` | 把每个结构映射成标量 | [relax_one](../evaluator.py)，存储能量和力，同时令 `raw_score = -E` |
| `Population` 和比较器 | 选亲本、限制种群规模、减少相似个体 | [GeneticAlgorithm](../src/algorithms/ga.py)，内存中低能优先去重，像原脚本一样等概率抽取两个不同亲本 |
| 切割拼接和变异选择器 | 创造新的吸附构型 | [GeneticAlgorithm._offspring](../src/algorithms/ga.py)，用真正的 ASE-GA 结构算子 |

教程里 GA 选择更大的 `raw_score`，故取能量的相反数。本项目各策略直接最小化 `Candidate.energy`。两种排序一致，轨迹也保留负能量分数供 ASE-GA 工具读取。

本项目没有引入教程的 SQLite 数据库、基于参与历史的亲本权重或 PBS 任务调度。`--initial` 可以复用起点，不能恢复某一轮的速度、随机数状态或整个种群历史。需要对照教程物理参数时，运行 [ase_tutorial.yaml](../examples/ase_tutorial.yaml)。

## 3. 按原来的五个文件读代码

| 关注点 | 从哪里开始读 | 下一步 |
| --- | --- | --- |
| 定义体系 | [config.yaml](../config.yaml) | `slab` 定义基底，`adsorb` 和 `placement_box` 定义吸附物与放置范围，`search` 指定算法和预算 |
| 启动任务 | [main.py](../main.py) 的 `main` | `config_from_args` 处理命令行覆盖项，[utils/settings.py](../utils/settings.py) 读取、迁移和校验配置 |
| 生成结构 | [struct_gen.py](../struct_gen.py) 的 `Surface` | `initial_candidates` 读取或生成起点，`encode` 和 `decode` 连接结构与算法坐标 |
| 评价能量 | [evaluator.py](../evaluator.py) 的 `Evaluator.evaluate` | `get_calculator` 选择计算器，`relax_one` 弛豫并保存能量和力 |
| 运行演化 | [ga_evolution.py](../ga_evolution.py) 的 `run_search` | `prepare_initial` 弛豫共享起点，`run_algorithm` 逐轮调用选定的 [搜索策略](../src/algorithms/) |

选中 GA 后，可从 [src/algorithms/ga.py](../src/algorithms/ga.py) 读交叉、变异与去重逻辑。十种方法共用 [历史记录](../utils/history.py)、[结果写入](../utils/output.py) 和 [绘图](../utils/plotting.py)。添加新策略时只需要实现一轮更新，详见[算法说明](algorithms.md)。

如果曾在 Python 中直接导入旧版的 `evolution.run_search`，请改用 `from ga_evolution import run_search`。原始 GA 的两步接口见第 5 节。

### GA 实现细节

- 原脚本构造了 `InteratomicDistanceComparator`，后续只按能量截断。现在 GA 先按能量从低到高扫描，以比较器过滤近似重复者，供下一轮选亲本。全部有效结构仍可在 `all_candidates.traj` 回看。比较器按能差和同种吸附原子间距判断相似，无法唯一辨认所有吸附位点。
- 交叉后直接变异，子代还没有 `confid`，部分 ASE 算子会读不到编号。现在先给交叉结果临时编号。无合法变异时保留交叉结果，交叉本身失败则只记一行。只有一种吸附元素时不做异种置换。
- 用首个已弛豫结构切出基底会带入该起点的局部形变。现在每次从同一个干净基底组装，未固定的层仍在每次 BFGS 中自由移动。
- 历史结构若继续共用一个活动计算器，反复排序或写轨迹可能触发额外的势能计算。现在把每次的能量和原始力保存到独立的 `SinglePointCalculator`。读取已弛豫结果无需再次加载 MACE。
- 原来输出信息声称写入 `result.traj`，实际文件是 `all_candidates.traj`。现在文件名和说明一致，并另存单帧 `best.traj`。

## 4. 用一帧理解哪些坐标可以动

默认体系有 32 个 Au 基底原子和 4 个吸附原子。下标从 0 开始。

| 原子下标 | 内容 | 全局算法直接改坐标 | BFGS 改坐标 |
| --- | --- | --- | --- |
| 0–15 | tag 2，Au 底层 | 否 | 否 |
| 16–31 | tag 1，Au 表层 | 否 | 是 |
| 32–35 | Au、Au、Pt、Pt | 是 | 是 |

所以全局向量长 12，BFGS 有 20 个可移动原子。固定层靠 `FixAtoms` 实现，吸附部分靠排列和长度确定。基底也含 Au，不能简单地把所有金原子都当作基底。

设放置盒起点为 `p₀`，矩阵 `B` 的三行是三个放置矢量。把每个吸附原子的三元组 `q` 转到实际的 Å 坐标时用 `r = p₀ + q @ B`，编码用 `q = (r - p₀) @ inv(B)`。矩阵写法同样适用于斜晶胞。初始放置在盒内，连续算法在整胞的面内方向周期回绕，其他方向反射。GA 沿用 ASE 交叉后的真实坐标。BFGS 不将吸附原子锁在初始放置盒里。

运行 [README 中的快速示例](../README.md#快速开始)后，读取实际配置和最终最低能量结构。用保存的提案还原它在 BFGS 弛豫前的坐标。

```python
import json
from pathlib import Path
from ase.io import read
from struct_gen import Surface

root = Path("runs/quick")
cfg = json.loads((root / "run.json").read_text(encoding="utf-8"))["config"]
best = read(root / "best.traj")
before = Surface(cfg).decode(best.info["proposal"])
print(before.positions[-4:])
print(best.positions[-4:])
```

## 5. 保留原来的两步调用方式

以下代码在仓库根目录执行。为保护已有数据，请使用新的输出目录。

```python
from main import load_config
from struct_gen import generate_initial_population
from ga_evolution import run_ga_evolution

cfg = load_config()
cfg["io"].update(outdir="runs/two_stage", pop_init_traj="runs/two_stage/pop_init.traj")

# 第一步，建模并保存未弛豫的种群。
slab = generate_initial_population(cfg)

# 第二步，读取初始结构，弛豫并运行 GA。
result = run_ga_evolution(cfg)
```

分两步时，第一步只生成原始结构。第二步若发现不合格者，会按相同随机种子继续补采，避开已尝试的结构。输入已有 `pop_init.traj` 位于输出目录内时，入选起点另存 `accepted_init.traj`。需要硬性固定某批起点时，请改用命令行 `--initial`。输入含不合格者时会给出错误和逐帧记录，不会擅自替换。
