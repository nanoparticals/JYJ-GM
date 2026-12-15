# JYJ-GM 算法框架手册

[安装与快速开始](../README.md) · [可变晶胞搜索](variable_cell.md) · [十种算法的参数表](algorithms.md) · [单算法配置](../examples/configs/) · [默认配置](../config.yaml)

**全局算法决定从哪里开始，BFGS 调整原子位置，势能模型计算能量和力。** 十种算法通过同一个目标函数，在给定晶胞和组成内比较弛豫后的总能量。

启用 `variable_cell.enabled` 后，[外层搜索](../src/variable_cell.py)为每个晶胞和组成调用下文的 `run_state`。每个组合的搜索变量仍是 `3N` 个坐标。跨组合比较时，[结果模块](../src/cell_results.py)扣除干净基底能量和活性原子的化学势贡献，再除以实际表面积。详见[可变晶胞手册](variable_cell.md)。

[运行算例](#运行算例) · [表示结构](#表示结构) · [评价候选](#评价候选) · [复算 NEP](#用-nep-复算能量和力) · [切换算法](#切换算法) · [读取结果](#读取结果) · [扩展算法](#扩展算法)

## 运行算例

在项目根目录运行和声搜索（HS）与遗传算法（GA）。两种算法使用相同的 10 个起点，各自安排 3 轮搜索和 12 次新增弛豫。

```bash
python main.py --algorithms HS GA --population 10 --epochs 3 --max-relaxations 12 --out runs/manual
python examples/verify_emt.py runs/manual
```

```mermaid
flowchart TD
    A["读取配置并构造优化器"] --> B["建立 Au(111) 表面"]
    B --> C["生成起点并用 BFGS 弛豫"]
    C --> D["共享 10 组起始坐标和对应能量"]
    D --> H["HS 搜索"]
    D --> G["GA 搜索"]
    H --> HR["HS/best.traj 和 HS/history.csv"]
    G --> GR["GA/best.traj 和 GA/history.csv"]
    HR --> R["summary.csv 和 convergence.png"]
    GR --> R
```

图中的两条分支表示数据如何分配。程序按命令行顺序依次运行 HS 和 GA，各自维护种群、缓存和计算记录。打开两份 `history.csv`，第 0 轮的 `best_eV` 应当相同。

| 想了解的环节 | 源码入口 | 关键数据 |
| --- | --- | --- |
| 命令行如何覆盖配置 | [main.py](../main.py) → [load_config](../src/config.py) | 依次合并默认配置、算例 YAML 和命令行选项 |
| 怎样选择超胞和组成 | [plan_cells](../src/variable_cell.py) → [select_compositions](../src/composition.py) | 面内整数矩阵、原子数和预算 |
| 初始结构怎样生成 | [Surface](../src/surface.py) → [prepare_initial](../src/search.py) | `initial.traj` 与 `initial_relaxed.traj` 按帧对应 |
| 如何选择优化器 | [ALGORITHMS 与 build_optimizer](../src/algorithms/__init__.py) | 算法简称、上游类和参数 |
| 哪个势能模型提供能量和力 | [get_calculator](../src/calculators.py) | `calculator.name` 与本地权重路径 `calculator.model_path` |
| 一个坐标向量怎样得到分数 | [SurfaceProblem.obj_func](../src/search.py) → [Evaluator.relax](../src/evaluator.py) | 弛豫后的总能量，单位 eV |
| 哪个结构成为历史最优 | [RunLog.record 与 checkpoint](../src/results.py) | 每次评价更新记录，每轮保存最优结构和统计量 |

## 表示结构

默认算例是 Au₂Pt₂ / Au(111)。两层金基底共有 32 个原子，底层 16 个固定。**全局搜索处理 4 个吸附原子的 12 个坐标，局部弛豫移动 4 个吸附原子和表层 16 个金原子。**

[Surface](../src/surface.py) 按 `surface.adsorbates` 的顺序，把每个吸附原子表示成三个归一化坐标 `(u, v, w)`。将所有三元组依次展开，就得到长度为 `3N` 的向量 `x`。

| 操作 | 在默认算例中的含义 |
| --- | --- |
| `encode(atoms)` | 把弛豫前 4 个吸附原子的位置转换成 12 个数 |
| `bound(x)` | 完整晶胞的面内坐标按周期回绕，局部放置范围和高度方向在边界反射 |
| `decode(x)` | 从干净基底出发，把每个三元组还原成以 Å 为单位的原子坐标 |

例如，`(0.25, 0.50, 0.40)` 表示沿放置盒的两个面内基矢分别移动 25% 和 50%。默认高度范围为 2 至 5 Å，因此该原子的起始高度是距干净表面 `2 + 0.40 × (5 − 2) = 3.2 Å`。

默认起点由 [ASE-GA 的 StartGenerator](https://dtu-energy.github.io/ase-ga/tutorials/ga_optimize.html) 生成。`surface.initialization: delaunay` 可从[周期吸附位点](../src/sites.py)取样。也可以把同一批原始起点交给 PSO。下面的命令读取 `initial.traj`，按当前配置重新弛豫，再启动搜索。

```bash
python main.py --algorithms PSO --initial runs/manual/initial.traj --epochs 3 --max-relaxations 12 --out runs/replay
```

## 评价候选

优化器提交向量 `x`。对于一个合格候选，目标函数返回从该起点弛豫得到的结构总能量，数值越低越好。

```mermaid
sequenceDiagram
    participant O as 全局优化器
    participant P as SurfaceProblem
    participant E as 评价器与 BFGS
    participant C as ASE 计算器
    O->>P: 提交起始坐标 x
    alt 已有缓存
        P-->>O: 复用评分
    else 新向量且已用完弛豫预算
        P-->>O: 返回内部罚值
    else 新向量且有计算预算
        P->>E: 解码结构并检查几何
        opt 几何检查通过
            loop BFGS 局部弛豫
                E->>C: 当前原子坐标
                C-->>E: 能量和力
                E->>E: 检查最大力并更新自由原子
            end
        end
        E-->>P: 返回评价状态和测量值
        P-->>O: 返回总能量或内部罚值
    end
```

- **势能模型**由 `calculator.name` 选择。默认的 [EMT](https://docs.ase-lib.org/_modules/ase/calculators/emt.html) 使用有效介质理论势。[NEP](https://calorine.materialsmodeling.org/get_started/ase_calculators.html) 和 [MACE](https://mace-docs.readthedocs.io/en/latest/guide/ase.html) 从 `calculator.model_path` 加载本地模型。
- **局部弛豫**使用 [ASE 的 BFGS](https://docs.ase-lib.org/ase/optimize.html#bfgs)，根据每一步的原子受力调整位置。默认以自由原子的最大力低于 `0.05 eV/Å` 为收敛条件，`relax.steps` 控制单次弛豫的步数预算。
- **评价与记录**由 [Evaluator.relax](../src/evaluator.py) 和 [RunLog.record](../src/results.py) 协作完成。几何合格且收敛的结构参与最低能量比较。其余候选向优化器返回内部罚值，评价表记录实际测量值和状态。

[SurfaceProblem](../src/search.py) 用起始向量的字节内容作为缓存键。每种算法启动时，缓存已经包含共享起点的评分。算法再次提出相同向量时，直接复用该评分。两个不同的起点即使最终弛豫到同一构型，也分别计为两次评价。

## 用 NEP 复算能量和力

按 [README](../README.md#nep-机器学习势) 准备模型并运行 [examples/nep.yaml](../examples/nep.yaml)。配置中的 `name: "nep"` 选择 Calorine 的 `CPUNEP`。程序先检查模型是否能计算能量和力、是否覆盖全部元素，再把计算器绑定到候选结构的 `atoms.calc`。所有算法共享同一份权重。

默认算例采用 [Song 等人发表的 UNEP-v1](https://doi.org/10.1038/s41467-024-54554-x)，包含 Au、Pt 等 16 种金属。这个势的径向截断为 6 Å。CPUNEP 使用周期晶胞，示例在基底上下各留 10 Å 真空，隔开表面法向的周期镜像。

下面的代码从 `run.json` 读取模型路径，校验权重后，在同一组坐标上重新计算 HS 最优结构的总能量和原子力。使用其他算法时，把 `HS` 换成对应简称。

```python
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from ase.io import read
from calorine.calculators import CPUNEP

root = Path("runs/nep")
run = json.loads((root / "run.json").read_text(encoding="utf-8"))
model = Path(run["config"]["calculator"]["model_path"]).expanduser()
assert sha256(model.read_bytes()).hexdigest() == run["model_sha256"]

best = read(root / "HS/best.traj")
energy = best.get_potential_energy()
forces = best.get_forces(apply_constraint=False)  # 连同固定层的原始力一起复核
best.calc = CPUNEP(str(model))
np.testing.assert_allclose(best.get_potential_energy(), energy, atol=1e-9, rtol=0)
np.testing.assert_allclose(best.get_forces(apply_constraint=False), forces, atol=1e-9, rtol=0)
print("总能量 (eV)", energy)
print("自由原子最大力 (eV/Å)", np.linalg.norm(best.get_forces(), axis=1).max())
```

要用 NEP 重新评价前面 EMT 示例的起点，可运行下列命令。程序会读取原始坐标，使用 NEP 重新弛豫，并在新的输出目录中计算该模型对应的第 0 轮能量。

```bash
python main.py --config examples/nep.yaml --initial runs/manual/initial.traj --algorithms HS GA --max-relaxations 12 --out runs/nep-replay
```

## 切换算法

[config.yaml](../config.yaml) 的 `search.algorithms` 决定运行哪些算法，`parameters` 按简称列出十种算法的参数。[十算法对比配置](../examples/compare.yaml) 继承这些参数，设置同一批起点、20 轮演化和每种算法 30 次新增弛豫。

```bash
# 查看简称与实际调用的类
python main.py --list-algorithms

# 使用对比配置运行十种算法
python main.py --config examples/compare.yaml
```

要运行单种算法，可直接使用 [examples/configs/](../examples/configs/) 里的同名文件，如 `python main.py --config examples/configs/PSO.yaml`。GWO 与 WOA 的参数写成 `{}`，两者使用 `search` 中的公共设置。

每种方法都通过 [Algorithm](../src/algorithms/__init__.py) 登记上游类和默认参数。`build_optimizer()` 把 `search.epochs` 传给 `epoch`，把 `search.population` 传给 `pop_size`，再展开对应的 `parameters`。随后 `SurfaceProblem.solve()` 把起始向量的副本、随机种子和轮末回调交给上游求解器。

下表的类名直接链接到各算法的 `evolve()`。HS 使用 [HASGO 的实现](../src/algorithms/hasgo/)，其余九种使用 [MEALPY 3.0.3](https://pypi.org/project/mealpy/3.0.3/)。各参数的中文含义见[参数表](algorithms.md)。

| 简称 | 演化代码 | 怎样生成新的起始坐标 |
| --- | --- | --- |
| HS | [DevHS](../src/algorithms/hasgo/HS.py#L81) | 按维度在随机坐标和历史最优坐标之间选择，再按当前带宽微调 |
| BBO | [DevBBO](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/bio_based/BBO.py#L145) | 从其他个体迁入部分坐标，随机改变部分分量，并保留精英个体 |
| GA | [BaseGA](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/evolutionary_based/GA.py#L285) | 选取双亲，对坐标向量做交叉和变异，再进行生存选择 |
| GWO | [OriginalGWO](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/GWO.py#L57) | 由当前前三个个体引导，合并三个方向的位置估计 |
| WOA | [OriginalWOA](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/WOA.py#L53) | 在围绕最优解收缩、螺旋移动和随机探索之间切换 |
| IGWO | [IGWO](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/GWO.py#L315) | 为三个引导个体分别设置随轮数变化的搜索系数 |
| PSO | [CL_PSO](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/PSO.py#L675) | 逐维选择自己或其他粒子的历史位置作为学习目标，更新速度和位置 |
| MVO | [OriginalMVO](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/physics_based/MVO.py#L164) | 在个体间交换分量，并在历史最优解附近施加扰动 |
| ABC | [OriginalABC](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/ABC.py#L63) | 利用个体间的坐标差试探邻域，重新生成长期停滞的食物源 |
| ACOR | [OriginalACOR](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/swarm_based/ACOR.py#L68) | 根据候选排名和个体间距建立高斯分布，逐维采样 |

例如，要比较两种 GA 变异概率，可以在 `my.yaml` 中设置 `parameters.GA.pm`，复用本手册开头的起点。其余字段沿用默认配置。

```yaml
search:
  algorithms: [GA]
  epochs: 3
  max_relaxations: 12
parameters:
  GA: {pm: 0.05}
```

```bash
python main.py --config my.yaml --initial runs/manual/initial.traj --out runs/ga-pm05
```

原算例使用 `pm=0.025`。对照 `runs/manual/GA/history.csv` 和 `runs/ga-pm05/GA/history.csv` 中的 `best_eV`，观察变异概率对搜索过程的影响。生效的参数保存在各自结果目录的 `run.json` 中。

## 读取结果

先看 `summary.csv` 的 `best_eV`。设第 0 轮共享起点中的最低能量为 `E₀`，则 `delta_eV = best_eV − E₀`。例如 `delta_eV = -0.20` 表示比起点中的最低能量又降低了 0.20 eV。

| 字段 | 统计对象 | 在哪里查看 |
| --- | --- | --- |
| `epoch` | 全局优化器完成的轮次，第 0 轮为初始种群 | `history.csv` |
| `relaxations` | 本算法新增的 BFGS 启动次数，起点准备阶段单独统计 | `evaluations.csv`、`history.csv` |
| `steps` | 单次弛豫的步数，或截至该轮的累计步数 | 前者在 `evaluations.csv`，后者在 `history.csv` |
| `accepted` | 通过几何与收敛检查的新增结构数，与 `candidates.traj` 帧数对应 | `history.csv` |
| `rejected` | 评价器筛掉的新增结构数，具体原因记在 `status` | `history.csv`、`evaluations.csv` |

**读一条评价记录时，先看 `steps`。** 空白表示在弛豫前完成筛选。例如，`too_close` 表示原子间距过小。`accepted` 行的数字 0 表示 BFGS 在起点就达到收敛条件。实际启动过 BFGS 的尝试都计入 `relaxations`。缓存命中直接返回已有评分，评价表保留实际调用评价器的记录。

每轮结束时，`Checkpoint` 调用 `RunLog.checkpoint()` 保存进度。轮内达到弛豫预算时，目标函数停止发起新计算，求解器在本轮结束时退出。`convergence.png` 的左图按轮数对齐，右图按新增弛豫次数对齐。

### 从最优结构还原起点

`best.traj` 保存弛豫后的结构，`best.info["proposal"]` 保存产生它的起始向量。下面的代码读取本次运行的实际配置，重建起点，再核对最低能量。

```python
import csv
import json
from pathlib import Path

import numpy as np
from ase.io import read

from src.surface import Surface

root = Path("runs/manual")
cfg = json.loads((root / "run.json").read_text(encoding="utf-8"))["config"]
surface = Surface(cfg["surface"], cfg["search"]["seed"])
best = read(root / "HS" / "best.traj")
x = np.asarray(best.info["proposal"])
start = surface.decode(x)

# 前后两组坐标的元素顺序保持一致
print("起始坐标 (Å)", start.positions[-surface.n :])
print("弛豫坐标 (Å)", best.positions[-surface.n :])
np.testing.assert_allclose(surface.encode(start), x, atol=1e-12)

with (root / "summary.csv").open(encoding="utf-8") as stream:
    row = next(r for r in csv.DictReader(stream) if r["algorithm"] == "HS")
assert np.isclose(best.get_potential_energy(), float(row["best_eV"]))
print("最低总能量 (eV)", row["best_eV"])
```

## 扩展算法

以下示例在当前 Python 进程中注册差分进化（[OriginalDE](https://github.com/thieu1995/mealpy/blob/v3.0.3/mealpy/evolutionary_based/DE.py#L15)），复用 HS 和 GA 的起点。注册放在 `load_config()` 之前，让配置读取器同时识别新简称和参数。项目文件保持原样。

```python
from mealpy import DE

from src.algorithms import ALGORITHMS, Algorithm
from src.config import load_config
from src.search import run_search

# wf 控制差分向量的缩放，cr 控制交叉概率
ALGORITHMS["DE"] = Algorithm(DE.OriginalDE, {"wf": 0.5, "cr": 0.9})
cfg = load_config(
    algorithms=["DE"],
    population=10,
    epochs=3,
    max_relaxations=12,
    out="runs/de-demo",
)
rows = run_search(cfg, initial="runs/manual/initial.traj")
print(rows[0]["best_eV"])
```

执行 `python examples/verify_emt.py runs/de-demo` 可复核新增结构。将算法永久加入项目时，按以下顺序修改。

1. 在[注册模块](../src/algorithms/__init__.py) 导入上游类，按相同格式添加 `Algorithm` 条目。命令行的 `--list-algorithms` 和 `--all` 直接读取注册表。
2. 在 [config.yaml](../config.yaml) 的 `parameters` 中写入同名参数，参照 [GA.yaml](../examples/configs/GA.yaml) 新增单算法配置。把简称加入[对比算例](../examples/compare.yaml)的 `search.algorithms`。
3. 在[算法测试](../tests/test_algorithms.py) 的 `UPSTREAM` 中加入上游类，同步[端到端测试](../tests/test_runs.py)的算法数量。执行 `python -m pytest -q`，检查注册入口与直接调用上游类的结果，以及 EMT 结构回读。
