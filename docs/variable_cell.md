# 可变晶胞搜索

[安装](../README.md#1-安装) · [算法框架](framework.md) · [十种算法参数](algorithms.md) · [默认配置](../config.yaml)

要比较不同表面重构，先选**晶胞与组成**，再找每个组合中能量最低的**原子坐标**。跨组合时，比较单位面积的表面巨势 $\gamma$。这样可以把原子数和面积不同的结构放在一起排名。

## 先跑一个小算例

在仓库根目录执行。第一条命令预览预算，第二条用 ASE 自带的 EMT 运行 HS 和 GA，第三条让 PSO 复用上一次的晶胞、组成和起点。

```bash
python main.py --config examples/variable_cell.yaml --plan
python main.py --config examples/variable_cell.yaml
python examples/verify_emt.py runs/variable-cell
python main.py --config examples/variable_cell.yaml --algorithms PSO \
  --initial runs/variable-cell --out runs/variable-cell-pso
```

切换到 Pd(100)–O 时，先安装 Calorine 并准备 NEP89。小算例在 $2\times2$ 晶胞上遍历四个组成，再从旋转的 $\sqrt5\times\sqrt5$ 晶胞里挑两个组成。

```bash
python -m pip install -r requirements-nep.txt
python examples/download_nep.py --nep89
python main.py --config examples/variable_cell_pd_o_small.yaml
```

| 配置文件 | 晶胞与组成 | 势能模型 |
| --- | --- | --- |
| [variable_cell.yaml](../examples/variable_cell.yaml) | Au(100)，两个指定矩阵，固定 Au₁Pt₁ | EMT |
| [variable_cell_nep.yaml](../examples/variable_cell_nep.yaml) | Au(100)，自动枚举 6 个晶胞，合计 20 组 | `python examples/download_nep.py` 下载 UNEP-v1 |
| [variable_cell_pd_o_small.yaml](../examples/variable_cell_pd_o_small.yaml) | Pd(100)，2 个晶胞，合计 6 组 | NEP89 |
| [variable_cell_pd_o.yaml](../examples/variable_cell_pd_o.yaml) | Pd(100)，按表 S1 设置 44 个晶胞与 664 组预算 | NEP89 |

已有模型时，在 `calculator` 中填写 `name: "nep"` 和 `model_path: "models/nep89.txt"`，路径相对于运行目录，也可填绝对路径。换势后同步设置该模型能量基准下的化学势。

## 修改晶胞与组成

以下是可以直接保存为 `my.yaml` 的例子。在 Au(100) 上搜索 Au 和 Pt 共吸附，比较 HS、GA 和 PSO。

```yaml
surface:
  element: Au
  facet: fcc100
  size: [1, 1, 3]
  fixed_layers: [3]
  height: [1.5, 3.5]
  initialization: delaunay
  repair_contacts: true
variable_cell:
  enabled: true
  area_range: [4, 5]
  matrices: []
  counts: {Au: [1, 2], Pt: [1, 2]}
  chemical_potentials: {Au: bulk, Pt: bulk}
  top_k: 2
search:
  algorithms: [HS, GA, PSO]
  population: 10
  epochs: 3
  max_relaxations: 2
output:
  plot: false
```

```bash
python main.py --config my.yaml --plan
python main.py --config my.yaml --out runs/my-cells
```

### 晶胞矩阵

[晶胞模块](../src/lattice.py)先取 `fcc100`、`fcc110` 或 `fcc111` 的 $1\times1$ 表面原胞。二维整数矩阵 $H$ 左乘 ASE 的两个面内行向量，法向和真空保持不变。

$$
\begin{pmatrix}\mathbf{u}'\\\mathbf{v}'\end{pmatrix}
= H\begin{pmatrix}\mathbf{u}\\\mathbf{v}\end{pmatrix},\qquad
R=\det H>0,\quad A=\lVert\mathbf{u}'\times\mathbf{v}'\rVert.
$$

$R$ 是面积倍率，$A$ 是实际面积。`[[2, 1], [-1, 2]]` 在方形原胞上得到旋转的 $\sqrt5\times\sqrt5$ 超胞，$R=5$。三层基底就有 15 个原子，`fixed_layers: [3]` 固定底层 5 个原子。

- `area_range: [4, 12]` 枚举倍率 4 至 12。按晶面实际基矢筛选边长比 $1 \le a/b < 3$、夹角 60° 至 90° 的矩阵。方形晶面沿用 ASOP 的边长去重顺序。
- `matrices` 可追加指定矩阵。若只想算两个指定晶胞，用 `area_range: null` 和 `matrices: [[[2, 0], [0, 2]], [[2, 1], [-1, 2]]]`。
- 使用矩阵时，`size` 的第三项决定层数，矩阵决定面内大小和夹角。要单算一个超胞，可用 `variable_cell.enabled: false` 和 `surface.matrix: [[2, 1], [-1, 2]]`。

### 组成和起点

`counts` 按元素设置活性区原子数，包含上下界。`[1, null]` 表示从 1 到 $R$，`[0, 2]` 允许该元素缺席。程序跳过所有元素同时为零的组合。`counts: null` 沿用 `surface.adsorbates` 的数量和顺序。

每个元素的覆盖度为 $\theta_i=n_i/R$。设置 `top_k` 后，首个面积倍率的所有晶胞遍历全部组成。随后[组成模块](../src/composition.py)取每个覆盖度下已算出的最低 $\gamma$，用多二次径向基函数插值，选择预测值最低的 $k$ 个组成。优先用负值样本，负值样本少于两个时使用全部已算样本。`top_k: null` 遍历全部组成。

`exploration` 默认是 0。若希望增加对未知区域的采样，可设为 1.0。程序轮流留出最多五组样本，按预测值减去 `exploration` 倍的预测标准差选点。此项为本项目的可选扩展。最终排名只使用实际弛豫结果。

`surface.initialization` 选择起点生成方式。`random` 使用 ASE-GA 的 `StartGenerator`。`delaunay` 对基底顶层和周期镜像做[三角剖分](../src/sites.py)，从顶位、桥位、空位取样。`height` 给出起始高度范围。`relaxed_min_height` 以原始基底顶层为零点，Pd–O 例中取 −1 Å，允许活性原子进入次表层。

在高覆盖度下，`repair_contacts: true` 会沿最近周期镜像方向移开过近的活性原子。所有候选仍须通过相同的距离检查与力收敛检查。晶胞在外层切换，BFGS 在每次弛豫中固定晶胞，只移动活性原子和未固定的基底原子。

## 能量与排名

每个晶胞用相同的计算器、固定层和弛豫参数计算一次干净基底参考能 $E_\mathrm{clean}$。每组搜索中，十种算法都通过 `run_state` 最小化弛豫后的总能量 $E$。跨组比较采用单侧表面巨势

$$
\gamma = \frac{E - E_\mathrm{clean} - \sum_i n_i\mu_i}{A}.
$$

$n_i$ 只数活性区原子。`chemical_potentials` 的数值以 eV/原子计，`bulk` 用当前计算器对 ASE `bulk` 默认晶格做单点计算并取每原子能量。Pd–O 示例的 $\mu_\mathrm{O}$ 取 NEP89 弛豫的孤立 O₂ 总能量的一半。研究具体温压时，可将对应条件下的原子化学势直接写入 YAML。

| 结果路径 | 读取内容 |
| --- | --- |
| `summary.csv` | 每种算法的最优矩阵、组成、表面巨势，以及 `completed_states`、`total_relaxations` 和 `total_steps` |
| `cells.csv` | 每个组合和算法的总能量、基底能、化学势贡献和面积 |
| `coverage.csv` | 同一覆盖度向量在所有晶胞和算法中的最低值 |
| `run.json` | 生效的配置、化学势、版本与 NEP 模型摘要 |
| `HS/best.traj`、`HS/best.extxyz` | HS 的跨晶胞优胜结构，其他算法使用各自简称 |
| `cells/A04_2_0_0_2/clean.traj` | $2\times2$ 晶胞的弛豫后干净基底 |
| `cells/A04_2_0_0_2/Pd2O2/` | 该组成的起点、逐轮记录和各算法的最优结构 |
| `skipped.csv` | 仅当某组起点不足时产生，记录对应目录与原因 |

用 Python 读取小算例中 HS 选出的结构，并从原始能量列复算 $\gamma$。

```python
import csv
from pathlib import Path
from ase.io import read

root = Path("runs/variable-cell-pd-o-small")
with (root / "summary.csv").open(encoding="utf-8") as stream:
    row = next(r for r in csv.DictReader(stream) if r["algorithm"] == "HS")
best = read(root / "HS/best.traj")
excess = best.get_potential_energy() - float(row["clean_eV"]) - float(row["chemical_eV"])
gamma = excess / float(row["area_A2"])
print(row["matrix"], row["composition"], gamma, "eV/Å²")
assert abs(gamma - float(row["gamma_eV_A2"])) < 1e-9
```

`gamma_J_m2` 用 J/m² 表示同一结果。`excess_eV_per_1x1` 将分子除以倍率 $R$，便于与 ASOP 的每原胞能量比较。`relaxations` 和 `steps` 对应当前行的单个组合，`total_relaxations` 和 `total_steps` 汇总该算法在所有组合中的实际新增计算。

## 论文规模的预算

```bash
python main.py --config examples/variable_cell_pd_o.yaml --plan
python main.py --config examples/variable_cell_pd_o.yaml
```

`search.population` 和 `search.epochs` 取 `auto` 时，按[补充材料 S12 和表 S1](https://doi.org/10.1021/acs.jctc.6c01917.s001)分配预算。命令行的整数优先。以下按一个算法统计。

| 面积倍率 | 晶胞数 | 组合数 | 种群 | 轮数 |
| --- | ---: | ---: | ---: | ---: |
| 4–6 | 10 | 154 | 20 | 10 |
| 7–9 | 12 | 180 | 20 | 20 |
| 10–12 | 20 | 300 | 50 | 20 |
| 16 | 1 | 15 | 50 | 100 |
| 25 | 1 | 15 | 50 | 200 |

合计 44 个晶胞、664 组搜索。按每组种群数乘以轮数再求和，预算为 **627,800**。具体入选的组成由当前势能模型与已完成的搜索决定。`--max-relaxations` 按每个组合、每种算法分别限制新增 BFGS 次数，共享起点和干净基底单独计算。

## 方法来源

变量定义与预算参考 Shiyang Chen 和 Xiao-Ming Cao 的 [JCTC 论文](https://doi.org/10.1021/acs.jctc.6c01917)及[补充材料](https://doi.org/10.1021/acs.jctc.6c01917.s001)。晶胞筛选、组成插值和相对能量计算参考 [HASGO 的 ASOP 实现](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/cli/run_asop.py#L432-L583)与[表面生成代码](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/generate.py#L33-L76)。本项目用 ASE 构造超胞并接入共同的算法和评价接口。Pd–O 示例权重来自 [GPUMD 的 NEP89](https://github.com/brucefan1983/GPUMD/tree/v5.9.1/potentials/nep/nep89_20250409)。
