# 十种全局搜索方法

[hasgo-design 的注册表](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/config.py)给出了十个算法名和对应变体。[参考仓库的演化入口](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/evolution.py)用 MEALPY 驱动连续搜索，并单独加载 HASGO 的 DevHS。本项目沿用这十个名称，GA 使用 ASE-GA 的结构算子，其余九种用 NumPy 实现。坐标、边界、拒绝规则和局部弛豫针对本项目的表面体系设计，结果不应与参考仓库的 Pd–O 曲线逐点比较。

## 一轮做多少工作

用 N 表示共享起点数，D 表示吸附坐标维数。默认 N = 20，D = 12。下表统计整轮的提案数。达到新增 BFGS 上限后停止接收新提案，末轮可能更短。

| 命令名 | 方法 | 参考变体 | 每轮提案 | 本项目源码 |
| --- | --- | --- | --- | --- |
| HS | 和声搜索 | DevHS | N | [hs.py](../src/algorithms/hs.py) |
| BBO | 生物地理学优化 | DevBBO | N | [bbo.py](../src/algorithms/bbo.py) |
| GA | 结构遗传算法 | 参考仓库用 BaseGA，项目采用 ASE-GA | `ga.offspring_per_epoch` | [ga.py](../src/algorithms/ga.py) |
| GWO | 灰狼优化 | OriginalGWO | N | [gwo.py](../src/algorithms/gwo.py) |
| WOA | 鲸鱼优化 | OriginalWOA | N | [woa.py](../src/algorithms/woa.py) |
| IGWO | 改进灰狼优化 | IGWO | N | [gwo.py](../src/algorithms/gwo.py) |
| PSO | 综合学习粒子群 | CL_PSO | N | [pso.py](../src/algorithms/pso.py) |
| MVO | 多宇宙优化 | OriginalMVO | N | [mvo.py](../src/algorithms/mvo.py) |
| ABC | 人工蜂群 | OriginalABC | 2N 加侦察蜂数 | [abc.py](../src/algorithms/abc.py) |
| ACOR | 连续蚁群优化 | OriginalACOR | `acor.samples` | [acor.py](../src/algorithms/acor.py) |

## 共用接口

算法集中在 [src/algorithms/](../src/algorithms/)。在仓库根目录运行 Python 时，可用 `from src.algorithms import ALGORITHMS` 读取注册表。命令行和 YAML 沿用表中的算法名。

[Candidate](../evaluator.py) 保存三件事。脚本用 `x` 表示弛豫前的放置盒坐标，`atoms` 表示弛豫后的原子结构，`energy` 表示相应的总能量。连续优化直接搜索函数 `E(x) = BFGS(干净基底 + 解码后的吸附原子).总能量`。GA 交叉和变异使用已弛豫的父代结构。两类算法都从同一干净基底开始下一次弛豫。

每个算法独立持有种群、随机数发生器和算法状态。[SearchHistory.evaluate](../utils/history.py) 对有效提案返回一个 Candidate，对拒绝的提案返回 `None`，精确重复的有效向量直接返回缓存对象。只有实际调用 BFGS 才消耗 `max_relaxations`，包括未收敛的尝试。拒绝者不会拿到可以混进最低能量记录的虚拟分数。

## 更新逻辑和参数

### GA

从按能量筛选、经比较器去重的种群中随机选两个不同亲本。ASE 的 `CutAndSplicePairing` 把两者切开拼合，以 `mutation_probability` 概率再做一次镜像、扰动或异种置换。父代和新子代一起竞争，优先保留低能且不同的代表。去重后只有一个亲本时，先通过扰动产生新构型。

`comparator.dE` 是比较器的能差阈值，单位 eV。`pair_cor_cum_diff` 和 `pair_cor_max` 用于比较同种元素的距离分布。`mic` 控制比较器是否按最短镜像计算。**碰撞检查始终按表面的周期性执行**，不受此开关影响。

### HS、BBO、ACOR

- **HS** 参考 [HASGO DevHS](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/mealpy/music_based/HS.py)。以 `memory_rate` 概率继承最优和声的分量，其余重新采样。以 `pitch_rate` 概率对每一维微调，扰动尺度为 `bandwidth × damping^(轮数−1)`。默认带宽 0.05 是相对盒长的比例。
- **BBO** 低能栖息地更可能提供坐标，高能栖息地更可能接收坐标。每一维以 `mutation_probability` 概率重新采样。`elites` 指定参与保留竞争的旧精英数。迁入结果和精英可能是同一份缓存结构，合并时按编号去重，再用上一轮剩余个体补足空位。
- **ACOR** 将档案按总能量排序。零起始排名 k 对应的权重正比于 `exp(−0.5 × (k / (qN))²)`。各坐标独立抽取高斯分布的中心，标准差为该中心和其他档案成员在该维的平均绝对距离乘 `zeta`。`q` 越小越偏向前排，`samples` 决定每轮采样量。

### GWO、IGWO、WOA、MVO

轮首进度 `t = (epoch − 1) / epochs`。这样即使只运行一轮，也还有探索幅度。

- **GWO** 由当前最好的三个结构引导。在每一维分别生成随机系数 A、C，按三个领袖的距离项 `A × |C × L − x|` 的平均值修正领袖中心。A 的半宽为 `2(1−t)`，C 在 0 至 2 间均匀采样。
- **IGWO** 使用同一个位置更新式，但领袖的 A 各有半宽。第一和第三个分别采用 `a_max × (a_min / a_max)^(t²)`、`a_max × (a_min / a_max)^(t³)`，第二个取两者平均。默认上下限是 2.2 和 0.02。
- **WOA** 随机切换螺旋接近和包围。包围分支在吸引系数绝对值小于 1 时跟随当前最优，否则产生随机目标扩大探索。仅在能量降低时替换原个体。
- **MVO** 用能量的相对位置确定接收其他宇宙分量的概率，低能个体更可能提供分量。虫洞出现概率从 `wep_min` 向 `wep_max` 增大，围绕最优解的移动尺度按 `1 − t^(1/6)` 缩小。等能种群使用均匀抽样，避免除零。

**为何灰狼需要对齐**　两个等价的 Au 原子可以交换编号。跨周期边界的 0.99 和 0.01 也应在 1.00 附近取平均。为此，[Surface.align](../struct_gen.py) 在真实晶胞内求最短镜像，用线性分配算法最小化同种元素的匹配距离之和，暂时保留跨边界的表示。如果三者中心仍有碰撞，就逐次向首领折半回退，最多检查四次，仍不可行时使用首领中心。最终提案仍接受相同的几何检查。

### PSO、ABC

- **PSO** 使用综合学习。每个粒子保存当前位置、速度、历史最优和逐维学习对象。惯性权重从 `inertia_max` 向 `inertia_min` 下降，`learning` 控制向历史最优移动的幅度。连续 `refresh` 次未改善时重选学习对象。当前位置可以升能，历史最优始终保留。
- **ABC** 先让雇佣蜂逐个访问蜜源，再让观察蜂偏向低能蜜源。新位置根据与另一蜜源的向量差随机扰动。某个蜜源连续 `limit` 次访问都没有改善时，侦察蜂尝试一个随机新位置。计数单位是访问次数，不是外层轮数。

参考变体可在 [MEALPY 3.0.3 源码](https://github.com/thieu1995/mealpy/tree/v3.0.3/mealpy)中查阅。本项目没有运行时依赖 MEALPY。尤其要留意本地的几何边界处理、灰狼对齐、粒子速度保留、精英去重、按实际弛豫计费和全局最低记录。这些细节会改变随机轨迹。

## 以后增加方法

1. 在 `src/algorithms/` 新建文件，继承 [Algorithm](../src/algorithms/base.py)，实现 `evolve(self, epoch, evaluate)`。只通过 `self.rng` 采样，避免直接修改父代的坐标数组。
2. 对每个一维坐标提案调用 `evaluate(x, "操作名")`。收到 `None` 时保留原个体或按算法定义处理。可调用 `self.greedy(i, trial)` 做逐个低能替换，或用 `self.select_low_energy(children)` 合并筛选。
3. 在 [ALGORITHMS](../src/algorithms/__init__.py) 注册名称。如果有新参数，在 [settings.py](../utils/settings.py) 里增加默认值和校验，并更新 YAML 和测试。
4. 用 [test_algorithms.py](../tests/test_algorithms.py) 验证更新逻辑，再用 [test_runs.py](../tests/test_runs.py) 检查 EMT 的实际能量、力和结构。策略内无需导入计算器、BFGS 或文件写入代码。
