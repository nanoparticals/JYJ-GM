# 验证记录

验证时使用 Python 3.12.7。随包结果对应 [constraints-verified.txt](../constraints-verified.txt)，其中 ASE 3.30.0、ase-ga 1.0.3、NumPy 1.26.0、SciPy 1.16.3。所有能量对比都用 EMT。浮点库、软件版本和设备变化可能使 BFGS 或随机搜索在后续轮次走向不同路径。

## 相同的新增弛豫次数

[完整短测目录](../runs/verified/)来自下列命令。这个目录已随项目提供，重跑时把输出改成新的路径。

```bash
python main.py --config examples/compare.yaml --out runs/verified-repeat
python examples/verify_emt.py runs/verified-repeat
```

- 8 个共享起点，种子 12345。初始最低总能量为 9.219951 eV。每个算法至多新增 30 次 BFGS，至多运行 20 轮，十个算法都先达到弛豫上限。
- 440 个提案中有 29 个缓存命中，300 个启动 BFGS。267 个新的候选通过几何和收敛检查。其余 144 个被拒绝，其中含弛豫前就不合格的提案。计数满足 `提案 = 新接受 + 拒绝 + 缓存命中`。
- [汇总表](../runs/verified/summary.csv)中本次最低值来自 [ACOR](../runs/verified/ACOR/best.traj)，为 8.925862 eV，相对起点降低 0.294089 eV。GA 共用 1,140 步 BFGS，ACOR 共用 4,084 步，说明相同弛豫次数也不保证计算量相同。
- 10 条归档轨迹共有 347 帧，其中含 10 份各 8 帧的共享起点。用全新 EMT 逐帧复算，能量最大绝对差约 3.55×10⁻¹⁴ eV，施加约束后力分量的最大绝对差约 2.13×10⁻¹⁴ eV/Å。各帧元素顺序、晶胞、周期性、固定层位置、收敛和升序排列均通过检查。

## 相同的轮数

[长测汇总](../runs/extended/summary.csv)来自各算法分别运行 20 轮的结果。所有进程读取同一份 20 帧的[原始起点](../runs/extended/pop_init.traj)，初始最低总能量为 8.955664 eV。采用根目录默认参数，GA 每轮一个子代，ACOR 每轮 25 个样本，ABC 含可能触发的侦察蜂。可用同一组起点在一次运行中复测。

```bash
python main.py --all --initial runs/extended/pop_init.traj --out runs/extended-repeat
```

总计 4,134 个提案、2,722 次新增弛豫、2,496 个新合格候选。十种算法都完成了 20 轮，完整轨迹的 2,696 帧均做过 EMT 单点能量和力的复核。此组的最低总能量是 IGWO 的 8.921617 eV，最大自由原子力约 0.03620 eV/Å。不同算法的预算不同，不能据此推断效率排名。

为减小体积，长测只附[曲线](../runs/extended/convergence.png)、逐轮与逐次统计、起点和[十帧最低结构](../runs/extended/best_by_algorithm.traj)。每帧用 `atoms.info["algorithm"]` 标注所属算法。完整的逐提案日志和单算法目录可参考上一组短测。

```python
from ase.io import read

for atoms in read("runs/extended/best_by_algorithm.traj", index=":"):
    print(atoms.info["algorithm"], atoms.get_potential_energy(), atoms.info["fmax"])
```

在长测中发现，直接平均三个领袖的原始坐标会造成元素错配或跨胞取平均。加入同种原子匹配、最短镜像和碰撞回退后，这组 IGWO 最后六轮实际弛豫从 0 次变成 118 次。两组测试里 IGWO 的表现不同，也说明起点数、参数和计算预算会影响结果。

另一项检查从两组共 20 个最低结构的 `proposal` 字段恢复弛豫前的坐标，再用干净基底和相同 BFGS 参数重做局部优化。在本次验证环境中，20 个结构的最终能量均与归档值一致。

## 兼容性和测试边界

- [ASE 教程配置](../examples/ase_tutorial.yaml)在单层固定 Au(111) 上完成 20 轮 Ag₂Au₂ 结构搜索。旧版五文件项目的配置也完成了 20 轮 GA。新版默认配置一键运行和原版分两步接口得到相同的最优坐标及能量。
- `python -m pytest -q` 共 66 项测试通过。分别检查了 ASE 3.30.0 搭配 NumPy 1.26.0 和 2.5.5，以及 ASE 3.25.0 搭配 NumPy 1.26.0。还检查了配置冲突、严格收敛失败、两步补采、算法次序独立性和轨迹回读。
- MACE 在 CPU 上用本地临时生成的未训练小模型做了加载、能量、力和 BFGS 流程检查，版本为 mace-torch 0.3.17 与 PyTorch 2.6.0。未用训练好的 Au–Pt 权重做物理验证，未测 CUDA，包内无模型。
- 上述数值只用于验证实现。没有复现 HASGO 论文的完整设置，没有比较不同势函数的绝对能量，也没有证明全局最优。用于科研时应增加独立随机种子，对低能结构以更严的力阈值和合适的势函数复核。
