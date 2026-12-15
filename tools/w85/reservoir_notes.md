# W85 短程热储库验收

## 运行

在求解器源码根目录执行。每个实验使用独立输出目录，同一实验可与相变分析共用目录。默认只读一个 rank 0 的 `global.log`，使用 Python 3.8 及以上版本的标准库。下列命令中的路径相对于当前目录。

```sh
python3 -B tools/w85/reservoir_report.py DATA/0/global.log --out audit
python3 -B tools/w85/reservoir_report.py A/DATA/0/global.log --out A/audit --expect-steps 120 --profiles-every 50
python3 -B tools/w85/reservoir_report.py B/DATA/0/global.log --out B/audit --expect-steps 120 --profiles-every 50
python3 -B tools/w85/reservoir_report.py C/DATA/0/global.log --out C/audit --expect-steps 50 --profiles-every 10
```

- `--expect-steps` 指实际接受的热步数量。未指定时只能检查日志内的步段，JSON 标明 `observed_steps_only`，不能判断整个作业是否结束。可另加 `--first-step 51` 检查首个热步。
- 新算例从第 1 步开始，先用第 0 步 Stokes 场。C 通过 `PICES_RESTORE step=50` 识别重启，第 51 步由检查点保存的速度驱动，驱动 Stokes 的迭代数据留空。恢复时会输出第 50 步的 CBF 基线，该步不计入热量统计。C 的热步共 51–100。
- `--profiles-every N` 额外读取日志旁同一目录下的 `profiles_hist_N.npz` 系列，需要 NumPy。按整步号检查初始或重启基线，以及所有到期文件。检查节点温度、速度和接受步的全局热账。只回传日志时省略此参数。
- `PICES_W85_RESERVOIR_INTERVAL=10` 在第一热步和步号为 10 的倍数时采样，设为 1 每步采样，设为 0 关闭。诊断需要重算积分、归约和写日志，测速时单列采样步。关闭时该报告会拒绝验收。
- 相变默认使用与热储库相同的间隔，只检查步号整除间隔的步。可以用 `--phase-interval N` 指定实际间隔。CBF 默认每步输出。只有运行时明确关闭某项检查才用 `--phase-interval 0` 或 `--cbf-interval 0`。JSON 中的 `phase_checked` 和 `cbf_steps` 给出覆盖情况。

## 读结果

先看 `reservoir_summary.json`。遇到缺记录、重复、非有限值、账本不闭合等错误，程序退出码为 1，JSON 中有首个失败原因。失败时本次不刷新 CSV，旧文件不能作为这次结果。测量时长由采样步的 `dt_s/dt_nd` 还原。全程均值与采样步均值分别按实际时间步长加权，不对未采样步补值。验收通过只说明记录齐全且所检恒等式成立。

| 文件 | 用途 |
| --- | --- |
| `reservoir_steps.csv` | 每个接受热步的全局能量、功率、边界、温度、CFL 和驱动速度场对应的迭代统计 |
| `reservoir_stokes.csv` | 实际执行的每次 Stokes 求解。`dvelocity` 是迭代相对变化量 |
| `reservoir_stages.csv` | 重映射后、同化后、每个接受热子步粒子更新前后的网格和粒子最低温度及位置 |
| `reservoir_bands.csv` | 六个深度区间内全体、C24 和其余成分的库存，含初末体积、均温和显热变化 |
| `reservoir_partitions.csv`、`reservoir_global_partitions.csv` | 按六层及全地幔分别统计全部、C24 和其余区的温度分位数、步末热导率、热源与显热拆分 |
| `reservoir_ledger.csv` | 每层冻结热容量热账、同化、真实热源及边界反力 |
| `reservoir_ta.csv` | 同化按实际节点与粒子深度分组，报告分组内升温与降温、权重和数量 |
| `reservoir_interfaces.csv` | 各层面净体积流、平流、扣除均温的平流和两侧导热估计 |
| `reservoir_checks.csv` | 求解器输出的分层和分区求和、阶段与同化残差 |
| `reservoir_phase_heat.csv`、`reservoir_phase_checks.csv`、`reservoir_phase_buoy.csv` | 分相压力项、热容量储热、相变区重叠及浮力闭合，详见 [相变说明](phase_notes.md) |
| `reservoir_extrema.csv`、`reservoir_profiles.csv` | 可选 NPZ 的全域和各径向节点最小、体积加权平均及最大温度与速率。速率由节点速度模转换，单位 mm/yr，取输出时刻 |

### 三种热量口径

1. 显热库存为八点高斯积分 `∫ρ Cp (T−Tref) dV`，单位 J。均温按体积加权。C24 使用与热导率相同的单元组分 `comp_el[1][23]`，其余按 `1−C24` 计。C24 库存变化包含组分移动和重分类，不应直接归因于热导率。空分区均温留空。
2. 分层求解器账本按实际冻结的等效热容量及集总节点质量统计，只有接受热子步进入。单步热储存满足 `internal_input + viscous_input − adiabatic_sink − phase_sink + boundary_reaction + heat_exchange`。层内 `heat_exchange` 是反推的层间净交换，各层求和等于全局热步残差。相变热容量项已在储存内，不能再加一次。TA 的重新投影差、同温更新热容量和真正同化分开记录。`interstep_rebase_nd` 在本步起始账本之前。
3. 界面通量按粒子移动前的场估计，正向朝外。名义深度 200、410、660、1500、2200 km 对齐最近网格节点，解释时使用 `depth_km`。平流采用绝对温度，`covariance_TW` 扣除平均径向速度搬运平均温度的贡献。导热使用相邻单元各自的热导率均值与温度斜率。界面估计和离散粒子跨层交换可有差异。表面与核幔边界另用原生 CBF，按下边界输入减上边界输出核对边界反力。

TA 的 `T_before_K`、`T_after_K` 按同一冻结节点热容量加权，正负项按节点投影增量拆分。节点深度与粒子实际深度独立分组，`alpha_mean` 包含零权重粒子，`alpha_active_mean` 只对正权重粒子求均值。无节点或无对应粒子时均值留空。190–200 km 等窄区间可能有粒子、无网格节点。

### 成分分区与温度分位数

每个采样热步结束时，以实际单元 C24 比例乘以高斯点体积，独立统计 C24、其余区和全体。热导率 `k_W_m_K`、温度因子 `kT`、成分因子 `kC` 分别为体积均值，调用实际导热关系。均值之积不能还原平均热导率。内热和实际黏性生热则对所有接受子步的积分按热阶段成分权重分摊。该分摊描述热源所在区域，不能识别某个组分本身的产热率。

- `T_p95_bin_lo_K` 和 `T_p99_bin_lo_K` 是步末体积加权温度分位数所在 5 K 区间的下界。5000 表示至少 5000 K，`overflow_fraction` 是进入该开区间的体积分数。全地幔分位数通过合并各层直方图计算。`T_max_gp_K` 来自体积权重为正的所有高斯点，不经分箱。包含少量 C24 的单元可以同时影响两个分区的极值。
- 令每单元初末显热分别为 S₀、S₁，组分权重为 f₀、f₁。`delta_temperature_J` 对各单元累加 (f₀+f₁)(S₁−S₀)/2，`delta_composition_J` 累加 (f₁−f₀)(S₁+S₀)/2。两项之和等于分区显热变化。成分权重项包含输运、投影和重分类，两个互补区的这一项应相互抵消。温度项也包含平流。
- 每个采样步增加两项单元初值缓存、直方图和一次最大值归约。未采样步不会分配这些单元缓存或重算热导率。

### 数值检查

- 分层求和、分区与阶段等主要闭合量按绝对误差 `1e-10` 无量纲检查。CBF 净输入与边界反力差的容许值为 `1e-3 TW`。换算默认地球半径 6371 km。
- 410、520、660 km 的热相变检查接受子步 `max_dX ≤ 0.05`；本试验的 pPv 只参与浮力，检查其绝对热贡献为零。浮力叠加的允许误差为 `1e-9 + 1e-8 × max_total_nd`。这些容许值用于识别日志和记账异常，不代表网格收敛标准。
- [列积分复核](phase_notes.md) 单独处理三维采样列与高阶径向再积分。这里的闭合检查无法替代空间分辨率和长期温度漂移检验。

## 本地合成测试

```sh
python3 -B tools/w85/reservoir_check.py
python3 -B tools/w85/reservoir_check.py --mpi
```

默认调用 `mpicc`，在临时目录编译六单元理想柱，单进程以恒等操作代替 MPI 通信。加 `--mpi` 再执行双进程归约。可通过 `MPICC` 和 `MPIEXEC` 指定可执行文件。测试直接调用热储库头文件，用人工构造的相变、Stokes、温度阶段与 CBF 记录检验汇总程序，包括缺记录、数值改坏、50→100 重启和非空输出目录。该测试不启动生产求解器。
