# M1 短程耗时诊断

按 Vis7 B0.5 pPv THERMAL_DIAG 的独立求解器分支 + tools/诊断工具 + 源模型旁独立结果目录的方式组织。本工具位于 global 仓库 `codex/m1-runtime-profile` 分支的 `tools/m1_timing/`。旧 scripts/PICES.M1_timing.lsf 入口已撤除。

## 实验

源模型为 `cmbhf_EBA_Q0_30_Vis7_scold1.0_LLSVPsV0.02_B24_0.4_PICES_1.0Ga_pPv`，生产求解器基于 `59ba6085241cd28a8f5e8bb016474e7761b7a118`。
从最新全体 384 ranks 完整检查点重启，control 和 diagnostic 各运行 120 步；前 20 步预热，后 100 步统计。两组物理设置、输出频率和 rank 布局相同，仅计时开关不同。400 核、10 节点、medium、4 小时，不启动在线后处理。

默认输出为源模型真实路径加 `_TIMING_DIAG`，已有目录则拒绝覆盖。目录内包含 `control/`、`diagnostic/`、`driver/`、`experiment.json` 和结果汇总。起始步写入 experiment.json；RESTART_STEP 可指定检查点，不完整则报错。准备时硬链接保留检查点，要求相同文件系统。生产模型可继续运行；准备过程中源文件被清理则会报错。

插桩不添加 MPI collective/barrier，不改变输运/热积分/速度求解算法。独立分支通过与 THERMAL_DIAG 相同的显式来源 allowlist 接受原生产 commit；仅 solver_commit 可不同，其余 metadata、物理参数、payload/hash 检查照常执行。

## 本地发布

```bash
cd /Volumes/Pōwehi/CitcomS/worktrees/src-global-m1-runtime-profile
git add CitcomS/Controller.py lib/Makefile.am lib/Pices.c lib/Pices_checkpoint.c lib/m1_timing.h tools/m1_timing
git commit -m "Add isolated M1 restart timing diagnostic"
git push -u origin codex/m1-runtime-profile
```

## HPC 首次建立独立 build

```bash
cd /work/ess-zhangkd/CitcomS/builds/global/cmbhf_EBA_PICES
git fetch origin codex/m1-runtime-profile
git worktree add --detach ../m1-runtime-profile origin/codex/m1-runtime-profile
cd ../m1-runtime-profile
bash config_script
```

后续更新这个独立 build：

```bash
cd /work/ess-zhangkd/CitcomS/builds/global/m1-runtime-profile
git fetch origin codex/m1-runtime-profile
git merge --ff-only origin/codex/m1-runtime-profile
bash config_script
```

## HPC 提交

```bash
cd /work/ess-zhangkd/CitcomS/builds/global/m1-runtime-profile
bsub -env "all,SOURCE_RUNROOT=/work/ess-zhangkd/CitcomS/run_links/cmbhf_EBA_Q0_30_Vis7_scold1.0_LLSVPsV0.02_B24_0.4_PICES_1.0Ga_pPv,CODE_DIR=$PWD" < tools/m1_timing/submit.lsf
```

可选环境变量与 THERMAL_DIAG 一致：RESTART_STEP、DIAG_RUNROOT、DIAG_STEPS；另有 WARMUP_STEPS。默认 120/20。要固定步数，在上面的 -env 字符串末尾追加 `,RESTART_STEP=13000`（要求该步仍完整）。

## 查看结果

```bash
SOURCE=$(readlink -f /work/ess-zhangkd/CitcomS/run_links/cmbhf_EBA_Q0_30_Vis7_scold1.0_LLSVPsV0.02_B24_0.4_PICES_1.0Ga_pPv)
cat "${SOURCE}_TIMING_DIAG/summary.txt"
```

summary.json 和 python_stage_times.csv：整步、温度推进、速度求解、材料/板块更新、场/CBF/检查点输出耗时。
c_stage_times.csv：粒子移动、组装、热源、热积分、映射和内部诊断耗时。
heat_trials_global.json：热子步接受/拒绝、初始限制和容量/k/相变限制。原始各 rank 日志在 diagnostic/timing/。

Python 分解使用每步最慢 rank 的各阶段，单独列出的各阶段跨 rank 最大值不能相加。C inclusive 包含子调用，exclusive 可加；C 计时已包含在 Python 温度推进内。计时包含现有 MPI 等待，不能当成纯 CPU 时间。热限制比值大于 1 表示越限，多个拒绝原因可重叠。

保留生产输出频率以量测 I/O，不采用 thermal audit 的轻量输出设置。control/diagnostic 的检查点和状态要求逐字节一致，采样的所有步和 ranks 必须完整，否则汇总失败。单次两组差异也可能受文件缓存影响；未启动在线后处理的实验不包含生产后处理争用。

本地已有 12-rank 小网格原版/开关计时数值一致性验证；当前布局及来源 allowlist 另有回归检查。真实 M1 384-rank 重放尚需 HPC 提交。详见 local_validation.json。本地检查：`python3 tools/m1_timing/test_package.py`。
