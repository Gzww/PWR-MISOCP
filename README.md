# PWR-MISOCP 审稿核验仓库 (Peer-Review Verification Package)

本仓库为投往《中国电机工程学报》（*Proceedings of the CSEE*）稿件 **《计及有限快频冲量退出与连续故障恢复的新能源调峰-调频协同调度方法》**（*Coordinated Peak-Shaving and Frequency-Regulation Dispatch for High-Renewable Grids Considering Finite Fast-Impulse Withdrawal and Consecutive-Contingency Recovery*）的**审稿阶段专用配套核验仓库**。

> **分阶段开源声明（Staged Open-Source Policy）**
> - **当前审稿阶段（Pre-Acceptance Peer-Review Release）**：为便于编辑部与审稿专家在不安装商业混合整数规划求解器（如 Gurobi）的环境下快速独立复核本文核心数学推导与算例真实性，本仓库开放：**① 第 3 节核心理论解析公式与文献基准独立复现核验代码**、**② 改进 IEEE RTS-GMLC 73 节点三分区公开算例参数配置**、以及 **③ 支撑正文表 1—表 3 与图 4—图 10 的核心汇总数据与 73 节点 90 s 非线性 DAE 时域波形数据**。
> - **正式录用后（Full Open-Source Release Upon Acceptance）**：为保护未录用阶段成果知识产权，完整的四阶段 `PWR-MISOCP` 主问题建模器、直连耦合站多面体离线认证工具、单调离散格点逻辑割主从迭代引擎及 `CURENT/andes` 73 节点批量回放脚本将于论文正式录用后在本仓库完整公开。

---

## 一、仓库目录结构

```text
PWR-MISOCP-Review/
├── config/
│   └── testbed_params.json                    # 改进 IEEE RTS-GMLC 73 节点三分区公开测试系统参数
├── core/
│   └── analytical_envelopes.py                # 引理 1、旋转锥延迟平移、定理 1 与水锤视角锥解析原语
├── data/
│   ├── tables/
│   │   ├── table1_four_day_benchmark.csv      # 正文表 1：4 代表日经济性、2 304 组快筛与午间 DAE 抽样对比
│   │   ├── table2_consecutive_fault_audit.csv # 正文表 2：60 s 连续双冲击 4 日总指标与夏季锁定外送对比
│   │   └── table3_global_boundary_sweep.csv   # 正文表 3：全整数空间 (MIPGap<=0.01%) 紧备用全局边界扫描
│   └── dae_waveforms/
│       ├── fig4_fig5_autumn_1101_hydro_bess.csv     # 正文图 4、图 5 水电在线台数、有效水锤与分档储能轨迹
│       ├── fig6_summer_0601_of_450mw_coi.csv        # 正文图 6 夏季锁定 450 MW 外送 73 节点 90 s 高频 COI 波形
│       ├── fig7_fig8_spring_0310_boundary_sweep.csv # 正文图 7、图 8 春季成本悬崖与快频冲量反向自锁扫描数据
│       └── fig10_spring_0310_uf_600_640mw_coi.csv   # 正文图 10 春季 600/640 MW 处 73 节点 90 s 低频 COI 波形
├── verify_review_package.py                   # 零商业求解器依赖的一键数学定理与算例指标核验脚本
├── requirements.txt                           # Python 基础科学计算依赖 (numpy, scipy, pandas)
└── LICENSE                                    # 审稿阶段使用声明
```

---

## 二、5 秒快速运行核验（无需 Gurobi 许可）

```bash
pip install -r requirements.txt
python verify_review_package.py
```

`verify_review_package.py` 将依次自动执行以下 4 项独立核验并输出精度报告：
1. **引理 1（式 13—式 15）核验**：随机生成 200 组多频次（$N \in \{2, 3, 5, 10\}$）连续故障工况，将式 (14) 三线仿射回充下界、式 (15) 最小安全故障间隔与式 (13) 逐次非负截断非线性递推二分真值逐点比对（误差 $< 10^{-10}\,\mathrm{MW}$）；
2. **第 3.2 节（式 16—式 17）及既有文献基准复现核验**：验证最坏盒式激活延迟平移恒等式 (17)，并独立复现 Badesa 等（*IEEE Trans. Power Syst.*, 2020）四服务极值基准（偏差 $< 10^{-12}$）与 Yang 等（*Energies*, 2025）二次频降解析传递函数分支（与矩阵指数真值偏差 $< 3\times 10^{-15}$）；
3. **定理 1（式 18—式 21）与水锤视角二阶锥（式 22）核验**：对比第 II 阶段凹二次根退出上界闭式解 $p_{\max}(I)$、一阶导数 $\mathrm{d}p_{\max}/\mathrm{d}I = (\xi_2^\star(I) - t_{\mathrm{wash}})^{-1}$ 与连续时间斜坡上确界数值真值（误差 $< 10^{-11}$），并验证水锤三维旋转二阶锥在单机额定比例射线上的严格零松弛间隙；
4. **算例结果与 73 节点时域波形一致性核验**：自动核对表 1—表 3 中 `PWR-MISOCP` 的零越限率、春季 `600 MW` 处固定退出 `+45.32%` 全局最优成本悬崖、`615~640 MW`（`+40 MW`）独占可行域，以及图 6、图 10 中 73 节点 `90 s` 连续双冲击 `COI` 频差全程不越 `±0.50 Hz` 安全边界。

---

## 三、公开外部基准数据来源

- **IEEE RTS-GMLC 73 节点测试网架**：https://github.com/GridMod/RTS-GMLC
- **NEMOSIS 5 min 风光荷实测轨迹**：https://github.com/UNSW-CEEM/NEMOSIS
- **大规模 GPU 集群算力负荷轨迹**：https://github.com/alibaba/clusterdata
- **CURENT/andes 全阶非线性 DAE 仿真平台**：https://github.com/CURENT/andes
