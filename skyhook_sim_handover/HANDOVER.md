# 旋转天钩（Rotating Skyhook）动力学仿真与分层控制交接包

## 1. 项目概览
本交接包提供一个**零外部依赖的 Rust 2D 旋转天钩最小物理仿真与分层控制框架**，以及配套的 Python 遥测可视化脚本。核心目标是验证百公里级柔性系绳在轨道环境下的动力学特性、捕获冲击响应，以及“大脑-小脑-脊髓”时间尺度解耦控制策略。

### 目录结构
```text
skyhook_sim_handover/
├── Cargo.toml                 # Rust 项目配置（零外部依赖）
├── HANDOVER.md                # 本交接文档
├── src/
│   ├── main.rs                # 实验入口与 CSV 遥测导出
│   ├── physics.rs             # 2D 珠簧物理引擎（浮动原点 + Velocity Verlet + 单边张力）
│   └── control.rs             # 分层控制器（脊髓无源阻尼 + 大脑轨道维持）
└── scripts/
    └── plot_telemetry.py      # Python 遥测对比绘图脚本
```

---

## 2. 核心设计要点（避坑指南）

### 2.1 自由度与控制量
* **自由度 (DoF)**：10 段珠簧模型对应 11 个质点（22 个 2D 位置自由度），完整保留轨道平动、旋转、横向弯曲与纵向弹性波。
* **核心控制量**：
  1. 绞盘收放速率 $\dot{L}_0$（快环/中环：吸收弹性波与相位微调）。
  2. 主站推力 $\mathbf{F}_{\text{hub}}$（慢环：轨道半长轴与角动量维持）。
  3. 末端微调推力 $\mathbf{F}_{\text{tip}}$（预留接口，用于对接窗口局部闭环）。

### 2.2 数值稳定性处理
1. **浮动原点 (Floating Origin)**：地球半径 $6.371\times 10^6$ m，而单段弹性伸长仅数米。`physics.rs` 每步将原点重定位到节点 0，避免 `f64` 大数吃小数导致的张力噪点。
2. **单边张力截断**：$T = \max(0, k(d - l_0) + c\dot{d})$，确保系绳只能拉不能推，真实复现松弛（Slack）与鞭抽冲击（Snap Load）。
3. **辛积分 (Velocity Verlet)**：相比显式欧拉，长期轨道能量和角动量守恒性极佳。

### 2.3 分层控制架构
* **脊髓层 (`update_spinal`, 100 Hz)**：无源阻抗匹配阻尼 $\dot{l}_0 = \alpha (T_0 - T_{\text{nom}})$。不依赖精确全局模态模型，从物理上保证严格消耗机械能，免疫高频模态溢出（Spillover）。
* **小脑层 (待扩展, 1 Hz)**：用于捕获窗口前几十分钟的滚动 MPC，微调目标绳长实现相位对齐。
* **大脑层 (`update_brain`, 0.01~1 Hz)**：基于活力公式计算质心轨道半长轴误差，施加切向推力恢复轨道高度。

---

## 3. 快速上手与验证步骤

### 运行仿真
```bash
cd skyhook_sim_handover
cargo run --release
```
运行完成后，当前目录会生成三个遥测文件：
* `telemetry_baseline.csv`（无控制基线）
* `telemetry_spinal.csv`（开启脊髓层绞盘无源阻尼）
* `telemetry_full.csv`（开启脊髓层 + 大脑层轨道维持）

### 绘制对比图
```bash
python3 scripts/plot_telemetry.py
```
将生成 `skyhook_comparison.png`，直观对比主站张力、末端张力在 $t=100\text{ s}$ 捕获冲击后的衰减速度。

---

## 4. 下一步演进路线图 (Roadmap)
1. **3D 扩展**：将 `Vec2` 升级为 `Vec3`，引入面外摆动与跳绳模态（Skip-rope mode），以及地磁场洛伦兹力 $\mathbf{F} = \int I d\mathbf{l} \times \mathbf{B}$。
2. **小脑层 MPC**：加入目标载荷轨道生成器，利用角动量守恒实现对接窗口相位闭环。
3. **可视化接入**：可将 `physics.rs` 直接作为库嵌入 Bevy 或前端 WASM Canvas 进行实时渲染。
