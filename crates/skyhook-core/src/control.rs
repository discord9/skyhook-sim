//! 分层控制架构（脊髓 + 小脑 + 大脑），三层带宽依次相差一到两个数量级
//! - 脊髓层 (Spinal, 100 Hz): 主站绞盘无源阻尼，**只放不收**。带 8% 预载门槛
//!   (`trip_margin`)，只有 `T_hub > 1.08 * t_nom` 才放线，此时绞盘注入系绳的机械功率
//!   `P = -T_hub * dl0/dt <= 0`，严格耗散，吸收高频弹性波且免疫模态溢出。
//!   代价：L0 单向增长，仅被 `l0_max` 限幅。
//! - 小脑层 (Cerebellum, ~1 Hz): 静默门控的慢速 re-trim，把泄压阀放出的绳长慢慢收回
//!   `l0_ref`；仍有冲击波/绞盘来回抽动时保持静默。
//! - 大脑层 (Brain, 0.01 Hz): 半长轴 + 偏心率耦合的切向电推，把轨道拉回目标高度并圆化

use crate::physics::{Skyhook, Vec3, MU, R_EARTH};

#[derive(Clone)]
pub struct HierarchicalController {
    pub enable_spinal: bool,
    pub enable_brain: bool,
    pub enable_cerebellum: bool,

    // 脊髓层参数
    pub t_nom: f64,          // 标称张力 (N)；脊髓层仅在 T_hub > trip_margin * t_nom 时动作
    pub trip_margin: f64,    // 放线阀门槛 = trip_margin * t_nom（1.08 = 8% 预载）
    pub winch_alpha: f64,    // 绞盘导纳系数 (m/s per N)，仅作用于超出门槛的张力
    pub max_winch_rate: f64, // 最大放线速率 (m/s)（只放不收）
    pub l0_min: f64,         // L0 下限 (m)；只放不收时仅作为初始值的下界
    pub l0_max: f64,         // L0 上限 (m)，限幅重放线累计行程

    // 小脑层参数
    pub retrim_rate: f64, // 收绳速率上限 (m/s)，极低限速
    pub retrim_gate: f64, // 静默门控：波幅超过 retrim_gate * t_nom 时不收绳
    pub l0_ref: f64,      // 段 0 原长的标称值 (m)，re-trim 的回收目标
    pub t_ripple: f64,    // 状态：一阶低通后的 |T_hub - t_nom| 波动幅值 (N)

    // 大脑层参数
    pub target_altitude: f64,
    pub max_hub_thrust: f64, // 主站最大电推力 (N)
    // 半长轴增益 (N per m)：修正平均能量，只在几十圈尺度上把 a 拉回目标。
    // 这个增益必须足够软：k_a * 误差一旦顶到 ±F_max，推力就被削成方波，±k_e 的调制
    // 只能分到约 40% 权限，偏心率反而降不下去（实测 k_a=0.05 时 25000 s 后 e 还有
    // 0.0055、摆动 ±29 km；k_a=0.01 时 e=0.0011、摆动 ±10 km）
    //
    // 用增益**调度**（`brain_k_a_sched`）时，这个字段是**近带**（误差小）的软增益；
    // 调度关闭时它就是那个常数增益（默认值 = 历史常量，逐位不变）。
    pub brain_k_a: f64,
    /// 远带（误差大）的硬增益 (N per m)：让复原真的用得上限幅，而不是被软增益拖成
    /// 一阶指数回落（k_a = 0.01 时 τ = M·v/(2a·k_a) ≈ 4139 s，加推完全无效）
    pub brain_k_a_far: f64,
    /// 近带边界 (m)：`|Δa| ≤ band` ⇒ 纯软增益；`|Δa| ≥ 4·band` ⇒ 纯硬增益；中间平滑过渡
    pub brain_k_a_band: f64,
    /// 增益调度开关。**默认 false**：不打开时 k_a 逐位等于历史常量，既有 CSV 一个比特都不变
    pub brain_k_a_sched: bool,
    /// 偏心率项的**优先级预留** `ρ ∈ [0, 1]`：限幅的 ρ 份专门留给 `−k_e·(e·r̂)`，
    /// 剩下 `(1−ρ)` 份留给半长轴项。`ρ = 0` 逐位等于历史的"单一共享钳位"。
    ///
    /// 为什么需要它：两项共用一个 `clamp(±cap)`，谁大谁独占。`k_a` 一硬（0.05 起），
    /// `k_a·Δa` 在 `|Δa| > cap/k_a = 10 km` 处就把整个限幅吃掉，`k_e` 拿到 0 权限 ⇒
    /// 轨道不圆化（`--long` 的 e 终态从 0.0011 退化到 0.0035…0.0095）。
    /// 而 `k_e` 的"吃得下"门槛是 `e > cap/k_e`（500 N 时 0.005、1.5 kN 时 0.015）——
    /// **门槛随限幅变**，正是它和被调度过的 `k_a` 打架的根源。分开钳位以后，
    /// `k_e` 永远有 `ρ·cap` 的权限，圆化能力不再取决于 `k_a` 或载荷。
    pub brain_k_e_reserve: f64,
    // 偏心率增益 (N per 单位偏心率，即偏心率向量的径向分量)：近/远地点附近的强主导项，
    // 直接抵消残余偏心率，比 k_a 大 ~6 个数量级，因为 1 m 的 a 误差不该和 1 个偏心率的
    // 量级平起平坐；k_a 只负责长期均值微调
    pub brain_k_e: f64,
}

impl HierarchicalController {
    pub fn new(target_altitude: f64, seg_len: f64) -> Self {
        Self {
            enable_spinal: true,
            enable_brain: false,
            enable_cerebellum: false,
            t_nom: 0.0,
            // 放线阀只在超过 1.08 * t_nom 时打开；没有这条预载时，捕获后持续约 14 kN 的
            // 过张力（载荷 2 t 抬高平衡态 + 轨道衰减）会让绞盘以 ~0.22 m/s 永远向外棘轮
            trip_margin: 1.08,
            winch_alpha: 2e-5,
            max_winch_rate: 20.0,
            l0_min: seg_len * 0.5,
            l0_max: seg_len * 1.5,
            retrim_rate: 0.08,
            retrim_gate: 0.10,
            l0_ref: 0.0,
            t_ripple: 0.0,
            target_altitude,
            max_hub_thrust: 500.0, // 500 N 级大功率电推/电动力等效推力
            brain_k_a: 0.01,       // N per m of semi-major-axis error（够软，避免把 ±k_e 调制挤掉）
            brain_k_a_far: 0.05,   // 远带硬增益（题目给的上手值；调度关闭时无效）
            brain_k_a_band: 5.0e3, // 近带边界 5 km ⇒ 过渡带 [5, 20] km
            brain_k_a_sched: false, // 默认关闭 = 与历史行为逐位相同
            brain_k_e_reserve: 0.0, // 0 = 历史的单一共享钳位（逐位不变）；ρ>0 见 --ke-reserve
            brain_k_e: 1.0e5,      // N per unit eccentricity
        }
    }

    /// 脊髓层（快环，每个物理步调用）：只放不收的无源绞盘阻尼
    ///
    /// 仅当主站张力 `t_hub` 超过 `trip_margin * t_nom` 时放线，因此绞盘注入系绳的机械
    /// 功率 `P = -T_hub * dl0/dt <= 0`，严格耗散，不会把能量泵回系统。
    /// 代价：L0 只能在过张力事件之后单向增长，且被 `l0_max` 限幅；真实飞行器需要
    /// 一条独立的慢速 re-trim 回路（小脑层）来收回多放出的绳长。
    pub fn update_spinal(&self, sim: &mut Skyhook, dt: f64) {
        if !self.enable_spinal || self.t_nom <= 0.0 {
            return;
        }
        let t_hub = sim.tensions[0];
        let excess = (t_hub - self.trip_margin * self.t_nom).max(0.0);
        let dl_dt = (self.winch_alpha * excess).clamp(0.0, self.max_winch_rate);
        sim.rest_len[0] = (sim.rest_len[0] + dl_dt * dt).clamp(self.l0_min, self.l0_max);
    }

    /// 小脑层（中环，~1 Hz 等效）：静默门控 + 极低限速的慢速 re-trim。
    /// 一阶低通估计 |T_hub - t_nom| 的波动幅值（tau = 10 s），只有波幅小于
    /// retrim_gate * t_nom（冲击波已衰减、绞盘没有在来回抽动）时才允许收绳，
    /// 收绳速率限死在 retrim_rate（0.08 m/s），把泄压阀放出的绳长慢慢收回 l0_ref。
    pub fn update_cerebellum(&mut self, sim: &mut Skyhook, dt: f64) {
        if !self.enable_cerebellum || self.t_nom <= 0.0 {
            return;
        }
        self.t_ripple += ((sim.tensions[0] - self.t_nom).abs() - self.t_ripple) * (dt / 10.0);
        if self.t_ripple > self.retrim_gate * self.t_nom {
            return;
        }
        let extra = sim.rest_len[0] - self.l0_ref;
        if extra <= 0.0 {
            return;
        }
        sim.rest_len[0] -= (self.retrim_rate * dt).min(extra);
    }

    /// 大脑层（慢环，低频调用）：半长轴 + 偏心率耦合的切向推力维持
    ///
    /// 为什么纯半长轴律不能圆化：`F ∝ (a_target - a)` 沿速度方向施加，而沿迹向推力对
    /// 偏心率的作用随真近点角变号——在远地点加速会抬高远地点（把近地点留低）从而**增大**
    /// 偏心率，在近地点加速则**减小**偏心率，两者量级相当、在整圈上几乎抵消。因此旧律只能
    /// 把平均半径 a 拉回来（464.7 -> 519.7 km），残余偏心率原封不动，质心高度继续上下摆
    /// ±40 km。
    ///
    /// 本律额外引入偏心率向量的径向分量 `e_vec · rhat`（近地点处为 +e，远地点处为 -e）作为
    /// 前馈：远地点（`e·rhat = -e`）加大推力以抬高近地点，近地点（`e·rhat = +e`）减小推力
    /// 以压低远地点，两项都朝着压缩偏心率的方向走，于是轨道真正收敛到圆。
    /// k_e 在近/远地点附近主导，k_a 只负责长期修正平均半长轴。
    pub fn update_brain(&self, sim: &mut Skyhook) {
        if !self.enable_brain {
            sim.hub_thrust = Vec3::default();
            return;
        }
        let (cm_pos, cm_vel, _, _) = sim.diagnostics();
        let r = cm_pos.norm();
        let v2 = cm_vel.dot(cm_vel);
        // 活力公式给半长轴
        let a = 1.0 / (2.0 / r - v2 / MU);
        // 偏心率矢量（指向近地点，Phase A 起升为 Vec3，平面场景 z = 0）：
        // e = (1/mu) * [ (v^2 - mu/r) r - (r.v) v ]
        let e_vec = cm_pos
            .scale(v2 - MU / r)
            .sub(cm_vel.scale(cm_pos.dot(cm_vel)))
            .scale(1.0 / MU);
        let rhat = cm_pos.scale(1.0 / r);
        let target_a = R_EARTH + self.target_altitude;
        let err_a = target_a - a;
        let k_a = self.brain_k_a_at(err_a.abs());
        // 在远地点 e.rhat = -e（推力加大，抬高近地点）；近地点 e.rhat = +e（推力减小，压低远地点）
        //
        // 两项**各自钳位**（优先级分配），而不是共享一个钳位：
        //   f_a = clamp(k_a·Δa, ±(1−ρ)·cap)      —— 半长轴项
        //   f_e = clamp(−k_e·(e·r̂), ±ρ·cap)       —— 偏心率项
        //   f_t = clamp(f_a + f_e, ±cap)
        // ρ = 0 时 else 分支就是历史的单钳位表达式，一个浮点运算都不差。
        let f_t = if self.brain_k_e_reserve > 0.0 {
            let rho = self.brain_k_e_reserve.min(1.0);
            let cap = self.max_hub_thrust;
            let f_a = (k_a * err_a).clamp(-cap * (1.0 - rho), cap * (1.0 - rho));
            let f_e = (-self.brain_k_e * e_vec.dot(rhat)).clamp(-cap * rho, cap * rho);
            (f_a + f_e).clamp(-cap, cap)
        } else {
            (k_a * err_a - self.brain_k_e * e_vec.dot(rhat))
                .clamp(-self.max_hub_thrust, self.max_hub_thrust)
        };
        let vn = v2.sqrt();
        if vn > 1e-6 {
            sim.hub_thrust = cm_vel.scale(f_t / vn);
        }
    }
}

impl HierarchicalController {
    /// 半长轴增益调度：`k_a` 随误差 `|Δa|` 在近带软增益与远带硬增益之间平滑过渡。
    ///
    /// 为什么需要它（实测依据，见 `--campaign-duty`）：大脑层的推力是
    /// `k_a·Δa − k_e·(e·r̂)`，常数 `k_a` 有内在矛盾：
    /// * 太软（0.01）：10 km 误差只下 100 N = 500 N 限幅的 1/5，复原变成一阶指数回落，
    ///   时间常数 `τ = M·v/(2a·k_a) ≈ 4139 s`，节奏由它定，加推**完全无效**
    ///   （500 N → 1500 N，100/250 kg 的节奏一位不差）；
    /// * 太硬（0.05 起）：`k_a·Δa` 在 10 km 处就吃满限幅，`−k_e·(e·r̂)` 拿不到权限，
    ///   轨道不再圆化（历史实测 k_a=0.05 时 25 ks 后 e 还有 0.0055）。
    /// 所以增益必须随误差**分段**：远带硬（用得上推力）、近带软（把限幅余量留给圆化）。
    ///
    /// 形状（一次定死，不按场景调）：`[band, 4·band]` 上做 **log2 空间的 smoothstep**
    /// ```text
    /// u = clamp(log2(|Δa|/band) / 2, 0, 1)      s = 3u² − 2u³
    /// k = k_near + (k_far − k_near)·s
    /// ```
    /// * `|Δa| ≤ band`（默认 5 km）⇒ 纯 `k_near`（0.01，与历史常量相同）；
    /// * `|Δa| ≥ 4·band`（默认 20 km）⇒ 纯 `k_far`（0.05）；
    /// * 中间按 |Δa| 的**对数**插值且两端导数为零：增益没有台阶、也没有折角，
    ///   不会给某个模态一个阶跃激励。用对数而不是线性，是因为"误差大到用不上推力"
    ///   这件事本来就是乘性的（10 km 与 100 km 是同一个量级的差别）。
    pub fn brain_k_a_at(&self, abs_da: f64) -> f64 {
        if !self.brain_k_a_sched
            || !(self.brain_k_a_band > 0.0)
            || self.brain_k_a_far == self.brain_k_a
        {
            return self.brain_k_a; // 调度关闭 ⇒ 逐位等于历史常量
        }
        let u = if abs_da <= self.brain_k_a_band {
            0.0
        } else {
            ((abs_da / self.brain_k_a_band).log2() / 2.0).min(1.0)
        };
        let s = u * u * (3.0 - 2.0 * u);
        self.brain_k_a + (self.brain_k_a_far - self.brain_k_a) * s
    }
}

/// 小脑层「相位模式」(`--rendezvous` 专用)：用绞盘把系绳的旋转相位锁到计划相位上。
///
/// 为什么是绞盘：系绳的旋转相位只由转动惯量决定，快转的系绳没有重力梯度回复力矩
/// （拍频 `2*(omega-omega_orb)` 上的扰动幅值只有 ~2e-3 rad），所以相位误差一旦存在就
/// 自己不会消失。收绳（`rest_len[0]` 减小）会提高整体转速、**推进**相位，于是
/// 「收绳 = 跑到相位前面」；本仿真里整条三角计划的实测增益约 `3.6e-7 rad/(m*s)`
/// （按 `∫-ΔL dt` 折算），20 deg (0.35 rad) 的追赶量只需要一百多米的有效行程。
///
/// 控制律 = 前馈三角形计划 + 相位误差比例项：
/// - 前馈：窗口前段 `plan_short_frac * t_c` 内以恒定速率收绳 `plan_a` 米；中段用
///   `(l0_ref - l0) / (t_restore_end - t)` 的直线律归位，在 `t_c - restore_margin`
///   时刻精确回到 `l0_ref`；末段 `restore_margin` 秒绞盘只留相位反馈。
///   归位必须精确：`rest_len[0]` 的残差会 1:1 变成末端半径误差，直接计进 miss。
/// - 反馈：`rate -= k_p * e`。`e = theta_target - theta_tip > 0` 表示系绳落后于计划相位，
///   需要加速 -> 收绳 -> rate 更负，符号自洽。
/// - 总速率限幅 ±`max_rate`（交会模式按 RFC-0001 §2.3 传 0.1 m/s）；行程限幅 ±`trim_limit`。
#[derive(Clone)]
pub struct PhaseController {
    pub l0_ref: f64,          // 段 0 原长标称值（平衡态预拉伸值，m）
    pub plan_a: f64,          // 前馈三角形计划的收绳幅度 (m)
    pub plan_short_frac: f64, // 收绳段占交会窗口 [0, t_c] 的比例
    pub k_p: f64,             // 相位误差比例增益 (m/s per rad)
    pub max_rate: f64,        // 绞盘速率限幅 (m/s)
    pub trim_limit: f64,      // 相对 l0_ref 的行程限幅 (m)
    pub restore_margin: f64,  // 归位在 t_c 之前多少秒完成 (s)，最后这段只留相位反馈
    pub rate: f64,            // 状态：最近一步实际下发的绞盘速率 (m/s)
}

impl PhaseController {
    pub fn new(
        l0_ref: f64,
        plan_a: f64,
        plan_short_frac: f64,
        k_p: f64,
        max_rate: f64,
        trim_limit: f64,
        restore_margin: f64,
    ) -> Self {
        Self {
            l0_ref,
            plan_a,
            plan_short_frac,
            k_p,
            max_rate,
            trim_limit,
            restore_margin,
            rate: 0.0,
        }
    }

    /// `t` 当前时刻, `t_c` 交会时刻, `phase_err` = theta_target - theta_tip（已归一化到 (-pi, pi]）
    pub fn update(&mut self, sim: &mut Skyhook, dt: f64, t: f64, t_c: f64, phase_err: f64) {
        let t_short_end = self.plan_short_frac * t_c;
        let t_restore_end = t_c - self.restore_margin;
        let plan_rate = if t < t_short_end {
            // 前段：匀速收绳，把转速提上去
            -self.plan_a / t_short_end
        } else if t < t_restore_end {
            // 中段：按剩余时间直线归位到 l0_ref（分母 -> 0 时刻正好回到标称值）
            (self.l0_ref - sim.rest_len[0]) / (t_restore_end - t).max(1.0e-6)
        } else {
            // 末段：归位已完成，绞盘只留相位反馈（避免 1/(t_c-t) 在最后一步爆增益）
            0.0
        };
        self.rate = (plan_rate - self.k_p * phase_err).clamp(-self.max_rate, self.max_rate);
        let lo = self.l0_ref - self.trim_limit;
        let hi = self.l0_ref + self.trim_limit;
        sim.rest_len[0] = (sim.rest_len[0] + self.rate * dt).clamp(lo, hi);
    }
}

// ============================================================================================
// 面外（法向）通道 —— RFC-0002 §3 Phase B（`--out-of-plane`）
// --------------------------------------------------------------------------------------------
// 它**不是大脑层**：大脑层是轨道级慢环（0.01 Hz），只认识面内的 a 与 e。面外是另一个尺度，
// 而且它自己就有两个模态，实测频率差 4 倍以上（刚体倾角 0.0150 rad/s = 自转频率，
// 挠曲 0.0706 rad/s）。把这三个尺度塞进同一个增益里没有意义，所以这里单独一个通道：
// 只在显式打开时接入，`enable = false` 时直接返回，与不存在的代码路径完全等价
// （`off` 段与 `on` 段的唯一差别就是这个标志）。
//
// 为什么标度指数才是真检验（RFC-0002 §2「面外模态标度律」）：
//   张紧系绳的回复力就是张力 T ∝ ω²，所以面外频率应当随 ω 线性走（周期上的指数 -1）。
//   指数 ≈ 0 说明这个模态是重力驱动的（z 与力模型解耦，"假 3D"）；指数 ≈ -2 说明纯离心。
//   ω/n ≈ 13 时重力梯度修正只有 O(n²/ω²) ≈ 0.6%，远小于离散误差，所以不要去匹配某个解析
//   系数，只测指数。
//
// 观测量（定义见 `out_of_plane_state`；遥测列见 `--out-of-plane`）：
//
// **β 不是倾角。** β = asin(ê·ẑ)，ê = (r_tip - r_hub)/|r_tip - r_hub|，ẑ = 轨道面法向。
// 设系绳相对轨道面倾斜 θ（倾斜方向在惯性系里不动），而系绳本身以 ω 自转，则倾斜方向相对
// 系绳的方位角就是 ωt，于是
//       β = asin(sin θ · sin ωt) ≈ θ · sin ωt，
// 也就是 β 只是倾斜矢量在法向上的**投影**，它的权重按 sin ωt 变号 —— β 以 ω 振荡与动力学
// 无关。实测 T_β = 418.95 s，而 2π/ω = 418.88 s（差 0.02%），正是这个投影的周期。
// 所以 β 只当**记录通道**用，不当倾角、也不当控制量。
//
// 真正的倾角要看角动量矢量：`plane_tilt = acos(h_z/|h|)`（由 `Skyhook::diagnostics` 给出）。
// 中心引力不产生绕地心的力矩，所以 h 的方向守恒，plane_tilt 全程应只有数值噪声量级——
// 它回答的是"轨道面有没有被扰动"，而 β/flex 回答的是"系绳相对这个面怎么动"。
//
// flex_i = z_i - [z_hub + (s_i/L)(z_tip - z_hub)]，s_i = (r_i - r_0)·ê。
// 扣掉过 hub 与 tip 的直线后剩下的**挠曲残差**：任意刚体倾斜下 flex ≡ 0，所以 flex 才是
// 真正的面外弹性模态（张力弦波），周期远短于自转（实测 177.9 s vs 418.9 s；早期报的
// 88.98 s 是 flex_rms 整流后的二倍频假象，见 RFC-0002 §3 Phase B 的更正）。
// β 与 flex 必须分开看：原始 β 信号被 ω 分量主导，挠曲模态藏在里面。
// ============================================================================================

/// 面外状态（法向通道的输入，也是遥测的观测定义）
#[derive(Clone, Copy, Debug, Default)]
pub struct OutOfPlaneState {
    pub beta: f64,      // 倾斜的法向投影 (rad)，asin(ê·ẑ)；= θ sin ωt，**不是**倾角本身
    pub beta_dot: f64,  // dβ/dt (rad/s)，解析式 (ê̇·ẑ)/sqrt(1-(ê·ẑ)²)；仅供记录
    pub tip_z: f64,     // 末端的法向偏移 (m)，相对过质心的轨道面
    pub flex_mid: f64,  // 中间节点的挠曲残差 (m)
    pub flex_rms: f64,  // 全部节点 flex_i 的 RMS (m)
    pub s_mid: f64,     // 中间节点到主站的弧长 (m)，挠曲角 = flex_mid / s_mid
    pub arm: f64,       // hub-tip 距离 (m)：力偶的力臂，力 = 力矩 / arm
    pub inertia: f64,   // I = Σ m_i ρ_i² (kg·m²)，ρ_i = 质心距离在轨道面内的投影
}

/// 轨道面法向：平面平衡态下总角动量逐位等于 `(0, 0, h)`，所以这里就是 +ẑ
/// （`--out-of-plane` 的 `beta` 定义里写死的 ẑ 与此一致）。
const ORBIT_NORMAL: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// 读取面外观测量：倾斜的法向投影 β（记录用）、挠曲残差 flex（判据用）、面内惯量 I。
///
/// `flex` 的参考直线取过 hub 与 tip 的那条（即用同一套坐标原点的 z_hub、z_tip 插值），
/// 因此它对"把法向坐标零点取在哪"是不变的，并且对任意刚体倾角恒等于 0。
pub fn out_of_plane_state(sim: &Skyhook) -> OutOfPlaneState {
    let n = sim.rel_pos.len();
    let tip = n - 1;
    let mut st = OutOfPlaneState::default();

    // ê（hub -> tip）与 L
    let d = sim.rel_pos[tip].sub(sim.rel_pos[0]);
    let len = d.norm().max(1e-9);
    let e = d.scale(1.0 / len);

    let sines = e.dot(ORBIT_NORMAL).clamp(-1.0, 1.0);
    st.beta = sines.asin();
    // β̇ = d/dt asin(ê·ẑ) = (ê̇·ẑ)/sqrt(1-(ê·ẑ)²)，ê̇ = [(v_tip - v_hub) 去掉沿 ê 分量] / L
    let dv = sim.vel[tip].sub(sim.vel[0]);
    let e_dot = dv.sub(e.scale(dv.dot(e))).scale(1.0 / len);
    let cosb = (1.0 - sines * sines).max(1e-12).sqrt();
    st.beta_dot = e_dot.dot(ORBIT_NORMAL) / cosb;

    // 质心（相对浮动原点）与面内惯量 I = Σ m ρ²，ρ 是质心距离在轨道面内的投影
    let m_tot: f64 = sim.mass.iter().sum();
    let mut cm = Vec3::default();
    for i in 0..n {
        cm = cm.add(sim.rel_pos[i].scale(sim.mass[i]));
    }
    cm = cm.scale(1.0 / m_tot);
    for i in 0..n {
        let r = sim.rel_pos[i].sub(cm);
        st.inertia += sim.mass[i] * (r.x * r.x + r.y * r.y);
    }

    // 法向坐标 z_i（相对过质心的轨道面）与沿系绳弧长 s_i（相对 hub）
    let mut z = vec![0.0; n];
    let mut s = vec![0.0; n];
    for i in 0..n {
        z[i] = sim.rel_pos[i].sub(cm).dot(ORBIT_NORMAL);
        s[i] = sim.rel_pos[i].sub(sim.rel_pos[0]).dot(e);
    }
    st.tip_z = z[tip];
    st.s_mid = s[n / 2];
    st.arm = len;

    // 扣掉过 hub 与 tip 的直线，剩下的才是挠曲残差
    let s_tip = s[tip].max(1e-9);
    let mut sum2 = 0.0;
    for i in 0..n {
        let chord = z[0] + (s[i] / s_tip) * (z[tip] - z[0]);
        let f = z[i] - chord;
        if i == n / 2 {
            st.flex_mid = f;
        }
        sum2 += f * f;
    }
    st.flex_rms = (sum2 / n as f64).sqrt();
    st
}

/// 面外（法向）通道：**独立于分层控制器**的 PD 力偶
///
/// 控制律（RFC-0002 §3 Phase B）：`τ = -(I w_add²) θ - (2 ζ I w_add) θ̇`，每端力 `F = τ / L`，
/// 限幅 `|F| ≤ F_MAX`。其中
/// - `θ` 是挠曲模态的等效角：取**中间节点的挠曲残差**除以它到主站的弧长（`θ = flex_mid / s_mid`）。
///   `flex_rms` 非负、无法定方向，所以误差信号必须取有符号量；这里选的是中间节点残差。
/// - `θ̇` 由相邻两步的差分给出（`dt` 是物理步长）。
/// - `I = Σ m_i ρ_i²` 由实时质量分布算出（ρ 是质心距离在轨道面内的投影）。
/// - `w_add = 0.5 ω_n`，`ω_n` 是同一次运行里 `off` 段**实测**的面外频率（先跑 off，把实测值
///   喂给 on；不拿解析值当输入）——这里自标定，不做任何手调。
/// - `1 / L`：`I w² θ` 的量纲是力矩 [N·m]，力偶的力臂是 hub-tip 距离 L，所以每端的力是 τ/L。
///   缺了这个 1/L 相当于把增益放大 L ≈ 1e5 倍，环永远顶在 ±500 N 上（实测：β 从 0.03 deg
///   冲到 80 deg、主站张力 32 MN、松弛 22 ks）。
///
/// 施加方式是**纯力偶**：主站 +F ẑ、末端 -F ẑ，净力为零，质心轨道不受力。
///
/// 实测（`--out-of-plane`，vz = 1 m/s，25 ks）——这个通道**不能把挠曲压住**，原因是被控对象
/// 本身对稳态横向端力不稳定：
/// * 恒定 1 N 力偶（不闭环）→ β 从 0 涨到 -45° @ 5 ks、-62° @ 25 ks，主站张力 227 kN → 3 MN；
///   恒定 50 N 时 100 s 就到 -50°。即"惯性系里恒定的横向端力"在这套系绳上是发散的
///   （倾角模态周期 = 2π/ω，与自转同频 → 任何直流分量都在泵它）。
/// * 没有阈值，只有"力越大越快"：把限幅 500 N 依次改成 1e-6 / 1e-3 / 0.1 N，
///   flex 峰（后半段/前半段）依次是 10.23/10.22 m（1.000，等于无控）、53.8/31.9 m（1.684）、
///   4337/2147 m（2.020）。即千分之一牛顿的**稳态**力偶在 25 ks 里已经把模态泵起来了。
/// * 力偶对两个模态的**广义力符号相反**：F > 0 让 flex_mid 变正、让 β 变负。因此任何标量
///   反馈压住一个就必然反阻尼另一个；实测该律（以及翻转符号、P/D 单用、降增益 1e3、
///   加 5~20 s 低通）共 12 组参数**全部发散**：β 74~88°、主站张力 0.5~45 MN、松弛 0.8~22 ks。
/// * 机制：倾角模态的周期实测 418.95 s = 2π/ω（相对 2π/ω 只有 0.02% 偏差），即它与自转
///   **同频**；而这里施加的是"惯性系里恒定的横向力偶"，在系绳随体系里就是一个以 ω 转动的
///   载荷 → 正好共振，所以直流分量再多也泵得起来。要真正压住挠曲，需要两个独立执行器，
///   或者一个不落在 ω 上的执行机构；这超出 Phase B 的 hub/tip 力偶。
/// 结论：hub/tip 力偶在"倾角 + 挠曲"这对模态上是一个单输入双模态执行器，本场景下无法只压
/// 挠曲；要真正做面外阻尼，需要两个独立执行器（或一个直接对倾角工作的机构），这超出 Phase B。
#[derive(Clone)]
pub struct NormalChannel {
    pub enable: bool,
    pub f_max: f64, // 力偶单侧限幅 (N)
    pub zeta: f64,  // 阻尼比
    pub w_add: f64, // 附加刚度/阻尼的频率 (rad/s) = 0.5 * 实测 ω_n
    pub f_cmd: f64, // 状态：最近一次下发的法向力 (N, 带符号)
    flex_prev: Option<f64>, // 状态：上一步的 flex_mid，用于差分求 θ̇
}

impl NormalChannel {
    pub fn new(w_add: f64) -> Self {
        Self {
            enable: true,
            f_max: 500.0,
            zeta: 0.7,
            w_add,
            f_cmd: 0.0,
            flex_prev: None,
        }
    }

    /// 每个物理步调用一次。`enable = false` 时直接返回（off 段与不存在等价）。
    pub fn update(&mut self, sim: &mut Skyhook, dt: f64) {
        if !self.enable {
            self.f_cmd = 0.0;
            return;
        }
        let st = out_of_plane_state(sim);
        let s_mid = st.s_mid.max(1.0);
        let theta = st.flex_mid / s_mid;
        let theta_dot = match self.flex_prev {
            Some(prev) => (st.flex_mid - prev) / (dt * s_mid),
            None => 0.0,
        };
        self.flex_prev = Some(st.flex_mid);

        let tau = -(st.inertia * self.w_add * self.w_add) * theta
            - (2.0 * self.zeta * st.inertia * self.w_add) * theta_dot;
        let f = (tau / st.arm.max(1.0)).clamp(-self.f_max, self.f_max);
        self.f_cmd = f;

        // 纯力偶：主站 +F ẑ、末端 -F ẑ（净力为零，质心不受力）。
        // 力矩：τ = (r_hub-r_cm)×(+F ẑ) + (r_tip-r_cm)×(-F ẑ) = -L F (ê×ẑ) = +L F ŷ (ê≈x̂)。
        // 由 fleẍ_mid ≈ -[(1-s_mid/L) a_hub + (s_mid/L) a_tip] = +F(1/2)(1/m_tip - 1/m_hub) > 0
        // 可知 F > 0 把 flex_mid 往正方向推，与 PD 的负号合成负反馈；同一力矩对 β 的符号相反。
        let f_vec = Vec3::new(0.0, 0.0, f);
        sim.hub_thrust = sim.hub_thrust.add(f_vec);
        sim.tip_thrust = sim.tip_thrust.sub(f_vec);
    }
}
