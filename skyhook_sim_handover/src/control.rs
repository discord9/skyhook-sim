//! 分层控制架构（脊髓 + 小脑 + 大脑），三层带宽依次相差一到两个数量级
//! - 脊髓层 (Spinal, 100 Hz): 主站绞盘无源阻尼，**只放不收**。带 8% 预载门槛
//!   (`trip_margin`)，只有 `T_hub > 1.08 * t_nom` 才放线，此时绞盘注入系绳的机械功率
//!   `P = -T_hub * dl0/dt <= 0`，严格耗散，吸收高频弹性波且免疫模态溢出。
//!   代价：L0 单向增长，仅被 `l0_max` 限幅。
//! - 小脑层 (Cerebellum, ~1 Hz): 静默门控的慢速 re-trim，把泄压阀放出的绳长慢慢收回
//!   `l0_ref`；仍有冲击波/绞盘来回抽动时保持静默。
//! - 大脑层 (Brain, 0.01 Hz): 半长轴 + 偏心率耦合的切向电推，把轨道拉回目标高度并圆化

use crate::physics::{Skyhook, Vec2, MU, R_EARTH};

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
    pub brain_k_a: f64,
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
            sim.hub_thrust = Vec2::default();
            return;
        }
        let (cm_pos, cm_vel, _, _) = sim.diagnostics();
        let r = cm_pos.norm();
        let v2 = cm_vel.dot(cm_vel);
        // 活力公式给半长轴
        let a = 1.0 / (2.0 / r - v2 / MU);
        // 2D 偏心率向量（指向近地点）：e = (1/mu) * [ (v^2 - mu/r) r - (r.v) v ]
        let e_vec = cm_pos
            .scale(v2 - MU / r)
            .sub(cm_vel.scale(cm_pos.dot(cm_vel)))
            .scale(1.0 / MU);
        let rhat = cm_pos.scale(1.0 / r);
        let target_a = R_EARTH + self.target_altitude;
        // 在远地点 e.rhat = -e（推力加大，抬高近地点）；近地点 e.rhat = +e（推力减小，压低远地点）
        let f_t = (self.brain_k_a * (target_a - a) - self.brain_k_e * e_vec.dot(rhat))
            .clamp(-self.max_hub_thrust, self.max_hub_thrust);
        let vn = v2.sqrt();
        if vn > 1e-6 {
            sim.hub_thrust = cm_vel.scale(f_t / vn);
        }
    }
}
