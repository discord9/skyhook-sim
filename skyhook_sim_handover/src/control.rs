//! 分层控制架构（大脑 + 小脑 + 脊髓）
//! - 脊髓层 (Spinal, 100 Hz): 主站绞盘无源阻抗阻尼，吸收高频弹性波，免疫模态溢出
//! - 小脑层 (Cerebellum, 1 Hz): 占位接口，用于对接窗口相位微调与前瞻 MPC
//! - 大脑层 (Brain, 0.01 Hz): 轨道高度维持（切向电推/洛伦兹力等效推力）

use crate::physics::{Skyhook, Vec2, MU, R_EARTH};

pub struct HierarchicalController {
    pub enable_spinal: bool,
    pub enable_brain: bool,

    // 脊髓层参数
    pub t_nom: f64,          // 标称张力 (N)
    pub winch_alpha: f64,    // 绞盘导纳系数 (m/s per N)
    pub max_winch_rate: f64, // 最大收放速率 (m/s)
    pub l0_min: f64,
    pub l0_max: f64,

    // 大脑层参数
    pub target_altitude: f64,
    pub max_hub_thrust: f64, // 主站最大电推力 (N)
}

impl HierarchicalController {
    pub fn new(target_altitude: f64, seg_len: f64) -> Self {
        Self {
            enable_spinal: true,
            enable_brain: false,
            t_nom: 0.0,
            winch_alpha: 2e-5,
            max_winch_rate: 20.0,
            l0_min: seg_len * 0.5,
            l0_max: seg_len * 1.5,
            target_altitude,
            max_hub_thrust: 500.0, // 500 N 级大功率电推/电动力等效推力
        }
    }

    /// 脊髓层（快环，每个物理步调用）：无源绞盘阻尼
    pub fn update_spinal(&self, sim: &mut Skyhook, dt: f64) {
        if !self.enable_spinal || self.t_nom <= 0.0 {
            return;
        }
        let t_hub = sim.tensions[0];
        let dl_dt = (self.winch_alpha * (t_hub - self.t_nom))
            .clamp(-self.max_winch_rate, self.max_winch_rate);
        sim.rest_len[0] = (sim.rest_len[0] + dl_dt * dt).clamp(self.l0_min, self.l0_max);
    }

    /// 大脑层（慢环，低频调用）：基于质心轨道半长轴误差的切向推力维持
    pub fn update_brain(&self, sim: &mut Skyhook) {
        if !self.enable_brain {
            sim.hub_thrust = Vec2::default();
            return;
        }
        let (cm_pos, cm_vel, _, _) = sim.diagnostics();
        let r = cm_pos.norm();
        let v2 = cm_vel.dot(cm_vel);
        // 活力公式计算当前半长轴 a
        let inv_a = 2.0 / r - v2 / MU;
        let current_a = 1.0 / inv_a;
        let target_a = R_EARTH + self.target_altitude;

        let err_a = target_a - current_a;
        let v_norm = v2.sqrt();
        if v_norm > 1e-6 {
            let tangent = cm_vel.scale(1.0 / v_norm);
            let thrust_mag = (err_a * 0.05).clamp(-self.max_hub_thrust, self.max_hub_thrust);
            sim.hub_thrust = tangent.scale(thrust_mag);
        }
    }
}
