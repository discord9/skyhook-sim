//! 2D 轨道平面内集中质量珠簧模型 (Lumped-Mass Bead-Spring Model)
//! 特性：
//! - 浮动原点 (Floating Origin) 避免 f64 大数吃小数
//! - Velocity Verlet 辛积分，保证长期轨道能量与角动量守恒
//! - 单边张力约束 (T >= 0)，真实复现松弛 (Slack) 与鞭抽冲击 (Snap Load)

pub const MU: f64 = 3.986004418e14; // 地球引力常数 (m^3/s^2)
pub const R_EARTH: f64 = 6.371e6;   // 地球半径 (m)

#[derive(Clone, Copy, Debug, Default)]
pub struct Vec2 {
    pub x: f64,
    pub y: f64,
}

impl Vec2 {
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s)
    }
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }
    pub fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }
}

pub struct SkyhookConfig {
    pub n_segments: usize,
    pub total_len: f64,
    pub altitude: f64,
    pub omega: f64,
    pub hub_mass: f64,
    pub tip_mass: f64,
    pub tether_mass: f64,
    pub stiffness_k: f64,
    pub damping_c: f64,
}

impl Default for SkyhookConfig {
    fn default() -> Self {
        Self {
            n_segments: 10,
            total_len: 100_000.0,  // 100 km
            altitude: 500_000.0,   // 500 km LEO
            omega: 0.015,          // rad/s (末端线速度约 1.5 km/s)
            hub_mass: 50_000.0,    // 50 t
            tip_mass: 5_000.0,     // 5 t
            tether_mass: 20_000.0, // 20 t
            stiffness_k: 20_000.0, // 单段等效刚度 EA/l0 (N/m)
            damping_c: 200.0,      // 微弱材料内阻尼 (N*s/m)
        }
    }
}

pub struct Skyhook {
    pub origin: Vec2,         // 浮动原点（节点0的地心惯性坐标）
    pub rel_pos: Vec<Vec2>,   // 各节点相对原点的局部坐标 (m)
    pub vel: Vec<Vec2>,       // 各节点惯性系速度 (m/s)
    pub acc: Vec<Vec2>,       // 各节点惯性系加速度 (m/s^2)
    pub mass: Vec<f64>,       // 各节点质量 (kg)
    pub rest_len: Vec<f64>,   // 各段原长 (m)
    pub k: f64,               // 轴向刚度
    pub c: f64,               // 内阻尼
    pub tensions: Vec<f64>,   // 当前各段张力 (N)
    pub hub_thrust: Vec2,     // 主站外推力 (N) - 慢环控制量
    pub tip_thrust: Vec2,     // 末端微调推力 (N) - 快环控制量
}

impl Skyhook {
    pub fn new(cfg: &SkyhookConfig) -> Self {
        let n = cfg.n_segments + 1;
        let seg_len = cfg.total_len / cfg.n_segments as f64;
        let r_orb = R_EARTH + cfg.altitude;
        let v_orb = (MU / r_orb).sqrt();

        let origin = Vec2::new(r_orb, 0.0);
        let mut rel_pos = Vec::with_capacity(n);
        let mut vel = Vec::with_capacity(n);
        let mut mass = Vec::with_capacity(n);

        for i in 0..n {
            let dist = i as f64 * seg_len;
            rel_pos.push(Vec2::new(dist, 0.0));
            vel.push(Vec2::new(0.0, v_orb + cfg.omega * dist));

            let m = if i == 0 {
                cfg.hub_mass
            } else if i == n - 1 {
                cfg.tip_mass
            } else {
                cfg.tether_mass / (cfg.n_segments - 1) as f64
            };
            mass.push(m);
        }

        let mut sim = Self {
            origin,
            rel_pos,
            vel,
            acc: vec![Vec2::default(); n],
            mass,
            rest_len: vec![seg_len; cfg.n_segments],
            k: cfg.stiffness_k,
            c: cfg.damping_c,
            tensions: vec![0.0; cfg.n_segments],
            hub_thrust: Vec2::default(),
            tip_thrust: Vec2::default(),
        };
        sim.compute_accelerations();
        sim
    }

    pub fn compute_accelerations(&mut self) {
        let n = self.rel_pos.len();
        for a in &mut self.acc {
            *a = Vec2::default();
        }

        // 1. 地球中心引力（自动包含重力梯度力矩）
        for i in 0..n {
            let r_global = self.origin.add(self.rel_pos[i]);
            let r_norm = r_global.norm();
            let g_factor = -MU / (r_norm * r_norm * r_norm);
            self.acc[i] = self.acc[i].add(r_global.scale(g_factor));
        }

        // 2. 单边弹簧-阻尼张力（只能拉，不能推）
        for i in 0..(n - 1) {
            let delta_p = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let dist = delta_p.norm();
            let l0 = self.rest_len[i];

            let tension = if dist > l0 && dist > 1e-9 {
                let dir = delta_p.scale(1.0 / dist);
                let delta_v = self.vel[i + 1].sub(self.vel[i]);
                let rel_vel = delta_v.dot(dir);
                (self.k * (dist - l0) + self.c * rel_vel).max(0.0)
            } else {
                0.0
            };

            self.tensions[i] = tension;

            if tension > 0.0 {
                let dir = delta_p.scale(1.0 / dist);
                let force = dir.scale(tension);
                self.acc[i] = self.acc[i].add(force.scale(1.0 / self.mass[i]));
                self.acc[i + 1] = self.acc[i + 1].sub(force.scale(1.0 / self.mass[i + 1]));
            }
        }

        // 3. 外部控制推力
        self.acc[0] = self.acc[0].add(self.hub_thrust.scale(1.0 / self.mass[0]));
        self.acc[n - 1] = self.acc[n - 1].add(self.tip_thrust.scale(1.0 / self.mass[n - 1]));
    }

    /// Velocity Verlet 辛积分 + 浮动原点重定位
    pub fn step(&mut self, dt: f64) {
        let n = self.rel_pos.len();

        // 1. 半步速度更新 & 位置更新
        for i in 0..n {
            self.vel[i] = self.vel[i].add(self.acc[i].scale(0.5 * dt));
            self.rel_pos[i] = self.rel_pos[i].add(self.vel[i].scale(dt));
        }

        // 2. 浮动原点对齐到节点0
        let shift = self.rel_pos[0];
        self.origin = self.origin.add(shift);
        for i in 0..n {
            self.rel_pos[i] = self.rel_pos[i].sub(shift);
        }

        // 3. 计算新加速度 & 完成剩余半步速度更新
        self.compute_accelerations();
        for i in 0..n {
            self.vel[i] = self.vel[i].add(self.acc[i].scale(0.5 * dt));
        }
    }

    /// 模拟末端捕获载荷瞬间的质量和动量冲击
    pub fn capture_payload(&mut self, payload_mass: f64, dv_error: Vec2) {
        let tip = self.mass.len() - 1;
        let old_m = self.mass[tip];
        let new_m = old_m + payload_mass;
        let p_old = self.vel[tip].scale(old_m);
        let p_payload = self.vel[tip].add(dv_error).scale(payload_mass);
        self.vel[tip] = p_old.add(p_payload).scale(1.0 / new_m);
        self.mass[tip] = new_m;
    }

    /// 计算系统质心位置、速度、总机械能与总角动量（用于守恒校验与慢环观测）
    pub fn diagnostics(&self) -> (Vec2, Vec2, f64, f64) {
        let n = self.rel_pos.len();
        let mut total_m = 0.0;
        let mut cm_pos = Vec2::default();
        let mut cm_vel = Vec2::default();
        let mut energy = 0.0;
        let mut ang_mom = 0.0;

        for i in 0..n {
            let r = self.origin.add(self.rel_pos[i]);
            let v = self.vel[i];
            let m = self.mass[i];
            total_m += m;
            cm_pos = cm_pos.add(r.scale(m));
            cm_vel = cm_vel.add(v.scale(m));

            // 动能 + 引力势能
            energy += 0.5 * m * v.dot(v) - MU * m / r.norm();
            ang_mom += m * r.cross(v);
        }

        // 弹性势能
        for i in 0..(n - 1) {
            let d = self.rel_pos[i + 1].sub(self.rel_pos[i]).norm();
            let l0 = self.rest_len[i];
            if d > l0 {
                energy += 0.5 * self.k * (d - l0) * (d - l0);
            }
        }

        (cm_pos.scale(1.0 / total_m), cm_vel.scale(1.0 / total_m), energy, ang_mom)
    }

    pub fn has_slack(&self) -> bool {
        self.tensions.iter().any(|&t| t <= 1e-3)
    }
}
