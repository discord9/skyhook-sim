//! 三维矢量表示下的集中质量珠簧模型 (Lumped-Mass Bead-Spring Model)
//!
//! Phase A（RFC-0002 §3）只做 `Vec2 -> Vec3` 的类型迁移：物理仍是平面问题，z 恒为
//! +0.0，没有任何面外力/面外耦合。特性：
//! - 浮动原点 (Floating Origin) 避免 f64 大数吃小数
//! - Velocity Verlet 辛积分，保证长期轨道能量与角动量守恒
//! - 单边张力约束 (T >= 0)，真实复现松弛 (Slack) 与鞭抽冲击 (Snap Load)

pub const MU: f64 = 3.986004418e14; // 地球引力常数 (m^3/s^2)
pub const R_EARTH: f64 = 6.371e6;   // 地球半径 (m)

/// 三维矢量：平面场景里 z 恒为 +0.0（`Vec3::xy` 构造），因此 x/y 走的是与 2D 版
/// 逐位相同的浮点运算序列。
#[derive(Clone, Copy, Debug, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    /// 平面（轨道面内）矢量的便捷构造：z = 0.0
    pub const fn xy(x: f64, y: f64) -> Self {
        Self { x, y, z: 0.0 }
    }
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// 矢量叉积（RFC-0002 Phase A：平面标量 -> 3D 矢量）
    pub fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }
}

// ============================================================================================
// RFC-0002 §3 Phase C：地磁偶极子 + 电动力系绳
// --------------------------------------------------------------------------------------------
// 磁场是**理想偶极子**，`m̂` 在积分（惯性）坐标系里写死 —— 它属于磁场，不随着系绳转。
// （把 m̂ 焊在系绳上等于让磁场跟着系绳转，力的大小不变但方向被偷偷改写，能量账会崩。）
// ============================================================================================

/// μ0/4π (T·m/A)
pub const MU0_4PI: f64 = 1.0e-7;
/// 地球偶极矩 (A·m²)
pub const EARTH_DIPOLE_MOMENT: f64 = 7.79e22;
/// 偶极轴单位矢量 `m̂`（固定在惯性系，默认 = ẑ：赤道面轨道里 B 沿 −ẑ）
pub const DIPOLE_AXIS: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// 理想偶极子磁场 `B(r) = (μ0 m / 4π r³) [3 (m̂·r̂) r̂ − m̂]`，`r` 是**惯性系**中的地心位置。
///
/// 赤道面（`m̂·r̂ = 0`）上退化为 `B = −(μ0 m/4π r³) ẑ`：r = 6.9e6 m 时 |B| ≈ 2.37e-5 T。
pub fn dipole_field(r: Vec3) -> Vec3 {
    let rn = r.norm();
    if !(rn >= 1.0) {
        // 地心处偶极子场发散（模型本身在那里就不成立）；退化点返回 0，避免 NaN 传播
        return Vec3::default();
    }
    let rhat = r.scale(1.0 / rn);
    rhat.scale(3.0 * DIPOLE_AXIS.dot(rhat))
        .sub(DIPOLE_AXIS)
        .scale(MU0_4PI * EARTH_DIPOLE_MOMENT / (rn * rn * rn))
}

/// 电动力（洛伦兹）载荷：通电系绳在磁场里受到的安培力。
///
/// `current = 0.0` 与"没有这个力"逐位等价：`compute_accelerations` 里整段跳过，
/// 不会给加速度加任何零项（`None` 路径因此逐位不变，见 Phase A 的 5 条不变量）。
#[derive(Clone, Copy, Debug, Default)]
pub struct Lorentz {
    /// 沿系绳方向（hub -> tip 为正）的电流 (A)，可正可负
    pub current: f64,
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

#[derive(Clone)]
pub struct Skyhook {
    pub origin: Vec3,         // 浮动原点（节点0的地心惯性坐标）
    pub rel_pos: Vec<Vec3>,   // 各节点相对原点的局部坐标 (m)
    pub vel: Vec<Vec3>,       // 各节点惯性系速度 (m/s)
    pub acc: Vec<Vec3>,       // 各节点惯性系加速度 (m/s^2)
    pub mass: Vec<f64>,       // 各节点质量 (kg)
    pub rest_len: Vec<f64>,   // 各段原长 (m)
    pub k: f64,               // 轴向刚度
    pub c: f64,               // 内阻尼
    pub tensions: Vec<f64>,   // 当前各段张力 (N)
    pub t_nominal: f64,       // 平衡态标称主站张力 (N) - 松弛判据与控制参考
    pub hub_thrust: Vec3,     // 主站外推力 (N) - 慢环控制量
    pub tip_thrust: Vec3,     // 末端微调推力 (N) - 快环控制量
    pub lorentz: Option<Lorentz>, // 电动力载荷（RFC-0002 §3 Phase C）；None = 无磁场、无电流
}

impl Skyhook {
    /// 构造重力 + 离心自洽的预张紧平衡态（初始条件）。
    ///
    /// 旧版把每段都放在原长（零预张力），并让所有节点做绕**主站**的刚体转动
    /// （`v_orb + omega * dist`）。质心因此多出 311 m/s 的速度（变成椭圆轨道），
    /// 系绳也被激发起全振幅的轴向呼吸模态（主站张力 0 -> 455 kN，周期约 13 s，
    /// 顶部段松弛），捕获冲击完全淹没在这个振荡里。
    ///
    /// 现在改为真正的平衡态：质心在圆轨道上、整体绕**质心**以 omega 刚体转动；
    /// 沿系绳用离散动量平衡（重力 - 质心重力 - 离心）逐段累加出张力剖面 T[i]，
    /// 再反解预拉伸量 `rest_len[i] = seg - T[i] / k`。这样 t=0 时刻各节点残余
    /// 加速度只剩离散化的高阶小量，捕获冲击才是唯一的激励源。
    pub fn new(cfg: &SkyhookConfig) -> Self {
        let n = cfg.n_segments + 1;
        let seg_len = cfg.total_len / cfg.n_segments as f64;
        let r_hub = R_EARTH + cfg.altitude;

        // 1. 质量分布（与旧版完全一致）
        let mut mass = Vec::with_capacity(n);
        for i in 0..n {
            mass.push(if i == 0 {
                cfg.hub_mass
            } else if i == n - 1 {
                cfg.tip_mass
            } else {
                cfg.tether_mass / (cfg.n_segments - 1) as f64
            });
        }
        let m_tot: f64 = mass.iter().sum();

        // 2. 质心相对主站的偏移 a（默认配置 = 20.0 km），质心走圆轨道
        let a = (0..n)
            .map(|i| mass[i] * (i as f64 * seg_len))
            .sum::<f64>()
            / m_tot;
        let r_cm = r_hub + a;
        let v_cm = (MU / r_cm).sqrt();
        let g_cm = MU / (r_cm * r_cm);

        let origin = Vec3::xy(r_hub, 0.0);
        let mut rel_pos = Vec::with_capacity(n);
        let mut vel = Vec::with_capacity(n);
        let mut tension_profile = Vec::with_capacity(cfg.n_segments);

        // 3. 从主站向上的张力剖面累加：T_-1 = 0（主站以上没有东西）
        let mut t_prev = 0.0;
        for i in 0..n {
            let s = i as f64 * seg_len; // 沿系绳到主站的距离
            rel_pos.push(Vec3::xy(s, 0.0));
            // 绕质心的刚体转动 + 质心的圆轨道速度
            vel.push(Vec3::xy(0.0, v_cm + cfg.omega * (s - a)));

            let r_i = r_hub + s;
            let g_i = MU / (r_i * r_i);
            let t_next = t_prev
                + mass[i] * (g_i - g_cm - cfg.omega * cfg.omega * (s - a));
            if i < cfg.n_segments {
                tension_profile.push(t_next);
            }
            t_prev = t_next;
        }
        // 末端之外必须没有残余：这是整个构造的自洽性校验
        debug_assert!(
            t_prev.abs() < 100.0,
            "张力剖面积分末尾残差 {} N，平衡态构造不自洽",
            t_prev
        );

        // 4. 由预张力反解各段原长（只能预拉伸，不能预压缩）
        let rest_len: Vec<f64> = tension_profile
            .iter()
            .map(|&t| (seg_len - t / cfg.stiffness_k).max(0.0))
            .collect();
        let t_nominal = tension_profile[0];

        let mut sim = Self {
            origin,
            rel_pos,
            vel,
            acc: vec![Vec3::default(); n],
            mass,
            rest_len,
            k: cfg.stiffness_k,
            c: cfg.damping_c,
            tensions: vec![0.0; cfg.n_segments],
            t_nominal,
            hub_thrust: Vec3::default(),
            tip_thrust: Vec3::default(),
            lorentz: None, // 默认没有电动力：既有场景的加速度序列逐位不变
        };
        sim.compute_accelerations();
        sim
    }

    pub fn compute_accelerations(&mut self) {
        let n = self.rel_pos.len();
        for a in &mut self.acc {
            *a = Vec3::default();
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

        // 4. 电动力（RFC-0002 §3 Phase C）：逐段 `dF = I (dl × B)`，B 在该段**中点**取值，
        //    力**各半分给两端** —— 这样总力与总力矩都等于沿系绳的分布载荷。
        //    段序 i = 0..n-2，每段只累加一次（不存在重复计力）。
        //    `None` 或 `current == 0.0` 时整段跳过：别的项一个浮点运算都不碰。
        if let Some(l) = self.lorentz {
            if l.current != 0.0 && n >= 2 {
                for i in 0..(n - 1) {
                    let dl = self.rel_pos[i + 1].sub(self.rel_pos[i]);
                    let mid = self
                        .origin
                        .add(self.rel_pos[i].add(self.rel_pos[i + 1]).scale(0.5));
                    // 半段的力：0.5 · I · (dl × B)
                    let df = dl.cross(dipole_field(mid)).scale(0.5 * l.current);
                    self.acc[i] = self.acc[i].add(df.scale(1.0 / self.mass[i]));
                    self.acc[i + 1] = self.acc[i + 1].add(df.scale(1.0 / self.mass[i + 1]));
                }
            }
        }
    }

    /// 内部阻尼耗散的功率 (W)：`Σ c·(Δv·d̂)²`，只统计拉紧（未被 `max(0)` 钳掉）的段。
    ///
    /// `diagnostics()` 的总机械能里**没有**这一项：它是本模型唯一非保守的内力项。
    /// 因此严格说能量账是 `E(t) − E(0) = ∫ΣF_L·v dt − ∫P_damp dt`（c = 200 N·s/m，
    /// 量级只有洛伦兹功的 1e-5，但确实存在）。
    pub fn damping_power(&self) -> f64 {
        let n = self.rel_pos.len();
        let mut p = 0.0;
        for i in 0..(n - 1) {
            let delta_p = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let dist = delta_p.norm();
            let l0 = self.rest_len[i];
            if dist > l0 && dist > 1e-9 {
                let dir = delta_p.scale(1.0 / dist);
                let rel_vel = self.vel[i + 1].sub(self.vel[i]).dot(dir);
                // 与 compute_accelerations 的 (k·Δl + c·ṡ).max(0) 一致：钳到 0 的段没有力，也不耗散
                if self.k * (dist - l0) + self.c * rel_vel > 0.0 {
                    p += self.c * rel_vel * rel_vel;
                }
            }
        }
        p
    }

    /// 逐节点的洛伦兹力 (N)：`dF = I (dl × B)` 在段中点求值，各半分给两端。
    ///
    /// 能量账必须用**这个**（对节点求和），不能用质心近似：力对系绳自转做的功是真实功。
    /// `None` / 零电流时全零。
    pub fn lorentz_forces(&self) -> Vec<Vec3> {
        let n = self.rel_pos.len();
        let mut f = vec![Vec3::default(); n];
        let l = match self.lorentz {
            Some(l) if l.current != 0.0 && n >= 2 => l,
            _ => return f,
        };
        for i in 0..(n - 1) {
            let dl = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let mid = self
                .origin
                .add(self.rel_pos[i].add(self.rel_pos[i + 1]).scale(0.5));
            let df = dl.cross(dipole_field(mid)).scale(0.5 * l.current);
            f[i] = f[i].add(df);
            f[i + 1] = f[i + 1].add(df);
        }
        f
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
    pub fn capture_payload(&mut self, payload_mass: f64, dv_error: Vec3) {
        let tip = self.mass.len() - 1;
        let old_m = self.mass[tip];
        let new_m = old_m + payload_mass;
        let p_old = self.vel[tip].scale(old_m);
        let p_payload = self.vel[tip].add(dv_error).scale(payload_mass);
        self.vel[tip] = p_old.add(p_payload).scale(1.0 / new_m);
        self.mass[tip] = new_m;
    }

    /// tip-up 相位判据：主站->末端的单位向量 与 地心->主站的单位向量 的夹角余弦。
    /// +1 = 末端正指背离地球（tip-up 抛载窗口），-1 = 末端指向地球（捕获窗口）。
    pub fn tip_radial_alignment(&self) -> f64 {
        let tip = self.rel_pos.len() - 1;
        let d = self.rel_pos[tip].sub(self.rel_pos[0]);
        let r = self.origin;
        let (dn, rn) = (d.norm(), r.norm());
        if dn < 1e-9 || rn < 1e-9 { 0.0 } else { d.dot(r) / (dn * rn) }
    }

    /// tip-up 抛载：载荷带着 `v_tip + dv_error` 离开 —— `capture_payload` 的动量镜像。
    ///
    /// `dv_error` 是分离瞬间载荷相对末端的速度差（3D：现实里的抛载不会是理想对称的，
    /// 法向/切向都会留残差）。动量守恒：
    ///
    /// ```text
    /// m_tip·v_tip = m_rem·v_new + m_p·(v_tip + dv)
    ///   ⇒  v_new = v_tip − (m_p / m_rem)·dv
    /// ```
    ///
    /// 其中 `m_rem = max(m_tip − m_p, 1 kg)`（与旧版同样的 1 kg 下限）。这与捕获侧完全对称：
    /// 捕获是 `v_new = (m_tip·v_tip + m_p·(v_tip + dv)) / (m_tip + m_p)`，抛载则因为质量转移
    /// 方向相反，剩下的系绳被**反向**推一下，量级 `(m_p/m_rem)·|dv|`。
    ///
    /// `dv_error = 0` 时 `v_new = v_tip − 0 = v_tip`，逐位等于旧行为（剩下的系绳速度连续、
    /// 只少掉这部分质量）；单边约束下卸载波仍会向上游传播，末端张力阶跃下跌。
    pub fn release_payload(&mut self, payload_mass: f64, dv_error: Vec3) {
        let tip = self.mass.len() - 1;
        let m_rem = (self.mass[tip] - payload_mass).max(1.0);
        self.vel[tip] = self.vel[tip].sub(dv_error.scale(payload_mass / m_rem));
        self.mass[tip] = m_rem;
    }

    /// 计算系统质心位置、速度、总机械能与总角动量（用于守恒校验与慢环观测）。
    ///
    /// 第 4 个返回值是**角动量矢量** `Σ m r × v`（RFC-0002 Phase A：平面标量 -> 矢量）；
    /// 平面场景下它就是 `(0, 0, h)`，取 `.z` 即旧版的标量角动量。
    pub fn diagnostics(&self) -> (Vec3, Vec3, f64, Vec3) {
        let n = self.rel_pos.len();
        let mut total_m = 0.0;
        let mut cm_pos = Vec3::default();
        let mut cm_vel = Vec3::default();
        let mut energy = 0.0;
        let mut ang_mom = Vec3::default();

        for i in 0..n {
            let r = self.origin.add(self.rel_pos[i]);
            let v = self.vel[i];
            let m = self.mass[i];
            total_m += m;
            cm_pos = cm_pos.add(r.scale(m));
            cm_vel = cm_vel.add(v.scale(m));

            // 动能 + 引力势能
            energy += 0.5 * m * v.dot(v) - MU * m / r.norm();
            ang_mom = ang_mom.add(r.cross(v).scale(m));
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
        // 低于标称张力 1% 即视为松弛（旧的 1e-3 N 绝对阈值永远不会触发）
        self.tensions.iter().any(|&t| t < 0.01 * self.t_nominal)
    }
}
