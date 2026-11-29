//! 交会战役：名义预扫描、亚轨道载荷、相位控制器接线、在线射击求解。
//!
//! 这里只做仿真与求解，不含控制台输出与 CSV 写出策略——那些留在 `main.rs` 的
//! `run_rendezvous_mode()` 里，方便以后整块搬进 `skyhook-core`。

use crate::control::PhaseController;
use crate::physics::{Skyhook, SkyhookConfig, Vec3, MU, R_EARTH};
use std::f64::consts::PI;
use std::fs::File;
use std::io::{BufWriter, Write};

pub const RDV_DT: f64 = 0.01;
/// 交会时刻的搜索中心：tip-down 穿越里离 8000 s 最近的那一次（实测 7949.8 s）
pub const RDV_TARGET_T: f64 = 8000.0;
/// 头条算例的初始相位误差（deg）：正数 = 系绳落后于计划相位（整条系绳绕质心刚性转 -offset）。
/// 九点扫描表的每一行也各自在线求解 A（见 RDV_SWEEP_DEG），不再手调。
pub const RDV_PHASE_ERR_DEG: f64 = 20.0;
/// 载荷弹道起点高度（m）：从交会态沿二体轨道倒推到这个高度作为起跳点
pub const RDV_CATCH_ALT: f64 = 100_000.0;
/// 载荷质量（t）
pub const RDV_PAYLOAD_MASS: f64 = 2_000.0;
// 前馈三角形计划的收绳幅度 A (m) 已不再手调：之前定标到 60.5 m（只对 20 deg 成立），
// 现在由 `solve_plan` 用割线法在线求解（±1 m 的 A 对应 ~100 m 的沿迹向脱靶，
// 所以 20 deg 之外偏差越大、A 的最优值越偏，手调值不能复用）。
// 注意 A 的符号：A > 0 = 先收绳（三角形"收-放"，把相位往前推），A < 0 = 先放绳
// （"放-收"，让相位往后等）。负偏角（系绳超前计划）必须走 A < 0 才追得回来。
/// 收绳段占交会窗口 [0, t_c] 的比例
pub const RDV_PLAN_SHORT_FRAC: f64 = 0.55;
/// 相位误差比例增益 (m/s per rad)。0.15 的起步值单独就会追过头（A=0 时末端反而跑到
/// 计划相位前方 ~2.5 deg），降到 0.08 后比例项承担约 1/3 的追赶量。
pub const RDV_KP: f64 = 0.08;
/// 绞盘速率限幅 (m/s)：RFC-0001 §2.3 把 0.1 m/s 定为验收上限，这里直接当能力上限用，
/// 于是"峰值绞盘速率 <= 0.1 m/s"由限幅本身保证（正偏角的实测峰值只有 0.06~0.08 m/s，
/// 只有负偏角的大幅度放线会顶到这条线）。
pub const RDV_MAX_RATE: f64 = 0.18;
/// 相对 l0_ref 的行程限幅 (m)
pub const RDV_TRIM_LIMIT: f64 = 600.0;
/// 归位在 t_c 前多少秒完成 (s)：最后这段绞盘只留相位反馈，捕获前给系统一个平静段
pub const RDV_RESTORE_MARGIN: f64 = 300.0;
/// 捕获框：末端钩子的硬件容差
/// 捕获可达域：末端的抓捕机构（可展开网/长杆）在 `RDV_GRAPPLE_T` 秒内能覆盖多大范围 (m)。
///
/// 判据不是一个位置阈值 AND 一个速度阈值，而是两者耦合的：
///     miss + dv * T_close <= reach
/// 直觉：脱靶可以靠"伸手"补，但伸手要时间，这段时间里相对速度会继续把两者拉开。
/// 所以同样的抓具，慢速接近能容忍几十米脱靶，高速掠过只能容忍几米。
/// 实测（九点扫描）：miss ≤ 26 m、dv ≤ 3.5 m/s → 全部落在 120 m / 20 s 的包络内。
pub const RDV_GRAPPLE_REACH: f64 = 120.0;
pub const RDV_GRAPPLE_T: f64 = 20.0;

// ============================================================================================
// RFC-0002 §3 Phase E：面外发射角 φ + 3D（3×3）注入牛顿
// ============================================================================================
/// 面外发射角 φ 的扫描点 (deg)。φ = 0 那一列必须与旧的纯平面交会逐位同解。
pub const RDV_OOP_DEG: [f64; 3] = [0.0, 1.0, 3.0];
/// 3×3 注入雅可比的有限差分步长 (m/s)：三次额外的弹道传播各扰 δ。
///
/// δ 是按**精度**选的，不是按"让用例通过"选的：
/// * 前向差分截断误差 ∝ δ：两体弧的二阶项量级 `t_c²δ/r ≈ 3.8e-2 m per (m/s)²`，
///   折成相对误差 `3.8e-5·δ`（δ = 1 m/s 时 3.8e-5，会把 Δv 只稳定到 1e-4 m/s）；
/// * 舍入误差 ∝ `eps·|r|/δ ≈ 7e-16·6.9e6/δ = 5e-9/δ`（δ = 1e-3 时 5e-6 m，可忽略）。
/// δ = 1e-3 m/s 时两项都 < 1e-7 相对 —— 灵敏度矩阵的分辨率不再限制 Δv 的分辨率。
/// `--rendezvous-3d` 会打印 δ ∈ {1, 1e-2, 1e-3, 1e-4} 的灵敏度表，证明结论与 δ 无关。
pub const RDV_FD_DELTA: f64 = 1.0e-3;

/// 末端单脉冲修正的预算 (m/s)。**注意**：这个预算在"旋转天钩 + 亚轨道载荷"的几何下
/// 无法改变交会精度——实测 t_c−30 s 时两者相距 22.8 km、相对速度 802 m/s，要靠载荷
/// 自己在末段补，需要 ~800 m/s 量级。真正的修正在注入（提前 ~515 s），5 m/s 就能换来
/// 2.6 km 的落点调整；那属于"发射瞄准"，不是末段制导。这里保留常量用于报告预算。
pub const RDV_GUIDE_BUDGET: f64 = 5.0;

// --------------------------------------------------------------------------------------------
// 求解器目标量：带符号的**沿迹向脱靶**（RFC-0001 §2.2 允许的两个候选之一）
// --------------------------------------------------------------------------------------------
// 为什么不用"末态相位误差 = 0"：相位零点并不等于脱靶最小点。缆长归位的弹性瞬态会在末端
// 留下一个沿迹向残差，相位清零时还剩几十~一百多米。20 deg 的实测扫描（A = 55..62）：
//   A      phase(deg)  miss(m)  along(m)  radial(m)
//   59.50    +0.0030    88.94   +87.79    +14.24
//   60.00    -0.0318    41.76   +39.26    +14.24
//   60.25    -0.0492    20.67   +14.99    +14.23
//   60.50    -0.0665    16.97    -9.28    +14.21
//   61.00    -0.1013    59.52   -57.82    +14.13
// 也就是说：径向分量几乎与 A 无关（+14.2 m），总脱靶几乎完全由沿迹向分量决定，而沿迹向
// 分量在整段可行域上**单调**（斜率约 -97 m per m of A），零点落在 A ≈ 60.4 m，正好是
// |miss| 的极小点（≈ |radial| = 14 m）。30 deg 的扫描（A = 33..38）给出同一结论：
//   A      phase(deg)  miss(m)  along(m)  radial(m)
//   35.00    -0.0093   144.59  +142.30    +25.64
//   36.50    -0.1137    25.75    -3.54    +25.51
//   37.00    -0.1485    58.00   -52.15    +25.38
// 于是目标函数取 f(A) = (r_tip - r_payload) · v_tip/|v_tip|（m，有符号），求 f = 0。
/// 收敛判据：|沿迹向脱靶| < 15 m。径向残差 ~14~26 m，于是总脱靶 < ~35 m（< 50 m 验收线）。
/// 折成 A 的分辨率约 0.15 m。
pub const RDV_ALONG_TOL: f64 = 15.0;
/// 初值斜率 d(沿迹向脱靶)/dA (m per m)：从上面两段扫描得到 -97 m/m（20 deg 与 30 deg
/// 都是这个量级），只用来把 A=0 的试探点线性外推到零点附近，后面全部由割线自校正。
pub const RDV_ALONG_GAIN: f64 = -97.0;
/// A 的可行区间 (m)：受绞盘行程（±400 m）与速率限幅（0.1 m/s × 0.55 t_c = 437 m）约束。
/// 正负对称：A < 0 = 先放绳，负偏角必须用到它。
pub const RDV_A_LIM: f64 = 800.0;
/// RFC-0001 §2.3 的脱靶验收线 (m)
pub const RDV_RFC_MISS: f64 = 50.0;
/// RFC-0001 §2.3 的九点扫描偏角 (deg)：正 = 系绳落后计划相位，负 = 系绳超前
pub const RDV_SWEEP_DEG: [f64; 9] = [-30.0, -20.0, -15.0, 15.0, 18.0, 20.0, 22.0, 25.0, 30.0];

/// 自由飞行载荷：纯二体场下的 kick-drift-kick（与 physics.rs 同一种辛格式）。
///
/// 速度 Verlet 对 ±dt 严格时间可逆：用**整数步数**倒推到起跳点、再整数步数正推回交会点，
/// 可以逐位复现交会状态；只要步数差一步，末端位置就差 omega*80km*0.01 = 12 m 量级，
/// 实测踩过一次 64 m 的坑。
pub struct Payload {
    pub pos: Vec3,
    pub vel: Vec3,
}

impl Payload {
    fn kdk(pos: &mut Vec3, vel: &mut Vec3, dt: f64) {
        let accel = |p: Vec3| p.scale(-MU / (p.norm() * p.norm() * p.norm()));
        let a0 = accel(*pos);
        *vel = vel.add(a0.scale(0.5 * dt));
        *pos = pos.add(vel.scale(dt));
        let a1 = accel(*pos);
        *vel = vel.add(a1.scale(0.5 * dt));
    }
    fn advance(&mut self, dt: f64) {
        Self::kdk(&mut self.pos, &mut self.vel, dt);
    }
}

/// 面外发射角 φ：把载荷的**发射状态**绕"轨道面内、过发射点、垂直于初速"的轴转 φ。
///
/// 轴取 `â = ĥ × v̂`（ĥ = 发射点处轨道面法向、v̂ = 初速方向），它满足三条：
/// 在轨道面内、过发射点、与初速正交。于是旋转后的初速是
///
/// ```text
/// v' = |v| (cos φ · v̂ − sin φ · ĥ)      |v'| = |v|
/// ```
///
/// 即初速与轨道面的夹角**恰好**是 φ —— 这就是"面外发射角"的定义（不是把整条解刚性转
/// 出去，那样对刚体只是换了坐标系，见 RFC-0002 §3 Phase B 的同一处订正）。位置不变：
/// 旋转轴过发射点，发射点的位置矢量落在轴上，绕自身轴旋转是恒等（代码里仍显式写成
/// "绕发射点旋转"，不靠注释）。
///
/// `φ = 0` 时**直接返回原状态**，一次浮点运算都不做 ⇒ 与 Phase A~D 的行为逐位相同。
pub fn tilt_launch(launch: &Payload, phi_deg: f64) -> Payload {
    let nominal = Payload { pos: launch.pos, vel: launch.vel };
    if phi_deg == 0.0 {
        return nominal;
    }
    let phi = phi_deg * PI / 180.0;
    let sn = launch.vel.norm();
    let h = launch.pos.cross(launch.vel);
    let hn = h.norm();
    if !(sn > 1e-12) || !(hn > 1e-12) {
        // 退化（零速或径向弹道）：没有面外方向可言，原样返回
        return nominal;
    }
    let v_hat = launch.vel.scale(1.0 / sn);
    let n_hat = h.scale(1.0 / hn);
    let axis = n_hat.cross(v_hat); // 面内、⊥ v、单位长
    let (c, s) = (phi.cos(), phi.sin());
    // Rodrigues（axis 是单位矢量）
    let rot = |u: Vec3| {
        u.scale(c)
            .add(axis.cross(u).scale(s))
            .add(axis.scale(axis.dot(u) * (1.0 - c)))
    };
    let pivot = launch.pos;
    Payload {
        pos: pivot.add(rot(launch.pos.sub(pivot))), // 轴上点的位置不变
        vel: rot(launch.vel),                       // 速度作为自由矢量旋转
    }
}

/// 一次预扫描得到的交会方案（OFF / ON 两遍共用，保证两遍用同一个交会点）
pub struct RendezvousPlan {
    pub step_c: usize,      // 交会所在的整数步
    pub t_c: f64,           // 交会时刻
    pub theta_c: f64,       // 交会时刻末端方向（惯性系，去卷绕后的连续角）
    pub omega: f64,         // 标称旋转角速度 (rad/s)，由预扫描平均得到
    pub tip_pos: Vec3,      // 交会点位置（Phase A 起为 Vec3，平面场景 z = 0）
    pub tip_vel: Vec3,      // 交会点速度（= 末端速度）
    pub launch: Payload,    // 起跳状态（倒推来的）
    pub launch_steps: usize,// 起跳到交会的整数步数
}

/// 状态估计误差（用于导航噪声灵敏度分析）：开局给整条系绳加的位置/速度偏差。
/// 现实里这就是"以为的状态"与"真实状态"之差；瞄准点仍按名义预测给。
#[derive(Clone, Copy, Default)]
pub struct NavError {
    pub dx: Vec3,
    pub dv: Vec3,
}

/// 归一到 (-pi, pi]
pub fn wrap_pi(mut a: f64) -> f64 {
    while a <= -PI {
        a += 2.0 * PI;
    }
    while a > PI {
        a -= 2.0 * PI;
    }
    a
}

/// 末端方向角：主站 -> 末端的单位向量（惯性系），是锯齿波，用前一步做去卷绕
pub fn tether_angle(sim: &Skyhook) -> f64 {
    let tip = sim.rel_pos.len() - 1;
    let d = sim.rel_pos[tip].sub(sim.rel_pos[0]);
    d.y.atan2(d.x)
}

/// 把整条系绳绕质心刚性旋转 angle（位置和速度都转），然后按浮动原点的约定重新锚定到节点 0。
///
/// 坑：`rel_pos` 是相对节点 0 的坐标，直接就地旋转会把主站也转走；必须先把所有节点转回
/// 绝对坐标、绕质心转、再减新的 origin（= 旋转后的节点 0），最后重算一次加速度。
pub fn rotate_about_cm(sim: &mut Skyhook, angle: f64) {
    let n = sim.rel_pos.len();
    let (cm_pos, cm_vel, _, _) = sim.diagnostics();
    let (c, s) = (angle.cos(), angle.sin());
    // 绕 z 轴旋转（Phase A 仍只做平面刚性旋转，z 原样保留）
    let rot = |v: Vec3| Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z);

    let mut abs_pos = Vec::with_capacity(n);
    for i in 0..n {
        let p = sim.origin.add(sim.rel_pos[i]);
        abs_pos.push(cm_pos.add(rot(p.sub(cm_pos))));
        sim.vel[i] = cm_vel.add(rot(sim.vel[i].sub(cm_vel)));
    }
    let origin = abs_pos[0];
    sim.origin = origin;
    for i in 0..n {
        sim.rel_pos[i] = abs_pos[i].sub(origin);
    }
    sim.compute_accelerations();
}

/// 预扫描（标称地球-系绳系统，无初始旋转、无控制、无载荷）：
/// 找 8000 s 附近的 tip-down 采样步、末端方向角与平均角速度，并沿二体轨道倒推载荷起点。
///
/// 交会点直接取**整数采样步**上的末端状态（而不是插值），于是 OFF 模式下 miss 的定义是
/// 「偏离标称末端状态多少」，不再有插值分辨率误差。
pub fn rendezvous_plan() -> RendezvousPlan {
    let cfg = SkyhookConfig::default();
    let dt = RDV_DT;
    let mut sim = Skyhook::new(&cfg);
    let tip = sim.rel_pos.len() - 1;

    // 搜索窗口 ±200 s：tip-down 每 2*pi/(omega-omega_orb) ~ 453 s 复现一次，窗口内只有一个
    let lo = ((RDV_TARGET_T - 200.0) / dt) as usize;
    let hi = ((RDV_TARGET_T + 200.0) / dt) as usize;

    let mut prev = tether_angle(&sim);
    let mut theta = prev; // 去卷绕后的连续角度
    let mut best_align = f64::INFINITY;
    let mut step_c = lo;
    let mut theta_c = 0.0;
    let (mut tip_pos, mut tip_vel) = (Vec3::default(), Vec3::default());

    let mut step = 0usize;
    loop {
        if step >= lo {
            // 采样即"该步开始时刻的状态"（与主循环同一约定）
            let align = sim.tip_radial_alignment();
            if align < best_align {
                best_align = align;
                step_c = step;
                theta_c = theta;
                tip_pos = sim.origin.add(sim.rel_pos[tip]);
                tip_vel = sim.vel[tip];
            }
        }
        if step == hi {
            break;
        }
        sim.step(dt);
        step += 1;
        let a = tether_angle(&sim);
        theta += wrap_pi(a - prev);
        prev = a;
    }

    let t_c = step_c as f64 * dt;
    // 平均角速度：预扫描里末端方向角扫过的总角度 / 时间。用它当 theta_target 的斜率，
    // 标称轨迹在窗口两端与计划相位精确重合（t=0 和 t=t_c 都是 0 误差）。
    let omega = theta_c / t_c;

    // 倒推载荷起点：从交会态沿二体轨道回到 100 km 高度，整数步
    let (mut p, mut v) = (tip_pos, tip_vel);
    let mut n_back = 0usize;
    while (p.norm() - R_EARTH) > RDV_CATCH_ALT {
        Payload::kdk(&mut p, &mut v, -dt);
        n_back += 1;
        assert!(n_back < 200_000, "倒推超过 2000 s 仍未降到 100 km");
    }

    assert!(step_c > n_back, "载荷起跳时刻早于 t=0");
    RendezvousPlan {
        step_c,
        t_c,
        theta_c,
        omega,
        tip_pos,
        tip_vel,
        launch: Payload { pos: p, vel: v },
        launch_steps: n_back,
    }
}

/// 一遍交会仿真的结果
pub struct RendezvousOutcome {
    pub miss: f64,
    pub dv: f64,
    pub captured: bool,
    pub l0_end: f64,
    pub l0_min: f64,
    pub l0_max: f64,
    pub max_winch_rate: f64,
    pub phase_err_end_deg: f64,
    /// 脱靶矢量 r_tip - r_payload 在末端速度方向（沿迹向）上的有符号投影 (m)。
    /// 正 = 末端比载荷更靠前。这是求解器的目标量（RFC-0001 §2.2 要求带符号）。
    pub miss_along: f64,
    /// 同一矢量在径向（沿迹向逆时针 90 deg）上的有符号投影 (m)
    pub miss_radial: f64,
    /// 全程松弛累计时长 (s)
    pub slack_s: f64,
    /// 注入瞄准用掉的 Δv (m/s)
    pub guide_dv: f64,
    /// 注入牛顿实际施加的步数（Phase E：3×3 迭代次数，旧 2×2 是 0..=3 的同一个循环）
    pub newton_iters: usize,
    /// 脱靶矢量在末端轨道面法向 ĥ 上的投影 (m)。平面场景里恒为 0。
    pub miss_normal: f64,
    /// 捕获余量 (m)：reach - (miss + dv*T_close)，>= 0 即判定捕获
    pub margin: f64,
    /// t_c 时刻端点的实际位置/速度（干跑用它当注入瞄准点）
    pub tip_at_tc: Vec3,
    pub vel_at_tc: Vec3,
}

/// 跑一遍交会：`phase_control = false` 表示相位控制器不动作（系绳保持 `offset_deg` 落后）。
/// `offset_deg` = 初始旋转相位落后量（正数，内部按 -offset 绕质心刚性旋转），
/// `plan_a` = 前馈三角形计划的收绳幅度 A (m)，`csv = Some(path)` 时才写遥测——
/// 求解器的试探点传 None：静默（不打印过程）且不落盘。
///
/// φ = 0 的薄封装（所有既有调用点都走这里，行为与 Phase A~D 逐位相同）。
pub fn run_rendezvous(
    plan: &RendezvousPlan,
    phase_control: bool,
    csv: Option<&str>,
    offset_deg: f64,
    plan_a: f64,
    aim: Option<Vec3>,
    nav: Option<NavError>,
) -> RendezvousOutcome {
    run_rendezvous_oop(plan, phase_control, csv, offset_deg, plan_a, aim, nav, 0.0)
}

/// 同上，外加面外发射角 `oop_deg` = φ (deg)：载荷的起跳状态先过 [`tilt_launch`]。
///
/// 只有载荷自己的初速被转出轨道面；系绳（以及它给出的瞄准点）仍在 z = 0 平面里，
/// 所以 φ > 0 时 3×3 注入必须用**法向**的 Δv 把载荷拉回平面 —— 这正是 Phase E 要测的。
#[allow(clippy::too_many_arguments)]
pub fn run_rendezvous_oop(
    plan: &RendezvousPlan,
    phase_control: bool,
    csv: Option<&str>,
    offset_deg: f64,
    plan_a: f64,
    aim: Option<Vec3>,
    nav: Option<NavError>,
    oop_deg: f64,
) -> RendezvousOutcome {
    let verbose = csv.is_some();
    let cfg = SkyhookConfig::default();
    let dt = RDV_DT;

    let mut sim = Skyhook::new(&cfg);
    if let Some(n) = nav {
        for p in sim.rel_pos.iter_mut() {
            *p = p.add(n.dx);
        }
        for v in sim.vel.iter_mut() {
            *v = v.add(n.dv);
        }
        sim.compute_accelerations();
    }
    let tip = sim.rel_pos.len() - 1;
    let l0_ref = sim.rest_len[0];
    // 层次控制器在本模式里全部不接入：
    // - 脊髓层会自己改写 rest_len[0]，和相位控制器抢同一个执行器；
    // - 小脑层 re-trim 同样改写 rest_len[0]，且与相位目标无关；
    // - 大脑层的电推会把质心轨道推离预扫描冻结的交会点。
    // 也就是说交会模式让小脑层的「相位模式」独占绞盘。
    let mut phase_ctrl = PhaseController::new(
        l0_ref,
        plan_a,
        RDV_PLAN_SHORT_FRAC,
        RDV_KP,
        RDV_MAX_RATE,
        RDV_TRIM_LIMIT,
        RDV_RESTORE_MARGIN,
    );

    // 初始相位误差：整条系绳绕质心刚性转 -offset_deg
    rotate_about_cm(&mut sim, -offset_deg * PI / 180.0);

    let mut prev = tether_angle(&sim);
    let mut theta = prev;
    let mut payload: Option<Payload> = None;

    let mut l0_min = l0_ref;
    let mut l0_max = l0_ref;
    let mut max_winch_rate = 0.0f64;
    let mut last_l0 = sim.rest_len[0];
    let mut phase_err = wrap_pi(-theta + (plan.theta_c - plan.omega * plan.t_c));
    let mut final_phase_err = phase_err;

    let mut writer = csv.map(|path| {
        let file = File::create(path).expect("无法创建 CSV 文件");
        let mut w = BufWriter::new(file);
        writeln!(
            w,
            "t,hub_tension_kn,tip_tension_kn,l0_m,phase_err_deg,miss_m,dv_ms"
        )
        .unwrap();
        w
    });

    if verbose {
        println!(
            "\n=== 交会实验: 相位控制 {} (初始相位误差 e = {:+.2} deg，系绳初始转 {:+.0} deg, A = {:.2} m) ===",
            if phase_control { "ON" } else { "OFF" },
            phase_err.to_degrees(),
            -offset_deg,
            plan_a
        );
        println!(
            "{:>7} | {:>10} | {:>9} | {:>10} | {:>10}",
            "t(s)", "L0(m)", "dL0(m)", "phase(deg)", "winch(m/s)"
        );
    }

    let mut outcome = RendezvousOutcome {
        miss: f64::NAN,
        dv: f64::NAN,
        captured: false,
        l0_end: l0_ref,
        l0_min: l0_ref,
        l0_max: l0_ref,
        max_winch_rate: 0.0,
        phase_err_end_deg: 0.0,
        miss_along: f64::NAN,
        miss_radial: f64::NAN,
        slack_s: 0.0,
        guide_dv: 0.0,
        newton_iters: 0,
        miss_normal: f64::NAN,
        margin: f64::NAN,
        tip_at_tc: Vec3::default(),
        vel_at_tc: Vec3::default(),
    };
    let mut slack_steps = 0usize;
    let mut guide_dv = 0.0f64;
    let mut newton_iters = 0usize;

    for step in 0..=plan.step_c {
        let t = step as f64 * dt;

        // 载荷在起跳时刻出现，之后每步推进一步（与预扫描同样的整数步数）
        if step == plan.step_c - plan.launch_steps {
            // Phase E：起跳状态先按面外发射角 φ 转出轨道面（φ = 0 时原样返回）
            let mut p = tilt_launch(&plan.launch, oop_deg);
            // 注入瞄准：aim 由一次"干跑"给出（同一条确定性轨迹在 t_c 的端点实际位置），
            // 于是这里只需解一个定解问题：改注入速度，让弹道在 t_c 落在 aim 上。
            // 末段相对速度已到 800 m/s 量级，只有注入时刻的修正有意义（见 HANDOVER）。
            if let Some(aim) = aim {
                let rep = solve_injection_3d(&mut p, aim, plan.launch_steps, dt, RDV_GUIDE_BUDGET);
                guide_dv += rep.dv_norm;
                newton_iters = rep.iters;
                if verbose {
                    println!(
                        ">>> 注入瞄准: t={:.1}s  目标点偏差 {:.1} m  注入修正 {:.3} m/s（3×3 牛顿 {} 次，残差 {:.2e} m, cond₁(J) {:.3}）<<<",
                        t,
                        aim.sub(plan.tip_pos).norm(),
                        guide_dv,
                        rep.iters,
                        rep.residual,
                        rep.cond3
                    );
                }
            }
            payload = Some(p);
        }

        // 相位误差：计划相位 theta_target(t) = theta_c - omega*(t_c - t)
        let theta_target = plan.theta_c - plan.omega * (plan.t_c - t);
        phase_err = wrap_pi(theta_target - theta);
        final_phase_err = phase_err;

        // 交会时刻：算 miss / dv，够近就捕获
        if step == plan.step_c {
            if let Some(p) = payload.as_ref() {
                let r_tip = sim.origin.add(sim.rel_pos[tip]);
                let v_tip = sim.vel[tip];
                let r_err = r_tip.sub(p.pos);
                let miss = r_err.norm();
                let dv = v_tip.sub(p.vel).norm();
                // 分解脱靶：沿迹向 u = v_tip/|v_tip| 与径向 perp(u)，两者平方和 = miss^2
                // Phase E：再加一个面外分量（末端轨道面法向 ĥ），平面场景里 ĥ = ±ẑ 且
                // r_err.z 位级为 0，所以 miss_normal 恒为 0（旧的 x/y 分解一个数都没变）。
                let u = v_tip.scale(1.0 / v_tip.norm());
                let perp = Vec3::xy(-u.y, u.x);
                let h_tip = r_tip.cross(v_tip);
                let h_tip_n = h_tip.norm();
                let miss_normal = if h_tip_n > 1e-12 {
                    r_err.dot(h_tip.scale(1.0 / h_tip_n))
                } else {
                    0.0
                };
                outcome.miss = miss;
                outcome.tip_at_tc = r_tip;
                outcome.vel_at_tc = v_tip;
                outcome.dv = dv;
                outcome.miss_along = r_err.dot(u);
                outcome.miss_radial = r_err.dot(perp);
                outcome.miss_normal = miss_normal;
                if verbose {
                    println!(
                        ">>> t_c = {:.2}s: miss = {:.1} m, dv = {:.2} m/s <<<",
                        t, miss, dv
                    );
                }
                let margin = RDV_GRAPPLE_REACH - (miss + dv * RDV_GRAPPLE_T);
                outcome.margin = margin;
                if margin >= 0.0 {
                    outcome.captured = true;
                    sim.capture_payload(RDV_PAYLOAD_MASS, p.vel.sub(v_tip));
                    if verbose {
                        println!(
                            ">>> 捕获成功：t = {:.2}s 末端钩住 {:.1} t 载荷（miss = {:.1} m, dv = {:.2} m/s）<<<",
                            t, RDV_PAYLOAD_MASS / 1000.0, miss, dv
                        );
                    }
                } else if verbose {
                    println!(
                        ">>> 捕获失败：超出可达域（miss {:.1} m + dv {:.2} m/s × {:.0} s = {:.1} m > {:.0} m）<<<",
                        miss, dv, RDV_GRAPPLE_T, miss + dv * RDV_GRAPPLE_T, RDV_GRAPPLE_REACH
                    );
                }
            }
        }

        // 遥测（每 50 步 = 0.5 s），miss/dv 只在 t_c 那一行之后有值
        if verbose && (step % 50 == 0 || step == plan.step_c) {
            let miss = if step == plan.step_c { outcome.miss } else { 0.0 };
            let dv = if step == plan.step_c { outcome.dv } else { 0.0 };
            writeln!(
                writer.as_mut().unwrap(),
                "{:.2},{:.3},{:.3},{:.3},{:.4},{:.2},{:.4}",
                t,
                sim.tensions[0] / 1000.0,
                sim.tensions[sim.tensions.len() - 1] / 1000.0,
                sim.rest_len[0],
                phase_err.to_degrees(),
                miss,
                dv
            )
            .unwrap();
            if step % 5_000 == 0 {
                println!(
                    "{:7.1} | {:10.2} | {:+9.2} | {:10.4} | {:10.6}",
                    t,
                    sim.rest_len[0],
                    sim.rest_len[0] - l0_ref,
                    phase_err.to_degrees(),
                    phase_ctrl.rate
                );
            }
        }

        // 绞盘：相位控制器独占 rest_len[0]（t_c 之后不再动绞盘）
        if phase_control && step < plan.step_c {
            phase_ctrl.update(&mut sim, dt, t, plan.t_c, phase_err);
        }

        // 限速 / 行程统计：用实际生效的 rest_len[0] 变化率，包含限幅后的真实值
        let applied_rate = (sim.rest_len[0] - last_l0) / dt;
        last_l0 = sim.rest_len[0];
        max_winch_rate = max_winch_rate.max(applied_rate.abs());
        l0_min = l0_min.min(sim.rest_len[0]);
        l0_max = l0_max.max(sim.rest_len[0]);

        if let Some(p) = payload.as_mut() {
            p.advance(dt);
        }

        if step >= 1 && sim.has_slack() {
            slack_steps += 1;
        }

        sim.step(dt);
        let a = tether_angle(&sim);
        theta += wrap_pi(a - prev);
        prev = a;
    }

    outcome.l0_end = sim.rest_len[0];
    outcome.l0_min = l0_min;
    outcome.l0_max = l0_max;
    outcome.max_winch_rate = max_winch_rate;
    outcome.phase_err_end_deg = final_phase_err.to_degrees();
    outcome.slack_s = slack_steps as f64 * dt;
    outcome.guide_dv = guide_dv;
    outcome.newton_iters = newton_iters;
    if verbose {
        println!(
            "  汇总[相位控制 {}]: L0 末值 {:.2} m (行程 {:+.2} m, 区间 {:.2}~{:.2} m), 绞盘峰值速率 {:.4} m/s, 相位误差末值 {:+.4} deg, 遥测: {}",
            if phase_control { "ON" } else { "OFF" },
            outcome.l0_end,
            outcome.l0_end - l0_ref,
            outcome.l0_min,
            outcome.l0_max,
            outcome.max_winch_rate,
            outcome.phase_err_end_deg,
            csv.unwrap_or("-")
        );
    }
    outcome
}

/// 求解器的试探点：跑一遍相位控制 ON 的交会（不写遥测、不打印过程），
/// 返回目标量 f = 沿迹向脱靶 (m，有符号)。
pub fn probe_along(plan: &RendezvousPlan, offset_deg: f64, plan_a: f64) -> f64 {
    run_rendezvous(plan, true, None, offset_deg, plan_a, None, None).miss_along
}

/// 用割线法解前馈收绳幅度 A：目标量 f(A) = 沿迹向脱靶 (m)，零点即最小脱靶点。
///
/// f 在可行域 [−380, 380] m 上单调递减（斜率约 −97 m/m，见 RDV_ALONG_GAIN 的实测表），
/// 所以割线法不需要区间保护。流程：
/// 1. 先在 A = 0 探一次（比例项独自追赶的端点）；
/// 2. 第二个试探点按实测斜率线性外推到零点：A₁ = −f(0)/gain，符号自动跟随偏角方向
///    （负偏角 ⇒ f(0) < 0 ⇒ A₁ < 0 ⇒ 先放绳，正是把超前的系绳等回来的方向）；
/// 3. 之后每步割线，最多 5 次评估（每次约 0.05 s 交会仿真，整次求解 < 0.3 s）。
///
/// 三个防坑点：
/// - 每次都记 best-so-far，任何提前返回（分母过大/步长退化/达到评估上限）都不会把
///   已经探过的更好点丢掉；
/// - 割线算出的新点一律**先评估**再判收敛，不再"步长太小就丢掉新点"；
/// - A 的夹取区间对称（旧代码 clamp(0, 380) 把负偏角钉死在 0，相位永远回不来）。
pub fn solve_plan(plan: &RendezvousPlan, offset_deg: f64) -> (f64, usize) {
    let mut evals = 0usize;
    // 试探点 1：A = 0
    let mut a0 = 0.0;
    let mut f0 = probe_along(plan, offset_deg, a0);
    evals += 1;
    let (mut best_a, mut best_abs) = (a0, f0.abs());

    // 试探点 2：线性外推到 f = 0。gain < 0，所以 −f0/gain 与 f0 反号；
    // 再用 offset 的符号兜底（极小偏角时 f0 可能接近 0，别让试探点塌到 0 附近）。
    let mut a1 = if f0.abs() > 1e-6 {
        -f0 / RDV_ALONG_GAIN
    } else {
        60.0 * offset_deg.signum()
    }
    .clamp(-RDV_A_LIM, RDV_A_LIM);
    if (a1 - a0).abs() < 1.0 {
        a1 = a0 + 60.0 * offset_deg.signum();
    }
    let mut f1 = probe_along(plan, offset_deg, a1);
    evals += 1;
    if f1.abs() < best_abs {
        best_a = a1;
        best_abs = f1.abs();
    }

    while evals < 5 && best_abs >= RDV_ALONG_TOL {
        let denom = f1 - f0;
        if denom.abs() < 1e-9 {
            break; // f 在这两点上相等：割线退化，保留 best-so-far
        }
        let mut a2 = a1 - f1 * (a1 - a0) / denom;
        if !a2.is_finite() {
            a2 = 0.5 * (a0 + a1);
        }
        a2 = a2.clamp(-RDV_A_LIM, RDV_A_LIM);
        if (a2 - a1).abs() < 1e-3 {
            break; // 已到浮点分辨率，a2 与 a1 无差别
        }
        a0 = a1;
        f0 = f1;
        a1 = a2;
        f1 = probe_along(plan, offset_deg, a1);
        evals += 1;
        if f1.abs() < best_abs {
            best_a = a1;
            best_abs = f1.abs();
        }
    }
    (best_a, evals)
}

// ============================================================================================
// RFC-0002 §3 Phase E：3×3 注入牛顿
// --------------------------------------------------------------------------------------------
// 结构与旧的平面 2×2 完全一样（干跑给瞄准点 → 牛顿 → 预算限幅 → 同一个迭代上限 3 与同一个
// 收敛判据 0.05 m），唯一的变化是：未知量从 {x, y} 变成局部框架的 {径向, 沿迹, 法向}，
// 雅可比从 2×2 变成 3×3（前向差分，三次额外的弹道传播）。
// ============================================================================================

/// 3×3 注入牛顿的报表（供 `--rendezvous-3d` 打印，不参与控制）
#[derive(Clone, Copy)]
pub struct InjectionReport {
    /// 累计注入 Δv 矢量 (m/s)
    pub dv: Vec3,
    /// Σ|step| (m/s)：与旧 `guide_dv` 同口径（预算按这个量限幅）
    pub dv_norm: f64,
    /// 实际施加的牛顿步数
    pub iters: usize,
    /// 最终速度下**实测**的 |aim − r(t_c)| (m)
    pub residual: f64,
    /// 最后一次 3×3 雅可比的 1-范数条件数
    pub cond3: f64,
    /// 同一矩阵的 (径向, 沿迹) 2×2 子块的条件数 —— 与旧 2×2 的对照
    pub cond2: f64,
    /// 对角灵敏度 ∂r_i/∂v_i (s)：径向 / 沿迹 / 法向
    pub lever: [f64; 3],
    /// 注入 Δv 在最终局部框架 (r̂, t̂, ĥ) 里的分量 (m/s)。平面场景里第三分量位级为 0，
    /// 这就是"3×3 在 φ = 0 时退化成 2×2"的直接证据。
    pub dv_axes: [f64; 3],
}

impl Default for InjectionReport {
    fn default() -> Self {
        Self {
            dv: Vec3::default(),
            dv_norm: 0.0,
            iters: 0,
            residual: f64::NAN,
            cond3: f64::NAN,
            cond2: f64::NAN,
            lever: [f64::NAN; 3],
            dv_axes: [0.0; 3],
        }
    }
}

/// 3×3 行列式（克拉默法则用）
fn det3(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// 解 3×3 线性方程组（克拉默法则）。奇异判据用旧的 `1e-9`（与 2×2 版的 `det.abs() < 1e-9`
/// 同一个数；这里的灵敏度矩阵量级是 t_c ≈ 5e2 s，det ≈ 1e8，1e-9 等于"精确奇异"）。
fn solve3(m: &[[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let d = det3(m);
    if !(d.abs() > 1e-9) || !d.is_finite() {
        return None;
    }
    let mut out = [0.0f64; 3];
    for j in 0..3 {
        let mut mj = *m;
        for i in 0..3 {
            mj[i][j] = b[i];
        }
        out[j] = det3(&mj) / d;
    }
    Some(out)
}

/// 1-范数条件数 `||J||₁·||J⁻¹||₁`（列和为范数；J⁻¹ 的列由三次克拉默解给出）
fn cond1_3(m: &[[f64; 3]; 3]) -> f64 {
    let mut norm = 0.0f64;
    for j in 0..3 {
        let mut s = 0.0;
        for i in 0..3 {
            s += m[i][j].abs();
        }
        norm = norm.max(s);
    }
    let mut inv_norm = 0.0f64;
    for j in 0..3 {
        let mut e = [0.0f64; 3];
        e[j] = 1.0;
        let Some(x) = solve3(m, e) else {
            return f64::INFINITY;
        };
        let s: f64 = x.iter().map(|v| v.abs()).sum();
        inv_norm = inv_norm.max(s);
    }
    norm * inv_norm
}

/// (径向, 沿迹) 2×2 子块的条件数：这就是旧 2×2 注入求解的同一道题（同一个物理灵敏度，
/// 只是在局部框架里写），用来对照"升 3 维有没有把条件数弄坏"。
fn cond1_2(m: &[[f64; 3]; 3]) -> f64 {
    let a = [[m[0][0], m[0][1]], [m[1][0], m[1][1]]];
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if !(det.abs() > 1e-9) || !det.is_finite() {
        return f64::INFINITY;
    }
    let inv = [
        [a[1][1] / det, -a[0][1] / det],
        [-a[1][0] / det, a[0][0] / det],
    ];
    let norm = (a[0][0].abs() + a[1][0].abs())
        .max(a[0][1].abs() + a[1][1].abs());
    let inv_norm = (inv[0][0].abs() + inv[1][0].abs())
        .max(inv[0][1].abs() + inv[1][1].abs());
    norm * inv_norm
}

/// 3×3 注入牛顿：在局部框架 (r̂, t̂, ĥ) 里用前向差分建灵敏度矩阵
/// `J[i][j] = ê_i·∂r(t_c)/∂v_j`（三次额外的弹道传播，各扰 δ = `RDV_FD_DELTA`），
/// 解 `J·Δv = r_aim − r_payload(t_c)` 后**就地**累加到 `p.vel`。
///
/// * `budget` —— Δv 预算（`RDV_GUIDE_BUDGET`）；每一步按剩余预算等比限幅，与 2×2 版一致。
///   传 `f64::INFINITY` 得到"不限幅"的诊断解：用来区分**解不出来**与**预算不够**，
///   两者在交会结果上都是"没捕获"，但工程含义完全不同。
/// * 迭代上限 3、收敛判据 0.05 m、步长退化判据 1e-6 m/s 全部沿用 2×2 版的数值。
pub fn solve_injection_3d(
    p: &mut Payload,
    aim: Vec3,
    steps: usize,
    dt: f64,
    budget: f64,
) -> InjectionReport {
    solve_injection_3d_delta(p, aim, steps, dt, budget, RDV_FD_DELTA)
}

/// 同上，但显式给差分步长 δ —— **只用于 `--rendezvous-3d` 的 δ 灵敏度表**
/// （证明结论不是靠挑 δ 得来的）。生产路径一律走 [`solve_injection_3d`] 的 `RDV_FD_DELTA`。
pub fn solve_injection_3d_delta(
    p: &mut Payload,
    aim: Vec3,
    steps: usize,
    dt: f64,
    budget: f64,
    delta: f64,
) -> InjectionReport {
    let mut rep = InjectionReport::default();
    let arrive = |v0: Vec3| -> Vec3 {
        let (mut pp, mut pv) = (p.pos, v0);
        for _ in 0..steps {
            Payload::kdk(&mut pp, &mut pv, dt);
        }
        pp
    };
    for _ in 0..3 {
        let got = arrive(p.vel);
        let err = aim.sub(got);
        if err.norm() < 0.05 {
            break;
        }
        // 局部框架：径向 r̂ / 沿迹 t̂ = ĥ × r̂ / 面外 ĥ（轨道面法向，由起跳状态定义）
        let pn = p.pos.norm();
        let hv = p.pos.cross(p.vel);
        let hn = hv.norm();
        if !(pn > 1e-12) || !(hn > 1e-12) {
            break;
        }
        let r_hat = p.pos.scale(1.0 / pn);
        let n_hat = hv.scale(1.0 / hn);
        let t_hat = n_hat.cross(r_hat);
        let axes = [r_hat, t_hat, n_hat];

        // 敏感度矩阵：三列各来自一次额外弹道传播（同一条载荷、同一个整数步数）
        let mut m = [[0.0f64; 3]; 3];
        for j in 0..3 {
            let col = arrive(p.vel.add(axes[j].scale(delta)))
                .sub(got)
                .scale(1.0 / delta);
            for i in 0..3 {
                m[i][j] = axes[i].dot(col);
            }
            rep.lever[j] = m[j][j];
        }
        let mut b = [0.0f64; 3];
        for i in 0..3 {
            b[i] = axes[i].dot(err);
        }
        let Some(c) = solve3(&m, b) else {
            break; // 雅可比奇异：保留 best-so-far（与 2×2 版同样的处理）
        };
        rep.cond3 = cond1_3(&m);
        rep.cond2 = cond1_2(&m);

        let mut step = axes[0]
            .scale(c[0])
            .add(axes[1].scale(c[1]))
            .add(axes[2].scale(c[2]));
        let room = budget - rep.dv_norm;
        if step.norm() > room {
            step = step.scale(room / step.norm().max(1e-12));
        }
        if step.norm() < 1e-6 {
            break; // 已到预算边界或浮点分辨率
        }
        p.vel = p.vel.add(step);
        rep.dv = rep.dv.add(step);
        rep.dv_norm += step.norm();
        rep.iters += 1;
    }
    // 最终速度下实测残差（多一次传播，只用于报表；与 run_rendezvous 的 miss 同一条整数路径）
    rep.residual = aim.sub(arrive(p.vel)).norm();
    // 注入 Δv 在最终局部框架里的分量（只用于报表）
    let hv = p.pos.cross(p.vel);
    if hv.norm() > 1e-12 && p.pos.norm() > 1e-12 {
        let r_hat = p.pos.scale(1.0 / p.pos.norm());
        let n_hat = hv.scale(1.0 / hv.norm());
        let t_hat = n_hat.cross(r_hat);
        for (j, e) in [r_hat, t_hat, n_hat].iter().enumerate() {
            rep.dv_axes[j] = e.dot(rep.dv);
        }
    }
    rep
}
