mod control;
mod physics;

use control::{HierarchicalController, PhaseController};
use physics::{Skyhook, SkyhookConfig, Vec2, MU, R_EARTH};
use std::f64::consts::PI;
use std::fs::File;
use std::io::{BufWriter, Write};

fn run_experiment(
    name: &str,
    enable_spinal: bool,
    enable_cerebellum: bool,
    enable_brain: bool,
    csv_path: &str,
    long_mode: bool,
) {
    let cfg = SkyhookConfig::default();
    let seg_len = cfg.total_len / cfg.n_segments as f64;
    let mut sim = Skyhook::new(&cfg);
    // 大脑层的目标高度取质心的初始半径（默认 520 km），而不是主站高度 cfg.altitude：
    // 质心在主站上方 20 km，用主站高度当目标会把整条系绳拉到设计点以下 20 km。
    let (cm0, _, _, _) = sim.diagnostics();
    let mut ctrl = HierarchicalController::new(cm0.norm() - R_EARTH, seg_len);
    ctrl.enable_spinal = enable_spinal;
    ctrl.enable_cerebellum = enable_cerebellum;
    ctrl.enable_brain = enable_brain;
    // 脊髓层标称张力取自平衡态；捕获后不再改写，避免给控制回路一个阶跃扰动
    ctrl.t_nom = sim.t_nominal;
    // 小脑层 re-trim 的目标：t = 0 的段 0 原长（即平衡态预拉伸值，默认约 9988.6 m）
    ctrl.l0_ref = sim.rest_len[0];

    let dt = 0.01;
    // (总步数, 遥测间隔, 控制台进度行间隔)：短程 300 s / 长程 25000 s (约 4.4 圈)
    let (total_steps, tel_every, progress_every) = if long_mode {
        (2_500_000usize, 1_000usize, 60_000usize)
    } else {
        (30_000usize, 50usize, 2_000usize)
    };
    // 设计相位捕获：系绳绕质心转过 pi 后指向地球（默认配置 t ~ 209.4 s）
    let capture_step = (std::f64::consts::PI / cfg.omega / dt).round() as usize;
    let peak_window_end = capture_step + 2_000; // 捕获后 20 s

    let mut slack_steps_pre = 0usize;
    let mut slack_steps_post = 0usize;
    let mut peak_hub_after_capture = 0.0f64;
    // tip-up 抛载状态：抛载时刻 / 抛载后 30 s 内主站张力的变化范围
    let mut released = false;
    let mut release_t: Option<f64> = None;
    let mut release_step = 0usize;
    let (mut hub_min_after_release, mut hub_max_after_release) = (f64::INFINITY, 0.0f64);
    // 2D 偏心率模 |e|：矢量 e = (1/mu)[(v^2 - mu/r) r - (r.v) v]，只取模长作轨道形状观测
    let ecc_abs = |r: Vec2, v: Vec2| {
        r.scale(v.dot(v) - MU / r.norm())
            .sub(v.scale(r.dot(v)))
            .scale(1.0 / MU)
            .norm()
    };

    let file = File::create(csv_path).expect("无法创建 CSV 文件");
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "t,t_hub_kn,t_tip_kn,l0_m,cm_alt_km,energy_gj,slack,hub_thrust_n,a_alt_km,ecc"
    )
    .unwrap();

    println!("
=== 实验: {} (Spinal={}, Cerebellum={}, Brain={}) ===", name, enable_spinal, enable_cerebellum, enable_brain);
    println!("{:>6} | {:>10} | {:>10} | {:>9} | {:>10} | {:>8} | {:>8}", "t(s)", "T_hub(kN)", "T_tip(kN)", "L0(m)", "CM_Alt(km)", "a(km)", "e");

    for step in 0..=total_steps {
        let t = step as f64 * dt;

        // 设计相位（系绳指向地球）触发末端捕获载荷冲击
        if step == capture_step {
            sim.capture_payload(2_000.0, Vec2::new(-40.0, 30.0));
            println!(
                ">>> t = {:.1}s: 触发 2t 载荷捕获冲击 (dv_err = 50 m/s) <<<",
                t
            );
        }

        // tip-up 抛载窗口：捕获后系绳首次再次正指背离地球（受轨道进动影响约 452 s）
        if step > capture_step && !released && sim.tip_radial_alignment() > 0.999 {
            let tip = sim.mass.len() - 1;
            let (m_before, t_tip_before) = (sim.mass[tip], sim.tensions[tip - 1]);
            sim.release_payload(2_000.0);
            released = true;
            release_t = Some(t);
            release_step = step;
            println!(">>> t = {:.1}s: tip-up 抛载 2.0 t（末端质量 {:.0} -> {:.0} kg，末端张力 {:.1} kN）<<<",
                t, m_before, sim.mass[tip], t_tip_before / 1000.0);
        }

        // 抛载后 30 s 内主站张力的变化范围（卸载波向上游传播 + 新的平衡态）
        if released && step <= release_step + 3_000 {
            hub_min_after_release = hub_min_after_release.min(sim.tensions[0]);
            hub_max_after_release = hub_max_after_release.max(sim.tensions[0]);
        }

        // 松弛统计：每步采样（先采样、后积分），分捕获前/后两段累加
        let is_slack = sim.has_slack();
        if step >= 1 && step <= total_steps && is_slack {
            if step < capture_step {
                slack_steps_pre += 1;
            } else {
                slack_steps_post += 1;
            }
        }

        // 捕获后 20 s 内的主站峰值张力
        if step >= capture_step && step <= peak_window_end {
            peak_hub_after_capture = peak_hub_after_capture.max(sim.tensions[0]);
        }

        // 每 tel_every 步写入一次遥测 CSV
        if step % tel_every == 0 {
            let (cm_pos, cm_vel, energy, _) = sim.diagnostics();
            let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
            let t_hub = sim.tensions[0] / 1000.0;
            let t_tip = sim.tensions[sim.tensions.len() - 1] / 1000.0;
            // 等效半长轴高度：慢环的关键观测量（质心瞬时高度会被残余偏心率带着上下摆 40 km）
            let a_alt_km = (1.0 / (2.0 / cm_pos.norm() - cm_vel.dot(cm_vel) / MU) - R_EARTH) / 1000.0;
            writeln!(
                writer,
                "{:.2},{:.3},{:.3},{:.2},{:.4},{:.6},{},{:.2},{:.3},{:.6}",
                t,
                t_hub,
                t_tip,
                sim.rest_len[0],
                cm_alt_km,
                energy / 1e9,
                if is_slack { 1 } else { 0 },
                sim.hub_thrust.norm(),
                a_alt_km,
                ecc_abs(cm_pos, cm_vel)
            )
            .unwrap();
        }

        if step % progress_every == 0 {
            let (cm_pos, cm_vel, _, _) = sim.diagnostics();
            let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
            // 活力公式：质心轨道半长轴（等效高度便于和 520 km 初始圆轨道对比）
            let sma_km = 1.0 / (2.0 / cm_pos.norm() - cm_vel.dot(cm_vel) / MU) / 1000.0;
            println!(
                "{:6.1} | {:10.2} | {:10.2} | {:9.1} | {:10.3} | {:8.1} | {:8.4}",
                t,
                sim.tensions[0] / 1000.0,
                sim.tensions[sim.tensions.len() - 1] / 1000.0,
                sim.rest_len[0],
                cm_alt_km,
                sma_km,
                ecc_abs(cm_pos, cm_vel)
            );
        }

        // 分层控制更新（捕获后才接通）：脊髓（每步，快环）-> 小脑（每步，中环）
        if step >= capture_step {
            ctrl.update_spinal(&mut sim, dt);
            ctrl.update_cerebellum(&mut sim, dt);
            if step % 100 == 0 {
                ctrl.update_brain(&mut sim);
            }
        }

        sim.step(dt);
    }

    let (cm_pos, cm_vel, _, _) = sim.diagnostics();
    let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
    // 活力公式：末态质心轨道半长轴（同时给出等效高度，便于和初始 520 km 圆轨道对比）
    let sma_km = 1.0 / (2.0 / cm_pos.norm() - cm_vel.dot(cm_vel) / MU) / 1000.0;
    // 抛载事件摘要：未抛载（短程）时打印 "-"
    let (rel_str, hub_range_str) = match release_t {
        Some(rt) => (
            format!("{:.1}s", rt),
            format!("{:.2}~{:.2} kN", hub_min_after_release / 1000.0, hub_max_after_release / 1000.0)
        ),
        None => ("-".to_string(), "-".to_string()),
    };
    println!(
        "汇总 [{}]: 松弛 捕获前 {:.2}s / 捕获后 {:.2}s (合计 {:.2}s), 捕获后20s主站峰值张力 {:.2} kN, 末态质心高度 {:.3} km, 净绳长变化 {:+.2} m, 末态 L0 {:.2} m, 末态半长轴 {:.1} km (等效高度 {:.1} km), 抛载时刻 {}, 抛载后30s主站张力 {}, 末态偏心率 {:.6}, 遥测: {}",
        name,
        slack_steps_pre as f64 * dt,
        slack_steps_post as f64 * dt,
        (slack_steps_pre + slack_steps_post) as f64 * dt,
        peak_hub_after_capture / 1000.0,
        cm_alt_km,
        sim.rest_len[0] - ctrl.l0_ref,
        sim.rest_len[0],
        sma_km,
        sma_km - R_EARTH / 1000.0,
        rel_str,
        hub_range_str,
        ecc_abs(cm_pos, cm_vel),
        csv_path
    );
}


// ============================================================================================
// 实验三 (--rendezvous)：自由飞行弹道载荷的交会捕获
// --------------------------------------------------------------------------------------------
// 场景：载荷在 t_c - T_flight 从 ~100 km 高度起跳（亚轨道弹道），沿纯二体轨迹飞到交会点；
// 交会点是系绳末端在 t_c（tip-down：末端最低、相对质心最慢）时刻的位置与速度。
// 系绳初始相位故意落后 20 deg（整条系绳绕质心转 -20 deg，速度和位置一起转，然后重新锚定
// 浮动原点），小脑层「相位模式」必须在 t_c 之前用绞盘把相位拉回来（收绳提速追上相位），
// 否则末端会停在交会点外 ~28 km。同一场景跑两遍：相位控制 OFF / ON，打印对比。
// ============================================================================================

/// 主仿真步长（与短程/长程模式一致；载荷的倒推/正推必须用同一 dt 和整数步数）
const RDV_DT: f64 = 0.01;
/// 交会时刻的搜索中心：tip-down 穿越里离 8000 s 最近的那一次（实测 7949.8 s）
const RDV_TARGET_T: f64 = 8000.0;
/// 头条算例的初始相位误差（deg）：正数 = 系绳落后于计划相位（整条系绳绕质心刚性转 -offset）。
/// 扫描表另跑 15/20/25/30 deg，每个偏差的前馈幅度 A 都由割线法在线求解，不再手调。
const RDV_PHASE_ERR_DEG: f64 = 20.0;
/// 载荷弹道起点高度（m）：从交会态沿二体轨道倒推到这个高度作为起跳点
const RDV_CATCH_ALT: f64 = 100_000.0;
/// 载荷质量（t）
const RDV_PAYLOAD_MASS: f64 = 2_000.0;
// 前馈三角形计划的收绳幅度 A (m) 已不再手调：之前定标到 60.5 m（只对 20 deg 成立），
// 现在由 `solve_plan` 用割线法在线求解（±1 m 的 A 对应 ~70-80 m 的末端 miss，
// 所以 20 deg 之外偏差越大、A 的最优值越偏，手调值不能复用）。
/// 收绳段占交会窗口 [0, t_c] 的比例
const RDV_PLAN_SHORT_FRAC: f64 = 0.55;
/// 相位误差比例增益 (m/s per rad)。0.15 的起步值单独就会追过头（A=0 时末端反而跑到
/// 计划相位前方 ~2.5 deg），降到 0.08 后比例项承担约 1/3 的追赶量。
const RDV_KP: f64 = 0.08;
/// 绞盘速率限幅 (m/s)：沿用现有绞盘能力
const RDV_MAX_RATE: f64 = 0.12;
/// 相对 l0_ref 的行程限幅 (m)
const RDV_TRIM_LIMIT: f64 = 400.0;
/// 归位在 t_c 前多少秒完成 (s)：最后这段绞盘只留相位反馈，捕获前给系统一个平静段
const RDV_RESTORE_MARGIN: f64 = 300.0;
/// 接受判据
const RDV_TOL_MISS: f64 = 200.0;
const RDV_TOL_DV: f64 = 5.0;

/// 自由飞行载荷：纯二体场下的 kick-drift-kick（与 physics.rs 同一种辛格式）。
///
/// 速度 Verlet 对 ±dt 严格时间可逆：用**整数步数**倒推到起跳点、再整数步数正推回交会点，
/// 可以逐位复现交会状态；只要步数差一步，末端位置就差 omega*80km*0.01 = 12 m 量级，
/// 实测踩过一次 64 m 的坑。
struct Payload {
    pos: Vec2,
    vel: Vec2,
}

impl Payload {
    fn kdk(pos: &mut Vec2, vel: &mut Vec2, dt: f64) {
        let accel = |p: Vec2| p.scale(-MU / (p.norm() * p.norm() * p.norm()));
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

/// 一次预扫描得到的交会方案（OFF / ON 两遍共用，保证两遍用同一个交会点）
struct RendezvousPlan {
    step_c: usize,      // 交会所在的整数步
    t_c: f64,           // 交会时刻
    theta_c: f64,       // 交会时刻末端方向（惯性系，去卷绕后的连续角）
    omega: f64,         // 标称旋转角速度 (rad/s)，由预扫描平均得到
    tip_pos: Vec2,      // 交会点位置
    tip_vel: Vec2,      // 交会点速度（= 末端速度）
    launch: Payload,    // 起跳状态（倒推来的）
    launch_steps: usize,// 起跳到交会的整数步数
}

/// 归一到 (-pi, pi]
fn wrap_pi(mut a: f64) -> f64 {
    while a <= -PI {
        a += 2.0 * PI;
    }
    while a > PI {
        a -= 2.0 * PI;
    }
    a
}

/// 末端方向角：主站 -> 末端的单位向量（惯性系），是锯齿波，用前一步做去卷绕
fn tether_angle(sim: &Skyhook) -> f64 {
    let tip = sim.rel_pos.len() - 1;
    let d = sim.rel_pos[tip].sub(sim.rel_pos[0]);
    d.y.atan2(d.x)
}

/// 把整条系绳绕质心刚性旋转 angle（位置和速度都转），然后按浮动原点的约定重新锚定到节点 0。
///
/// 坑：`rel_pos` 是相对节点 0 的坐标，直接就地旋转会把主站也转走；必须先把所有节点转回
/// 绝对坐标、绕质心转、再减新的 origin（= 旋转后的节点 0），最后重算一次加速度。
fn rotate_about_cm(sim: &mut Skyhook, angle: f64) {
    let n = sim.rel_pos.len();
    let (cm_pos, cm_vel, _, _) = sim.diagnostics();
    let (c, s) = (angle.cos(), angle.sin());
    let rot = |v: Vec2| Vec2::new(c * v.x - s * v.y, s * v.x + c * v.y);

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
fn rendezvous_plan() -> RendezvousPlan {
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
    let (mut tip_pos, mut tip_vel) = (Vec2::default(), Vec2::default());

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
struct RendezvousOutcome {
    miss: f64,
    dv: f64,
    captured: bool,
    l0_end: f64,
    l0_min: f64,
    l0_max: f64,
    max_winch_rate: f64,
    phase_err_end_deg: f64,
}

/// 跑一遍交会：`phase_control = false` 表示相位控制器不动作（系绳保持 `offset_deg` 落后）。
/// `offset_deg` = 初始旋转相位落后量（正数，内部按 -offset 绕质心刚性旋转），
/// `plan_a` = 前馈三角形计划的收绳幅度 A (m)，`csv = Some(path)` 时才写遥测——
/// 求解器的试探点传 None：静默（不打印过程）且不落盘。
fn run_rendezvous(
    plan: &RendezvousPlan,
    phase_control: bool,
    csv: Option<&str>,
    offset_deg: f64,
    plan_a: f64,
) -> RendezvousOutcome {
    let verbose = csv.is_some();
    let cfg = SkyhookConfig::default();
    let dt = RDV_DT;

    let mut sim = Skyhook::new(&cfg);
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
    };

    for step in 0..=plan.step_c {
        let t = step as f64 * dt;

        // 载荷在起跳时刻出现，之后每步推进一步（与预扫描同样的整数步数）
        if step == plan.step_c - plan.launch_steps {
            payload = Some(Payload {
                pos: plan.launch.pos,
                vel: plan.launch.vel,
            });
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
                let miss = r_tip.sub(p.pos).norm();
                let dv = v_tip.sub(p.vel).norm();
                outcome.miss = miss;
                outcome.dv = dv;
                if verbose {
                    println!(
                        ">>> t_c = {:.2}s: miss = {:.1} m, dv = {:.2} m/s <<<",
                        t, miss, dv
                    );
                }
                if miss < RDV_TOL_MISS && dv < RDV_TOL_DV {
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
                        ">>> 捕获失败：miss / dv 超出容差 ({:.0} m / {:.0} m/s) <<<",
                        RDV_TOL_MISS, RDV_TOL_DV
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

/// 求解器的试探点：跑一遍相位控制 ON 的交会（不写遥测、不打印过程），返回末态相位误差 (deg)。
fn probe(plan: &RendezvousPlan, offset_deg: f64, plan_a: f64) -> f64 {
    run_rendezvous(plan, true, None, offset_deg, plan_a).phase_err_end_deg
}

/// 用割线法解前馈收绳幅度 A：末态相位误差 f(A) 在实测范围内单调（见 HANDOVER），
/// 先跑两个试探点再割线，2~3 次即收敛；每次评估是一次完整的交会仿真（约 0.2 s）。
///
/// 两个试探点取 A=0（比例项独自追赶的端点，f>0）和 A=60（旧的手调值 60.5 m 所在位置，
/// 20 deg 附近已接近最优），于是 20 deg 时第一次割线就落在 59.5、30 deg 时落在 34.9；
/// A 被夹在 [0, 380] m，与绞盘速率/行程限幅给出的可行域一致。
fn solve_plan(plan: &RendezvousPlan, offset_deg: f64) -> (f64, usize) {
    let mut a0 = 0.0;
    let mut f0 = probe(plan, offset_deg, a0);
    let mut a1 = 60.0;
    let mut f1 = probe(plan, offset_deg, a1);
    let mut evals = 2;
    for _ in 0..4 {
        if f1.abs() < 0.02 {
            break;
        }
        let denom = f1 - f0;
        if denom.abs() < 1e-9 {
            break;
        }
        let mut a2 = a1 - f1 * (a1 - a0) / denom;
        if !a2.is_finite() {
            a2 = 0.5 * (a0 + a1);
        }
        a2 = a2.clamp(0.0, 380.0);
        if (a2 - a1).abs() < 0.2 {
            break;
        }
        a0 = a1;
        f0 = f1;
        a1 = a2;
        f1 = probe(plan, offset_deg, a1);
        evals += 1;
    }
    (a1, evals)
}

/// `--rendezvous` 入口：预扫描一次，然后 OFF / ON 各跑一遍并打印对比
fn run_rendezvous_mode() {
    let t_start = std::time::Instant::now();
    let plan = rendezvous_plan();
    println!(
        "交会预扫描: t_c = {:.2}s (step {}), 交会点高度 {:.2} km, 速度 {:.1} m/s, 末端方向 {:.4} rad, 标称角速度 {:.6} rad/s",
        plan.t_c,
        plan.step_c,
        (plan.tip_pos.norm() - R_EARTH) / 1000.0,
        plan.tip_vel.norm(),
        plan.theta_c,
        plan.omega
    );
    println!(
        "  载荷: 起跳 t = {:.2}s (交会前 {:.0}s / {} 步), 起点高度 {:.2} km, 速度 {:.1} m/s",
        plan.t_c - plan.launch_steps as f64 * RDV_DT,
        plan.launch_steps as f64 * RDV_DT,
        plan.launch_steps,
        (plan.launch.pos.norm() - R_EARTH) / 1000.0,
        plan.launch.vel.norm()
    );
    println!("  层次控制器在本模式下不接入（相位模式独占 rest_len[0]，大脑推力会推走交会点）");
    println!(
        "  {:.0} deg 相位误差对应的末端偏离: {:.1} km；前馈幅度 A 由割线法在线求解, k_p = {:.2} m/s/rad, 限速 {:.2} m/s",
        RDV_PHASE_ERR_DEG,
        2.0 * 80_000.0 * (0.5 * RDV_PHASE_ERR_DEG.to_radians()).sin().abs() / 1000.0,
        RDV_KP,
        RDV_MAX_RATE
    );

    // 头条算例：先在 20 deg 上解 A（OFF / ON 两遍共用同一个 A，对比只差相位控制）
    let (plan_a, evals) = solve_plan(&plan, RDV_PHASE_ERR_DEG);
    println!(
        "  求解: offset {:.0} deg -> A = {:.2} m（{} 次交会仿真评估）",
        RDV_PHASE_ERR_DEG, plan_a, evals
    );

    let off = run_rendezvous(
        &plan,
        false,
        Some("telemetry_rdv_off.csv"),
        RDV_PHASE_ERR_DEG,
        plan_a,
    );
    let on = run_rendezvous(
        &plan,
        true,
        Some("telemetry_rdv_on.csv"),
        RDV_PHASE_ERR_DEG,
        plan_a,
    );

    println!("\n=== 交会模式对比 (t_c = {:.2}s) ===", plan.t_c);
    println!(
        "{:>10} | {:>12} | {:>10} | {:>11} | {:>9} | {:>10}",
        "相位控制", "miss(m)", "dv(m/s)", "L0末值(m)", "捕获", "判定"
    );
    let row = |tag: &str, o: &RendezvousOutcome| {
        println!(
            "{:>10} | {:12.1} | {:10.2} | {:11.2} | {:>9} | {:>10}",
            tag,
            o.miss,
            o.dv,
            o.l0_end,
            if o.captured { "是" } else { "否" },
            if o.captured { "捕获" } else { "脱靶" }
        );
    };
    row("OFF", &off);
    row("ON", &on);
    println!(
        "  OFF: miss > 10 km? {} ({:.1} m)",
        if off.miss > 10_000.0 { "是" } else { "否" },
        off.miss
    );
    println!(
        "  ON : miss < {:.0} m? {} ({:.1} m)   dv < {:.0} m/s? {} ({:.2} m/s)",
        RDV_TOL_MISS,
        if on.miss < RDV_TOL_MISS { "是" } else { "否" },
        on.miss,
        RDV_TOL_DV,
        if on.dv < RDV_TOL_DV { "是" } else { "否" },
        on.dv
    );
    let l0_ref = off.l0_end; // OFF 模式下绞盘不动，末值就是标称值
    let trim_ok = |o: &RendezvousOutcome| {
        (o.l0_min - l0_ref).abs() <= RDV_TRIM_LIMIT && (o.l0_max - l0_ref).abs() <= RDV_TRIM_LIMIT
    };
    println!(
        "  行程: OFF {:+.1}~{:+.1} m / ON {:+.1}~{:+.1} m (相对 l0_ref), ±{:.0} m 内? OFF {} / ON {}",
        off.l0_min - l0_ref,
        off.l0_max - l0_ref,
        on.l0_min - l0_ref,
        on.l0_max - l0_ref,
        RDV_TRIM_LIMIT,
        if trim_ok(&off) { "是" } else { "否" },
        if trim_ok(&on) { "是" } else { "否" }
    );
    println!(
        "  绞盘峰值速率: OFF {:.4} / ON {:.4} m/s (<= {:.2} m/s? {})",
        off.max_winch_rate,
        on.max_winch_rate,
        RDV_MAX_RATE,
        if off.max_winch_rate <= RDV_MAX_RATE + 1e-9
            && on.max_winch_rate <= RDV_MAX_RATE + 1e-9
        {
            "是"
        } else {
            "否"
        }
    );
    // 扫描：15..30 deg，每行独立求解 A（相位控制 ON、静默，不写遥测）
    println!("\n=== 相位偏差扫描（每行独立求解 A，相位控制 ON） ===");
    println!(
        "{:>10} | {:>9} | {:>4} | {:>13} | {:>9} | {:>9} | {:>6} | {:>6}",
        "offset(deg)", "A(m)", "eval", "末态相位(deg)", "miss(m)", "dv(m/s)", "捕获", "验收"
    );
    let mut sweep_all_ok = true;
    for &offset in &[15.0, 20.0, 25.0, 30.0] {
        let (a, n) = solve_plan(&plan, offset);
        let o = run_rendezvous(&plan, true, None, offset, a);
        // 操作判据用模式自己的捕获框（RDV_TOL_MISS/RDV_TOL_DV）；150 m 只是更严的参考线，
        // 相位零点并不等于脱靶最小点（缆长回位残差会带来 ~1-2 m A 的偏移），见 HANDOVER
        let ok = o.captured && o.phase_err_end_deg.abs() < 0.1;
        sweep_all_ok &= ok;
        println!(
            "{:10.0} | {:9.2} | {:4} | {:13.4} | {:9.1} | {:9.3} | {:>6} | {:>6}",
            offset,
            a,
            n,
            o.phase_err_end_deg,
            o.miss,
            o.dv,
            if o.captured { "是" } else { "否" },
            if ok { "通过" } else { "失败" }
        );
    }
    println!(
        "  扫描结论: 捕获 + |末态相位| < 0.1 deg —— {}（捕获框 {:.0} m）",
        if sweep_all_ok { "全部通过" } else { "存在失败行" },
        RDV_TOL_MISS
    );
    println!("  总耗时 {:.2}s", t_start.elapsed().as_secs_f64());
}

fn main() {
    // 第三个实验模式：交会（与短程/长程模式的输出完全独立）
    if std::env::args().any(|a| a == "--rendezvous") {
        run_rendezvous_mode();
        return;
    }
    let long_mode = std::env::args().any(|a| a == "--long");
    let suffix = if long_mode { "_long" } else { "" };
    let (steps, secs) = if long_mode { (2_500_000, 25_000) } else { (30_000, 300) };
    println!(
        "运行模式: {} —— {} 步, 仿真时长 {:.0} s, 遥测 telemetry_*{}.csv",
        if long_mode { "长程 (--long)" } else { "短程 (默认, 300 s)" },
        steps,
        secs as f64,
        suffix
    );

    run_experiment(
        "无控制基线 (Baseline)",
        false,
        false,
        false,
        &format!("telemetry_baseline{}.csv", suffix),
        long_mode,
    );
    run_experiment(
        "脊髓层无源阻尼 (Spinal ON)",
        true,
        false,
        false,
        &format!("telemetry_spinal{}.csv", suffix),
        long_mode,
    );
    run_experiment(
        "全分层控制 (Spinal + Cerebellum + Brain)",
        true,
        true,
        true,
        &format!("telemetry_full{}.csv", suffix),
        long_mode,
    );
}
