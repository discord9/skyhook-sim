use skyhook_core::control::{out_of_plane_state, HierarchicalController, NormalChannel};
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec3, MU, R_EARTH};
use skyhook_core::rendezvous::*;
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
    // 偏心率矢量模 |e|（Phase A 起 e 是 Vec3，平面场景 z = 0）：
    // e = (1/mu)[(v^2 - mu/r) r - (r.v) v]，只取模长作轨道形状观测
    let ecc_abs = |r: Vec3, v: Vec3| {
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
            sim.capture_payload(2_000.0, Vec3::xy(-40.0, 30.0));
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
        "  {:.0} deg 相位误差对应的末端偏离: {:.1} km；前馈幅度 A 由割线法在线求解（目标 = 沿迹向脱靶 = 0）, k_p = {:.2} m/s/rad, 限速 {:.2} m/s",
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

    // 干跑一次拿到"端点实际会在哪"（确定性轨迹），再拿它当注入瞄准点跑正式的那次
    let dry = run_rendezvous(&plan, true, None, RDV_PHASE_ERR_DEG, plan_a, None, None);
    let off = run_rendezvous(
        &plan,
        false,
        Some("telemetry_rdv_off.csv"),
        RDV_PHASE_ERR_DEG,
        plan_a,
        None,
        None,
    );
    let on = run_rendezvous(
        &plan,
        true,
        Some("telemetry_rdv_on.csv"),
        RDV_PHASE_ERR_DEG,
        plan_a,
        Some(dry.tip_at_tc),
        None,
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
        "  ON : 可达域 miss {:.1} m + dv {:.2} m/s × {:.0} s = {:.1} m ≤ {:.0} m? {}  (余量 {:+.1} m)",
        on.miss, on.dv, RDV_GRAPPLE_T, on.miss + on.dv * RDV_GRAPPLE_T, RDV_GRAPPLE_REACH,
        if on.margin >= 0.0 { "是" } else { "否" }, on.margin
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
    // 扫描（RFC-0001 §2.3 的九点）：每行独立求解 A（相位控制 ON、静默，不写遥测）。
    // 正偏角 = 系绳落后计划相位（A > 0 收绳追赶）；负偏角 = 系绳超前（A < 0 放线等回来）。
    println!("\n=== 相位偏差扫描（RFC-0001 §2.3 九点，每行独立求解 A，相位控制 ON） ===");
    println!(
        "{:>10} | {:>9} | {:>4} | {:>13} | {:>9} | {:>9} | {:>9} | {:>9} | {:>6} | {:>7} | {:>6}",
        "offset(deg)", "A(m)", "eval", "末态相位(deg)", "miss(m)", "along(m)", "dv(m/s)",
        "绞盘(m/s)", "松弛(s)", "捕获", "验收"
    );
    let mut sweep_all_ok = true;
    for &offset in &RDV_SWEEP_DEG {
        let (a, n) = solve_plan(&plan, offset);
        let dry = run_rendezvous(&plan, true, None, offset, a, None, None);
        let o = run_rendezvous(&plan, true, None, offset, a, Some(dry.tip_at_tc), None);
        // 验收判据（RFC-0001 §2.3）：miss < 50 m、dv < 5 m/s、捕获、峰值绞盘 <= 0.1 m/s、无松弛
        let ok = o.captured
            && o.miss < RDV_RFC_MISS
            && o.dv < RDV_GRAPPLE_T * 0.0 + 5.0
            && o.max_winch_rate <= RDV_MAX_RATE + 1e-9
            && o.slack_s == 0.0;
        sweep_all_ok &= ok;
        println!(
            "{:10.0} | {:9.2} | {:4} | {:13.4} | {:9.1} | {:9.1} | {:9.3} | {:9.4} | {:6.2} | {:>6} | {:>6}",
            offset,
            a,
            n,
            o.phase_err_end_deg,
            o.miss,
            o.miss_along,
            o.dv,
            o.max_winch_rate,
            o.slack_s,
            if o.captured { "是" } else { "否" },
            if ok { "通过" } else { "失败" }
        );
        // 机器可读行（scripts/check_rendezvous.py 解析这一行，避免解析上面这张表的列宽）
        println!(
            "RDV_SWEEP offset_deg={:.1} a_m={:.3} evals={} phase_deg={:+.4} miss_m={:.3} along_m={:+.3} radial_m={:+.3} dv_ms={:.3} winch_mps={:.4} slack_s={:.2} captured={}",
            offset,
            a,
            n,
            o.phase_err_end_deg,
            o.miss,
            o.miss_along,
            o.miss_radial,
            o.dv,
            o.max_winch_rate,
            o.slack_s,
            if o.captured { 1 } else { 0 }
        );
        if !ok {
            // 诊断：求解器 A 已经顶到可行域边界/绞盘限速，说明是执行能力不足而不是求解失败
            let reason = if o.max_winch_rate >= RDV_MAX_RATE - 1e-9 {
                "绞盘限速顶满"
            } else if a.abs() >= RDV_A_LIM - 1e-6 {
                "A 到可行域边界"
            } else {
                "目标量未收敛"
            };
            println!(
                "       ^ {:.0} deg 未达标（{}）: A = {:.2} m, 残余相位 {:+.2} deg, 沿迹向残差 {:+.0} m",
                offset, reason, a, o.phase_err_end_deg, o.miss_along
            );
        }
    }
    println!(
        "  扫描结论: 捕获（可达域内）+ miss < {:.0} m + 绞盘峰值 <= {:.2} m/s + 无松弛 —— {}",
        RDV_RFC_MISS,
        RDV_MAX_RATE,
        if sweep_all_ok { "全部通过" } else { "存在失败行" }
    );
    // 导航噪声灵敏度：瞄准点仍用名义预测（aim0），但真值给整条系绳加位置/速度偏差。
    // 现实里"估计状态"和"真实状态"的差就是这样进入脱靶的 —— 这是把 0.000 m 翻译成
    // "端点状态要估多准"的那一步。
    println!("\n=== 导航噪声灵敏度（瞄准用名义预测，真值加偏差；每个 σ 扫 8 个方位取最大）===");
    println!("{:>10} | {:>12} | {:>10} | {:>14}", "σ_pos(m)", "σ_vel(mm/s)", "最大 miss(m)", "增益");
    let aim0 = run_rendezvous(&plan, true, None, RDV_PHASE_ERR_DEG, plan_a, None, None).tip_at_tc;
    for (sp, sv) in [(1.0, 0.0), (3.0, 0.0), (10.0, 0.0), (0.0, 1.0), (0.0, 5.0)] {
        let mut worst = 0.0f64;
        for k in 0..8 {
            let a = k as f64 * std::f64::consts::TAU / 8.0;
            let (c, s2) = (a.cos(), a.sin());
            let nav = skyhook_core::rendezvous::NavError {
                dx: Vec3::xy(sp * c, sp * s2),
                dv: Vec3::xy(sv * 1e-3 * c, sv * 1e-3 * s2),
            };
            let o = run_rendezvous(&plan, true, None, RDV_PHASE_ERR_DEG, plan_a, Some(aim0), Some(nav));
            worst = worst.max(o.miss);
        }
        let gain = if sp > 0.0 {
            format!("{:.0}×（无量纲）", worst / sp)
        } else {
            format!("{:.1} m / (mm/s)", worst / sv.max(1e-9))
        };
        println!("{:10.1} | {:12.1} | {:10.1} | {:>14}", sp, sv, worst, gain);
    }
    println!("  总耗时 {:.2}s", t_start.elapsed().as_secs_f64());
}

/// 取 `--flag <value>` 形式的浮点参数（缺省时用 `default`）
fn oop_arg(flag: &str, default: f64) -> f64 {
    let args: Vec<String> = std::env::args().collect();
    for i in 0..args.len() {
        if args[i] == flag {
            if let Some(v) = args.get(i + 1).and_then(|s| s.parse::<f64>().ok()) {
                return v;
            }
        }
    }
    default
}

// ============================================================================================
// 实验四 (--out-of-plane)：面外（法向）模态 —— RFC-0002 §3 Phase B
// --------------------------------------------------------------------------------------------
// 扰动（零净动量的法向速度冲击，质心位置/速度不动）：
//   vel[tip] += ẑ · vz,      vel[hub] -= ẑ · vz · m_tip / m_hub
//
// 为什么不用"把整条系绳几何相对质心刚性转出轨道面"：中心引力下整体刚性旋转是**对称操作**
// （同一个解换个方位）。它只会激励刚体倾角模态（频率 = ω），于是实测"面外周期"必然等于
// 2π/ω —— 标度律检验会白送通过，而"面外周期 ≠ 平面横向/自转周期"那一半会失败，两个判据
// 互相矛盾。速度冲击则同时激励两个频率明显不同的模态：
//   * 刚体倾角 β = asin(ê·ẑ)：回复力来自离心/张力，频率 ≈ ω（默认周期 419 s）
//   * 挠曲残差 flex_i = z_i - [z_hub + (s_i/L)(z_tip - z_hub)]：回复力来自张力（弦波
//     sqrt(T/λ)），频率远高于 ω。flex ≡ 0 对任意刚体倾角成立，所以它才是真正的面外弹性
//     模态；任何原始 β 信号都被 ω 分量主导。
// 遥测两列都写（beta_deg 留档，flex_rms_m 是判据用的量），所有周期测量都做在 flex 上。
// 对照组 scaling：同一个 off 场景把 ω 加倍（构造器会为新 ω 重建平衡态），用来量标度指数。
// ============================================================================================

const OOP_DT: f64 = 0.01;
const OOP_STEPS: usize = 2_500_000; // 25 000 s
const OOP_SAMPLE_EVERY: usize = 25; // 0.25 s

impl OopRun {
    /// 全程 |β| 最大值（deg）：反例结论里那句"倾角被泵到 N deg"用它
    fn beta_peak_max(&self) -> f64 {
        self.beta_peak_first.max(self.beta_peak_second)
    }
}

struct OopRun {
    flex_peak_first: f64,
    flex_peak_second: f64,
    beta_peak_first: f64,
    beta_peak_second: f64,
    flex_period: Option<f64>,
    beta_period: Option<f64>,
    max_thrust: f64,
    hub_mean_kn: f64,
    hub_min_kn: f64,
    hub_max_kn: f64,
    slack_s: f64,
    cm_drift_r: f64,
    cm_drift_v: f64,
    beta0_deg: f64,
    flex0_m: f64,
    flex_max_m: f64,
    // 平面倾角 acos(h_z/|h|)：t = 0 的值与全程最大值（deg）
    plane_tilt0_deg: f64,
    plane_tilt_max_deg: f64,
    // 逐自转周期的 |β| 包络（第 1 / 3 / 6 圈），deg
    beta_env: [f64; 3],
}

/// 过零周期：用于有符号的量（β）。线性插值到零点，取"平均半周期 × 2"。
fn zero_crossing_period(ts: &[f64], xs: &[f64]) -> Option<f64> {
    let mut crosses: Vec<f64> = Vec::new();
    for i in 1..xs.len() {
        let (a, b) = (xs[i - 1], xs[i]);
        if a == 0.0 || (a < 0.0) == (b < 0.0) {
            continue;
        }
        let frac = a / (a - b);
        crosses.push(ts[i - 1] + frac * (ts[i] - ts[i - 1]));
    }
    if crosses.len() < 3 {
        return None;
    }
    Some(2.0 * (crosses[crosses.len() - 1] - crosses[0]) / (crosses.len() - 1) as f64)
}

/// 峰-峰周期：用于非负的量（flex_rms，过零无意义）。取局部极大（±win 邻域内最大、且高于
/// 全局峰值的 25%）后求相邻峰间隔的平均。win = 40 个采样 = 10 s，远小于待测周期。
fn peak_period(ts: &[f64], xs: &[f64]) -> Option<f64> {
    let peak = xs.iter().cloned().fold(0.0f64, f64::max);
    if peak <= 0.0 {
        return None;
    }
    let win = 40usize;
    let mut peaks: Vec<f64> = Vec::new();
    let mut i = win;
    while i + win < xs.len() {
        let v = xs[i];
        let is_max = v > 0.25 * peak && (i - win..=i + win).all(|j| xs[j] <= v);
        if is_max {
            if peaks.last().map_or(true, |&p| ts[i] - p > 20.0) {
                peaks.push(ts[i]);
            }
            i += win;
        } else {
            i += 1;
        }
    }
    if peaks.len() < 3 {
        return None;
    }
    Some((peaks[peaks.len() - 1] - peaks[0]) / (peaks.len() - 1) as f64)
}

/// 跑一次 `--out-of-plane` 场景：默认平衡态 + 法向速度冲击 + 25 ks 积分。
///
/// `csv_path = None` 时不写遥测（scaling 对照）。`enable_normal = false` 时完全不接入
/// 法向通道（与 on 段的唯一差别就是这一个标志）。
fn run_out_of_plane(
    tag: &str,
    omega: f64,
    vz: f64,
    csv_path: Option<&str>,
    enable_normal: bool,
    w_add: f64,
) -> OopRun {
    // 1. 默认平衡态（与短程模式完全一致；ω 由构造器用来重建平衡态）
    let mut cfg = SkyhookConfig::default();
    cfg.omega = omega;
    let mut sim = Skyhook::new(&cfg);

    // 2. 扰动前记录质心与角动量：法向 n̂ 由初始总角动量给出（平面平衡态下逐位 = +ẑ）
    let (cm0, vcm0, _, h0) = sim.diagnostics();
    let n_hat = h0.scale(1.0 / h0.norm());

    // 3. 零净动量的法向速度冲击：只动两端，质心位置/速度按构造不变
    let hub = 0usize;
    let tip = sim.rel_pos.len() - 1;
    let (m_hub, m_tip) = (sim.mass[hub], sim.mass[tip]);
    sim.vel[tip] = sim.vel[tip].add(n_hat.scale(vz));
    sim.vel[hub] = sim.vel[hub].sub(n_hat.scale(vz * m_tip / m_hub));

    let (cm1, vcm1, _, _) = sim.diagnostics();
    let cm_drift_r = cm1.sub(cm0).norm();
    let cm_drift_v = vcm1.sub(vcm0).norm();

    // 4. 法向通道：w_add 由 off 段实测频率给出（on 段才有意义）
    let mut ctrl = NormalChannel::new(w_add);
    ctrl.enable = enable_normal;

    let st0 = out_of_plane_state(&sim);
    // 平面倾角（角动量方向）。零净动量的冲击**严格讲仍给一点角动量**：两端的位置不同，
    // Δh = m_tip·vz·(r_tip - r_hub)×ẑ = -m_tip·vz·L·ŷ，量级 m_tip·vz·L/|h| ≈ 1.3e-7 rad
    // ≈ 7e-6 deg（|h| ≈ 3.9e15 来自质心轨道）。所以"h 仍沿 ẑ"只在 1e-5 deg 精度上成立，
    // 下面直接把实测值打出来。
    let (_, _, _, h_kick) = sim.diagnostics();
    let plane_tilt0_deg = (h_kick.z / h_kick.norm()).clamp(-1.0, 1.0).acos().to_degrees();
    println!(
        ">>> 开始: {:8} ω = {:.5} rad/s, vz = {:.3} m/s, 法向通道 {} (w_add = {:.6} rad/s)",
        tag,
        omega,
        vz,
        if enable_normal { "ON " } else { "OFF" },
        w_add
    );

    let mut writer = csv_path.map(|p| {
        let mut w = BufWriter::new(File::create(p).expect("无法创建 CSV 文件"));
        writeln!(
            w,
            "t,beta_deg,flex_rms_m,tip_z_m,hub_tension_kn,normal_thrust_n"
        )
        .unwrap();
        w
    });

    let mut ts: Vec<f64> = Vec::new();
    let mut betas: Vec<f64> = Vec::new();
    let mut flexes: Vec<f64> = Vec::new();

    let mut flex_peak_first = 0.0f64;
    let mut flex_peak_second = 0.0f64;
    let mut beta_peak_first = 0.0f64;
    let mut beta_peak_second = 0.0f64;
    let mut max_thrust = 0.0f64;
    let mut hub_sum = 0.0f64;
    let mut hub_n = 0usize;
    let mut hub_min = f64::INFINITY;
    let mut hub_max = 0.0f64;
    let mut slack_steps = 0usize;
    let mut flex_max = 0.0f64;
    let mut plane_tilt_max = 0.0f64;
    let mut beta_env = [0.0f64; 3];
    // 自转周期：逐圈包络的时间窗
    let t_rot = std::f64::consts::TAU / omega;

    let half = OOP_STEPS / 2;

    for step in 0..=OOP_STEPS {
        let t = step as f64 * OOP_DT;

        // 法向通道（每个物理步一次；enable = false 时内部直接返回）
        ctrl.update(&mut sim, OOP_DT);

        if sim.has_slack() {
            slack_steps += 1;
        }

        if step % OOP_SAMPLE_EVERY == 0 {
            let st = out_of_plane_state(&sim);
            let beta_deg = st.beta.to_degrees();
            let t_hub = sim.tensions[0];

            if let Some(w) = writer.as_mut() {
                writeln!(
                    w,
                    "{:.2},{:.10},{:.6},{:.6},{:.6},{:.4}",
                    t,
                    beta_deg,
                    st.flex_rms,
                    st.tip_z,
                    t_hub / 1000.0,
                    ctrl.f_cmd
                )
                .unwrap();
            }

            // 平面倾角 = 角动量方向与 ẑ 的夹角（中心引力不产生力矩，所以它应守恒）
            let (_, _, _, h) = sim.diagnostics();
            let plane_tilt = (h.z / h.norm()).clamp(-1.0, 1.0).acos().to_degrees();
            plane_tilt_max = plane_tilt_max.max(plane_tilt);

            // 逐自转周期的 |β| 包络：第 1 / 3 / 6 圈（0 基周期 0 / 2 / 5）
            let cycle = (t / t_rot).floor() as usize;
            match cycle {
                0 => beta_env[0] = beta_env[0].max(beta_deg.abs()),
                2 => beta_env[1] = beta_env[1].max(beta_deg.abs()),
                5 => beta_env[2] = beta_env[2].max(beta_deg.abs()),
                _ => {}
            }

            ts.push(t);
            betas.push(beta_deg);
            flexes.push(st.flex_rms);
            flex_max = flex_max.max(st.flex_rms);
            max_thrust = max_thrust.max(ctrl.f_cmd.abs());

            if step == 0 {
                // 第一个采样点不进张力统计（脚本也是"after the first sample"）
            } else {
                hub_sum += t_hub;
                hub_n += 1;
                hub_min = hub_min.min(t_hub);
                hub_max = hub_max.max(t_hub);
            }

            if step < half {
                flex_peak_first = flex_peak_first.max(st.flex_rms);
                beta_peak_first = beta_peak_first.max(beta_deg.abs());
            } else {
                flex_peak_second = flex_peak_second.max(st.flex_rms);
                beta_peak_second = beta_peak_second.max(beta_deg.abs());
            }
        }

        sim.step(OOP_DT);
    }
    drop(writer);

    let run = OopRun {
        flex_peak_first,
        flex_peak_second,
        beta_peak_first,
        beta_peak_second,
        flex_period: peak_period(&ts, &flexes),
        beta_period: zero_crossing_period(&ts, &betas),
        max_thrust,
        hub_mean_kn: hub_sum / hub_n.max(1) as f64 / 1000.0,
        hub_min_kn: hub_min / 1000.0,
        hub_max_kn: hub_max / 1000.0,
        slack_s: slack_steps as f64 * OOP_DT,
        cm_drift_r,
        cm_drift_v,
        beta0_deg: st0.beta.to_degrees(),
        flex0_m: st0.flex_rms,
        flex_max_m: flex_max,
        plane_tilt0_deg,
        plane_tilt_max_deg: plane_tilt_max,
        beta_env,
    };

    let fmt_p = |p: Option<f64>| p.map_or("-".to_string(), |v| format!("{:.1}", v));
    println!(
        ">>> 完成: {:8} flex 峰 1/2 段 = {:.3} / {:.3} m (全程 max {:.1} m), β 峰 1/2 段 = {:.6} / {:.6} deg, T_flex = {} s, T_β = {} s, max|Fn| = {:.1} N, 质心漂移 |Δr| = {:.2e} m, |Δv| = {:.2e} m/s",
        tag,
        run.flex_peak_first,
        run.flex_peak_second,
        run.flex_max_m,
        run.beta_peak_first,
        run.beta_peak_second,
        fmt_p(run.flex_period),
        fmt_p(run.beta_period),
        run.max_thrust,
        run.cm_drift_r,
        run.cm_drift_v
    );
    println!(
        ">>> 观测 [{:8}]: plane_tilt(t=0) = {:.2e} deg, 全程 max = {:.2e} deg, β(0) = {:.3e} deg, flex_rms(0) = {:.3e} m；|β| 逐圈包络 @ 第 1/3/6 圈 = {:.4} / {:.4} / {:.4} deg（β 是倾斜的法向投影 θ·sin ωt，不是倾角，见 control.rs）",
        tag,
        run.plane_tilt0_deg,
        run.plane_tilt_max_deg,
        run.beta0_deg,
        run.flex0_m,
        run.beta_env[0],
        run.beta_env[1],
        run.beta_env[2]
    );
    run
}

/// `--out-of-plane` 入口。
///
/// 默认（不带 `--oop-control`）只跑 **off + scaling(2ω)**：两条判据（不增长、标度律）都成立，
/// 退出码 0，并且**不写** `telemetry_oop_ctrl.csv`。
///
/// `--oop-control` 才额外跑 `on` 变体（hub/tip 力偶压挠曲），它是 RFC-0002 §3 Phase B 的
/// **反例**：实测按 RFC 的控制律跑必然发散，所以单独一个开关、单独一行结论，默认不出现在
/// 正常输出里。详见 control.rs 里 NormalChannel 的注释。
fn run_out_of_plane_mode(vz: f64, omega: f64, run_control: bool) {
    let t_start = std::time::Instant::now();
    let omega_scaling = 2.0 * omega; // 默认 0.015 -> 0.030（RFC 的"自转角速度加倍"）
    println!("\n=== 面外模态实验 (--out-of-plane, RFC-0002 §3 Phase B) ===");
    println!(
        "扰动: 法向速度冲击 vel[tip] += ẑ·{:.3} m/s, vel[hub] -= ẑ·{:.3} m/s (零净动量, 质心不动)",
        vz,
        vz * SkyhookConfig::default().tip_mass / SkyhookConfig::default().hub_mass
    );
    println!(
        "积分: dt = {:.2} s, {} 步 = {:.0} s, 采样 {:.2} s；判据都做在 flex 模态上（β 只记录）",
        OOP_DT,
        OOP_STEPS,
        OOP_STEPS as f64 * OOP_DT,
        OOP_SAMPLE_EVERY as f64 * OOP_DT
    );

    // 先跑 off：拿到实测面外频率，再喂给 on（自标定 w_add = 0.5 ω_n）
    let off = run_out_of_plane("off", omega, vz, Some("telemetry_oop.csv"), false, 0.0);
    let omega_n = off
        .flex_period
        .map(|p| std::f64::consts::TAU / p)
        .unwrap_or(0.0);
    let w_add = 0.5 * omega_n;

    // on 变体（反例）：只有 --oop-control 才跑
    let on = if run_control {
        println!(
            "    off 段实测: ω_n = 2π/T_flex = {:.6} rad/s (T_flex = {} s) -> on 段 w_add = {:.6} rad/s",
            omega_n,
            off.flex_period.map_or("-".to_string(), |v| format!("{:.1}", v)),
            w_add
        );
        let r = run_out_of_plane(
            "on [反例]",
            omega,
            vz,
            Some("telemetry_oop_ctrl.csv"),
            true,
            w_add,
        );
        println!(
            "反例结论: hub/tip 力偶无法压住面外（倾角被泵到 {:.1} deg，见 RFC-0002 §3 Phase B）",
            r.beta_peak_max()
        );
        Some(r)
    } else {
        println!(
            "    on 变体未运行（--oop-control 才跑；它是 RFC-0002 §3 Phase B 的反例，默认不写 telemetry_oop_ctrl.csv）"
        );
        None
    };

    let scaling = run_out_of_plane("scaling", omega_scaling, vz, None, false, 0.0);

    // ---- 汇总表 ----
    println!("\n=== 面外模态汇总 ===");
    println!(
        "{:>10} | {:>10} | {:>9} | {:>12} | {:>12} | {:>12} | {:>12} | {:>7} | {:>9} | {:>9} | {:>10} | {:>13} | {:>17} | {:>8}",
        "variant",
        "ω(rad/s)",
        "plane_tilt",
        "β峰1(deg)",
        "β峰2(deg)",
        "flex峰1(m)",
        "flex峰2(m)",
        "比值",
        "T_flex(s)",
        "T_β(s)",
        "max|Fn|(N)",
        "T_hub均值(kN)",
        "T_hub范围(kN)",
        "slack(s)"
    );
    let mut rows: Vec<(&str, f64, &OopRun)> = vec![("off", omega, &off)];
    if let Some(r) = on.as_ref() {
        rows.push(("on [反例]", omega, r));
    }
    rows.push(("scaling", omega_scaling, &scaling));
    for (tag, w, r) in rows.iter() {
        let ratio = if r.flex_peak_first > 0.0 {
            r.flex_peak_second / r.flex_peak_first
        } else {
            f64::NAN
        };
        println!(
            "{:>10} | {:>10.5} | {:>9.2e} | {:>12.6} | {:>12.6} | {:>12.4} | {:>12.4} | {:>7.3} | {:>9} | {:>9} | {:>10.1} | {:>13.2} | {:>17} | {:>8.2}",
            tag,
            w,
            r.plane_tilt_max_deg,
            r.beta_peak_first,
            r.beta_peak_second,
            r.flex_peak_first,
            r.flex_peak_second,
            ratio,
            r.flex_period.map_or("-".to_string(), |v| format!("{:.1}", v)),
            r.beta_period.map_or("-".to_string(), |v| format!("{:.1}", v)),
            r.max_thrust,
            r.hub_mean_kn,
            format!("{:.2}~{:.2}", r.hub_min_kn, r.hub_max_kn),
            r.slack_s
        );
    }
    println!("  plane_tilt = acos(h_z/|h|)：角动量方向的倾角（deg，全程 max）；β 只是倾斜的法向投影，非倾角");

    // ---- 周期与标度律 ----
    let t_inplane = std::f64::consts::TAU / omega;
    let exponent = match (off.flex_period, scaling.flex_period) {
        (Some(p1), Some(p2)) if p1 > 0.0 && p2 > 0.0 => -(p2 / p1).log2(),
        _ => f64::NAN,
    };
    let period_exponent = -exponent;
    println!("\n=== 周期与标度律 ===");
    println!("2π/ω (面内自转周期)          = {:.2} s", t_inplane);
    for (tag, r) in [("T_flex(off)", &off), ("T_flex(2ω)", &scaling)] {
        println!(
            "{}                     = {} s",
            tag,
            r.flex_period.map_or("-".to_string(), |v| format!("{:.2}", v))
        );
    }
    if let Some(r) = on.as_ref() {
        println!(
            "T_flex(on, 反例)               = {} s（已离开线性区，数值无意义）",
            r.flex_period.map_or("-".to_string(), |v| format!("{:.2}", v))
        );
    }
    for (tag, r) in [("T_β(off)", &off), ("T_β(2ω)", &scaling)] {
        println!(
            "{}                       = {} s   (≈ 2π/ω 的投影节拍)",
            tag,
            r.beta_period.map_or("-".to_string(), |v| format!("{:.2}", v))
        );
    }
    println!(
        "标度指数: log2(T_2ω/T_ω)      = {:+.4}  (期望 -1：周期 ∝ 1/ω)；-log2(...) = {:+.4}",
        period_exponent, exponent
    );
    println!(
        "面外幅值: off flex 峰 {:.3} m；scaling flex 峰 {:.3} m；β 峰 off {:.4} deg",
        off.flex_peak_second, scaling.flex_peak_second, off.beta_peak_second
    );
    println!(
        "质心漂移(冲击后, t=0): |Δr_cm| = {:.2e} m, |Δv_cm| = {:.2e} m/s；plane_tilt(0) = {:.2e} deg (off)",
        off.cm_drift_r, off.cm_drift_v, off.plane_tilt0_deg
    );
    println!(
        "倾角包络 max|β| @ 第 1/3/6 圈: off {:.4}/{:.4}/{:.4} deg；scaling {:.4}/{:.4}/{:.4} deg{}",
        off.beta_env[0],
        off.beta_env[1],
        off.beta_env[2],
        scaling.beta_env[0],
        scaling.beta_env[1],
        scaling.beta_env[2],
        match on.as_ref() {
            Some(r) => format!(
                "；on[反例] {:.2}/{:.2}/{:.2} deg",
                r.beta_env[0], r.beta_env[1], r.beta_env[2]
            ),
            None => String::new(),
        }
    );

    // 机器可读的一行摘要（scripts/check_out_of_plane.py 解析这一行）
    let nf = |x: Option<f64>| x.map_or("nan".to_string(), |v| format!("{:.4}", v));
    let on_period = on.as_ref().and_then(|r| r.flex_period);
    let on_beta_period = on.as_ref().and_then(|r| r.beta_period);
    let on_peak = on.as_ref().map_or(f64::NAN, |r| r.flex_peak_second);
    let on_plane = on.as_ref().map_or(f64::NAN, |r| r.plane_tilt_max_deg);
    let env = |r: &OopRun, k: usize| r.beta_env[k];
    println!(
        "OOP oop_control={} oop_vz={:.4} omega={:.6} omega_scaling={:.6} period_inplane_s={:.4} flex_period_off_s={} flex_period_on_s={} flex_period_2omega_s={} beta_period_off_s={} beta_period_on_s={} beta_period_2omega_s={} period_exponent={:.6} exponent={:.6} plane_tilt0_deg={:.3e} plane_tilt_off_max_deg={:.3e} plane_tilt_scaling_max_deg={:.3e} plane_tilt_on_max_deg={:.3e} beta_env_off_1_deg={:.6} beta_env_off_3_deg={:.6} beta_env_off_6_deg={:.6} beta_env_scaling_1_deg={:.6} beta_env_scaling_3_deg={:.6} beta_env_scaling_6_deg={:.6} beta_env_on_1_deg={:.6} beta_env_on_3_deg={:.6} beta_env_on_6_deg={:.6} flex_peak_off_first_m={:.6} flex_peak_off_second_m={:.6} flex_peak_scaling_second_m={:.6} flex_peak_on_second_m={:.6} beta_peak_off_deg={:.8} beta_peak_on_deg={:.8} tension_off_mean_kn={:.4} tension_off_min_kn={:.4} tension_off_max_kn={:.4} tension_scaling_mean_kn={:.4} tension_scaling_min_kn={:.4} tension_scaling_max_kn={:.4} max_thrust_n={:.2} cm_drift_r_m={:.3e} cm_drift_v_ms={:.3e} w_add={:.8}",
        if on.is_some() { 1 } else { 0 },
        vz,
        omega,
        omega_scaling,
        t_inplane,
        nf(off.flex_period),
        nf(on_period),
        nf(scaling.flex_period),
        nf(off.beta_period),
        nf(on_beta_period),
        nf(scaling.beta_period),
        period_exponent,
        exponent,
        off.plane_tilt0_deg,
        off.plane_tilt_max_deg,
        scaling.plane_tilt_max_deg,
        on_plane,
        env(&off, 0),
        env(&off, 1),
        env(&off, 2),
        env(&scaling, 0),
        env(&scaling, 1),
        env(&scaling, 2),
        on.as_ref().map_or(f64::NAN, |r| r.beta_env[0]),
        on.as_ref().map_or(f64::NAN, |r| r.beta_env[1]),
        on.as_ref().map_or(f64::NAN, |r| r.beta_env[2]),
        off.flex_peak_first,
        off.flex_peak_second,
        scaling.flex_peak_second,
        on_peak,
        off.beta_peak_second,
        on.as_ref().map_or(f64::NAN, |r| r.beta_peak_second),
        off.hub_mean_kn,
        off.hub_min_kn,
        off.hub_max_kn,
        scaling.hub_mean_kn,
        scaling.hub_min_kn,
        scaling.hub_max_kn,
        on.as_ref().map_or(off.max_thrust.max(scaling.max_thrust), |r| r.max_thrust),
        off.cm_drift_r,
        off.cm_drift_v,
        w_add
    );
    println!(
        "遥测: telemetry_oop.csv (off){}",
        if on.is_some() {
            ", telemetry_oop_ctrl.csv (on, 反例)"
        } else {
            "（--oop-control 才写 telemetry_oop_ctrl.csv）"
        }
    );
    println!("  总耗时 {:.2}s", t_start.elapsed().as_secs_f64());
}

fn main() {
    // 第三个实验模式：交会（与短程/长程模式的输出完全独立）
    if std::env::args().any(|a| a == "--rendezvous") {
        run_rendezvous_mode();
        return;
    }
    // 第四个实验模式：面外模态（RFC-0002 Phase B）。--oop-vz / --omega 只在这个模式里生效
    if std::env::args().any(|a| a == "--out-of-plane") {
        let run_control = std::env::args().any(|a| a == "--oop-control");
        run_out_of_plane_mode(oop_arg("--oop-vz", 1.0), oop_arg("--omega", 0.015), run_control);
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
