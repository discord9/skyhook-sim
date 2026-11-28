use skyhook_core::control::HierarchicalController;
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
