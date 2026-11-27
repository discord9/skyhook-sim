mod control;
mod physics;

use control::HierarchicalController;
use physics::{Skyhook, SkyhookConfig, Vec2, MU, R_EARTH};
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

fn main() {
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
