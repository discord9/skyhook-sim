mod control;
mod physics;

use control::HierarchicalController;
use physics::{Skyhook, SkyhookConfig, Vec2, R_EARTH};
use std::fs::File;
use std::io::{BufWriter, Write};

fn run_experiment(name: &str, enable_spinal: bool, enable_brain: bool, csv_path: &str) {
    let cfg = SkyhookConfig::default();
    let seg_len = cfg.total_len / cfg.n_segments as f64;
    let mut sim = Skyhook::new(&cfg);
    let mut ctrl = HierarchicalController::new(cfg.altitude, seg_len);
    ctrl.enable_spinal = enable_spinal;
    ctrl.enable_brain = enable_brain;
    // 脊髓层标称张力取自平衡态；捕获后不再改写，避免给控制回路一个阶跃扰动
    ctrl.t_nom = sim.t_nominal;

    let dt = 0.01;
    let total_steps = 30_000; // 300 秒
    // 设计相位捕获：系绳绕质心转过 pi 后指向地球（默认配置 t ~ 209.4 s）
    let capture_step = (std::f64::consts::PI / cfg.omega / dt).round() as usize;
    let peak_window_end = capture_step + 2_000; // 捕获后 20 s

    let mut slack_steps_pre = 0usize;
    let mut slack_steps_post = 0usize;
    let mut peak_hub_after_capture = 0.0f64;

    let file = File::create(csv_path).expect("无法创建 CSV 文件");
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "t,t_hub_kn,t_tip_kn,l0_m,cm_alt_km,energy_gj,slack,hub_thrust_n"
    )
    .unwrap();

    println!("
=== 实验: {} (Spinal={}, Brain={}) ===", name, enable_spinal, enable_brain);
    println!("{:>6} | {:>10} | {:>10} | {:>9} | {:>10}", "t(s)", "T_hub(kN)", "T_tip(kN)", "L0(m)", "CM_Alt(km)");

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

        // 每 0.5 秒写入一次遥测 CSV
        if step % 50 == 0 {
            let (cm_pos, _, energy, _) = sim.diagnostics();
            let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
            let t_hub = sim.tensions[0] / 1000.0;
            let t_tip = sim.tensions[sim.tensions.len() - 1] / 1000.0;
            writeln!(
                writer,
                "{:.2},{:.3},{:.3},{:.2},{:.4},{:.6},{},{:.2}",
                t,
                t_hub,
                t_tip,
                sim.rest_len[0],
                cm_alt_km,
                energy / 1e9,
                if is_slack { 1 } else { 0 },
                sim.hub_thrust.norm()
            )
            .unwrap();
        }

        if step % 2_000 == 0 {
            let (cm_pos, _, _, _) = sim.diagnostics();
            let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
            println!(
                "{:6.1} | {:10.2} | {:10.2} | {:9.1} | {:10.3}",
                t,
                sim.tensions[0] / 1000.0,
                sim.tensions[sim.tensions.len() - 1] / 1000.0,
                sim.rest_len[0],
                cm_alt_km
            );
        }

        // 分层控制更新（捕获后才接通）
        if step >= capture_step {
            ctrl.update_spinal(&mut sim, dt);
            if step % 100 == 0 {
                ctrl.update_brain(&mut sim);
            }
        }

        sim.step(dt);
    }

    let (cm_pos, _, _, _) = sim.diagnostics();
    let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
    println!(
        "汇总 [{}]: 松弛 捕获前 {:.2}s / 捕获后 {:.2}s (合计 {:.2}s), 捕获后20s主站峰值张力 {:.2} kN, 末态质心高度 {:.3} km, 遥测: {}",
        name,
        slack_steps_pre as f64 * dt,
        slack_steps_post as f64 * dt,
        (slack_steps_pre + slack_steps_post) as f64 * dt,
        peak_hub_after_capture / 1000.0,
        cm_alt_km,
        csv_path
    );
}

fn main() {
    run_experiment("无控制基线 (Baseline)", false, false, "telemetry_baseline.csv");
    run_experiment("脊髓层无源阻尼 (Spinal ON)", true, false, "telemetry_spinal.csv");
    run_experiment("全分层控制 (Spinal + Brain)", true, true, "telemetry_full.csv");
}
