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

    let dt = 0.01;
    let total_steps = 30_000; // 300 秒
    let mut slack_steps = 0usize;

    let file = File::create(csv_path).expect("无法创建 CSV 文件");
    let mut writer = BufWriter::new(file);
    writeln!(writer, "t,t_hub_kn,t_tip_kn,l0_m,cm_alt_km,energy_gj,slack").unwrap();

    println!("
=== 实验: {} (Spinal={}, Brain={}) ===", name, enable_spinal, enable_brain);
    println!("{:>6} | {:>10} | {:>10} | {:>9} | {:>10}", "t(s)", "T_hub(kN)", "T_tip(kN)", "L0(m)", "CM_Alt(km)");

    for step in 0..=total_steps {
        let t = step as f64 * dt;

        // t = 100s 触发末端捕获载荷冲击
        if step == 10_000 {
            ctrl.t_nom = sim.tensions[0];
            sim.capture_payload(2_000.0, Vec2::new(-40.0, 30.0));
            println!(">>> t = 100.0s: 触发 2t 载荷捕获冲击 (dv_err = 50 m/s) <<<");
        }

        let is_slack = sim.has_slack();
        if step > 10_000 && is_slack {
            slack_steps += 1;
        }

        // 每 0.5 秒写入一次遥测 CSV
        if step % 50 == 0 {
            let (cm_pos, _, energy, _) = sim.diagnostics();
            let cm_alt_km = (cm_pos.norm() - R_EARTH) / 1000.0;
            let t_hub = sim.tensions[0] / 1000.0;
            let t_tip = sim.tensions[sim.tensions.len() - 1] / 1000.0;
            writeln!(
                writer,
                "{:.2},{:.3},{:.3},{:.2},{:.4},{:.6},{}",
                t,
                t_hub,
                t_tip,
                sim.rest_len[0],
                cm_alt_km,
                energy / 1e9,
                if is_slack { 1 } else { 0 }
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

        // 分层控制更新
        if step >= 10_000 {
            ctrl.update_spinal(&mut sim, dt);
            if step % 100 == 0 {
                ctrl.update_brain(&mut sim);
            }
        }

        sim.step(dt);
    }

    println!(
        "完成! 冲击后松弛总步数: {} ({:.2}s), 遥测已导出至 {}",
        slack_steps,
        slack_steps as f64 * dt,
        csv_path
    );
}

fn main() {
    run_experiment("无控制基线 (Baseline)", false, false, "telemetry_baseline.csv");
    run_experiment("脊髓层无源阻尼 (Spinal ON)", true, false, "telemetry_spinal.csv");
    run_experiment("全分层控制 (Spinal + Brain)", true, true, "telemetry_full.csv");
}
