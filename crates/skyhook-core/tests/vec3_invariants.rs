//! RFC-0002 Phase A 的 3D 物理不变量（`Vec2 -> Vec3` 的类型迁移验收）。
//!
//! 判据全部是 3D 自己的物理量（RFC-0002 §2），不是"2D 输出逐位复现"：
//! - 平面场景不许长出 z 自由度（没有面外力）；
//! - 整体刚性旋转后轨迹必须一致（力场各向同性、没有硬编码坐标系假设）；
//! - 角动量**矢量**守恒（`cross` 从标量改成矢量没错、外力是中心力）；
//! - 无控能量守恒（积分器没被改坏）；
//! - 平衡态张力仍等于解析值（初始条件构造没被改坏）。
//!
//! 全部 std-only、确定性（同一份 f64 运算、同一台机器上逐位可复现）。

use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec3, MU};

const DT: f64 = 0.01;
/// 短程回放的步数（60 s）
const STEPS_60S: usize = 6_000;
/// 无控守恒检验的步数（300 s）
const STEPS_300S: usize = 30_000;

/// 一次回放：返回 (能量 J, |h| kg·m²/s, 各段张力 N)
fn replay(steps: usize) -> (f64, f64, Vec<f64>) {
    let cfg = SkyhookConfig::default();
    let mut sim = Skyhook::new(&cfg);
    for _ in 0..steps {
        sim.step(DT);
    }
    let (_, _, energy, h) = sim.diagnostics();
    (energy, h.norm(), sim.tensions.clone())
}

/// Rodrigues 旋转矩阵（行主序，绕单位轴 `axis` 转 `angle` 弧度）。
fn rotation(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let (x, y, z) = (axis[0] / n, axis[1] / n, axis[2] / n);
    let (c, s) = (angle.cos(), angle.sin());
    let t = 1.0 - c;
    [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]
}

fn apply(r: &[[f64; 3]; 3], v: Vec3) -> Vec3 {
    Vec3::new(
        r[0][0] * v.x + r[0][1] * v.y + r[0][2] * v.z,
        r[1][0] * v.x + r[1][1] * v.y + r[1][2] * v.z,
        r[2][0] * v.x + r[2][1] * v.y + r[2][2] * v.z,
    )
}

/// 把整个初始状态（origin / 所有 rel_pos / 所有 vel）刚性旋转后回放同样步数。
/// `origin` 与 `rel_pos` 必须一起转：绝对位置 r = origin + rel_pos，旋转对两者线性。
fn replay_rotated(rot: &[[f64; 3]; 3], steps: usize) -> (f64, f64, Vec<f64>) {
    let cfg = SkyhookConfig::default();
    let mut sim = Skyhook::new(&cfg);
    sim.origin = apply(rot, sim.origin);
    for p in sim.rel_pos.iter_mut() {
        *p = apply(rot, *p);
    }
    for v in sim.vel.iter_mut() {
        *v = apply(rot, *v);
    }
    sim.compute_accelerations();
    for _ in 0..steps {
        sim.step(DT);
    }
    let (_, _, energy, h) = sim.diagnostics();
    (energy, h.norm(), sim.tensions.clone())
}

// ------------------------------------------------------------------------------------------
// 1. 平面场景不许出现面外分量
// ------------------------------------------------------------------------------------------

/// 排除"多了个 z 自由度就被某个漏改的项顶出平面"（例如把某个 2D 分量当 z 写错、
/// 或给 z 加了非零的初始值/外力）。
#[test]
fn planar_stays_planar() {
    let cfg = SkyhookConfig::default();
    let mut sim = Skyhook::new(&cfg);
    // 与 CLI / wasm / desktop 同一处捕获：平面速度误差
    sim.capture_payload(2_000.0, Vec3::xy(-40.0, 30.0));

    let n = sim.rel_pos.len();
    assert_eq!(n, cfg.n_segments + 1);
    let zero = 0.0f64.to_bits();

    for step in 0..STEPS_60S {
        sim.step(DT);
        for i in 0..n {
            assert_eq!(
                sim.rel_pos[i].z.to_bits(),
                zero,
                "t={:.2}s 节点 {} 的 z = {:?} 不是 +0.0（出现了面外位移）",
                (step + 1) as f64 * DT,
                i,
                sim.rel_pos[i].z
            );
            assert_eq!(
                sim.vel[i].z.to_bits(),
                zero,
                "t={:.2}s 节点 {} 的 vz = {:?} 不是 +0.0（出现了面外速度）",
                (step + 1) as f64 * DT,
                i,
                sim.vel[i].z
            );
        }
        // 浮动原点也必须留在轨道面内
        assert_eq!(sim.origin.z.to_bits(), zero, "浮动原点跑出面外");
    }
    // 平面场景的角动量矢量只该有 z 分量
    let (_, _, _, h) = sim.diagnostics();
    eprintln!(
        "[planar_stays_planar] 60 s 后 h = ({:?}, {:?}, {:.6e})，所有 z / vz 逐位为 +0.0",
        h.x, h.y, h.z
    );
    assert_eq!(h.x.to_bits(), zero);
    assert_eq!(h.y.to_bits(), zero);
}

// ------------------------------------------------------------------------------------------
// 2. 旋转对称性
// ------------------------------------------------------------------------------------------

/// 排除"硬编码的坐标系假设、非各向同性的力"：整体绕任意过地心的轴刚性旋转后，
/// 轨迹在旋转后坐标下必须一致（能量 / |h| / 各段张力）。
#[test]
fn rotation_symmetry() {
    let (e0, h0, t0) = replay(STEPS_60S);
    // 张力的相对误差用标称主站张力归一（各段张力都在 91~227 kN 量级，t_nom 是自然尺度）
    let t_scale = Skyhook::new(&SkyhookConfig::default()).t_nominal;
    eprintln!(
        "[rotation_symmetry] 基准（未旋转，60 s）: E = {:.9e} J, |h| = {:.9e}, T0 = {:.3} kN, T_last = {:.3} kN",
        e0,
        h0,
        t0[0] / 1e3,
        t0[t0.len() - 1] / 1e3
    );

    let angle = 37.0f64.to_radians();
    let cases: [(&str, [f64; 3]); 3] = [
        ("绕 x 轴", [1.0, 0.0, 0.0]),
        ("绕 y 轴", [0.0, 1.0, 0.0]),
        ("绕倾斜轴 (1,2,3)/|·|", [1.0, 2.0, 3.0]),
    ];

    let (mut worst_e, mut worst_h, mut worst_t) = (0.0f64, 0.0f64, 0.0f64);
    for (label, axis) in cases {
        let rot = rotation(axis, angle);
        let (e1, h1, t1) = replay_rotated(&rot, STEPS_60S);
        let de = (e1 - e0).abs() / e0.abs();
        let dh = (h1 - h0).abs() / h0.abs();
        let dt_max = t0
            .iter()
            .zip(t1.iter())
            .map(|(a, b)| (a - b).abs() / t_scale)
            .fold(0.0f64, f64::max);
        eprintln!(
            "[rotation_symmetry] {} 37°: |ΔE|/E = {:.3e}, |Δ|h||/|h| = {:.3e}, 最大段张力偏差/ t_nom = {:.3e}",
            label, de, dh, dt_max
        );
        worst_e = worst_e.max(de);
        worst_h = worst_h.max(dh);
        worst_t = worst_t.max(dt_max);
    }
    eprintln!(
        "[rotation_symmetry] 三者最坏值: energy {:.3e} (< 1e-9), |h| {:.3e} (< 1e-9), 段张力 {:.3e} (< 1e-6)",
        worst_e, worst_h, worst_t
    );

    assert!(worst_e < 1e-9, "旋转后能量相对偏差 {:.3e} 超过 1e-9", worst_e);
    assert!(worst_h < 1e-9, "旋转后 |h| 相对偏差 {:.3e} 超过 1e-9", worst_h);
    assert!(
        worst_t < 1e-6,
        "旋转后段张力相对偏差 {:.3e} 超过 1e-6",
        worst_t
    );
}

// ------------------------------------------------------------------------------------------
// 3. 角动量矢量守恒
// ------------------------------------------------------------------------------------------

/// 排除"cross 仍是平面标量/用错分量"以及"漏写力矩项、外力非中心"：
/// 无控 300 s 内 h 的模与方向都必须守恒。
#[test]
fn angular_momentum_vector() {
    let cfg = SkyhookConfig::default();
    let mut sim = Skyhook::new(&cfg);
    let (_, _, _, h0) = sim.diagnostics();
    for _ in 0..STEPS_300S {
        sim.step(DT);
    }
    let (_, _, _, h1) = sim.diagnostics();

    let n0 = h0.norm();
    let rel_change = h1.sub(h0).norm() / n0;
    // 方向的夹角：|h0 × h1| / (|h0||h1|) = sin(θ)，小角度下即 θ（rad）
    let sin_dir = h0.cross(h1).norm() / (n0 * h1.norm());
    let dir_rad = sin_dir.asin();
    // 题目要求的叉积判据（用 |h0|² 归一）
    let cross_rel = h0.cross(h1).norm() / (n0 * n0);

    eprintln!(
        "[angular_momentum_vector] h0 = ({:.9e}, {:.9e}, {:.9e}) kg·m²/s, |h0| = {:.9e}",
        h0.x, h0.y, h0.z, n0
    );
    eprintln!(
        "[angular_momentum_vector] 300 s: |Δh|/|h| = {:.3e}, 方向变化 = {:.3e} rad, |h0×h1|/|h0|² = {:.3e}",
        rel_change, dir_rad, cross_rel
    );

    assert!(rel_change < 1e-12, "|Δh|/|h| = {:.3e} 超过 1e-12", rel_change);
    assert!(dir_rad < 1e-9, "方向变化 {:.3e} rad 超过 1e-9", dir_rad);
    assert!(cross_rel < 1e-9, "|h0×h1|/|h0|² = {:.3e} 超过 1e-9", cross_rel);
}

// ------------------------------------------------------------------------------------------
// 4. 无控能量漂移
// ------------------------------------------------------------------------------------------

/// 排除"力与势不一致、辛积分器被改坏"：同一个无控 300 s 回放的相对能量漂移 < 1e-6。
#[test]
fn energy_drift() {
    let cfg = SkyhookConfig::default();
    let mut sim = Skyhook::new(&cfg);
    let (_, _, e0, _) = sim.diagnostics();
    for _ in 0..STEPS_300S {
        sim.step(DT);
    }
    let (_, _, e1, _) = sim.diagnostics();
    let drift = (e1 - e0).abs() / e0.abs();
    eprintln!(
        "[energy_drift] 300 s: E {:.9e} -> {:.9e} J, 相对漂移 = {:.3e}",
        e0, e1, drift
    );
    assert!(drift < 1e-6, "无控能量相对漂移 {:.3e} 超过 1e-6", drift);
}

// ------------------------------------------------------------------------------------------
// 5. 平衡态张力
// ------------------------------------------------------------------------------------------

/// 排除"初始条件构造（预张力剖面/预拉伸反解）被 3D 改写搞坏"：
/// 构造出来的 t=0 张力必须还是 CLI 打印的那两个解析值 227.4 / 91.0 kN。
///
/// 定义与 `crates/skyhook-cli/src/main.rs` 的 `T_hub` / `T_tip` 完全一致：
/// `T_hub = tensions[0]`、`T_tip = tensions[len-1]`（即最后一段，段 9）。
#[test]
fn equilibrium_tensions() {
    let cfg = SkyhookConfig::default();
    let sim = Skyhook::new(&cfg);
    let t_hub = sim.tensions[0] / 1e3;
    let t_tip = sim.tensions[sim.tensions.len() - 1] / 1e3;
    let t_nom = sim.t_nominal / 1e3;
    eprintln!(
        "[equilibrium_tensions] T_hub = {:.3} kN (t_nominal {:.3}), T_tip = {:.3} kN (期望 227.4 / 91.0)",
        t_hub, t_nom, t_tip
    );

    assert!(
        (t_nom - 227.4).abs() / 227.4 < 1e-2,
        "t_nominal = {:.3} kN 与解析值 227.4 kN 相差超过 1%",
        t_nom
    );
    assert!(
        (t_hub - 227.4).abs() / 227.4 < 1e-2,
        "段 0 张力 = {:.3} kN 与解析值 227.4 kN 相差超过 1%",
        t_hub
    );
    assert!(
        (t_tip - 91.0).abs() / 91.0 < 1e-2,
        "末段张力 = {:.3} kN 与解析值 91.0 kN 相差超过 1%",
        t_tip
    );
    // 质量/长度自检：11 质点、10 段、总长 100 km（防止有人顺手改默认配置）
    assert_eq!(sim.mass.len(), cfg.n_segments + 1);
    let total: f64 = sim
        .rel_pos
        .windows(2)
        .map(|w| w[1].sub(w[0]).norm())
        .sum();
    assert!((total - cfg.total_len).abs() < 1.0, "总长 {:.3} m 不是 100 km", total);
    // 质心圆轨道速度自检（构造函数用 MU 定质心圆轨道速度）
    let (cm, cmv, _, _) = sim.diagnostics();
    let v_circ = (MU / cm.norm()).sqrt();
    assert!(
        (cmv.norm() - v_circ).abs() / v_circ < 1e-6,
        "质心速度 {:.3} m/s 不是圆轨道速度 {:.3} m/s",
        cmv.norm(),
        v_circ
    );
}
