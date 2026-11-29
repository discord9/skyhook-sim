//! `skyhook-wasm`：把 `skyhook-core` 暴露给浏览器的裸 C ABI。
//!
//! 不用 wasm-bindgen、不引入任何依赖：JS 侧用 `WebAssembly.instantiate` 直接实例化，
//! 通过导出的 `memory` 把一块扁平的 `f64` 快照当 `Float64Array` 读，零拷贝、零 GC。
//!
//! 一个句柄就是一次实验；`snapshot` 的内存布局固定（`SNAPSHOT_LEN` 个 f64）：
//!
//! ```text
//!  [0] t (s)                  [1] T_hub (N)              [2] T_nom (N)
//!  [3] L0 (m)                 [4] l0_ref (m)             [5] cm_x   [6] cm_y   (m, 地心惯性)
//!  [7] vcm_x  [8] vcm_y (m/s) [9] a_alt (km)             [10] ecc
//! [11] tip_speed (m/s)       [12] captured (0/1)        [13] released (0/1)
//! [14] payload_mass (kg)     [15] hub_thrust (N)
//! [16..38)  节点相对主站坐标  11 × (x, y) 米
//! [38..48)  各段张力          10 × N
//! [48..56)  预留（滑杆标量等）
//! [56..67)  节点相对主站 z     11 × m   ← RFC-0002 §3 Phase D 追加的具名块
//! ```
//!
//! **追加而不是重排**：0..56 这 56 槽前缀与 Phase A/B/C 逐位一致（slot 0 是时间，
//! 48..55 已全部占用），z 只能挂在末尾。因此 JS 侧必须先用 `sim_snapshot_len` 校验
//! 长度再 `Float64Array.set()`，否则 67 个元素的快照塞进 56 槽的采样缓冲要么抛异常、
//! 要么错位画出别的量（`web/app.js` 的 `SNAPSHOT_LEN` 就是这条契约）。
//!
//! 所有函数对空指针都是安全的（no-op），因为 JS 侧在页面卸载时可能会乱序调用。

use skyhook_core::control::HierarchicalController;
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec3, MU, R_EARTH};

/// 与 CLI 一致的积分步长（`crates/skyhook-cli/src/main.rs` 的 `dt = 0.01`）。
const DT: f64 = 0.01;
/// 捕获时刻（设计相位：`pi / omega`）。
const CAPTURE_T: f64 = 209.4;
/// 快照长度（f64 个数）。
pub const SNAPSHOT_LEN: usize = 67;
const NODES: usize = 11;
const SEGS: usize = 10;
/// 节点坐标起始下标。
const OFF_POS: usize = 16;
/// 张力起始下标。
const OFF_TEN: usize = OFF_POS + 2 * NODES;
/// 节点面外坐标（相对主站的 z）起始下标：Phase D 追加块，`[OFF_Z, OFF_Z + NODES)`。
const OFF_Z: usize = 56;
/// 面外冲击的默认法向速度冲量（m/s），与 CLI `--oop-vz` 的缺省值一致。
pub const OOP_VZ: f64 = 1.0;

/// FFI 句柄：物理仿真 + 控制器的接线状态 + 扁平快照缓冲。
pub struct Sim {
    sk: Skyhook,
    ctrl: HierarchicalController,
    snap: Vec<f64>,
    t: f64,
    /// 是否在 `CAPTURE_T` 自动投放 2 t 载荷（演示用）。
    auto_capture: bool,
    captured: bool,
    released: bool,
    payload_mass: f64,
}

impl Sim {
    fn build() -> Self {
        let cfg = SkyhookConfig::default();
        let seg_len = cfg.total_len / cfg.n_segments as f64;
        let sk = Skyhook::new(&cfg);
        let (cm0, _, _, _) = sk.diagnostics();
        let mut ctrl = HierarchicalController::new(cm0.norm() - R_EARTH, seg_len);
        ctrl.enable_spinal = true;
        ctrl.enable_cerebellum = true;
        ctrl.enable_brain = true;
        ctrl.t_nom = sk.t_nominal;
        ctrl.l0_ref = sk.rest_len[0];
        let mut me = Self {
            sk,
            ctrl,
            snap: vec![0.0; SNAPSHOT_LEN],
            t: 0.0,
            auto_capture: true,
            captured: false,
            released: false,
            payload_mass: 0.0,
        };
        me.sync();
        me
    }

    /// 推进一个物理步（含捕获/抛载事件与分层控制），然后刷新快照。
    fn step_once(&mut self) {
        if self.auto_capture && !self.captured && self.t >= CAPTURE_T {
            self.sk.capture_payload(2000.0, Vec3::xy(-40.0, 30.0));
            self.captured = true;
            self.payload_mass = 2000.0;
        }
        if self.captured {
            self.ctrl.update_spinal(&mut self.sk, DT);
            self.ctrl.update_cerebellum(&mut self.sk, DT);
        }
        if self.ctrl.enable_brain {
            self.ctrl.update_brain(&mut self.sk);
        }
        self.sk.step(DT);
        self.t += DT;
    }

    /// 把当前状态写进扁平快照。
    fn sync(&mut self) {
        let (cm, cmv, _, _) = self.sk.diagnostics();
        let r = cm.norm();
        let a = 1.0 / (2.0 / r - cmv.dot(cmv) / MU);
        let e_vec = cm
            .scale(cmv.dot(cmv) - MU / r)
            .sub(cmv.scale(cm.dot(cmv)))
            .scale(1.0 / MU);
        let hub = self.sk.rel_pos[0];
        let tip = self.sk.rel_pos[NODES - 1].sub(hub);
        let s = &mut self.snap;
        s[0] = self.t;
        s[1] = self.sk.tensions[0];
        s[2] = self.sk.t_nominal;
        s[3] = self.sk.rest_len[0];
        s[4] = self.ctrl.l0_ref;
        s[5] = cm.x;
        s[6] = cm.y;
        s[7] = cmv.x;
        s[8] = cmv.y;
        s[9] = (a - R_EARTH) / 1000.0;
        s[10] = e_vec.norm();
        s[11] = self.sk.vel[NODES - 1].norm();
        s[12] = self.captured as u8 as f64;
        s[13] = self.released as u8 as f64;
        s[14] = self.payload_mass;
        s[15] = self.sk.hub_thrust.norm();
        for i in 0..NODES {
            let p = self.sk.rel_pos[i].sub(hub);
            s[OFF_POS + 2 * i] = p.x;
            s[OFF_POS + 2 * i + 1] = p.y;
        }
        for i in 0..SEGS {
            s[OFF_TEN + i] = self.sk.tensions[i];
        }
        // Phase D 追加块：面外坐标，口径与 OFF_POS 的 x/y 完全一致（相对主站）
        for i in 0..NODES {
            s[OFF_Z + i] = self.sk.rel_pos[i].z - hub.z;
        }
        // 48..56 预留：主站半径、末端半径、末端相对角、标称张力比等
        s[48] = self.sk.origin.norm();
        s[49] = tip.norm();
        s[50] = tip.y.atan2(tip.x);
        s[51] = self.sk.tensions[0] / self.sk.t_nominal;
        s[52] = self.ctrl.enable_spinal as u8 as f64;
        s[53] = self.ctrl.enable_cerebellum as u8 as f64;
        s[54] = self.ctrl.enable_brain as u8 as f64;
        s[55] = self.ctrl.retrim_rate * 0.0 + self.sk.mass[NODES - 1];
    }

    /// 回到 t=0 的平衡态，保留三层控制开关与“自动捕获”标记（`sim_reset` 与面外冲击共用）。
    fn reset_preserving_switches(&mut self) {
        let (spinal, cereb, brain) = (
            self.ctrl.enable_spinal,
            self.ctrl.enable_cerebellum,
            self.ctrl.enable_brain,
        );
        let auto = self.auto_capture;
        *self = Sim::build();
        self.ctrl.enable_spinal = spinal;
        self.ctrl.enable_cerebellum = cereb;
        self.ctrl.enable_brain = brain;
        self.auto_capture = auto;
    }

    /// 零净动量的法向（面外）速度冲击，与 CLI `--out-of-plane` 逐项一致：
    ///
    /// ```text
    /// n̂ = ĥ(0)/|ĥ(0)|            （初始总角动量方向；平面平衡态下 = +ẑ）
    /// vel[tip] += n̂ · vz
    /// vel[hub] -= n̂ · vz · m_tip / m_hub
    /// ```
    ///
    /// 只改速度、不改位置：质心位置与速度按构造不变（CLI 实测位级 0）。用速度冲击而不是
    /// “把系绳整体转出平面”，是因为后者在中心引力下只是同一个解换方位，只会激励刚性倾角
    /// 模态（频率 = ω），测不出真正的挠曲模态（有符号残差 177.9 s）。
    fn kick_normal(&mut self, vz: f64) {
        if vz == 0.0 {
            return;
        }
        let (_, _, _, h0) = self.sk.diagnostics();
        let n_hat = h0.scale(1.0 / h0.norm());
        let (hub, tip) = (0usize, NODES - 1);
        let (m_hub, m_tip) = (self.sk.mass[hub], self.sk.mass[tip]);
        self.sk.vel[tip] = self.sk.vel[tip].add(n_hat.scale(vz));
        self.sk.vel[hub] = self.sk.vel[hub].sub(n_hat.scale(vz * m_tip / m_hub));
    }
}

// ------------------------------------------------------------------ 生命周期

/// 新建一个平衡态天钩。返回拥有的句柄（不会为 null）。
#[no_mangle]
pub extern "C" fn sim_new() -> *mut Sim {
    Box::into_raw(Box::new(Sim::build()))
}

/// 释放句柄。空指针是 no-op。
///
/// # Safety
/// `sim` 必须来自 `sim_new`，之后不得再用。
#[no_mangle]
pub unsafe extern "C" fn sim_free(sim: *mut Sim) {
    if !sim.is_null() {
        drop(Box::from_raw(sim));
    }
}

/// 回到 t=0 的平衡态（保留控制开关）。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_reset(sim: *mut Sim) {
    if let Some(s) = sim.as_mut() {
        s.reset_preserving_switches();
    }
}

/// 面外场景（RFC-0002 §3 Phase D）：**先复位到平衡态，再**施加与 CLI 一致的零净动量法向
/// 速度冲击（`vz` 单位 m/s，CLI 缺省 1.0）。
///
/// * `vz != 0`：一条面外初值 —— 末端法向 +vz、主站 −vz·m_tip/m_hub，质心不动；
/// * `vz == 0`：等价于 `sim_reset`（关掉面外场景就回到平面演示）。
///
/// 复位保留三层控制开关与“自动捕获”标记，所以这个入口是**幂等**的：反复用同一个 `vz`
/// 调用总是从同一条初值出发，反复开/关不会累积冲击。调用后快照立即刷新（t = 0）。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_kick_out_of_plane(sim: *mut Sim, vz: f64) {
    if let Some(s) = sim.as_mut() {
        s.reset_preserving_switches();
        s.kick_normal(vz);
        s.sync();
    }
}

// ------------------------------------------------------------------ 步进与事件

/// 推进 `n` 个 10 ms 物理步。
///
/// # Safety
/// `sim` 必须来自 `sim_new`。
#[no_mangle]
pub unsafe extern "C" fn sim_step_n(sim: *mut Sim, n: u32) {
    if let Some(s) = sim.as_mut() {
        for _ in 0..n {
            s.step_once();
        }
        s.sync();
    }
}

/// 立即捕获一个载荷（质量 kg，相对末端的横向速度误差 m/s）。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_capture(sim: *mut Sim, mass: f64, dvx: f64, dvy: f64) {
    if let Some(s) = sim.as_mut() {
        s.sk.capture_payload(mass, Vec3::xy(dvx, dvy));
        s.captured = true;
        s.payload_mass += mass;
        s.sync();
    }
}

/// 抛载（质量 kg）：末端质量减去该值，速度连续。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_release(sim: *mut Sim, mass: f64) {
    if let Some(s) = sim.as_mut() {
        s.sk.release_payload(mass, Vec3::default());   // 无分离残差 = 旧行为（dv_error = 0）
        s.released = true;
        s.payload_mass = (s.payload_mass - mass).max(0.0);
        s.sync();
    }
}

/// 分层控制开关（1 = 开）。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_set_controls(sim: *mut Sim, spinal: u32, cerebellum: u32, brain: u32) {
    if let Some(s) = sim.as_mut() {
        s.ctrl.enable_spinal = spinal != 0;
        s.ctrl.enable_cerebellum = cerebellum != 0;
        s.ctrl.enable_brain = brain != 0;
        s.sync();
    }
}

/// 打开/关闭“到 209.4 s 自动投放 2 t 载荷”。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_set_auto_capture(sim: *mut Sim, on: u32) {
    if let Some(s) = sim.as_mut() {
        s.auto_capture = on != 0;
    }
}

// ------------------------------------------------------------------ 快照

/// 快照起始指针（`SNAPSHOT_LEN` 个 f64）。
///
/// # Safety
/// 同上；返回的指针只在下次 `sim_step_n`/`sim_capture`/`sim_release`/`sim_reset` 之前有效。
#[no_mangle]
pub unsafe extern "C" fn sim_snapshot_ptr(sim: *const Sim) -> *const f64 {
    match sim.as_ref() {
        Some(s) => s.snap.as_ptr(),
        None => std::ptr::null(),
    }
}

/// 快照长度（f64 个数，固定 `SNAPSHOT_LEN`）。
///
/// # Safety
/// 同上。
#[no_mangle]
pub unsafe extern "C" fn sim_snapshot_len(sim: *const Sim) -> u32 {
    if sim.is_null() {
        0
    } else {
        SNAPSHOT_LEN as u32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn snapshot_has_the_documented_layout() {
        let sim = Sim::build();
        assert_eq!(sim.snap.len(), SNAPSHOT_LEN);
        // t=0：标称张力、平衡态原长、无载荷
        assert!((sim.snap[1] - 227_447.0).abs() < 100.0);
        assert!((sim.snap[3] - 9988.63).abs() < 1.0);
        assert_eq!(sim.snap[12], 0.0);
        // 末端相对主站 100 km
        let tipx = sim.snap[OFF_POS + 2 * (NODES - 1)];
        let tipy = sim.snap[OFF_POS + 2 * (NODES - 1) + 1];
        assert!((tipx.hypot(tipy) - 100_000.0).abs() < 10.0);
    }

    #[test]
    fn auto_capture_fires_at_the_design_phase() {
        let mut sim = Sim::build();
        for _ in 0..25_000 {
            sim.step_once();
        }
        sim.sync();
        assert!(sim.captured, "capture should have fired by t=250 s");
        assert_eq!(sim.snap[12], 1.0);
    }

    #[test]
    fn z_block_is_appended_after_the_56_slot_prefix() {
        assert_eq!(SNAPSHOT_LEN, 67, "Phase D: 56 槽前缀 + 11 个节点 z");
        assert_eq!(OFF_Z, 56, "z 块必须紧跟在旧前缀之后，不得重排旧槽");
        assert_eq!(OFF_Z + NODES, SNAPSHOT_LEN);
        // 旧前缀的最后一个具名槽（末端质量）仍在 55，z 不得侵占它
        let mut sim = Sim::build();
        sim.sync();
        assert!((sim.snap[55] - 5000.0).abs() < 1e-9, "slot 55 仍是末端质量");
        assert_eq!(sim.snap.len(), SNAPSHOT_LEN);
    }

    #[test]
    fn planar_scene_keeps_z_bitwise_zero() {
        let mut sim = Sim::build();
        for _ in 0..6000 {
            sim.step_once();
        }
        sim.sync();
        for i in 0..NODES {
            assert_eq!(sim.snap[OFF_Z + i], 0.0, "平面场景第 {i} 个节点的 z 不是 +0.0");
        }
    }

    #[test]
    fn kick_is_zero_net_momentum_and_keeps_the_plane_clean() {
        let mut sim = Sim::build();
        sim.reset_preserving_switches();
        let (cm0, vcm0, _, _) = sim.sk.diagnostics();
        sim.kick_normal(OOP_VZ);
        let (cm1, vcm1, _, _) = sim.sk.diagnostics();
        // 只动两端速度、按 m_tip/m_hub 配平：质心位置/速度不动
        assert!(cm1.sub(cm0).norm() < 1e-9, "质心位置漂移 {}", cm1.sub(cm0).norm());
        assert!(vcm1.sub(vcm0).norm() < 1e-9, "质心速度漂移 {}", vcm1.sub(vcm0).norm());
        // 冲击后末端 z 速度 = 1 m/s（主站反向 = m_tip/m_hub）
        let (tip, hub) = (NODES - 1, 0usize);
        assert!((sim.sk.vel[tip].z - OOP_VZ).abs() < 1e-12);
        assert!((sim.sk.vel[hub].z + OOP_VZ * 5000.0 / 50_000.0).abs() < 1e-12);
    }

    #[test]
    fn abi_snapshot_len_and_kick_entry_point() {
        unsafe {
            let p = sim_new();
            assert_eq!(sim_snapshot_len(p), SNAPSHOT_LEN as u32);

            // 复位 + 1 m/s 面外冲击后再走 25 s：z 必须离开平面（挠曲/倾角都被激励）
            sim_kick_out_of_plane(p, OOP_VZ);
            sim_step_n(p, 2_500);
            let snap = std::slice::from_raw_parts(sim_snapshot_ptr(p), SNAPSHOT_LEN);
            let zmax = (0..NODES).map(|i| snap[OFF_Z + i].abs()).fold(0.0, f64::max);
            assert!(zmax > 1.0, "25 s 后 max|z| = {zmax} m，面外自由度没被激励");
            assert!(snap[0] > 24.9 && snap[0] < 25.1, "t = {}", snap[0]);

            // 幂等：同一个冲击再调一次，时间回到 0 且 z 复零
            sim_kick_out_of_plane(p, OOP_VZ);
            let snap0 = std::slice::from_raw_parts(sim_snapshot_ptr(p), SNAPSHOT_LEN);
            assert_eq!(snap0[0], 0.0);
            for i in 0..NODES {
                assert_eq!(snap0[OFF_Z + i], 0.0);
            }

            // vz = 0 == 只复位：跑一段再关掉，快照必须回到平面 t=0
            sim_step_n(p, 500);
            sim_kick_out_of_plane(p, 0.0);
            let flat = std::slice::from_raw_parts(sim_snapshot_ptr(p), SNAPSHOT_LEN);
            assert_eq!(flat[0], 0.0);
            for i in 0..NODES {
                assert_eq!(flat[OFF_Z + i], 0.0);
            }
            sim_free(p);
        }
    }
}
