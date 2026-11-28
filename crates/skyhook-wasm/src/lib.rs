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
//! ```
//!
//! 所有函数对空指针都是安全的（no-op），因为 JS 侧在页面卸载时可能会乱序调用。

use skyhook_core::control::HierarchicalController;
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec2, MU, R_EARTH};

/// 与 CLI 一致的积分步长（`crates/skyhook-cli/src/main.rs` 的 `dt = 0.01`）。
const DT: f64 = 0.01;
/// 捕获时刻（设计相位：`pi / omega`）。
const CAPTURE_T: f64 = 209.4;
/// 快照长度（f64 个数）。
pub const SNAPSHOT_LEN: usize = 56;
const NODES: usize = 11;
const SEGS: usize = 10;
/// 节点坐标起始下标。
const OFF_POS: usize = 16;
/// 张力起始下标。
const OFF_TEN: usize = OFF_POS + 2 * NODES;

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
            self.sk.capture_payload(2000.0, Vec2::new(-40.0, 30.0));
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
        let (spinal, cereb, brain) = (s.ctrl.enable_spinal, s.ctrl.enable_cerebellum, s.ctrl.enable_brain);
        let auto = s.auto_capture;
        *s = Sim::build();
        s.ctrl.enable_spinal = spinal;
        s.ctrl.enable_cerebellum = cereb;
        s.ctrl.enable_brain = brain;
        s.auto_capture = auto;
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
        s.sk.capture_payload(mass, Vec2::new(dvx, dvy));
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
        s.sk.release_payload(mass);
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
}
