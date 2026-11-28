//! 桌面端：原生 Rust + egui 的三视口查看器。
//!
//! 直接复用 `skyhook-core`（与 CLI / wasm 同一份物理与控制），不走任何 IPC：
//! 每帧推进 `speed * 50` 个物理步，然后刷新三个视口与示波器。
//!
//! 宏观视口是手写的正交 3D 投影（RFC-0002 §3 Phase D），面外位移来自 Phase B 的
//! 确定性场景（`--oop` / 控制栏「面外模态」开关）。
//!
//! 用法：
//!   cargo run -p skyhook-desktop --release              # 开窗口
//!   cargo run -p skyhook-desktop --release -- --selftest 120   # 无窗口自检（CI/无显示环境）
//!   cargo run -p skyhook-desktop --release -- --selftest 60 --oop   # 带面外扰动的自检
//!   cargo run -p skyhook-desktop --release -- --shot /tmp/a.ppm --oop --frames 120

use eframe::egui;
use skyhook_core::control::HierarchicalController;
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec3, MU, R_EARTH};

const DT: f64 = 0.01;
const FRAME_STEPS: usize = 50;
const CAPTURE_T: f64 = 209.4;
const RELEASE_T: f64 = 452.0;
const LONG_CAP_T: f64 = 25_000.0;
const NODES: usize = 11;
const SEGS: usize = 10;
const HISTORY: usize = 240;

/// Phase B（RFC-0002 §3）的法向速度冲量：末端 +1 m/s、主站按质量比反向（零净动量）。
const OOP_KICK_VZ: f64 = 1.0;
/// 面外位移的夸大因子。真实 z 只有几十米（`--selftest 60 --oop` 实测 max|z| = 42.3 m），
/// 而宏观视口 1 px ≈ 35 km（scale = 0.42·视口高 / 6891 km ≈ 2.8e-5 px/m），不夸大就永远
/// 看不见。42 m × 2e4 ≈ 850 km ≈ 23 px，再乘投影的 sin(pitch)≈0.64 还有 ~15 px，够看。
/// 画面上不隐藏这件事——视口标题印「面外 ×20000」，左上角同时给出真实的 z 米数
///（与共转视口的「弯曲 ×50」同一做法）。
const OOP_EXAG: f64 = 20_000.0;
/// 100 km 系绳在轨道比例尺上只有 ~6 px，给一个最小可见长度（沿用 2D 版的做法）。
const MIN_TETHER_PX: f32 = 14.0;
/// 共转视口**下条**（面外 z）的纵向夸张。横向比例尺是 (宽−40)/100 km ≈ 3.9e-3 px/m，
/// 再乘 400 ⇒ 1.55 px/m：Phase B 实测的 max|z| = 42.3 m 画出来 ≈ ±66 px，
/// 约占条带高度（~215 px）的 60%——面外模态在下条上是一眼可见的波形，不是一条噪声线。
const Z_STRIP_EXAG: f32 = 400.0;
/// 宏观视口默认视角：yaw 绕 ẑ、pitch 把轨道面倾出屏幕（40° ⇒ 正弦 0.64 的 z 可见度）。
const YAW_DEFAULT: f64 = 25.0 * std::f64::consts::PI / 180.0;
const PITCH_DEFAULT: f64 = 40.0 * std::f64::consts::PI / 180.0;

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Short,
    Long,
}

impl Mode {
    fn label(self) -> &'static str {
        match self {
            Mode::Short => "短跑 300 s",
            Mode::Long => "长跑 25 ks",
        }
    }
}

/// 与 wasm / serve 一致的 56 个标量快照（本 crate 只需要渲染用的子集，但仍按同一份布局取数）。
#[derive(Clone, Copy, Default)]
struct Snap {
    t: f64,
    t_hub: f64,
    t_nom: f64,
    l0: f64,
    l0_ref: f64,
    a_alt: f64,
    ecc: f64,
    tip_speed: f64,
    captured: bool,
    released: bool,
    payload: f64,
    thrust: f64,
    pos: [(f64, f64); NODES],
    /// 各节点相对主站的面外位移 `rel_pos[i].z`（米，真实值，未夸张）
    z: [f64; NODES],
    /// 主站（节点 0）的绝对地心位置 = `sk.origin`；`pos`/`z` 都是相对它的偏移
    origin: Vec3,
    ten: [f64; SEGS],
    tip_mass: f64,
}

struct Sim {
    sk: Skyhook,
    ctrl: HierarchicalController,
    t: f64,
    captured: bool,
    released: bool,
    payload: f64,
    auto_capture: bool,
    mode: Mode,
    /// 面外场景开关（RFC-0002 §3 Phase B）；默认关闭 ⇒ z ≡ 0，物理与以前逐位一致
    oop: bool,
    /// 本次运行里 `max|z|`（节点相对主站的面外位移峰值，米）：selftest 用它断言
    max_abs_z: f64,
}

impl Sim {
    fn new(mode: Mode, oop: bool) -> Self {
        let cfg = SkyhookConfig::default();
        let seg = cfg.total_len / cfg.n_segments as f64;
        let sk = Skyhook::new(&cfg);
        let (cm0, _, _, _) = sk.diagnostics();
        let mut ctrl = HierarchicalController::new(cm0.norm() - R_EARTH, seg);
        ctrl.enable_spinal = true;
        ctrl.enable_cerebellum = true;
        ctrl.enable_brain = true;
        ctrl.t_nom = sk.t_nominal;
        ctrl.l0_ref = sk.rest_len[0];
        let mut sim =
            Self { sk, ctrl, t: 0.0, captured: false, released: false, payload: 0.0, auto_capture: true, mode, oop, max_abs_z: 0.0 };
        if oop {
            sim.kick_out_of_plane();
        }
        sim
    }

    /// RFC-0002 §3 Phase B 的确定性扰动：`Δv_tip = +n̂·1 m/s`、`Δv_hub = −n̂·1·m_tip/m_hub`。
    ///
    /// `n̂` 由**初始**总角动量给出（平面平衡态下逐位 = +ẑ，不写死）。零净动量 ⇒
    /// 质心位置/速度不变（位级 0），所以"面外模态"不是靠整体平移伪造出来的。
    fn kick_out_of_plane(&mut self) {
        let (_, _, _, h0) = self.sk.diagnostics();
        let hn = h0.norm();
        if !(hn > 0.0) {
            return;
        }
        let n_hat = h0.scale(1.0 / hn);
        let hub = 0usize;
        let tip = self.sk.rel_pos.len() - 1;
        let m_ratio = self.sk.mass[tip] / self.sk.mass[hub];
        self.sk.vel[tip] = self.sk.vel[tip].add(n_hat.scale(OOP_KICK_VZ));
        self.sk.vel[hub] = self.sk.vel[hub].sub(n_hat.scale(OOP_KICK_VZ * m_ratio));
    }

    fn step_once(&mut self) {
        if self.auto_capture && !self.captured && self.t >= CAPTURE_T {
            self.sk.capture_payload(2000.0, Vec3::xy(-40.0, 30.0));
            self.captured = true;
            self.payload += 2000.0;
        }
        if self.mode == Mode::Long && !self.released && self.t >= RELEASE_T {
            self.sk.release_payload(2000.0);
            self.released = true;
            self.payload = (self.payload - 2000.0).max(0.0);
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
        for q in &self.sk.rel_pos {
            let az = q.z.abs();
            if az > self.max_abs_z {
                self.max_abs_z = az;
            }
        }
    }

    fn snap(&self) -> Snap {
        let (cm, cmv, _, _) = self.sk.diagnostics();
        let r = cm.norm();
        let a = 1.0 / (2.0 / r - cmv.dot(cmv) / MU);
        let e = cm
            .scale(cmv.dot(cmv) - MU / r)
            .sub(cmv.scale(cm.dot(cmv)))
            .scale(1.0 / MU)
            .norm();
        let hub = self.sk.rel_pos[0];
        let mut pos = [(0.0, 0.0); NODES];
        let mut z = [0.0; NODES];
        for i in 0..NODES {
            let p = self.sk.rel_pos[i].sub(hub);
            pos[i] = (p.x, p.y);
            z[i] = self.sk.rel_pos[i].z; // 面外位移（相对主站，米）
        }
        let mut ten = [0.0; SEGS];
        ten.copy_from_slice(&self.sk.tensions[..SEGS]);
        Snap {
            t: self.t,
            t_hub: self.sk.tensions[0],
            t_nom: self.sk.t_nominal,
            l0: self.sk.rest_len[0],
            l0_ref: self.ctrl.l0_ref,
            a_alt: (a - R_EARTH) / 1000.0,
            ecc: e,
            tip_speed: self.sk.vel[NODES - 1].norm(),
            captured: self.captured,
            released: self.released,
            payload: self.payload,
            thrust: self.sk.hub_thrust.norm(),
            pos,
            z,
            origin: self.sk.origin,
            ten,
            tip_mass: self.sk.mass[NODES - 1],
        }
    }

    fn reset(&mut self) {
        let (mode, oop) = (self.mode, self.oop);
        *self = Sim::new(mode, oop); // t = 0 重建：`--oop` 的冲量因此永远打在 t = 0
    }

    /// 切换面外场景：直接重置到 t = 0（而不是半路插一个冲量），
    /// 这样"同一开关 ⇒ 同一轨迹"，截图/自检可复现。
    fn set_oop(&mut self, on: bool) {
        self.oop = on;
        self.reset();
    }
}

/// egui 自带字体只有拉丁字形，中文会渲染成豆腐块（□□□）。这里把系统里的 CJK 字体
/// 追加为**回退**字体：拉丁仍走默认字体（字形更好看），缺字时落到中文字体。
fn install_cjk_font(ctx: &egui::Context) -> Option<String> {
    const CANDIDATES: &[&str] = &[
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/System/Library/Fonts/PingFang.ttc",
        "C:/Windows/Fonts/msyh.ttc",
    ];
    for path in CANDIDATES {
        let Ok(bytes) = std::fs::read(path) else { continue };
        let mut fonts = egui::FontDefinitions::default();
        fonts.font_data.insert("cjk".to_owned(), egui::FontData::from_owned(bytes));
        for fam in [egui::FontFamily::Proportional, egui::FontFamily::Monospace] {
            fonts.families.entry(fam).or_default().push("cjk".to_owned());
        }
        ctx.set_fonts(fonts);
        return Some((*path).to_string());
    }
    None
}

struct App {
    sim: Sim,
    paused: bool,
    speed: f64,
    hist: Vec<(f64, f64, f64, f64)>, // t, T_hub(kN), L0(m), e
    flash_t: f64,
    frames: usize,
    show_help: bool,
    /// `--shot <path>`：跑若干帧后向合成器要一张自身截图，落盘为 PPM 后退出。
    shot: Option<String>,
    shot_requested: bool,
    /// `--frames N`：截图前跑多少帧（默认 30，与加入该参数前一致）
    shot_frames: usize,
    /// 宏观视口的 3D 视角（弧度）：主键拖拽改这两个数，别的一概不碰
    yaw: f64,
    pitch: f64,
}

impl App {
    fn new(cc: &eframe::CreationContext<'_>, mode: Mode, oop: bool) -> Self {
        install_cjk_font(&cc.egui_ctx);
        Self {
            sim: Sim::new(mode, oop),
            paused: false,
            speed: 20.0,
            hist: Vec::new(),
            flash_t: -1e9,
            frames: 0,
            show_help: false,
            shot: None,
            shot_requested: false,
            shot_frames: 30,
            yaw: YAW_DEFAULT,
            pitch: PITCH_DEFAULT,
        }
    }

    fn advance(&mut self, steps: usize) {
        if self.sim.mode == Mode::Long && self.sim.t >= LONG_CAP_T {
            return; // 长跑封顶，避免帧率被无限仿真拖垮
        }
        let before = (self.sim.captured, self.sim.released);
        for _ in 0..steps {
            self.sim.step_once();
        }
        let after = (self.sim.captured, self.sim.released);
        if after.0 && !before.0 || after.1 && !before.1 {
            self.flash_t = self.sim.t;
        }
        let s = self.sim.snap();
        self.hist.push((s.t, s.t_hub / 1e3, s.l0, s.ecc));
        if self.hist.len() > HISTORY {
            self.hist.remove(0);
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui) {
        let snap = self.sim.snap();

        ui.horizontal(|ui| {
            if ui.button(if self.paused { "▶ 继续" } else { "⏸ 暂停" }).clicked() {
                self.paused = !self.paused;
            }
            ui.label("倍速");
            for x in [1.0, 5.0, 20.0] {
                ui.selectable_value(&mut self.speed, x, format!("{x:.0}×"));
            }
            if ui.button("立即捕获 2 t").clicked() {
                self.sim.sk.capture_payload(2000.0, Vec3::xy(-40.0, 30.0));
                self.sim.captured = true;
                self.sim.payload += 2000.0;
                self.flash_t = self.sim.t;
            }
            if ui.button("抛载 2 t").clicked() {
                self.sim.sk.release_payload(2000.0);
                self.sim.released = true;
                self.sim.payload = (self.sim.payload - 2000.0).max(0.0);
                self.flash_t = self.sim.t;
            }
            if ui.button("抛载 5 t（看松弛）").clicked() {
                self.sim.sk.release_payload(5000.0);
                self.sim.released = true;
                self.flash_t = self.sim.t;
            }
            ui.separator();
            ui.checkbox(&mut self.sim.ctrl.enable_spinal, "脊髓");
            ui.checkbox(&mut self.sim.ctrl.enable_cerebellum, "小脑");
            ui.checkbox(&mut self.sim.ctrl.enable_brain, "大脑");
            // 面外场景（RFC-0002 §3 Phase B）：勾上 = 重置到 t = 0 并打一个法向速度冲量
            let mut oop = self.sim.oop;
            if ui.checkbox(&mut oop, "面外模态 --oop").changed() {
                self.sim.set_oop(oop);
                self.hist.clear();
            }
            if ui.button("重置").clicked() {
                self.sim.reset();
                self.hist.clear();
            }
            ui.separator();
            let mut mode = self.sim.mode;
            for m in [Mode::Short, Mode::Long] {
                ui.selectable_value(&mut mode, m, m.label());
            }
            if mode != self.sim.mode {
                self.sim.mode = mode;
                self.sim.reset();
                self.hist.clear();
            }
        });

        ui.separator();
        ui.label(
            egui::RichText::new(format!(
                "t = {:8.2} s   T_hub = {:6.1} kN ({:.3} T_nom)   a = {:7.2} km   e = {:.5}   {}{}",
                snap.t,
                snap.t_hub / 1e3,
                snap.t_hub / snap.t_nom,
                snap.a_alt,
                snap.ecc,
                if snap.captured { "已捕获 " } else { "" },
                if snap.released { "已抛载" } else { "" },
            ))
            .monospace(),
        );
        ui.label(
            egui::RichText::new(format!(
                "载荷 {:4.0} kg   末端 {:4.0} kg   v_tip = {:6.1} m/s   L0 = {:.2} m (标称 {:.2})   F_hub = {:4.0} N",
                snap.payload,
                snap.tip_mass,
                snap.tip_speed,
                snap.l0,
                snap.l0_ref,
                snap.thrust,
            ))
            .monospace(),
        );
        ui.add_space(4.0);

        // 三视口 + 示波器：直接按像素算矩形，不走 Frame::group（它的边距会把第三块挤出窗口）
        let area = ui.available_rect_before_wrap();
        let gap = 8.0;
        let w3 = ((area.width() - 2.0 * gap) / 3.0).floor();
        let h_views = (area.height() * 0.62).floor();
        let h_charts = area.height() - h_views - gap;
        // 面外夸张因子与视角都印在标题里：看图的人必须能一眼看出"哪些是放大的"
        let titles = [
            format!(
                "宏观轨道 3D · 正交 yaw {:+.0}° pitch {:+.0}° · 面外 ×{:.0}",
                self.yaw.to_degrees(),
                self.pitch.to_degrees(),
                OOP_EXAG
            ),
            format!("共转系绳（上：面内 ×50 · 下：面外 z ×{:.0}）", Z_STRIP_EXAG),
            "末端 2 km（网格 100 m）".to_string(),
        ];
        for i in 0..3usize {
            let r = egui::Rect::from_min_size(
                egui::pos2(area.left() + i as f32 * (w3 + gap), area.top()),
                egui::vec2(w3, h_views),
            );
            let p = ui.painter_at(r);
            p.rect_filled(r, 3.0, egui::Color32::from_rgb(10, 14, 24));
            p.rect_stroke(r, 3.0, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(40, 56, 80)));
            p.text(r.left_top() + egui::vec2(8.0, 5.0), egui::Align2::LEFT_TOP, titles[i].as_str(),
                   egui::FontId::proportional(12.0), egui::Color32::from_rgb(150, 175, 210));
            let inner = egui::Rect::from_min_max(r.min + egui::vec2(4.0, 22.0), r.max - egui::vec2(4.0, 4.0));
            match i {
                0 => self.draw_macro(ui, inner, &snap),
                1 => self.draw_tether(ui, inner, &snap),
                _ => self.draw_scope(ui, inner, &snap),
            }
        }
        let cr = egui::Rect::from_min_size(
            egui::pos2(area.left(), area.top() + h_views + gap),
            egui::vec2(area.width(), h_charts),
        );
        let p = ui.painter_at(cr);
        p.rect_filled(cr, 3.0, egui::Color32::from_rgb(10, 14, 24));
        p.rect_stroke(cr, 3.0, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(40, 56, 80)));
        p.text(cr.left_top() + egui::vec2(8.0, 5.0), egui::Align2::LEFT_TOP, "示波器：T_hub / L0 / e",
               egui::FontId::proportional(12.0), egui::Color32::from_rgb(150, 175, 210));
        self.draw_charts(ui, egui::Rect::from_min_max(cr.min + egui::vec2(4.0, 22.0), cr.max - egui::vec2(4.0, 4.0)));
        ui.allocate_space(area.size());
    }

    // ------------------------------------------------------------ 三个视口

    /// 3D 正交投影（手写，没有相机抽象）：绝对地心坐标 → 屏幕像素。
    ///
    /// 先绕 ẑ 转 yaw，再绕屏幕横轴倾 pitch：
    ///   u = x·cosψ − y·sinψ,  v = x·sinψ + y·cosψ,  w = z·K
    ///   屏幕 x = u,  屏幕 y = −(v·cosθ + w·sinθ)      （egui 的 y 向下，故取负）
    /// 深度（正 = 更远）= −v·sinθ + w·cosθ，与投影是同一个旋转，只给遮挡判断用。
    /// `z_exag` = 面外夸张因子：只乘 z，面内的比例尺仍是原来看惯的那个。
    fn project(&self, r: Vec3, scale: f64, c: egui::Pos2, z_exag: f64) -> egui::Pos2 {
        let (syaw, cyaw) = self.yaw.sin_cos();
        let (spit, cpit) = self.pitch.sin_cos();
        let u = r.x * cyaw - r.y * syaw;
        let v = r.x * syaw + r.y * cyaw;
        let w = r.z * z_exag;
        egui::pos2(c.x + (u * scale) as f32, c.y - ((v * cpit + w * spit) * scale) as f32)
    }

    /// 视线方向的深度（正 = 离观察者更远），与 `project` 用的是同一个 yaw/pitch。
    fn depth(&self, r: Vec3) -> f64 {
        let (syaw, cyaw) = self.yaw.sin_cos();
        let (spit, cpit) = self.pitch.sin_cos();
        -spit * (r.x * syaw + r.y * cyaw) + cpit * r.z
    }

    /// 该点是否被地球挡住：投影落在地球圆内，且在视线的远端。
    fn is_hidden(&self, r: Vec3, scale: f64, c: egui::Pos2, earth_r: f32) -> bool {
        (self.project(r, scale, c, 0.0) - c).length() < earth_r && self.depth(r) > 0.0
    }

    /// 宏观视口：地球圆 + 轨道 + 系绳，三者共用同一个正交投影（RFC-0002 §3 Phase D）。
    ///
    /// 面外位移按 `OOP_EXAG` 显式夸大：真实的 z 只有几十米，而这里 1 px ≈ 33 km，
    /// 不夸大就永远看不见。视口标题印着这个因子，左上角另给真实的 z 米数。
    fn draw_macro(&mut self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));

        // 主键拖拽改视角：1 px = 0.5°，除了这两个数没有别的相机状态
        let resp = ui.interact(rect, ui.id().with("macro3d"), egui::Sense::drag());
        if resp.dragged() {
            let d = resp.drag_delta();
            self.yaw += d.x as f64 * 0.0087;
            self.pitch = (self.pitch + d.y as f64 * 0.0087).clamp(-1.55, 1.55);
        }

        // 现有比例尺：地球占视口高度 42%，地心 = 视口中心。地球是球，正交投影后
        // 永远是"圆心在地心投影处"的圆，所以直接画圆；轨道与系绳才是投影折线。
        let hub_r = R_EARTH + 520e3;
        let scale = rect.height() as f64 * 0.42 / hub_r;
        let c = rect.center();
        let earth_r = (R_EARTH * scale) as f32;
        p.circle_filled(c, earth_r, egui::Color32::from_rgb(16, 67, 107));
        p.circle_stroke(c, earth_r, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(60, 140, 200)));

        // 轨道 = 椭圆折线（虚线用隔段画近似）。倾斜视角下轨道有两个交点落在地球圆内：
        // 那半圈在几何上确实被地球挡住，画暗一档，不做假。
        let steps = 240usize;
        let mut prev = self.project(Vec3::xy(hub_r, 0.0), scale, c, 0.0);
        let mut prev_hidden = self.is_hidden(Vec3::xy(hub_r, 0.0), scale, c, earth_r);
        for k in 1..=steps {
            let a = std::f64::consts::TAU * k as f64 / steps as f64;
            let r = Vec3::xy(hub_r * a.cos(), hub_r * a.sin());
            let cur = self.project(r, scale, c, 0.0);
            let hidden = self.is_hidden(r, scale, c, earth_r);
            if k % 2 == 0 {
                p.line_segment(
                    [prev, cur],
                    egui::Stroke::new(
                        1.0_f32,
                        if hidden && prev_hidden {
                            egui::Color32::from_rgb(38, 56, 80)
                        } else {
                            egui::Color32::from_rgb(70, 110, 150)
                        },
                    ),
                );
            }
            prev = cur;
            prev_hidden = hidden;
        }

        // 系绳：11 个节点的绝对地心坐标 = 主站绝对位置 + 相对偏移，z 按夸张因子放大
        let abs = |i: usize| {
            Vec3::new(s.origin.x + s.pos[i].0, s.origin.y + s.pos[i].1, s.origin.z + s.z[i])
        };
        let mut pts: Vec<egui::Pos2> =
            (0..NODES).map(|i| self.project(abs(i), scale, c, OOP_EXAG)).collect();
        // 100 km 在轨道比例尺上只有 ~6 px：给最小可见长度（沿用 2D 版的做法），
        // 沿 hub→tip 方向整体放大，形状不变。
        let hub_p = pts[0];
        let len = (pts[NODES - 1] - hub_p).length();
        if len < MIN_TETHER_PX {
            if len > 1e-3 {
                let f = MIN_TETHER_PX / len;
                for q in pts.iter_mut().skip(1) {
                    *q = hub_p + (*q - hub_p) * f;
                }
            } else {
                pts[NODES - 1] = hub_p + egui::vec2(MIN_TETHER_PX, 0.0);
            }
        }
        let tip = pts[NODES - 1];
        for w in pts.windows(2) {
            p.line_segment([w[0], w[1]], egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(230, 200, 60)));
        }
        p.text(tip + egui::vec2(6.0, -3.0), egui::Align2::LEFT_BOTTOM, "系绳 100 km",
               egui::FontId::proportional(10.0), egui::Color32::from_rgb(200, 190, 120));
        p.circle_filled(hub_p, 3.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(tip, 2.5, egui::Color32::from_rgb(90, 220, 140));
        // 推力箭头（只表达量级，方向沿屏幕切向近似；不参与 3D 投影）
        if s.thrust > 1.0 {
            let len = 14.0 + 26.0 * (s.thrust / 500.0).min(1.0) as f32;
            let start = hub_p + egui::vec2(2.0, 0.0);
            p.add(egui::Shape::line(
                vec![start, start + egui::vec2(len, 0.0)],
                egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(255, 160, 60)),
            ));
            // 标签放在箭头**下方**居中：箭头右侧正是系绳/末端的方位，压上去会看不清
            p.text(start + egui::vec2(len * 0.5, 16.0), egui::Align2::CENTER_TOP,
                   format!("F {:.0} N", s.thrust),
                   egui::FontId::monospace(11.0), egui::Color32::from_rgb(255, 180, 90));
        }
        p.text(rect.left_top() + egui::vec2(8.0, 6.0), egui::Align2::LEFT_TOP,
               format!("主站 520 km · 质心 a {:.1} km · e {:.5}", s.a_alt, s.ecc),
               egui::FontId::monospace(11.0), egui::Color32::from_rgb(180, 200, 220));
        // 真实米数在这里明写：画面只夸大了 z，别的都没动
        p.text(rect.left_top() + egui::vec2(8.0, 22.0), egui::Align2::LEFT_TOP,
               format!("真实 z：主站 {:+.1} m，末端 {:+.1} m（画面 ×{:.0}）",
                       s.origin.z, s.origin.z + s.z[NODES - 1], OOP_EXAG),
               egui::FontId::monospace(10.0), egui::Color32::from_rgb(150, 170, 200));
    }

    /// 共转视口：上下两条**都**是弦对齐（主站→末端转成水平），共用同一套弧长参数。
    ///   上条 = 面内弯曲：节点相对弦的法向偏移 ×50（与 2D 版逐像素同一套算法）；
    ///   下条 = 面外 z 随弧长（RFC-0002 §3 Phase D「共转视口显示面外弯曲」）：
    ///          纵向按 `Z_STRIP_EXAG` 夸张，条带标题里同时印因子与**真实** max|z|（米）。
    /// 两条都按 T/T_nom 上色：灰 <0.2、绿 ≈1、红 >1.3；上条逐段标 kN。
    /// 面外关闭时下条是一条平直的零线并写明「max|z| = 0.00 m」——通道在不在，一眼能看出来。
    fn draw_tether(&self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));
        // 弦对齐：把主站->末端旋转到水平
        let (hx, hy) = s.pos[0];
        let (tx, ty) = s.pos[NODES - 1];
        let (dx, dy) = (tx - hx, ty - hy);
        let ang = -dy.atan2(dx);
        let (ca, sa) = (ang.cos() as f32, ang.sin() as f32);
        let rot = |x: f64, y: f64| -> egui::Vec2 {
            let (x, y) = ((x - hx) as f32, (y - hy) as f32);
            egui::vec2(x * ca - y * sa, x * sa + y * ca)
        };
        let span = ((tx - hx).hypot(ty - hy)) as f32;
        let scale = (rect.width() - 40.0) / span.max(1.0);
        // 节点在弦系里的坐标：(沿弦的弧长分数 t ∈ 0..1, 相对弦的法向偏移 米)。
        // 刚体倾斜下法向偏移 ≡ 0，所以上条只装面内挠度。
        let nodes: Vec<(f32, f32)> = (0..NODES)
            .map(|i| {
                let r = rot(s.pos[i].0, s.pos[i].1);
                ((r.x / span.max(1.0)).clamp(0.0, 1.0), r.y)
            })
            .collect();

        // 上下两条：等高的条带，中间留一条 20 px 的缝放标题
        let gap = 20.0;
        let strip_h = ((rect.height() - gap) * 0.5).max(40.0);
        let top = egui::Rect::from_min_size(rect.left_top(), egui::vec2(rect.width(), strip_h));
        let bot = egui::Rect::from_min_size(
            rect.left_top() + egui::vec2(0.0, strip_h + gap),
            egui::vec2(rect.width(), strip_h),
        );
        // 两条共用的水平映射：弦的 0..1 → 条带的 left+20 .. right-20（与 2D 版逐像素相同）
        let x_of = |strip: egui::Rect, t: f32| strip.left() + 20.0 + t * (strip.width() - 40.0);
        let color_of = |i: usize| {
            let ratio = if s.t_nom > 0.0 { s.ten[i] / s.t_nom } else { 0.0 };
            if ratio < 0.2 {
                egui::Color32::from_rgb(120, 120, 120)
            } else if ratio > 1.3 {
                egui::Color32::from_rgb(230, 80, 80)
            } else {
                egui::Color32::from_rgb(90, 210, 130)
            }
        };

        // ---- 上条：面内弯曲 ×50（原样搬过来）
        let inplane: Vec<egui::Pos2> = nodes
            .iter()
            .map(|&(t, normal)| egui::pos2(x_of(top, t), top.center().y + normal * 50.0 * scale * 0.9))
            .collect();
        for i in 0..SEGS {
            p.line_segment([inplane[i], inplane[i + 1]], egui::Stroke::new(2.0_f32, color_of(i)));
            let mid = inplane[i] + (inplane[i + 1] - inplane[i]) * 0.5;
            p.text(mid + egui::vec2(0.0, -8.0), egui::Align2::CENTER_BOTTOM,
                   format!("{:.0}", s.ten[i] / 1e3),
                   egui::FontId::monospace(10.0), egui::Color32::from_rgb(190, 210, 230));
        }
        p.circle_filled(inplane[0], 4.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(inplane[NODES - 1], 4.0, egui::Color32::from_rgb(90, 220, 140));
        p.text(top.left_top() + egui::vec2(6.0, 3.0), egui::Align2::LEFT_TOP,
               "上：面内弯曲 ×50 · 逐段标 kN", egui::FontId::monospace(10.0),
               egui::Color32::from_rgb(120, 140, 170));

        // ---- 下条：面外 z 随弧长（×Z_STRIP_EXAG）
        let z_scale = scale * Z_STRIP_EXAG;
        let z_clip = strip_h * 0.5 - 8.0;
        let out_of_plane: Vec<egui::Pos2> = (0..NODES)
            .map(|i| {
                let (t, _) = nodes[i];
                let dz = (s.z[i] as f32 * z_scale).clamp(-z_clip, z_clip);
                egui::pos2(x_of(bot, t), bot.center().y - dz) // 屏幕 y 向下，+z 画在上方
            })
            .collect();
        // 零线：面外没开启时这里就是一条平线，别让它无声消失
        p.line_segment(
            [egui::pos2(bot.left() + 20.0, bot.center().y), egui::pos2(bot.right() - 20.0, bot.center().y)],
            egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(46, 62, 86)),
        );
        for i in 0..SEGS {
            p.line_segment([out_of_plane[i], out_of_plane[i + 1]], egui::Stroke::new(2.0_f32, color_of(i)));
        }
        p.circle_filled(out_of_plane[0], 4.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(out_of_plane[NODES - 1], 4.0, egui::Color32::from_rgb(90, 220, 140));
        let max_z = s.z.iter().fold(0.0f64, |m, q| m.max(q.abs()));
        p.text(bot.left_top() + egui::vec2(6.0, 3.0), egui::Align2::LEFT_TOP,
               if max_z > 0.0 {
                   format!("下：面外 z ×{:.0} · 真实 max|z| = {:.2} m", Z_STRIP_EXAG, max_z)
               } else {
                   format!("下：面外 z ×{:.0} · max|z| = 0.00 m（面外模态未开启）", Z_STRIP_EXAG)
               },
               egui::FontId::monospace(10.0), egui::Color32::from_rgb(120, 140, 170));
    }

    fn draw_scope(&self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(6, 10, 16));
        // 2 km 视口，末端居中；网格 100 m
        let scale = rect.width().min(rect.height()) / 2000.0;
        let c = rect.center();
        let stroke = egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(22, 34, 52));
        for k in -10..=10 {
            let off = k as f32 * 100.0 * scale;
            p.line_segment([egui::pos2(c.x - 1000.0 * scale, c.y + off), egui::pos2(c.x + 1000.0 * scale, c.y + off)], stroke);
            p.line_segment([egui::pos2(c.x + off, c.y - 1000.0 * scale), egui::pos2(c.x + off, c.y + 1000.0 * scale)], stroke);
        }
        // 最后两段（相对末端）
        let tip = s.pos[NODES - 1];
        let to_screen = |x: f64, y: f64| -> egui::Pos2 {
            c + egui::vec2(((x - tip.0) as f32) * scale, ((y - tip.1) as f32) * scale)
        };
        for i in (NODES - 2)..(NODES - 1) {
            let a = to_screen(s.pos[i].0, s.pos[i].1);
            let b = to_screen(s.pos[i + 1].0, s.pos[i + 1].1);
            let seg = egui::Shape::line_segment([a, b], egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(90, 210, 130)));
            p.add(seg);
        }
        p.circle_filled(c, 3.5, egui::Color32::from_rgb(120, 255, 170));
        // 捕获/抛载闪光
        let dt = s.t - self.flash_t;
        if (0.0..6.0).contains(&dt) {
            let a = (1.0 - dt / 6.0).clamp(0.0, 1.0);
            let col = egui::Color32::from_rgba_unmultiplied(255, 200, 80, (160.0 * a as f32) as u8);
            p.circle_stroke(c, 18.0 + 30.0 * (1.0 - a as f32), egui::Stroke::new(2.0_f32, col));
        }
        p.text(rect.left_top() + egui::vec2(8.0, 6.0), egui::Align2::LEFT_TOP,
               format!("末端 2 km × 2 km · 网格 100 m · T_末段 {:.1} kN", s.ten[SEGS - 1] / 1e3),
               egui::FontId::monospace(10.0), egui::Color32::from_rgb(150, 170, 200));
    }

    fn draw_charts(&self, ui: &egui::Ui, rect: egui::Rect) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));
        if self.hist.len() < 2 {
            return;
        }
        let strips = 3usize;
        let h = rect.height() / strips as f32;
        let cols = [
            (egui::Color32::from_rgb(255, 170, 60), 0usize),
            (egui::Color32::from_rgb(90, 210, 130), 1),
            (egui::Color32::from_rgb(120, 170, 255), 2),
        ];
        for (color, idx) in cols {
            let top = rect.top() + idx as f32 * h;
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for r in &self.hist {
                let v = match idx {
                    0 => r.1,
                    1 => r.2,
                    _ => r.3,
                };
                lo = lo.min(v);
                hi = hi.max(v);
            }
            if !(hi > lo) {
                continue;
            }
            let n = self.hist.len();
            let pts: Vec<egui::Pos2> = self
                .hist
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    let v = match idx {
                        0 => r.1,
                        1 => r.2,
                        _ => r.3,
                    };
                    let x = rect.left() + 8.0 + (rect.width() - 16.0) * (i as f32 / (n - 1) as f32);
                    let y = top + 4.0 + (h - 10.0) * (1.0 - ((v - lo) / (hi - lo)) as f32);
                    egui::pos2(x, y)
                })
                .collect();
            p.add(egui::Shape::line(pts, egui::Stroke::new(1.5_f32, color)));
            let name = ["T_hub (kN)", "L0 (m)", "e"][idx];
            p.text(egui::pos2(rect.left() + 8.0, top + 4.0), egui::Align2::LEFT_TOP,
                   format!("{name}  {:.3} .. {:.3}", lo, hi),
                   egui::FontId::monospace(10.0), egui::Color32::from_rgb(150, 170, 200));
        }
    }
}

impl App {
    /// 每帧推进：暂停时不动，否则走 `speed * 50` 个物理步。
    /// `update()` 和 `--selftest` 都走这一条路径，避免"自检能跑、窗口不动"这种偏差。
    fn tick(&mut self) {
        if !self.paused {
            self.advance((self.speed * FRAME_STEPS as f64) as usize);
        }
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.tick();
        self.frames += 1;
        ctx.request_repaint(); // 连续动画
        egui::CentralPanel::default().show(ctx, |ui| {
            ui.add_space(2.0);
            self.ui(ui);
        });
        if ctx.input(|i| i.key_pressed(egui::Key::Questionmark)) {
            self.show_help = !self.show_help;
        }
        if self.show_help {
            egui::Window::new("说明（按 ? 关闭）")
                .collapsible(false)
                .resizable(false)
                .default_width(620.0)
                .show(ctx, |ui| {
                    ui.label(egui::RichText::new(HELP_TEXT).monospace());
                });
        }
        // 自截图：请求 -> 下一帧拿到 ColorImage -> 写 PPM -> 退出
        if let Some(path) = self.shot.clone() {
            if self.frames >= self.shot_frames && !self.shot_requested {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot);
                self.shot_requested = true;
            }
            let img = ctx.input(|i| {
                i.events.iter().find_map(|e| match e {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            });
            if let Some(img) = img {
                let [w, h] = img.size;
                let mut out = Vec::with_capacity(w * h * 3 + 32);
                out.extend_from_slice(format!("P6\n{} {}\n255\n", w, h).as_bytes());
                for px in &img.pixels {
                    out.extend_from_slice(&[px.r(), px.g(), px.b()]);
                }
                match std::fs::write(&path, &out) {
                    Ok(()) => println!(
                        "screenshot: {path} ({w}x{h}) t={:.2}s  max|z|={:.3} m  yaw={:+.1}° pitch={:+.1}°",
                        self.sim.t,
                        self.sim.max_abs_z,
                        self.yaw.to_degrees(),
                        self.pitch.to_degrees()
                    ),
                    Err(e) => eprintln!("screenshot 写入失败 {path}: {e}"),
                }
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                std::process::exit(0);
            }
        }
    }
}

const HELP_TEXT: &str = "\
【三个视口】
宏观轨道  手写正交 3D 投影（先绕 ẑ 转 yaw、再倾 pitch），地球仍是真半径的圆，轨道与系绳
          是投影折线，被地球挡住的半圈画暗一档。**主键在此视口拖动可改 yaw/pitch**，
          当前角度印在视口标题上。地球(6371 km)与 520 km 轨道(6891 km，仅高 8%)按真实比例；
          橙箭头 = 主站推力(大脑层近/远地点开关圆化)。100 km 系绳在此比例只有 6 px，
          给了最小可见长度。真实的 z 只有几十米（1 px ≈ 35 km），所以面外位移按标题上的
          「面外 ×N」显式夸大，左上角同时给出真实的 z 米数——放大多少写得明明白白。
共转系绳  相机锁定主站→末端弦线，上下两条都按弦对齐（同一个弧长横轴）× 同一个 T/T_nom
          配色：灰<0.2 绿≈1 红>1.3。
          上条 = 面内弯曲，法向偏移放大 ×50（真实纵向弛度约 150 m / 100 km），逐段标 kN；
          下条 = **面外 z**（Phase B 的模态就在这里看），纵向放大 ×400，标题同时印真实
          max|z| 米数。面外模态关着时下条是一条平直零线并写「max|z| = 0.00 m」。
末端 2 km 绳尖居中、100 m 网格；最后一段 10 km 比视口大，所以斜着出画。
【面外模态】控制栏「面外模态 --oop」/ CLI `--oop`：勾上即**重置到 t = 0**并注入 Phase B 的
          确定性扰动——末端 +n̂·1 m/s、主站 −n̂·1·m_tip/m_hub（n̂ = 初始角动量方向，
          零净动量 ⇒ 质心不动）。默认关闭：关着时 z ≡ 0，物理与数字与以前一致。
          命令行：`--selftest 60 --oop` 打印 max|z| 并在其为 0 时以非零码退出；
          `--shot out.ppm --oop --frames 120` 跑 120 帧后存 PPM 截图。
【底部三条曲线】与上方三视口同一时间轴
T_hub(kN) 顶段张力。捕获瞬间冲到 ~358 kN，之后按轴向呼吸模态振荡；脊髓泄压阀开着时
          几十秒收敛，关掉就一路振。
L0(m)     绞盘段原长。只在 T_hub > 1.08·T_nom 时单向放绳；平静后小脑以 0.08 m/s 收回。
e         质心偏心率。捕获/抛载各是一次冲量，会把它顶上去；大脑用 −k_e·e·r̂ 压回 0。
【因果读法】e 阶跃 = 有冲量 → T_hub 尖峰 = 冲量传到顶部 → L0 抬升 = 泄压阀放绳卸力。
【时间尺度】短跑 300 s 只看捕获与快环；轨道恢复要几千秒（一次捕获丢 31 m/s，500 N 需
          ~80 分钟），所以圆化请切「长跑 25 ks」。";

fn main() -> eframe::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // `--oop`：面外场景（RFC-0002 §3 Phase B 的确定性扰动）。默认关闭 ⇒ z ≡ 0。
    let oop = args.iter().any(|a| a == "--oop");
    let selftest = args.iter().position(|a| a == "--selftest");
    if let Some(i) = selftest {
        let n: usize = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(60);
        let ctx = egui::Context::default();
        let font = install_cjk_font(&ctx);
        let mut app = App::new_dummy(oop);
        // 中文字形是否真的进来：'中' 的宽度应接近整字宽（全角），而不是回退豆腐块的窄框。
        // egui 要跑过一帧才建立字体表，所以先空转一帧再查询。
        let _ = ctx.run(egui::RawInput::default(), |_| {});
        let w_cjk = ctx.fonts(|f| f.glyph_width(&egui::FontId::proportional(14.0), '中'));
        let w_lat = ctx.fonts(|f| f.glyph_width(&egui::FontId::proportional(14.0), 'A'));
        println!("CJK 字体: {:?}  '中' 宽 {:.2}px, 'A' 宽 {:.2}px", font, w_cjk, w_lat);
        // 投影参数先打出来：同样的 yaw/pitch 才能复现同一张画面
        println!(
            "3D 投影: yaw = {:+.1}°, pitch = {:+.1}°（宏观视口正交投影，面外夸张 ×{:.0}）",
            app.yaw.to_degrees(),
            app.pitch.to_degrees(),
            OOP_EXAG
        );
        for _ in 0..n {
            app.tick();
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| app.ui(ui));
            });
        }
        let s = app.sim.snap();
        println!(
            "selftest: {} 帧, t = {:.1} s, T_hub = {:.1} kN, a = {:.2} km, e = {:.5}, 载荷 {:.0} kg, 捕获={} 抛载={}",
            n, s.t, s.t_hub / 1e3, s.a_alt, s.ecc, s.payload, s.captured, s.released
        );
        // 面外自由度必须真的动起来：只打印不算验收
        println!(
            "面外: max|z| = {:.3} m（节点相对主站，峰值）{}",
            app.sim.max_abs_z,
            if oop { "，--oop 已在 t = 0 注入 n̂·1 m/s 的零净动量冲量" } else { "，平面场景未注入" }
        );
        println!(
            "共转视口下条（面外 z）夸张 ×{:.0}；上条（面内弯曲）夸张 ×50",
            Z_STRIP_EXAG
        );
        if oop && app.sim.max_abs_z == 0.0 {
            eprintln!("FAIL: --oop 场景的 max|z| = 0 —— 面外自由度没有接进来");
            std::process::exit(1);
        }
        return Ok(());
    }
    let shot = args.iter().position(|a| a == "--shot").and_then(|i| args.get(i + 1).cloned());
    let shot_frames = args
        .iter()
        .position(|a| a == "--frames")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(30usize);
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1320.0, 860.0]),
        ..Default::default()
    };
    eframe::run_native("Skyhook 3D", options, Box::new(move |cc| {
        let mut app = App::new(cc, Mode::Short, oop);
        app.shot = shot;
        app.shot_frames = shot_frames;
        Ok(Box::new(app))
    }))
}

impl App {
    fn new_dummy(oop: bool) -> Self {
        Self {
            sim: Sim::new(Mode::Short, oop),
            paused: false,
            speed: 20.0,
            hist: Vec::new(),
            flash_t: -1e9,
            frames: 0,
            show_help: false,
            shot: None,
            shot_requested: false,
            shot_frames: 30,
            yaw: YAW_DEFAULT,
            pitch: PITCH_DEFAULT,
        }
    }
}
