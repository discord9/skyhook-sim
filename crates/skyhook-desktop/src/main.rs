//! 桌面端：原生 Rust + egui 的三视口查看器。
//!
//! 直接复用 `skyhook-core`（与 CLI / wasm 同一份物理与控制），不走任何 IPC：
//! 每帧推进 `speed * 50` 个物理步，然后刷新三个视口与示波器。
//!
//! 用法：
//!   cargo run -p skyhook-desktop --release              # 开窗口
//!   cargo run -p skyhook-desktop --release -- --selftest 120   # 无窗口自检（CI/无显示环境）

use eframe::egui;
use skyhook_core::control::HierarchicalController;
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec2, MU, R_EARTH};

const DT: f64 = 0.01;
const FRAME_STEPS: usize = 50;
const CAPTURE_T: f64 = 209.4;
const RELEASE_T: f64 = 452.0;
const LONG_CAP_T: f64 = 25_000.0;
const NODES: usize = 11;
const SEGS: usize = 10;
const HISTORY: usize = 240;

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
}

impl Sim {
    fn new(mode: Mode) -> Self {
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
        Self { sk, ctrl, t: 0.0, captured: false, released: false, payload: 0.0, auto_capture: true, mode }
    }

    fn step_once(&mut self) {
        if self.auto_capture && !self.captured && self.t >= CAPTURE_T {
            self.sk.capture_payload(2000.0, Vec2::new(-40.0, 30.0));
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
        for i in 0..NODES {
            let p = self.sk.rel_pos[i].sub(hub);
            pos[i] = (p.x, p.y);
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
            ten,
            tip_mass: self.sk.mass[NODES - 1],
        }
    }

    fn reset(&mut self) {
        let mode = self.mode;
        *self = Sim::new(mode);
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
}

impl App {
    fn new(cc: &eframe::CreationContext<'_>, mode: Mode) -> Self {
        install_cjk_font(&cc.egui_ctx);
        Self { sim: Sim::new(mode), paused: false, speed: 20.0, hist: Vec::new(), flash_t: -1e9, frames: 0, show_help: false, shot: None, shot_requested: false }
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
                self.sim.sk.capture_payload(2000.0, Vec2::new(-40.0, 30.0));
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
        let titles = ["宏观轨道", "共转系绳（弯曲 ×50）", "末端 2 km（网格 100 m）"];
        for i in 0..3usize {
            let r = egui::Rect::from_min_size(
                egui::pos2(area.left() + i as f32 * (w3 + gap), area.top()),
                egui::vec2(w3, h_views),
            );
            let p = ui.painter_at(r);
            p.rect_filled(r, 3.0, egui::Color32::from_rgb(10, 14, 24));
            p.rect_stroke(r, 3.0, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(40, 56, 80)));
            p.text(r.left_top() + egui::vec2(8.0, 5.0), egui::Align2::LEFT_TOP, titles[i],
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

    fn draw_macro(&self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));
        // 以主站为中心：地球半径 6371 km，轨道 6891 km，系绳 100 km
        let hub_r = (R_EARTH + 520e3) as f32;
        let scale = rect.height() * 0.42 / hub_r; // 地球占视口高度 42%
        // c 是轨道圆心 = 地心；主站在 c 正上方一个轨道半径处。之前把地心错放到
        // c 下方一个半径，等于把地球整体往下挪了一个地球半径（看起来"轨道圈偏上"）。
        let c = rect.center();
        let earth_c = c;
        let earth_r = R_EARTH as f32 * scale;
        p.circle_filled(earth_c, earth_r, egui::Color32::from_rgb(16, 67, 107));
        p.circle_stroke(earth_c, earth_r, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(60, 140, 200)));
        // 轨道圈（虚线用短线段近似）
        let orbit_r = hub_r * scale;
        let mut a = 0.0f32;
        while a < std::f32::consts::TAU {
            let p1 = c + egui::vec2(orbit_r * a.cos(), orbit_r * a.sin());
            let p2 = c + egui::vec2(orbit_r * (a + 0.03).cos(), orbit_r * (a + 0.03).sin());
            p.line_segment([p1, p2], egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(70, 110, 150)));
            a += 0.06;
        }
        // 系绳真实长度只有 100 km ≈ 6 px（轨道半径的 1.4%）：按真实比例画，
        // 但给一个最小可见长度，并在旁边标注，避免看成"没有系绳"。
        let hub = c + egui::vec2(0.0, -orbit_r);
        let tip_real = hub + egui::vec2(s.pos[NODES - 1].0 as f32 * scale, s.pos[NODES - 1].1 as f32 * scale);
        let dir = (tip_real - hub).normalized();
        let len_min = 14.0;
        let tip = hub + dir * (tip_real - hub).length().max(len_min);
        p.line_segment([hub, tip], egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(230, 200, 60)));
        p.text(tip + egui::vec2(6.0, -3.0), egui::Align2::LEFT_BOTTOM, "系绳 100 km",
               egui::FontId::proportional(10.0), egui::Color32::from_rgb(200, 190, 120));
        p.circle_filled(hub, 3.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(tip, 2.5, egui::Color32::from_rgb(90, 220, 140));
        // 推力箭头（沿主站速度方向，这里近似切向）
        if s.thrust > 1.0 {
            // 推力箭头沿切向（水平），从主站往右画；标签放箭头右边，避开上方的系绳标注
            let len = 14.0 + 26.0 * (s.thrust / 500.0).min(1.0) as f32;
            let start = hub + egui::vec2(2.0, 0.0);
            p.add(egui::Shape::line(
                vec![start, start + egui::vec2(len, 0.0)],
                egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(255, 160, 60)),
            ));
            p.text(start + egui::vec2(len + 5.0, 0.0), egui::Align2::LEFT_CENTER,
                   format!("F {:.0} N", s.thrust),
                   egui::FontId::monospace(11.0), egui::Color32::from_rgb(255, 180, 90));
        }
        p.text(rect.left_top() + egui::vec2(8.0, 6.0), egui::Align2::LEFT_TOP,
               format!("主站 {:.0} km · 质心 a {:.1} km · e {:.5}", (R_EARTH + 520e3 - R_EARTH) / 1e3, s.a_alt, s.ecc),
               egui::FontId::monospace(11.0), egui::Color32::from_rgb(180, 200, 220));
    }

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
        // 以弦的中点作为屏幕中心：否则整条系绳会从面板正中往右画出面板
        let base = rect.center() - egui::vec2(span * scale * 0.5, 0.0);
        let to_screen = |v: egui::Vec2| base + egui::vec2(v.x * scale, v.y * scale * 0.9);
        // 弯曲放大：取节点相对弦线的法向偏移 ×50
        let pts: Vec<egui::Pos2> = (0..NODES)
            .map(|i| {
                let r = rot(s.pos[i].0, s.pos[i].1);
                let t = (r.x / span.max(1.0)).clamp(0.0, 1.0);
                let chord = egui::vec2(t * span, 0.0);
                let normal = r - chord;
                to_screen(chord + normal * 50.0)
            })
            .collect();
        for i in 0..SEGS {
            let ratio = if s.t_nom > 0.0 { s.ten[i] / s.t_nom } else { 0.0 };
            let color = if ratio < 0.2 {
                egui::Color32::from_rgb(120, 120, 120)
            } else if ratio > 1.3 {
                egui::Color32::from_rgb(230, 80, 80)
            } else {
                egui::Color32::from_rgb(90, 210, 130)
            };
            p.line_segment([pts[i], pts[i + 1]], egui::Stroke::new(2.0_f32, color));
            let mid = pts[i] + (pts[i + 1] - pts[i]) * 0.5;
            p.text(mid + egui::vec2(0.0, -8.0), egui::Align2::CENTER_BOTTOM,
                   format!("{:.0}", s.ten[i] / 1e3),
                   egui::FontId::monospace(10.0), egui::Color32::from_rgb(190, 210, 230));
        }
        p.circle_filled(pts[0], 4.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(pts[NODES - 1], 4.0, egui::Color32::from_rgb(90, 220, 140));
        let sag = 0.5 * (0.0f32);
        p.text(rect.left_bottom() + egui::vec2(8.0, -6.0), egui::Align2::LEFT_BOTTOM,
               format!("弯曲 ×50 · 逐段标注 kN{sag}"), egui::FontId::monospace(10.0),
               egui::Color32::from_rgb(120, 140, 170));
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
            if self.frames >= 30 && !self.shot_requested {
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
                    Ok(()) => println!("screenshot: {path} ({w}x{h}) t={:.2}s", self.sim.t),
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
宏观轨道  地球(6371 km)与 520 km 轨道(6891 km，仅高 8%)按真实比例；橙箭头 = 主站推力
          (大脑层近/远地点开关圆化)。100 km 系绳在此比例只有 6 px，给了最小可见长度。
共转系绳  相机锁定主站→末端弦线；每段标 kN，颜色按 T/T_nom：灰<0.2 绿≈1 红>1.3；
          弯曲量放大 ×50（真实纵向弛度约 150 m / 100 km）。
末端 2 km 绳尖居中、100 m 网格；最后一段 10 km 比视口大，所以斜着出画。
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
    let selftest = args.iter().position(|a| a == "--selftest");
    if let Some(i) = selftest {
        let n: usize = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(60);
        let ctx = egui::Context::default();
        let font = install_cjk_font(&ctx);
        let mut app = App::new_dummy();
        // 中文字形是否真的进来：'中' 的宽度应接近整字宽（全角），而不是回退豆腐块的窄框。
        // egui 要跑过一帧才建立字体表，所以先空转一帧再查询。
        let _ = ctx.run(egui::RawInput::default(), |_| {});
        let w_cjk = ctx.fonts(|f| f.glyph_width(&egui::FontId::proportional(14.0), '中'));
        let w_lat = ctx.fonts(|f| f.glyph_width(&egui::FontId::proportional(14.0), 'A'));
        println!("CJK 字体: {:?}  '中' 宽 {:.2}px, 'A' 宽 {:.2}px", font, w_cjk, w_lat);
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
        return Ok(());
    }
    let shot = args.iter().position(|a| a == "--shot").and_then(|i| args.get(i + 1).cloned());
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1320.0, 860.0]),
        ..Default::default()
    };
    eframe::run_native("Skyhook 2D", options, Box::new(move |cc| {
        let mut app = App::new(cc, Mode::Short);
        app.shot = shot;
        Ok(Box::new(app))
    }))
}

impl App {
    fn new_dummy() -> Self {
        Self { sim: Sim::new(Mode::Short), paused: false, speed: 20.0, hist: Vec::new(), flash_t: -1e9, frames: 0, show_help: false, shot: None, shot_requested: false }
    }
}
