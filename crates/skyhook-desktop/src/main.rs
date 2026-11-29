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
/// 运营 a–t 累计曲线的点数上限（超了就抽稀一半，保留全程）
const A_HIST_MAX: usize = 4000;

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
/// 共转 3D 视口的两个**非几何轴**夸张因子（只有画出来的长度被放大，数字永远是真实米数）。
/// 固定常数、**不随数据自动量程**（否则波形会随帧跳动）：
///   Y 面内弯曲 ×300 —— 实测 max|y| ≈ 117 m ⇒ 画幅 35 km，约 1/3 根弦；
///   Z 面外     ×2000 —— 实测 max|z| = 42.3 m ⇒ 画幅 85 km，与弦同量级，摆动一眼可见。
const Y_EXAG: f64 = 300.0;
const Z_EXAG: f64 = 2000.0;
/// 共转 3D 视口的默认相机；轴长（真实米数）印在轴的标签上
const TYAW_DEFAULT: f64 = 45.0 * std::f64::consts::PI / 180.0;
/// 45° 等轴测的标准俯角：atan(1/√2) = 35.264°
const TPITCH_DEFAULT: f64 = 0.6154797086703873;
/// 名义峰值偏离（实测 max|y| ≈ 117 m、max|z| = 42.3 m，留一点余量）：只用来定画幅比例尺，
/// 是常数 ⇒ 永不随帧缩放；画幅足以容下整段运行的摆动，不会把带子/茎画出面板。
const NOM_Y_M: f64 = 150.0;
const NOM_Z_M: f64 = 45.0;
/// 画幅用的**名义弦长**（100 km）。轴的长度、刻度的位置只由它决定，不用实测弦长——
/// 实测弦长会随张力和呼吸模态伸缩（±10 m 量级），用它定画幅会让整根轴和所有刻度数字
/// 每帧跟着抖零点几个像素。真值仍然印在数字和标题里（弦 ≈ 100 km）。
const NOM_CHORD_M: f64 = 100_000.0;
/// 频谱：中点节点的弦去趋势面外挠曲 `flex_mid`（RFC-0002 §3 Phase B 的定义），
/// **每 100 个物理步（= 1.0 s 仿真时间）采一个点**，与倍速/帧率无关。
/// 4096 点 ⇒ 0.244 mHz 分辨率、0 … 500 mHz 量程（Nyquist = 0.5 Hz）。
const FFT_N: usize = 4096;
/// eframe Storage 里存面板开关掩码的键
const SHOW_KEY: &str = "skyhook.panels";
const FFT_EVERY: usize = 100;
/// 质心轨迹环的长度：61 个样本 × 1 s = 最近 60 s（含两端）
const CM_TRACE: usize = 61;
/// 已知的两个频率：自转 2π/ω = 2.39 mHz（419 s）与裸系绳的面外挠曲模态。
/// 后者用**有符号** flex_mid 测得的 5.6 mHz（178 s）——Phase B 公布的 88.98 s 是 flex_rms 的
/// |·| 把频率翻倍造成的假象（5.60 mHz 的 |sin| 过同一个 FFT 会落在 11.23 mHz）。
const F_ROT_MHZ: f64 = 2.39;
const F_FLEX_MHZ: f64 = 5.6;
/// 宏观视口的默认视角（度）。**这两个数不能随手加大**：
/// 轨道半径/地球半径 = 6891/6371 = 0.9245，正交投影下轨道椭圆的竖直半轴 = R_orbit·scale·cos(pitch)，
/// 要让它整圈落在球外（不"插进地球"）就必须
///     cos(pitch) ≥ R_earth/R_orbit = 0.9245  ⇒  pitch ≤ 22.4°
/// 40° 时竖直半轴只有 149 px、地球 175 px，上下两段弧必然被地球盖住——即使画家顺序是对的，
/// 看上去也像"轨道在地球里"。所以默认取 15°（cos = 0.966，竖直半轴 ≈ 183 px vs 175 px，约 8 px 余量）；
/// z 仍然可见（sin 15° = 0.26），想更"3D"请自己拖动——拖过 22.4° 之后遮挡就是真实画面了。
const MACRO_YAW_DEG: f64 = 25.0;
const MACRO_PITCH_DEG: f64 = 15.0;
const YAW_DEFAULT: f64 = MACRO_YAW_DEG * std::f64::consts::PI / 180.0;
const PITCH_DEFAULT: f64 = MACRO_PITCH_DEG * std::f64::consts::PI / 180.0;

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
    /// 质心速度大小 (m/s)：恢复模型的 τ 需要它
    v_cm: f64,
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

/// 入站:出站比的显示形式：`1:2` / `1:0`（单向）/ `1:0.25`。
fn ratio_label(r: f64) -> String {
    if (r - r.round()).abs() < 1e-9 {
        format!("1:{:.0}", r)
    } else {
        format!("1:{:.2}", r)
    }
}

/// 质心轨道的半长轴 (m)：`a = 1 / (2/r − v²/μ)`。`--campaign-duty` 的复原判据就是它。
fn sma_of(cm: Vec3, cmv: Vec3) -> f64 {
    let r = cm.norm();
    1.0 / (2.0 / r - cmv.dot(cmv) / MU)
}

/// 迭代 radix-2 Cooley–Tukey（就地）。没有依赖，4096 点只要 ~50k 次运算。
fn fft_radix2(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2usize;
    while len <= n {
        let ang = -2.0 * std::f64::consts::PI / len as f64;
        let (wr, wi) = (ang.cos(), ang.sin());
        let mut i = 0usize;
        while i < n {
            let (mut cr, mut ci) = (1.0f64, 0.0f64);
            for k in 0..len / 2 {
                let (ur, ui) = (re[i + k], im[i + k]);
                let (xr, xi) = (re[i + k + len / 2], im[i + k + len / 2]);
                let (vr, vi) = (xr * cr - xi * ci, xr * ci + xi * cr);
                re[i + k] = ur + vr;
                im[i + k] = ui + vi;
                re[i + k + len / 2] = ur - vr;
                im[i + k + len / 2] = ui - vi;
                let ncr = cr * wr - ci * wi;
                ci = cr * wi + ci * wr;
                cr = ncr;
            }
            i += len;
        }
        len <<= 1;
    }
}

/// 两路**有符号**弦残差的环形缓冲 + 频谱（面内 / 面外），采样在物理步里做（1 Hz）。
/// 有符号很关键：`|sin|` 的谱峰会跑到两倍频去（Phase B 的 flex_rms 88.98 s 就是这么来的）。
struct Spectrum {
    buf_in: Vec<f32>,
    buf_out: Vec<f32>,
    pos: usize,
    filled: usize,
    dirty: bool,
    /// 归一化幅度谱 0..=N/2（各自峰值 = 1.0）
    mag_in: Vec<f32>,
    mag_out: Vec<f32>,
    /// 原始峰值幅度（米）
    amp_in: f64,
    amp_out: f64,
    /// 每路前两个峰：(mHz, 周期 s)
    peaks_in: [(f64, f64); 2],
    peaks_out: [(f64, f64); 2],
    /// 每路信号自身的历史最大 |值|（米）：判断通道到底有没有被激励
    max_in: f64,
    max_out: f64,
}

impl Spectrum {
    fn new() -> Self {
        Self {
            buf_in: vec![0.0; FFT_N],
            buf_out: vec![0.0; FFT_N],
            pos: 0,
            filled: 0,
            dirty: false,
            mag_in: vec![0.0; FFT_N / 2 + 1],
            mag_out: vec![0.0; FFT_N / 2 + 1],
            amp_in: 0.0,
            amp_out: 0.0,
            peaks_in: [(0.0, 0.0); 2],
            peaks_out: [(0.0, 0.0); 2],
            max_in: 0.0,
            max_out: 0.0,
        }
    }

    fn push(&mut self, in_v: f32, out_v: f32) {
        self.buf_in[self.pos] = in_v;
        self.buf_out[self.pos] = out_v;
        self.pos = (self.pos + 1) % FFT_N;
        self.filled = (self.filled + 1).min(FFT_N);
        self.dirty = true;
        self.max_in = self.max_in.max(in_v.abs() as f64);
        self.max_out = self.max_out.max(out_v.abs() as f64);
    }

    /// Hann 窗 + radix-2 FFT；返回 (幅度谱 0..N/2, 原始峰值, 前两个峰)
    fn one_channel(buf: &[f32], pos: usize, filled: usize) -> (Vec<f32>, f64, [(f64, f64); 2]) {
        let n = FFT_N;
        let mut re = vec![0.0f64; n];
        let mut im = vec![0.0f64; n];
        let filled = filled.max(2);
        let start = (pos + n - filled) % n;
        for i in 0..filled {
            let v = buf[(start + i) % n] as f64;
            let w = 0.5 - 0.5 * (2.0 * std::f64::consts::PI * i as f64 / (filled - 1) as f64).cos();
            re[i] = v * w;
        }
        fft_radix2(&mut re, &mut im);
        let raw: Vec<f64> = (0..=n / 2).map(|k| (re[k] * re[k] + im[k] * im[k]).sqrt()).collect();
        let peak = raw.iter().cloned().fold(0.0f64, f64::max).max(1e-15);
        let mut mag: Vec<f32> = vec![0.0; n / 2 + 1];
        for (k, m) in raw.iter().enumerate() {
            mag[k] = (*m / peak) as f32;
        }
        // 前两个峰：忽略 DC（bin 0..2），只取局部极大，且两个峰至少隔 3 个 bin
        let mut cand: Vec<(f64, usize)> = (2..mag.len() - 1)
            .filter(|&k| mag[k] >= mag[k - 1] && mag[k] >= mag[k + 1])
            .map(|k| (mag[k] as f64, k))
            .collect();
        cand.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
        let bin_hz = 1.0 / (FFT_N as f64); // 1 s 采样
        let mut chosen: Vec<usize> = Vec::new();
        for (_, k) in cand {
            if chosen.iter().all(|&c| c.abs_diff(k) > 3) {
                chosen.push(k);
                if chosen.len() == 2 {
                    break;
                }
            }
        }
        let mut peaks = [(0.0, 0.0); 2];
        for (slot, k) in peaks.iter_mut().zip(chosen.iter()) {
            let f_hz = *k as f64 * bin_hz;
            *slot = (f_hz * 1e3, if f_hz > 0.0 { 1.0 / f_hz } else { 0.0 });
        }
        (mag, 4.0 * peak / n as f64, peaks)
    }

    fn recompute(&mut self) {
        let (mi, ai, pi) = Self::one_channel(&self.buf_in, self.pos, self.filled);
        let (mo, ao, po) = Self::one_channel(&self.buf_out, self.pos, self.filled);
        self.mag_in = mi;
        self.mag_out = mo;
        self.amp_in = ai;
        self.amp_out = ao;
        self.peaks_in = pi;
        self.peaks_out = po;
        self.dirty = false;
    }
}

/// 负载/捕获相关的可调项（控制栏「负载」组编辑的就是它；重置回到这里的 Default）。
#[derive(Clone, Copy)]
struct Load {
    /// 捕获质量 (kg)
    mass: f64,
    /// 捕获法向误差 dz (m/s)：加在捕获速度误差的 z 分量上，0 = 与旧行为逐位一致
    dz: f64,
    /// 抛载质量 (kg)
    rel_mass: f64,
    /// 到点自动捕获（`--bare` 的预设会把它关掉，之后可以再单独打开）
    auto: bool,
    /// 初始带载：t = 0 就把载荷装在末端（只加质量，不动速度）
    initial: bool,
    /// 周期作业（捕获 → 抛载），按姿态触发
    seq: bool,
    /// 作业周期：每 N 圈做一次
    seq_n: u32,
    /// 运营节拍（等补能恢复）：节奏由"质心半长轴复原要多久"决定，= CLI 的 `--campaign-duty`。
    /// 与 `seq` 互斥（打开一个就关掉另一个）。
    duty: bool,
    /// 复原带宽 (km)：半长轴回到 目标 − 带宽 以内才允许抓下一件
    duty_band_km: f64,
    /// 最长等待 (s)：等这么久还没复原 ⇒ 记一次「复原超时」，下一个窗口照抓
    duty_wait_s: f64,
    /// 主站电推限幅 (N)：CLI 的 `--thrust`，默认 500
    thrust_n: f64,
    /// 入站:出站质量比 `r = m_in / m_out`（CLI 的 `--campaign-exchange`）。0 = 单向 = 今天的行为。
    exchange: f64,
    /// 入站相对速度 (m/s)（CLI 的 `--inbound-dv`）：−1 = 自动（末端半径上的圆轨道），>= 0 = 就用它
    inbound_dv: f64,
}

impl Default for Load {
    fn default() -> Self {
        Self {
            mass: 2000.0,
            dz: 0.0,
            rel_mass: 5000.0,
            auto: true,
            initial: false,
            seq: false,
            seq_n: 1,
            duty: false,
            duty_band_km: 1.0,
            duty_wait_s: 20_000.0,
            thrust_n: 500.0,
            // 入站:出站比全局默认 2.0（动量中性附近）：两个循环模式一开就是双向搬运。
            // 0 = 单向是**对照**，不是运营方案 —— 显式设 0 仍然允许，但会触发预警。
            exchange: 2.0,
            // 入站相对速度默认 300 m/s = 由**兼容设施接力交付**的入站（准静态、温和交接）。
            // `自动（−1）` 仍可选：那是"末端半径上的圆轨道载荷"（520 km 处 ≈1244 m/s），
            // 冲击大到会把系绳打到接近松弛 —— 只用于冲击对比，不适合当运营默认。
            inbound_dv: 300.0,
        }
    }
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
    /// 裸系绳（Phase B 的原配置）：不自动捕获载荷、三层控制器全关，只打 t = 0 的法向冲量
    bare: bool,
    /// 本次运行里 `max|z|`（节点相对主站的面外位移峰值，米）：selftest 用它断言
    max_abs_z: f64,
    /// 负载/捕获配置（控制栏可改）
    load: Load,
    /// 系统失效（塌陷/坠入地球）：一旦置位就冻结仿真，HUD 与宏观视口显示原因
    fault: Option<String>,
    /// 主站张力连续为 0 的累计时间（秒），配合质心下降判据
    slack_t: f64,
    /// 上一帧的质心高度（米），用于"张力为 0 且在下降"判据
    prev_alt: f64,
    /// 周期作业状态：已完成的圈数、事件计数、上/下穿越的去抖标志
    seq_rot: usize,
    seq_k: usize,
    seq_down_armed: bool,
    seq_up_armed: bool,
    seq_last_t: f64,
    /// 物理步计数：频谱按"每 100 步（1 s 仿真时间）"采样，与帧率/倍速无关
    steps: usize,
    /// 中点挠曲的频谱（Phase B 的 flex_mid）
    spec: Spectrum,
    /// 质心轨迹环（61 个样本、1 s 一个）：(t, r_cm 千米, |v_cm| 千米/秒, 该秒内的 max|v| 千米/秒)。
    /// 失效判据靠它把"真的掉进大气"和"数值炸了"分开——只看当前这一帧是分不清的。
    cm_trace: [(f64, f64, f64, f64); CM_TRACE],
    /// 环里下一个要写的位置 / 已写样本数（<= CM_TRACE）
    cm_head: usize,
    cm_count: usize,
    /// 本次运行里所有节点的 max|v|（米/秒）：数值失稳的直接判据
    max_v_node: f64,
    /// 运营节拍状态机：0 = 等捕获窗口，1 = 等抛载窗口，2 = 等复原
    duty_state: u8,
    /// 下一次允许捕获的时刻（复原后立刻放行，所以通常就是"当下"）
    duty_next_capture_t: f64,
    /// 本件抛载的时刻：复原计时从它开始
    duty_release_t: f64,
    /// 捕获之后过了多少步（抛载要等 >= 1000 步 = 10 s，与 CLI 的 REL_GUARD 一致）
    duty_since_capture: usize,
    /// 目标质心半长轴 (m)：本场景 t = 0 的值（= 初始 520 km 圆轨道）
    duty_a_target: f64,
    /// 每次**捕获**的时刻（算节拍）/ 每次复原等了多久 / 已经抛出去的件数
    duty_captures: Vec<f64>,
    duty_waits: Vec<f64>,
    duty_delivered: usize,
    /// 当前这次复原是否已超时 / 累计超时次数
    duty_timeout: bool,
    duty_timeouts: usize,
    /// 每件载荷的 Δv (m/s/圈)：与 CLI 同一套记账 `½·v_cm·|Δa|/a`（捕获前 vs 抛载后）
    duty_dvs: Vec<f64>,
    /// 自转角速度 ω (rad/s)：动量记账 `Δv = 2ω·L_tip·m/M` 用（取自 SkyhookConfig）
    omega: f64,
    /// 运营节拍全程的主站张力 min/max (kN)：用来判断"是不是一直在贴近松弛"
    ops_t_hub_min: f64,
    ops_t_hub_max: f64,
    /// 末端朝地（tip-down）时的**最低高度** (km)：设计门限 200 / 硬底线 120 都看它
    min_tip_km: f64,
    /// 首次跌破 200 km 的时刻（s）：selftest 用它打印事件
    tip_warn_t: Option<f64>,
    /// 本次捕获前的质心半长轴 / |v_cm|（Δv 记账用）
    duty_a_pre: f64,
    duty_v_pre: f64,
}

impl Sim {
    fn new(mode: Mode, oop: bool, bare: bool, mut load: Load) -> Self {
        if bare {
            load.auto = false; // --bare 预设：关掉自动捕获（之后可再单独打开）
        }
        let cfg = SkyhookConfig::default();
        let seg = cfg.total_len / cfg.n_segments as f64;
        let sk = Skyhook::new(&cfg);
        let (cm0, vcm0, _, _) = sk.diagnostics();
        let mut ctrl = HierarchicalController::new(cm0.norm() - R_EARTH, seg);
        ctrl.enable_spinal = !bare;
        ctrl.enable_cerebellum = !bare;
        ctrl.enable_brain = !bare;
        ctrl.t_nom = sk.t_nominal;
        ctrl.l0_ref = sk.rest_len[0];
        ctrl.max_hub_thrust = load.thrust_n; // CLI 的 `--thrust`，默认 500 N
        let mut sim = Self {
            sk,
            ctrl,
            t: 0.0,
            captured: false,
            released: false,
            payload: 0.0,
            auto_capture: load.auto,
            load,
            fault: None,
            slack_t: 0.0,
            prev_alt: f64::INFINITY,
            seq_rot: 0,
            seq_k: 0,
            seq_down_armed: true,
            seq_up_armed: true,
            seq_last_t: 0.0,
            mode,
            oop,
            bare,
            max_abs_z: 0.0,
            steps: 0,
            spec: Spectrum::new(),
            cm_trace: [(0.0, 0.0, 0.0, 0.0); CM_TRACE],
            cm_head: 0,
            cm_count: 0,
            max_v_node: 0.0,
            duty_state: 0,
            // 首次捕获窗口 = π/ω（与 CLI 的 `next_capture_t` 同一约定），之后由复原时刻决定
            duty_next_capture_t: std::f64::consts::PI / cfg.omega,
            duty_release_t: 0.0,
            duty_since_capture: 0,
            duty_a_target: sma_of(cm0, vcm0),
            duty_captures: Vec::new(),
            duty_waits: Vec::new(),
            duty_delivered: 0,
            duty_timeout: false,
            duty_timeouts: 0,
            duty_dvs: Vec::new(),
            omega: cfg.omega,
            ops_t_hub_min: f64::INFINITY,
            ops_t_hub_max: f64::NEG_INFINITY,
            min_tip_km: f64::INFINITY,
            tip_warn_t: None,
            duty_a_pre: 0.0,
            duty_v_pre: 0.0,
        };
        // `--oop` 或 `--bare` 都注入 Phase B 的零净动量法向冲量（bare 就是 Phase B 的完整配置）
        if oop || bare {
            sim.kick_out_of_plane();
        }
        // 初始带载：t = 0 就把载荷装到末端（只加质量、先动量为零 ⇒ 速度不变）
        if load.initial && load.mass > 0.0 {
            sim.sk.capture_payload(load.mass, Vec3::default());
            sim.captured = true;
            sim.payload += load.mass;
        }
        sim
    }

    /// 入站载荷在末端处的相对速度（与 CLI `--inbound-dv` 同一条推导）：
    ///   * `Load.inbound_dv >= 0`：纯切向顺行、模长就是它（干净的交接，不含径向分量）；
    ///   * −1：**末端所在半径上的圆轨道**速度减掉末端速度 —— `v_circ(r_tip)·t̂ − v_tip`。
    /// `t̂ = ẑ × r̂` 是顺行切向。全部从当前状态算出来，不虚构转移轨道。
    fn inbound_rel_vel(&self) -> Vec3 {
        let tip = NODES - 1;
        let r = self.sk.origin.add(self.sk.rel_pos[tip]);
        let rn = r.norm();
        let rhat = r.scale(1.0 / rn);
        let that = Vec3::new(0.0, 0.0, 1.0).cross(rhat);
        if self.load.inbound_dv >= 0.0 {
            that.scale(self.load.inbound_dv)
        } else {
            that.scale((MU / rn).sqrt()).sub(self.sk.vel[tip])
        }
    }

    /// tip-down 捕获 = CLI `exchange_catch` 的同款**双向交换**（真实的加质 + 动量事件）：
    ///   1. `r = 0`：逐位等于旧行为 —— 直接按 `(-40, +30, dz)` 的捕获误差抓 `m_out`；
    ///   2. `r > 0`：先抓入站 `m_in = r·m_out`（相对速度 = 上一条的推导值）；
    ///      `r > 1` 时多出来的 `(r−1)·m_out` 立刻在底部就地放出（零相对速度）；
    ///      `r < 1` 时缺的 `(1−r)·m_out` 按老规矩用捕获误差挂上来（= 出站那件货自己）；
    ///   3. 末端最后带着 `m_out` 去 tip-up 抛。捕获误差只作用在**出站**那部分上。
    fn catch_outbound(&mut self, m_out: f64) {
        let r = self.load.exchange.max(0.0);
        if r <= 0.0 {
            self.sk.capture_payload(m_out, Vec3::new(-40.0, 30.0, self.load.dz));
            return;
        }
        let m_in = r * m_out;
        let dv_in = self.inbound_rel_vel();
        self.sk.capture_payload(m_in, dv_in);
        if m_in > m_out {
            self.sk.release_payload(m_in - m_out, Vec3::default());
        } else if m_in < m_out {
            self.sk.capture_payload(m_out - m_in, Vec3::new(-40.0, 30.0, self.load.dz));
        }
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
        if self.fault.is_some() {
            return; // 已失效：冻结（图表不再延长，HUD 显示原因）
        }
        if self.auto_capture && !self.captured && self.t >= CAPTURE_T {
            let (m, dz) = (self.load.mass, self.load.dz);
            self.sk.capture_payload(m, Vec3::new(-40.0, 30.0, dz));
            self.captured = true;
            self.payload += 2000.0;
        }
        if self.mode == Mode::Long && !self.released && self.t >= RELEASE_T {
            self.sk.release_payload(self.load.mass.min(self.sk.mass[NODES - 1] - 1.0), Vec3::default());
            self.released = true;
            self.payload = (self.payload - 2000.0).max(0.0);
        }
        // 周期作业：按姿态触发（tip-down 捕获 / tip-up 抛载），每 N 圈做一次
        if self.load.seq {
            let n = self.load.seq_n.max(1) as usize;
            let align = self.sk.tip_radial_alignment();
            // 去抖：离开窗口才重新武装，一次穿越只出一次事件
            if align > -0.80 {
                self.seq_down_armed = true;
            }
            if align < 0.80 {
                self.seq_up_armed = true;
            }
            if align < -0.95 && self.seq_down_armed && self.payload < 1.0 && self.seq_rot % n == 0 {
                self.seq_down_armed = false;
                let m = self.load.mass;
                if m > 0.0 {
                    self.catch_outbound(m);
                    self.captured = true;
                    self.payload += m;
                    self.seq_k += 1;
                    self.seq_last_t = self.t;
                    let (cm, _, _, _) = self.sk.diagnostics();
                    println!(
                        "作业: 第 {} 次捕获 t = {:.1} s · 质心高度 {:.1} km · max|z| = {:.1} m",
                        self.seq_k, self.t, (cm.norm() - R_EARTH) / 1e3, self.max_abs_z
                    );
                }
            } else if align > 0.95 && self.seq_up_armed && self.payload >= 1.0 {
                self.seq_up_armed = false;
                let m = self.load.rel_mass.min(self.sk.mass[NODES - 1] - 1.0);
                self.sk.release_payload(m, Vec3::default());
                self.released = true;
                self.payload = (self.payload - m).max(0.0);
                self.seq_rot += 1;
                self.seq_last_t = self.t;
                let (cm, _, _, _) = self.sk.diagnostics();
                println!(
                    "作业: 第 {} 圈抛载 t = {:.1} s · 质心高度 {:.1} km · max|z| = {:.1} m",
                    self.seq_rot, self.t, (cm.norm() - R_EARTH) / 1e3, self.max_abs_z
                );
            }
        }

        // ---- 运营节拍（CLI `--campaign-duty` 的桌面版）：抓 → 抛 → **等质心半长轴复原** → 再抓。
        // 节奏由"复原要多久"决定，而不是由自转周期决定；等超过 `最长等待` 就记一次「复原超时」
        // （增推跟不上），下一个窗口照抓 —— 这样界面永远能看见节拍，而不是卡死。
        if self.load.duty {
            match self.duty_state {
                0 => {
                    // 等 tip-down 捕获窗口（阈值与 CLI 的 -0.999 一致）
                    if self.t >= self.duty_next_capture_t && self.sk.tip_radial_alignment() < -0.999 {
                        let m = self.load.mass;
                        if m > 0.0 {
                            // Δv 记账：捕获**之前**取质心状态（捕获会改它）
                            let (cmp, vcmp, _, _) = self.sk.diagnostics();
                            self.duty_a_pre = sma_of(cmp, vcmp);
                            self.duty_v_pre = vcmp.norm();
                            self.catch_outbound(m);
                            self.captured = true;
                            self.payload += m;
                            self.duty_captures.push(self.t);
                            self.duty_since_capture = 0;
                            self.duty_state = 1;
                            let (cm, _, _, _) = self.sk.diagnostics();
                            println!(
                                "运营: 第 {} 件捕获 t = {:.1} s · 质心高度 {:.1} km",
                                self.duty_captures.len(),
                                self.t,
                                (cm.norm() - R_EARTH) / 1e3
                            );
                        }
                    }
                }
                1 => {
                    // 等 tip-up 抛载窗口（至少 10 s，抑制同一次穿越的抖动 = CLI 的 REL_GUARD）
                    self.duty_since_capture += 1;
                    if self.sk.tip_radial_alignment() > 0.999 && self.duty_since_capture >= 1_000 {
                        let m = self.load.mass.min(self.sk.mass[NODES - 1] - 1.0);
                        self.sk.release_payload(m, Vec3::default());
                        self.released = true;
                        self.payload = (self.payload - m).max(0.0);
                        self.duty_delivered += 1;
                        self.duty_release_t = self.t;
                        self.duty_state = 2;
                        // Δv (m/s/圈)：抛载**之后**的质心半长轴才是这一圈的终点（与 CLI 同式）
                        let (cmp, vcmp, _, _) = self.sk.diagnostics();
                        let a_post = sma_of(cmp, vcmp);
                        if self.duty_a_pre > 0.0 {
                            self.duty_dvs.push(
                                0.5 * self.duty_v_pre * ((a_post - self.duty_a_pre) / self.duty_a_pre).abs(),
                            );
                        }
                        let (cm, _, _, _) = self.sk.diagnostics();
                        println!(
                            "运营: 第 {} 件抛载 t = {:.1} s · 质心高度 {:.1} km",
                            self.duty_delivered,
                            self.t,
                            (cm.norm() - R_EARTH) / 1e3
                        );
                    }
                }
                _ => {
                    // 等复原：每 1 s 看一次（= CLI 的 100 步），半长轴回到 目标−带宽 就放行
                    if self.steps % FFT_EVERY == 0 {
                        let (cm, cmv, _, _) = self.sk.diagnostics();
                        let a = sma_of(cm, cmv);
                        let band = self.load.duty_band_km * 1e3;
                        if a >= self.duty_a_target - band {
                            self.duty_waits.push(self.t - self.duty_release_t);
                            self.duty_timeout = false;
                            self.duty_state = 0;
                            self.duty_next_capture_t = self.t;
                        } else if self.t - self.duty_release_t > self.load.duty_wait_s {
                            self.duty_waits.push(self.t - self.duty_release_t);
                            self.duty_timeout = true;
                            self.duty_timeouts += 1;
                            self.duty_state = 0;
                            self.duty_next_capture_t = self.t;
                            println!(
                                "运营: 复原超时 t = {:.1} s（等了 {:.0} s，Δa 还差 {:.1} km）",
                                self.t,
                                self.t - self.duty_release_t,
                                (self.duty_a_target - a) / 1e3
                            );
                        }
                    }
                }
            }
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
        // ---- 失效判据：坠入地球 / 张力长期为 0 且质心在下降
        {
            let (cm, cmv, _, _) = self.sk.diagnostics();
            let r = cm.norm();
            let alt = r - R_EARTH;
            // 所有节点的 max|v|：单侧弹簧从松弛到张紧的那一下先在这里露头（质心还完全正常）
            let v_node = self.sk.vel.iter().fold(0.0f64, |m, v| m.max(v.norm()));
            if v_node > self.max_v_node {
                self.max_v_node = v_node;
            }
            // 质心轨迹：每 1 s 一个样本（= 100 个物理步，与倍速/帧率无关），环里始终是最近 60 s。
            // 判"数值失稳"还是"真实衰减"必须看这一段历史：炸开的那一帧 r_cm 自己也会变 0，单帧分不清。
            if (self.steps + 1) % FFT_EVERY == 0 {
                self.cm_trace[self.cm_head] =
                    (self.t, r / 1e3, cmv.norm() / 1e3, self.max_v_node / 1e3);
                self.cm_head = (self.cm_head + 1) % CM_TRACE;
                self.cm_count = (self.cm_count + 1).min(CM_TRACE);
                self.max_v_node = 0.0; // 每秒重新计峰：判词要的是"这一秒"的节点速度，不是整段运行的
            }
            // 末端朝地的最低高度：设计门限 200 km（阻力 29 N 量级）→ 橙字提醒；
            // 硬底线 120 km（稠密大气）→ 直接判失效、冻结（与失效机制同一套，重置可清）
            let r_tip = self.sk.origin.add(self.sk.rel_pos[NODES - 1]).norm();
            let tip_km = (r_tip - R_EARTH) / 1e3;
            if tip_km < self.min_tip_km {
                self.min_tip_km = tip_km;
                if self.min_tip_km < 200.0 && self.tip_warn_t.is_none() {
                    self.tip_warn_t = Some(self.t);
                    println!(
                        "设计余量不足：末端朝地 {:.1} km < 200 km（阻力 29 N 量级，且快速上升）（t = {:.1} s 首次触发）",
                        self.min_tip_km, self.t
                    );
                }
            }
            if self.load.duty {
                let th = self.sk.tensions[0] / 1e3;
                if th < self.ops_t_hub_min {
                    self.ops_t_hub_min = th;
                }
                if th > self.ops_t_hub_max {
                    self.ops_t_hub_max = th;
                }
            }
            if !alt.is_finite() || r <= R_EARTH || alt < 0.0 || v_node > 50e3 {
                let msg = self.verdict(r, cmv.norm(), v_node);
                self.fault = Some(msg);
            } else if self.min_tip_km < 120.0 {
                self.fault = Some(format!("末端进大气（{:.1} km），仿真中止", self.min_tip_km));
            } else if self.sk.tensions[0] <= 0.0 {
                self.slack_t += DT;
                if self.slack_t > 3.0 && alt < self.prev_alt {
                    self.fault = Some(format!(
                        "主站张力连续 {:.1} s 为 0 且质心在下降（{:.0} km）",
                        self.slack_t,
                        alt / 1e3
                    ));
                }
            } else {
                self.slack_t = 0.0;
            }
            if alt.is_finite() {
                self.prev_alt = alt;
            }
        }
        self.steps += 1;
        for q in &self.sk.rel_pos {
            let az = q.z.abs();
            if az > self.max_abs_z {
                self.max_abs_z = az;
            }
        }
        // 频谱采样必须在这里（物理步循环内）：每 100 步 = 1.0 s 仿真时间一个样本，
        // 与倍速/帧率无关——按帧采样会因为 20× 倍速而混叠。
        if self.steps % FFT_EVERY == 0 {
            self.sample_flex_mid();
        }
    }

    /// RFC-0002 §3 Phase B 的 `flex_rms`（与 CLI 遥测同一列）：逐节点相对 hub→tip 弦线的面外残差取 RMS
    ///   flex_i = z_i − [z_0 + (s_i/s_tip)(z_tip − z_0)]
    /// 刚体倾斜下逐位为 0（所以它真的是弹性模态，不是整体摆动），且是**有符号**的标量，
    /// 不会像取模那样把 ω 折叠成 2ω。
    fn sample_flex_mid(&mut self) {
        let n = self.sk.rel_pos.len();
        let hub = self.sk.rel_pos[0];
        let tip = self.sk.rel_pos[n - 1];
        let chord = tip.sub(hub);
        let len = chord.norm();
        if !(len > 1.0) {
            return;
        }
        let e = chord.scale(1.0 / len);
        // 轨道面内的单位法向：ẑ × ê
        let n_hat = Vec3::new(0.0, 0.0, 1.0).cross(e);
        let nn = n_hat.norm();
        let i = n / 2;
        let r = self.sk.rel_pos[i].sub(hub);
        let f = (r.dot(e) / len).clamp(0.0, 1.0);
        let z0 = hub.z;
        let zt = tip.z;
        // 两路**有符号**残差（取模/RMS 会把 |sin| 的谱峰推到两倍频——Phase B 的 88.98 s 就是这个假象）
        let out = self.sk.rel_pos[i].z - (z0 + f * (zt - z0));
        let in_plane = if nn > 1e-12 { r.dot(n_hat.scale(1.0 / nn)) } else { 0.0 };
        self.spec.push(in_plane as f32, out as f32);

    }

    /// 失效分类：只在**第一次**越过失效判据时调用一次（`r_cm` / `v_cm` 用米与米/秒，
    /// `v_node` = 触发那一帧所有节点的 max|v|）。
    ///
    /// 三种判词：
    ///   * 真实衰减 —— 质心真的掉到 100 km 大气线以内，且速度还是轨道量级；
    ///   * 数值失稳 —— `|v_cm| > 20 km/s` 或任一节点 `|v| > 50 km/s`：dt = 0.01 s 扛不住
    ///     单侧弹簧从松弛到张紧那一下的冲击（质心仍然健康，崩的只是一个节点的速度）；
    ///   * 其余情况 —— 沿用原来的保守判词。
    fn verdict(&self, r_cm: f64, v_cm: f64, v_node: f64) -> String {
        // 判词里的 r_cm / |v_cm| 用轨迹环里**最近一个还正常的 1 s 样本**：炸开的那一帧数字
        // 已经没有意义（单侧弹簧从松弛到张紧的一步之内 |v| 就能窜好几个量级），
        // 而真实衰减的样本本来就是正常的，照样读得到。没有可用样本时才退回当前帧。
        let sane = |r: f64, v: f64, vm: f64| {
            r.is_finite() && v.is_finite() && vm.is_finite() && r > 1.0e6 && v <= 20e3 && vm <= 50e3
        };
        let mut pick: Option<(f64, f64, f64)> = None;
        if self.cm_count > 0 {
            let newest = (self.cm_head + CM_TRACE - 1) % CM_TRACE;
            for back in 0..self.cm_count {
                let (_, r, v, vm) = self.cm_trace[(newest + CM_TRACE - back) % CM_TRACE];
                let (r, v, vm) = (r * 1e3, v * 1e3, vm * 1e3);
                if sane(r, v, vm) {
                    pick = Some((r, v, vm));
                    break;
                }
            }
        }
        let (r_c, v_c, v_sec) = pick.unwrap_or((r_cm, v_cm, v_node));
        // |v|_max 报"触发帧"与"上一秒峰值"里更大的那个：触发帧才是判据用的那个数
        let v_max = if v_node.is_finite() { v_sec.max(v_node) } else { v_sec };
        let km = |x: f64| -> String {
            if !x.is_finite() {
                return "—".to_string();
            }
            let v = x / 1e3;
            if v.abs() < 1.0e3 {
                format!("{v:.3}")
            } else if v.abs() < 1.0e5 {
                format!("{v:.1}")
            } else {
                format!("{v:.2e}")
            }
        };
        let unstable = v_c > 20e3 || v_max > 50e3;
        if r_c <= R_EARTH + 100e3 && !unstable {
            return format!(
                "轨道衰减进入大气（r ≤ R_EARTH+100 km，v_cm = {} km/s）",
                km(v_c)
            );
        }
        if unstable {
            return format!(
                "数值失稳（r_cm = {} km，|v_cm| = {} km/s，|v|_max = {} km/s，dt = {:.2} s 不足）",
                km(r_c),
                km(v_c),
                km(v_max),
                DT
            );
        }
        format!("质心高度 {} km，已进入地球", km(r_c - R_EARTH))
    }

    /// 最近 60 s 的质心轨迹（每 5 s 一个点），失效时与判词一起打出来：
    /// 一眼能看出是"质心自己在掉"还是"质心没事、某个节点炸了"。
    fn print_cm_trace(&self) {
        if self.cm_count == 0 {
            return;
        }
        println!("质心轨迹（最近 {} s，每 5 s 一个点）：", self.cm_count - 1);
        let oldest = if self.cm_count < CM_TRACE { 0 } else { self.cm_head };
        for k in 0..self.cm_count {
            if (self.cm_count - 1 - k) % 5 != 0 {
                continue; // 从最新往回每 5 个样本打一个（最近的那个一定打）
            }
            let (t, r, v, vm) = self.cm_trace[(oldest + k) % CM_TRACE];
            println!(
                "  t = {:8.1} s   r_cm = {:8.1} km   |v_cm| = {:.3} km/s   |v|_max = {:6.2} km/s",
                t, r, v, vm
            );
        }
        println!("  节点 |v|_max（本次运行峰值）= {:.1} km/s", self.max_v_node / 1e3);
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
            v_cm: cmv.norm(),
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
        let (mode, oop, bare, load) = (self.mode, self.oop, self.bare, self.load);
        *self = Sim::new(mode, oop, bare, load); // t = 0 重建：冲量因此永远打在 t = 0
    }

    /// 切换"裸系绳"（Phase B 原配置）：同样重置到 t = 0。
    fn set_bare(&mut self, on: bool) {
        self.bare = on;
        self.reset();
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

/// 正交投影的公共实现（宏观视口与共转 3D 视口共用同一套公式）：
///   u = x·cosψ − y·sinψ,  v = x·sinψ + y·cosψ
///   屏幕 = c + scale·( u , −(v·cosθ + z·sinθ) )      （egui 的 y 向下，所以取负）
fn ortho(yaw: f64, pitch: f64, r: Vec3, scale: f64, c: egui::Pos2) -> egui::Pos2 {
    let (syaw, cyaw) = yaw.sin_cos();
    let (spit, cpit) = pitch.sin_cos();
    let u = r.x * cyaw - r.y * syaw;
    let v = r.x * syaw + r.y * cyaw;
    egui::pos2(c.x + (u * scale) as f32, c.y - ((v * cpit + r.z * spit) * scale) as f32)
}

/// 同一次旋转下的视线深度（正 = 离观察者更远）。
fn ortho_depth(yaw: f64, pitch: f64, r: Vec3) -> f64 {
    let (syaw, cyaw) = yaw.sin_cos();
    let (spit, cpit) = pitch.sin_cos();
    -spit * (r.x * syaw + r.y * cyaw) + cpit * r.z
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
    /// 共转 3D 视口的视角（弧度）：主键拖拽改，双击复位到默认
    tyaw: f64,
    tpitch: f64,
    /// 四个示波器面板的开关（关掉的可以在「视图」菜单里重开；窗口位置由 egui 自己记）
    p_t_hub: bool,
    p_l0: bool,
    p_e: bool,
    p_spec: bool,
    /// 第 5 块面板：运营半长轴（累计 a–t 曲线，默认关，从「视图」打开）
    p_a: bool,
    /// 运营 a–t 曲线的累计历史 (t, a_alt km)：整段运行都留着（超长时抽稀一半）
    a_hist: Vec<(f64, f64)>,
    /// 四个面板是否已经放过默认位置（只放一次，之后交给 egui/用户）
    placed: [bool; 5],
    /// 上一帧的屏幕尺寸：尺寸一变就重新摆一次面板
    last_screen: egui::Vec2,
    /// 三视口占的那块矩形（点）：示波器窗口默认平铺在它下面的空档里
    view_area: egui::Rect,
    /// 底部面板要占的高度（点）：三视口按它让位
    reserved_bottom: f32,
    /// 每块面板当前的位置（拖拽会改它；重摆会覆盖它）
    panel_pos: [Option<egui::Pos2>; 5],
    /// 控制栏「负载」组的当前值（重置回到默认）
    load: Load,
    /// `--until <s>`：跑到该仿真时刻就停（默认 None = 各模式自己的结束条件）
    until: Option<f64>,
    /// 上一帧各面板是否可见（用于"从关闭变打开 ⇒ 回默认格子"）
    prev_show: [bool; 5],
    /// 上一帧各面板的实际矩形（自检/调试用）
    last_rects: [egui::Rect; 5],
    /// 启动/重置后的"稳定期"帧数：这期间每帧都重新摆面板，窗口尺寸settle后交给用户
    settle: u32,
    /// 本次重摆是否已经清过 egui 的窗口记忆
    areas_reset: bool,
    /// 上一帧实测的两行控制栏宽度（点）：自检打印它，用来证明窄窗口下不会被右边缘切掉
    bar_w: [f32; 2],
}

impl App {
    fn new(cc: &eframe::CreationContext<'_>, mode: Mode, oop: bool, bare: bool, load: Load) -> Self {
        install_cjk_font(&cc.egui_ctx);
        // 面板开关跨启动保留：eframe 的 Storage 存一个 4 字符掩码，不用引入 serde
        let mask = cc
            .storage
            .and_then(|st| st.get_string(SHOW_KEY))
            .unwrap_or_else(|| "11110".to_string());
        // 老版本存的是 4 位掩码：第 5 块（运营 a）没有记录时按"关"处理，其余按"开"
        let bit = |i: usize| mask.as_bytes().get(i).map(|b| *b == b'1').unwrap_or(i < 4);
        Self {
            sim: Sim::new(mode, oop, bare, load),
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
            tyaw: TYAW_DEFAULT,
            tpitch: TPITCH_DEFAULT,
            p_t_hub: bit(0),
            p_l0: bit(1),
            p_e: bit(2),
            p_spec: bit(3),
            p_a: bit(4),
            a_hist: Vec::new(),
            placed: [true; 5],
            last_screen: egui::Vec2::ZERO,
            view_area: egui::Rect::NOTHING,
            reserved_bottom: 0.0,
            panel_pos: [None; 5],
            load,
            until: None,
            prev_show: [true; 5],
            last_rects: [egui::Rect::NOTHING; 5],
            settle: 150,
            areas_reset: false,
            bar_w: [0.0; 2],
        }
    }

    /// `--panels 11111`：直接给 5 个面板的开关（截图/自检用，绕过 eframe 存储的掩码）
    fn apply_panel_mask(&mut self, mask: &str) {
        let bit = |i: usize, d: bool| mask.as_bytes().get(i).map(|b| *b == b'1').unwrap_or(d);
        self.p_t_hub = bit(0, true);
        self.p_l0 = bit(1, true);
        self.p_e = bit(2, true);
        self.p_spec = bit(3, true);
        self.p_a = bit(4, false);
        self.placed = [true; 5];
        self.settle = 150;
        self.areas_reset = false;
    }

    /// 恢复时间常数 τ = μ·M / (2·a²·v·k_a)：一阶指数回落的时间常数。
    /// k_a 直接读控制器（不在界面里硬编码），M / a / v 全部取当前状态。
    fn recovery_tau(&self, a: f64, v: f64) -> f64 {
        let m: f64 = self.sim.sk.mass.iter().sum();
        let k_a = self.sim.ctrl.brain_k_a.max(1e-9);
        MU * m / (2.0 * a * a * v * k_a)
    }

    /// 预计"从当前 Δa 回落到收敛带"还要多久（秒）。用同一条指数：t = τ·ln(Δa / band)。
    fn recovery_eta(&self, s: &Snap) -> f64 {
        let a = (s.a_alt + R_EARTH / 1e3) * 1e3;
        let gap = (self.sim.duty_a_target - a).max(1.0);
        let band = (self.load.duty_band_km * 1e3).max(1.0);
        if gap <= band {
            return 0.0;
        }
        self.recovery_tau(a, s.v_cm.max(1.0)) * (gap / band).ln()
    }

    /// 不可持续预警：用 campaign 的动量记账（Δv = 2ω·L_tip/M 每 kg）算出每圈掉多少 Δa，
    /// 再用恢复模型估计"能不能在最长等待内补回来"。返回 None = 这套配置可持续。
    ///
    /// 记账全部从状态读：M = 系统总质量、L_tip = 质心到末端的距离、ω 取自 SkyhookConfig、
    /// k_a 取自控制器 —— 没有一个是硬编码的。
    fn sustain_warning(&self, s: &Snap) -> Option<String> {
        if !(self.load.duty || self.load.seq) || self.load.mass <= 0.0 {
            return None;
        }
        let mm: f64 = self.sim.sk.mass.iter().sum();
        let (cm, cmv, _, _) = self.sim.sk.diagnostics();
        // 质心到末端的**力臂**：末端的相对位置减掉质心相对主站的偏移（rel_pos 是相对主站的）。
        // 这样它不随系绳姿态变（t = 0 时约 80 km，与 CLI 的记账同一个数）。
        let cm_off = cm.sub(self.sim.sk.origin);
        let l_tip = self.sim.sk.rel_pos[NODES - 1].sub(cm_off).norm().max(1.0);
        let r_cm = cm.norm();
        let k_a = self.sim.ctrl.brain_k_a.max(1e-9);
        // campaign 的动量记账：每 kg 每件 2ω·L_tip/M (m/s)
        // 每 kg 每件的动量代价 = 2ω·L_tip/M（campaign 的记账）；入站把它按 r 抵掉一部分
        let dv_cost = 2.0 * self.sim.omega * l_tip / mm;
        // 入站相对速度：显式给了就用它；「自动」用 tip-down 的**名义**几何估
        // （末端被自转拖慢 ω·L_tip），而不是当前这一刻的瞬时值 —— 否则预估值会随相位抖。
        let dv_in = if self.load.exchange > 0.0 {
            if self.load.inbound_dv >= 0.0 {
                self.load.inbound_dv
            } else {
                ((MU / (r_cm + l_tip)).sqrt() - (cmv.norm() - self.sim.omega * l_tip)).max(0.0)
            }
        } else {
            0.0
        };
        let dv_signed = (dv_cost - self.load.exchange * dv_in / mm) * self.load.mass;
        let dv = dv_signed.abs();
        // dv = (v/2)·Δa/a ⇒ Δa
        let a_t = self.sim.duty_a_target;
        let v_t = cmv.norm().max(1.0);
        let da = (2.0 * a_t * dv / v_t).max(1.0);
        // 恢复是从"掉完之后"的低轨道开始的：用 a_post / v_post 估 τ
        let a_post = (a_t - da).max(R_EARTH * 0.5);
        let v_post = (MU / a_post).sqrt();
        let band = (self.load.duty_band_km * 1e3).max(1.0);
        let t_rec = self.recovery_tau(a_post, v_post) * (da / band).ln();
        let cap = self.load.duty_wait_s.max(1.0);
        let mut lines: Vec<String> = Vec::new();
        // 周期作业（每圈一件、节奏由自转定）：这个节拍本身就是单向搬运 —— 一开就点名，
        // 不再等它自己掉下来才发现问题。
        if self.load.seq {
            lines.push(if self.load.exchange <= 0.0 {
                format!(
                    "⚠ 每圈一件 + {}：每圈掉 {:.1} km，单向搬运必然衰减；对照实验可以跑，但别把它当运营方案",
                    ratio_label(self.load.exchange),
                    da / 1e3
                )
            } else {
                format!(
                    "⚠ 每圈一件（节拍由自转定，不是由补能定）+ {}：每圈 Δa ≈ {:+.1} km（模型记账）；这个节拍只适合当对照，可持续的运营请用「运营节拍」",
                    ratio_label(self.load.exchange),
                    // 符号约定：正的 dv_signed = 净丢动量 ⇒ Δa **下降**（负号让文字读起来对）
                    -2.0 * a_t * dv_signed / v_t / 1e3
                )
            });
        } else if self.load.exchange <= 0.0 {
            // r = 0（单向）：运营节拍的"补能追得回来"依赖双向交换 —— 单独点名
            lines.push(format!(
                "⚠ 单向（r=0）每圈掉 {:.1} km，靠补能追不回来；本模式建议 r≥2（模型估计恢复 {:.1} ks / 最长等待 {:.0} ks）",
                da / 1e3,
                t_rec / 1e3,
                cap / 1e3
            ));
        }
        // 载荷/推力/带宽本身撑不住：预计恢复超出最长等待（运营节拍专属，周期作业已由上面那条点名）
        if !self.load.seq && t_rec > 0.97 * cap {
            let tol = if t_rec > cap { ">" } else { "≈" };
            lines.push(format!(
                "⚠ 该载荷在 {:.0} N / k_a={:.3} 下不可持续：每圈掉 {:.1} km，预计恢复 {:.1} ks {} 最长等待 {:.0} ks（可用 --ka-schedule on 或减小载荷）",
                self.load.thrust_n,
                k_a,
                da / 1e3,
                t_rec / 1e3,
                tol,
                cap / 1e3
            ));
        }
        let _ = s;
        if lines.is_empty() {
            None
        } else {
            Some(lines.join("\n"))
        }
    }

    /// 运营节拍的一行读数（只在运营模式显示）：件数 / 节拍 / 吞吐 / 状态 / 当前 Δa。
    /// 节拍 = 两次**捕获**的平均间隔（只有 >= 2 件才有定义）；吞吐 ton/天 = 载荷 × 86400 / 节拍。
    fn duty_line(&self, s: &Snap) -> String {
        let n = self.sim.duty_captures.len();
        let cadence = if n >= 2 {
            (self.sim.duty_captures[n - 1] - self.sim.duty_captures[0]) / (n - 1) as f64
        } else {
            0.0
        };
        let t_day = if cadence > 0.0 {
            self.load.mass * 86400.0 / cadence / 1000.0
        } else {
            0.0
        };
        let target_km = (self.sim.duty_a_target - R_EARTH) / 1e3;
        let band_km = self.load.duty_band_km;
        let status = match self.sim.duty_state {
            1 => "投送中".to_string(),
            2 if self.sim.duty_timeout => "复原超时".to_string(),
            2 => {
                // 恢复中：给"还差多少 → 收敛带"和预计剩余时间（同一条指数，τ 从控制器常量算）
                let gap = (target_km - s.a_alt).max(0.0);
                let eta = self.recovery_eta(s);
                let eta_txt = if eta > self.load.duty_wait_s {
                    format!("> {:.0} ks，会超时", self.load.duty_wait_s / 1e3)
                } else {
                    format!("{:.1} ks", eta / 1e3)
                };
                format!("恢复中 {:.1}→{:.1} km（还剩约 {}）", gap, band_km, eta_txt)
            }
            _ => "等待窗口".to_string(),
        };
        let dv_mean = if self.sim.duty_dvs.is_empty() {
            0.0
        } else {
            self.sim.duty_dvs.iter().sum::<f64>() / self.sim.duty_dvs.len() as f64
        };
        // 一行、按用户给的字段顺序：件数 · 平均节拍 · t/天 · 状态 · 当前 Δa · 交换 · Δv
        format!(
            "运营：第 {} 件 · 节拍 {:.0} s · {:.2} t/天 · 状态 {} · 当前 Δa = {:+.2} km · 交换 {} · Δv {:.2} m/s/圈",
            self.sim.duty_delivered,
            cadence,
            t_day,
            status,
            s.a_alt - target_km,
            if self.load.exchange <= 0.0 {
                "1:0（单向，不可持续）".to_string()
            } else {
                ratio_label(self.load.exchange)
            },
            dv_mean,
        )
    }

    fn advance(&mut self, steps: usize) {
        if self.sim.fault.is_some() {
            return; // 系统失效：冻结
        }
        if let Some(until) = self.until {
            if self.sim.t >= until {
                return; // --until：跑到指定仿真时刻就停
            }
        }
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
        // 运营 a–t：这是**累计**曲线（整个战役都留着），所以不用 HISTORY 那个 240 点环；
        // 超过 A_HIST_MAX 点就抽稀一半 —— 时间轴按真实 t 画，抽稀后的不等间隔也没关系。
        self.a_hist.push((s.t, s.a_alt));
        if self.a_hist.len() > A_HIST_MAX {
            self.a_hist = self.a_hist.iter().step_by(2).cloned().collect();
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui) {
        let snap = self.sim.snap();

        // 控制栏分两行：一行放"运行 / 操作"（每帧都在点），一行放"状态 / 控制 / 实验 / 视图"。
        // 挤在一行时最后几个控件会被窗口右边缘切掉（窄窗口下 100% 发生），两行都留得住。
        let row1 = ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 6.0; // 条目多，间距收到 6 px（省 ~30 px/行）
            if ui.button(if self.paused { "▶ 继续" } else { "⏸ 暂停" }).clicked() {
                self.paused = !self.paused;
            }
            ui.label("倍速");
            for x in [1.0, 5.0, 20.0] {
                ui.selectable_value(&mut self.speed, x, format!("{x:.0}×"));
            }
            if ui.button("重置").clicked() {
                self.sim.reset();
                self.hist.clear();
            }
            ui.separator();
            if ui.button("立即捕获").clicked() {
                let m = self.load.mass;
                self.sim.sk.capture_payload(m, Vec3::new(-40.0, 30.0, self.load.dz));
                self.sim.captured = true;
                self.sim.payload += m;
                self.flash_t = self.sim.t;
            }
            if ui.button("抛载").on_hover_text("按「抛载」质量抛掉末端载荷（无分离残差）").clicked() {
                let m = self.load.rel_mass.min(self.sim.sk.mass[NODES - 1] - 1.0);
                self.sim.sk.release_payload(m, Vec3::default()); // 无分离残差 = 旧行为
                self.sim.released = true;
                self.sim.payload = (self.sim.payload - m).max(0.0);
                self.flash_t = self.sim.t;
            }
            // 负载组：质量、捕获法向误差、抛载质量（自动/初始带载在第二行）
            ui.separator();
            ui.label("负载");
            ui.add(egui::DragValue::new(&mut self.load.mass).speed(50.0).range(0.0..=5000.0)
                .prefix("捕获 ").suffix(" kg"));
            ui.add(egui::DragValue::new(&mut self.load.dz).speed(0.1).range(-10.0..=10.0)
                .prefix("dz ").suffix(" m/s"))
                .on_hover_text("捕获速度误差的法向（z）分量，对应 CLI 的 --capture-dz。默认 0 与旧行为逐位一致。");
            ui.add(egui::DragValue::new(&mut self.load.rel_mass).speed(50.0).range(0.0..=5000.0)
                .prefix("抛载 ").suffix(" kg"));
            // 双向交换（只在运营节拍 / 周期作业时才有意义）：入站:出站比 + 入站相对速度
            if self.load.duty || self.load.seq {
                ui.add(egui::DragValue::new(&mut self.load.exchange).speed(0.25).range(0.0..=4.0)
                    .prefix("r ").custom_formatter(|v, _| format!("{:.2}", v)))
                    .on_hover_text(
                        "入站:出站质量比 r = m_in / m_out（CLI 的 --campaign-exchange）。\n\
                         0 = 单向（今天的行为）；tip-down 抓入站 r×抛载质量，r>1 时多出来的\n\
                         (r−1)×抛载质量在底部就地放出，剩下的抛载质量带到 tip-up 抛出。\n\
                         默认 r = 2 / Δv入 = 300 m/s 是「兼容设施接力」的准静态点。\n\
                         注意：动量中性点随入站速度走 —— 1244 m/s 时约在 r ≈ 2，300 m/s 时要 r ≈ 8\n\
                         （超出量程），所以 r = 2 + 300 m/s 是**温和的净损失**，靠补能能补回来。\n\
                         r = 0（单向）只是对照，会一直掉轨道。");
                ui.add(egui::DragValue::new(&mut self.load.inbound_dv).speed(10.0).range(-1.0..=2000.0)
                    .prefix("Δv入 ").suffix(" m/s"))
                    .on_hover_text(
                        "入站载荷在末端处的相对速度（CLI 的 --inbound-dv）。\n\
                         **300 m/s（默认）= 由兼容设施接力交付的入站**：准静态、温和交接，系绳张力留在正常带内。\n\
                         −1 = 自动：末端所在半径上的**圆轨道**载荷的相对速度（520 km 处约 1244 m/s）——\n\
                         冲击大到会让系绳长时间贴近松弛，只用于冲击对比。\n\
                         ≥ 0 = 纯切向顺行、模长就是它。");
                self.sim.load.exchange = self.load.exchange;
                self.sim.load.inbound_dv = self.load.inbound_dv;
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
        })
        .response
        .rect
        .width();
        let row2 = ui.horizontal(|ui| {
            // 第二行条目最多（两个循环模式的控件都在这儿），间距收到 5 px 才装得下
            ui.spacing_mut().item_spacing.x = 5.0;
            ui.checkbox(&mut self.load.auto, "自动捕获")
                .on_hover_text("到 t = 209.4 s 自动捕获一次（--bare 预设会关掉它，之后可以再打开）");
            // 周期作业与运营节拍互斥：只显示**当前开着**那一组的时间参数（另一组的控件藏起来），
            // 这样 963 px 宽的窗口里两行也不会溢出。
            let mut seq_changed = false;
            if !self.load.duty {
                let seq_box = ui.checkbox(&mut self.load.seq, "周期作业（每圈一件，对照用）")
                    .on_hover_text("周期作业（每圈一件，对照用）：节奏由**自转周期**定 —— 末端朝下（tip-down）捕获、朝上（tip-up）抛载。\n这是旧假设，实测单向搬运每圈掉 0.032 m/s/kg 的轨道能量，只能当对照；可持续的运营请用「运营节拍」。\n一开就自动套用循环模式的默认值：250 kg + r = 2（双向、动量中性附近）。\n与「运营节拍」互斥：打开它会关掉运营节拍。");
                ui.add(egui::DragValue::new(&mut self.load.seq_n).speed(0.1).range(1..=10)
                    .prefix("每 ").suffix(" 圈"));
                seq_changed = seq_box.changed();
            }
            if seq_changed {
                if self.load.seq {
                    self.load.duty = false; // 两个作业模式互斥
                    // 循环模式的默认载荷 = 500 N 下可持续的那一档；普通短跑/长跑仍是 2000 kg。
                    // 捕获与抛载都设 250 kg：这一模式本来就是"每圈一件"的搬运，两边不一样
                    // （抓 250 抛 5000）等于每圈净丢质量，照样掉轨道。
                    self.load.mass = 250.0;
                    self.load.rel_mass = 250.0;
                    self.load.inbound_dv = 300.0;
                }
                self.sim.load = self.load;
                self.hist.clear();
            } else {
                self.sim.load.seq = self.load.seq;
                self.sim.load.seq_n = self.load.seq_n;
            }
            // 运营节拍（等补能恢复）：节奏由"质心半长轴复原要多久"决定（= CLI 的 --campaign-duty）
            let duty_box = ui.checkbox(&mut self.load.duty, "运营节拍")
                .on_hover_text("运营节拍（等补能恢复）· 默认 250 kg / r=2 / Δv入=自动（500 N 下可持续的那一档）：抓一件 → 抛出去 → **等**质心半长轴回到「目标 − 收敛带」以内（大脑层继续增推）→ 再抓下一件。\n节奏因此由复原速度决定，而不是由自转周期决定；等超过「最长等待」记一次「复原超时」。\n与「周期作业」互斥：打开它会关掉周期作业。");
            if duty_box.changed() {
                if self.load.duty {
                    self.load.seq = false; // 两个作业模式互斥
                    self.load.auto = false;
                    // 运营节拍自己的默认值（通用 负载 默认值不变）：
                    //   250 kg = 500 N 下的可持续载荷；r = 2 = 动量中性附近；Δv入 = 自动（圆轨道推导）
                    self.load.mass = 250.0;
                    self.load.exchange = 2.0;
                    self.load.inbound_dv = 300.0; // 兼容设施接力交付（准静态），不是 1244 的冲击工况
                }
                self.sim.load = self.load;
                self.sim.duty_captures.clear();
                self.sim.duty_waits.clear();
                self.sim.duty_delivered = 0;
                self.sim.duty_timeouts = 0;
                self.sim.duty_timeout = false;
                self.sim.duty_state = 0;
                self.sim.duty_next_capture_t = self.sim.t;
                self.hist.clear();
            }
            if self.load.duty {
                ui.add(egui::DragValue::new(&mut self.load.duty_band_km).speed(0.1).range(0.2..=20.0)
                    .prefix("收敛带 ").suffix(" km"))
                    .on_hover_text("半长轴回到 目标 − 收敛带 以内才允许抓下一件。小 = 恢复得更彻底、节拍更慢。");
                ui.add(egui::DragValue::new(&mut self.load.duty_wait_s).speed(100.0).range(100.0..=100_000.0)
                    .prefix("最长等待 ").suffix(" s"))
                    .on_hover_text("等这么久还没复原 ⇒ 记一次「复原超时」（增推跟不上），下一个捕获窗口照抓。");
                self.sim.load.duty_band_km = self.load.duty_band_km;
                self.sim.load.duty_wait_s = self.load.duty_wait_s;
            }
            self.sim.load.duty = self.load.duty;
            // 其余字段每帧同步（drag 是就地改的）
            self.sim.load.mass = self.load.mass;
            self.sim.load.dz = self.load.dz;
            self.sim.load.rel_mass = self.load.rel_mass;
            self.sim.load.thrust_n = self.load.thrust_n;

            self.sim.load.auto = self.load.auto;
            self.sim.auto_capture = self.load.auto;
            if ui.checkbox(&mut self.load.initial, "初始带载").changed() {
                self.sim.load = self.load;
                self.sim.reset(); // 重新从 t = 0 开始，带上/卸下初始载荷
                self.hist.clear();
            }
            ui.separator();
            ui.checkbox(&mut self.sim.ctrl.enable_spinal, "脊髓");
            ui.checkbox(&mut self.sim.ctrl.enable_cerebellum, "小脑");
            ui.checkbox(&mut self.sim.ctrl.enable_brain, "大脑");
            ui.separator();
            // 面外场景（RFC-0002 §3 Phase B）：勾上 = 重置到 t = 0 并打一个法向速度冲量
            let mut oop = self.sim.oop;
            let oop_box = ui.checkbox(&mut oop, "面外扰动").on_hover_text("面外初始扰动（1 m/s，勾上会重置到 t=0）：在 t=0 给末端一个沿轨道面法向的 1 m/s 速度冲量，主站反向补偿，总动量为零、质心轨道不动。不勾时平面平衡解使 z 恒为 0（不是“三维没开”）。");
            if oop_box.changed() {
                self.sim.set_oop(oop);
                self.hist.clear();
            }
            // 裸系绳 = Phase B 的原配置：不捕获载荷、控制器全关（频谱里应看到 89 s 的模态）
            let mut bare = self.sim.bare;
            let bare_box = ui.checkbox(&mut bare, "空载无控").on_hover_text("Phase B 场景：关掉自动捕获与三层控制器，得到 CLI --out-of-plane 测量的同一套裸系绳配置，用于对照模态频率。");
            if bare_box.changed() {
                self.sim.set_bare(bare);
                self.hist.clear();
            }
            ui.separator();
            // 关掉的示波器面板从这里重开（窗口右上角的 × 关掉它们）
            ui.menu_button("视图 ▾", |ui| {
                ui.checkbox(&mut self.p_t_hub, "T_hub（主站张力）");
                ui.checkbox(&mut self.p_l0, "L0（绞盘原长）");
                ui.checkbox(&mut self.p_e, "e（偏心率）");
                ui.checkbox(&mut self.p_spec, "频谱（flex_rms）");
                ui.checkbox(&mut self.p_a, "运营半长轴 a（累计 a–t）");
            });
            if ui.button("全部打开").clicked() {
                self.p_t_hub = true;
                self.p_l0 = true;
                self.p_e = true;
                self.p_spec = true;
                self.p_a = true;
            }
            if ui.button("重置布局").on_hover_text("打开全部面板并回到默认平铺（找不到窗口时的逃生口）").clicked() {
                // 打开全部 + 强制回到默认平铺（找不到窗口时的逃生口）
                self.p_t_hub = true;
                self.p_l0 = true;
                self.p_e = true;
                self.p_spec = true;
                self.p_a = true;
                self.placed = [true; 5];
                self.settle = 150;
                self.areas_reset = false;
            }
        })
        .response
        .rect
        .width();
        self.bar_w = [row1, row2];

        ui.separator();
        let fnum = |v: f64, prec: usize| -> String {
            if v.is_finite() { format!("{v:.prec$}") } else { "—".to_string() }
        };
        if let Some(reason) = &self.sim.fault {
            ui.label(
                egui::RichText::new(format!("系统失效：{reason}（仿真已冻结，按「重置」清除）"))
                    .monospace()
                    .color(egui::Color32::from_rgb(255, 110, 110)),
            );
        }
        ui.label(
            egui::RichText::new(format!(
                "t = {:8.2} s   T_hub = {:6.1} kN ({:.3} T_nom)   a = {:>7} km   e = {:>8}   {}{}",
                snap.t,
                snap.t_hub / 1e3,
                snap.t_hub / snap.t_nom,
                fnum(snap.a_alt, 2),
                fnum(snap.ecc, 5),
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
        if self.load.duty {
            ui.label(
                egui::RichText::new(self.duty_line(&snap))
                    .monospace()
                    .color(egui::Color32::from_rgb(150, 220, 190)),
            );
        }
        // 可持续性预警（运营节拍 / 周期作业都算）：起飞前就把"这档载荷/这个 r 补不回来"讲清楚，
        // 但不拦着不让跑 —— 拦的是下面的末端高度硬底线。
        if let Some(w) = self.sustain_warning(&snap) {
            ui.label(
                egui::RichText::new(w)
                    .monospace()
                    .color(egui::Color32::from_rgb(255, 180, 90)),
            );
        }
        // 设计门限 200 km：末端朝地低于它就开始提醒（阻力 29 N 量级，且快速上升）
        if self.sim.min_tip_km < 200.0 && self.sim.fault.is_none() {
            ui.label(
                egui::RichText::new(format!(
                    "⚠ 设计余量不足：末端朝地 {:.1} km < 200 km（阻力 29 N 量级，且快速上升）",
                    self.sim.min_tip_km
                ))
                .monospace()
                .color(egui::Color32::from_rgb(255, 180, 90)),
            );
        }
        ui.add_space(4.0);

        // 三视口 + 示波器：直接按像素算矩形，不走 Frame::group（它的边距会把第三块挤出窗口）
        let area = ui.available_rect_before_wrap();
        self.view_area = area;
        let gap = 8.0;
        let w3 = ((area.width() - 2.0 * gap) / 3.0).floor();
        let h_views = (area.height() - self.reserved_bottom - gap).max(150.0);
        // 面外夸张因子与视角都印在标题里：看图的人必须能一眼看出"哪些是放大的"
        let titles = [
            format!(
                "宏观轨道 3D · 正交 yaw {:+.0}° pitch {:+.0}° · 面外 ×{:.0}",
                self.yaw.to_degrees(),
                self.pitch.to_degrees(),
                OOP_EXAG
            ),
            format!("共转系绳 · 3D 轴测（Y 面内 ×{:.0} · Z 面外 ×{:.0}）", Y_EXAG, Z_EXAG),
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
        ui.allocate_space(area.size());

    }


    /// 四个可拖动 / 可缩放 / 可关闭的示波器窗口。
    /// **默认布局**：按当前窗口尺寸把四块平铺在底部空档里（宽度 ≈ (可用−3·gap)/4，高度固定），
    /// 全部在屏内、互不重叠、不压住三视口；太窄就退成 2×2，再窄就继续缩，绝不溢出。
    /// 位置只在首次出现 / 窗口尺寸变化 / 点了「重置布局」/ 面板从关闭变打开时才重置，之后归用户。
    fn show_panels(&mut self, ctx: &egui::Context) {
        let snap = self.sim.snap();
        // 宽/底用 ctx.screen_rect()（每帧可靠更新）；视口高度用 central panel 记下的那块（点）
        let screen = ctx.screen_rect();
        if !screen.is_positive() {
            return;
        }
        let area = egui::Rect::from_min_max(
            egui::pos2(screen.left() + 8.0, self.view_area.top().max(screen.top() + 60.0)),
            egui::pos2(screen.right() - 8.0, screen.bottom()),
        );
        let gap = 8.0;
        // 默认平铺：宽度够就一行四块，否则 2×2；每块至少 HIGH 高。
        // 底部放不下就**从三视口身上拿**（视口变矮），而不是把图表压扁。
        const CHROME_W: f32 = 14.0; // 窗口自身边框的实测宽度（~10.6）+ 余量
        const HEADER: f32 = 26.0; // 紧凑标题栏（18）+ 内边距
        const HIGH: f32 = 140.0; // 目标绘图高度
        let avail_w = area.width() - gap;
        // 列数按**当前显示的面板数**算（4 块或开了运营 a 的 5 块）：先试着一排放得下，
        // 放不下再退成两列
        let panels: [(&str, bool); 5] = [
            ("T_hub（主站张力）", self.p_t_hub),
            ("L0（绞盘原长）", self.p_l0),
            ("e（偏心率）", self.p_e),
            ("频谱（flex_rms）", self.p_spec),
            ("运营 a（半长轴）", self.p_a),
        ];
        let n_vis = panels.iter().filter(|(_, sh)| *sh).count().max(1);
        let pw_a = ((avail_w - (n_vis as f32 + 1.0) * gap - n_vis as f32 * CHROME_W) / n_vis as f32)
            .max(60.0);
        let cols0 = if pw_a >= 200.0 { n_vis } else { 2usize.min(n_vis) };
        let rows0 = n_vis.div_ceil(cols0);
        let pw = if cols0 == n_vis {
            pw_a
        } else {
            ((avail_w - 3.0 * gap - 2.0 * CHROME_W) / 2.0).max(60.0)
        };
        // 需要的总高 + 至少给三视口留 150 px
        let need = rows0 as f32 * (HIGH + HEADER + gap) + gap;
        let view_floor = 150.0;
        let band_top = (area.bottom() - need)
            .max(area.top() + view_floor)
            .min(area.bottom() - 60.0);
        let ph = (((area.bottom() - band_top) - gap) / rows0 as f32 - HEADER - gap).clamp(40.0, 260.0);
        self.reserved_bottom = area.bottom() - band_top + gap; // 下一帧三视口按这个变矮
        // 布局参数变了、或者还在启动后的"稳定期"内：重新摆一遍（之后位置归用户）
        let mut relayout = self.settle > 0;
        if relayout && !self.areas_reset {
            // 窗口的位置/尺寸是有记忆的：重摆之前先把 egui 记的那份忘掉，
            // 否则原来的大窗口会把隔壁那块盖住（fixed_size 也压不住已存的尺寸）
            ctx.memory_mut(|m| m.reset_areas());
            self.areas_reset = true;
        }
        self.settle = self.settle.saturating_sub(1);
        let sz = egui::vec2(pw, ph);
        if (sz.x - self.last_screen.x).abs() > 0.5 || (sz.y - self.last_screen.y).abs() > 0.5 {
            relayout = true;
        }
        self.last_screen = sz;
        let mut init = self.placed;
        for k in 0..4 {
            if init[k] {
                relayout = true;
            }
        }
        // 顺序流式摆放：每个面板放到"上一块的右边缘 + gap"，放不下就换行。
        // 位置用上一帧的实测矩形推进 ⇒ 结构上不可能重叠，也永远在窗口内。
        let mut cursor = egui::pos2(area.left() + gap, band_top + gap);
        let mut row_h = 0.0f32;
        for (k, (title, shown)) in panels.iter().enumerate() {
            if !self.prev_show[k] && *shown {
                relayout = true;
            }
            if !*shown {
                init[k] = false;
                continue; // 关掉的面板不建窗口
            }
            let want = cursor;
            let mut close = false;
            let mut drag = egui::Vec2::ZERO;
            let mut win = egui::Window::new(*title)
                .id(egui::Id::new(("chart_panel", k)))
                .title_bar(false) // 自带一条 18 px 的紧凑标题栏（左对齐小字 + ×）
                .movable(false) // 拖动由标题栏自己处理
                .resizable(true)
                .collapsible(false);
            if relayout {
                self.panel_pos[k] = Some(want);
            }
            let pos_now = self.panel_pos[k].unwrap_or(want);
            win = win.current_pos(pos_now).fixed_size([pw, ph]);
            let r = win.show(ctx, |ui| {
                let (hrect, hresp) =
                    ui.allocate_exact_size(egui::vec2(ui.available_width(), 16.0), egui::Sense::click_and_drag());
                let p = ui.painter();
                p.text(hrect.left_center() + egui::vec2(2.0, 0.0), egui::Align2::LEFT_CENTER,
                       format!("#{k} {title}"), egui::FontId::proportional(11.0),
                       egui::Color32::from_rgb(170, 190, 215));
                let xr = egui::Rect::from_center_size(
                    egui::pos2(hrect.right() - 9.0, hrect.center().y), egui::vec2(16.0, 16.0));
                let xresp = ui.interact(xr, ui.id().with("close"), egui::Sense::click());
                p.text(xr.center(), egui::Align2::CENTER_CENTER, "×",
                       egui::FontId::proportional(13.0), egui::Color32::from_rgb(170, 170, 180));
                if xresp.clicked() {
                    close = true;
                }
                if hresp.dragged() {
                    drag = hresp.drag_delta();
                }
                let hh = ph - 18.0;
                self.chart_panel(ui, k, &snap, egui::vec2(pw, hh));
            });
            if close {
                match k {
                    0 => self.p_t_hub = false,
                    1 => self.p_l0 = false,
                    2 => self.p_e = false,
                    3 => self.p_spec = false,
                    _ => self.p_a = false,
                }
            }
            if drag != egui::Vec2::ZERO {
                // 拖到哪算哪，但始终夹在窗口内
                let np = pos_now + drag;
                self.panel_pos[k] = Some(egui::pos2(
                    np.x.clamp(area.left(), (area.right() - pw).max(area.left())),
                    np.y.clamp(area.top(), (area.bottom() - 40.0).max(area.top())),
                ));
            }
            let open = true;
            match k {
                0 => self.p_t_hub = open,
                1 => self.p_l0 = open,
                2 => self.p_e = open,
                3 => self.p_spec = open,
                _ => self.p_a = open,
            }
            self.prev_show[k] = *shown;
            if let Some(ir) = r {
                let rc = ir.response.rect;
                self.last_rects[k] = rc;
                row_h = row_h.max(rc.height());
                cursor.x = rc.right() + gap;
                if cursor.x + rc.width() > area.right() - gap {
                    cursor.x = area.left() + gap;
                    cursor.y += row_h + gap;
                    row_h = 0.0;
                }
                // 到底了就地夹住（不回到顶上去，免得重叠）
                if cursor.y + rc.height() > area.bottom() - gap {
                    cursor.y = (area.bottom() - gap - rc.height()).max(area.top() + gap);
                }
            }
            init[k] = false;
        }
        self.placed = init;
        if self.settle == 0 {
            self.areas_reset = false;
        }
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
        ortho(self.yaw, self.pitch, Vec3::new(r.x, r.y, r.z * z_exag), scale, c)
    }

    /// 视线方向的深度（正 = 离观察者更远），与 `project` 用的是同一个 yaw/pitch。
    fn depth(&self, r: Vec3) -> f64 {
        ortho_depth(self.yaw, self.pitch, r)
    }

    /// 宏观视口：地球圆 + 轨道 + 系绳，三者共用同一个正交投影（RFC-0002 §3 Phase D）。
    ///
    /// **画家顺序**：背景 → 远端轨道 → 地球（不透明，挡住后面的一切）→ 近端轨道 → 系绳。
    /// 远端轨道不"画在地球上面变暗"——它就该被地球盖住，露出来的只有投影落在地球圆外的部分。
    /// 面外位移按 `OOP_EXAG` 显式夸大：真实的 z 只有几十米，而这里 1 px ≈ 35 km，
    /// 不夸大就永远看不见。视口标题印着这个因子，左上角另给真实的 z 米数。
    fn draw_macro(&mut self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));
        if let Some(reason) = &self.sim.fault {
            let band = egui::Rect::from_min_size(
                egui::pos2(rect.left(), rect.bottom() - 22.0),
                egui::vec2(rect.width(), 22.0),
            );
            p.rect_filled(band, 0.0, egui::Color32::from_rgba_unmultiplied(140, 30, 30, 230));
            p.text(band.center(), egui::Align2::CENTER_CENTER,
                   format!("系统失效：{reason}"), egui::FontId::monospace(11.0),
                   egui::Color32::from_rgb(255, 220, 220));
        }

        // 主键拖拽改视角：1 px = 0.5°，除了这两个数没有别的相机状态
        let resp = ui.interact(rect, ui.id().with("macro3d"), egui::Sense::drag());
        if resp.dragged() {
            let d = resp.drag_delta();
            self.yaw += d.x as f64 * 0.0087;
            self.pitch = (self.pitch + d.y as f64 * 0.0087).clamp(-1.55, 1.55);
        }

        // 比例尺：按**画幅短边**定，并且把整幅画面（地球 + 轨道环 + 系绳）一起装进面板。
        // 旧版只看高度（0.42·H）⇒ 窄视口里地球横向溢出、被面板边缘切掉。
        // 相机约束不变：轨道环的竖直半轴 = hub_r·cos(pitch)，默认 pitch = 15° 时是 1.045·R_EARTH，
        // 仍大于地球半径 ⇒ 环整圈都在球外（pitch > 22.4° 才会插进地球，那是真实遮挡）。
        // 视口很宽时球就停在短边给出的大小上、不再填满高度——宁可留白，不许裁切。
        let hub_r = R_EARTH + 520e3;
        let steps = 240usize;
        // 先在 scale = 1（单位 = 米）下量出"轨道环 + 系绳"相对地心投影的包围盒
        let mut bb = egui::Rect::NOTHING;
        for k in 0..=steps {
            let a = std::f64::consts::TAU * k as f64 / steps as f64;
            let r = Vec3::xy(hub_r * a.cos(), hub_r * a.sin());
            bb.extend_with(self.project(r, 1.0, egui::Pos2::ZERO, 0.0));
        }
        for i in 0..NODES {
            let r = Vec3::new(
                s.origin.x + s.pos[i].0,
                s.origin.y + s.pos[i].1,
                s.origin.z + s.z[i],
            );
            bb.extend_with(self.project(r, 1.0, egui::Pos2::ZERO, OOP_EXAG));
        }
        // 左边/右边/下边各留 18 px（末端 100 km 会被撑到 MIN_TETHER_PX，这点余量够），
        // 顶上多留一点给左上角两行读数。
        let avail = egui::Rect::from_min_max(
            rect.min + egui::vec2(18.0, 40.0),
            rect.max - egui::vec2(18.0, 18.0),
        );
        let scale = (avail.width().max(1.0) as f64 / bb.width().max(1.0) as f64)
            .min(avail.height().max(1.0) as f64 / bb.height().max(1.0) as f64);
        // bb 是在 scale = 1 下量的（米），换成像素后把包围盒中心对到可用区中心
        let c = avail.center() - bb.center().to_vec2() * scale as f32;
        let earth_r = (R_EARTH * scale) as f32;

        // 文本一律夹进面板：末端在主站外侧时，标签很容易顶到面板边缘被切掉
        let text_in = |pos: egui::Pos2, align: egui::Align2, txt: String, font: egui::FontId, col: egui::Color32| {
            let gal = p.layout_no_wrap(txt, font, col);
            let r = align.anchor_size(pos, gal.size());
            let dx = (rect.left() + 2.0 - r.min.x).max(0.0) - (r.max.x - (rect.right() - 2.0)).max(0.0);
            let dy = (rect.top() + 2.0 - r.min.y).max(0.0) - (r.max.y - (rect.bottom() - 2.0)).max(0.0);
            p.galley(r.min + egui::vec2(dx, dy), gal, col);
        };

        // 轨道采样：240 段虚线，逐点记深度符号（depth > 0 = 在地球后面）
        let samples: Vec<(egui::Pos2, bool)> = (0..=steps)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / steps as f64;
                let r = Vec3::xy(hub_r * a.cos(), hub_r * a.sin());
                (self.project(r, scale, c, 0.0), self.depth(r) > 0.0)
            })
            .collect();
        // 一条虚线只归一边：跨过深度零点的两段按"任一端在远端"算远端
        let draw_orbit = |far: bool, col: egui::Color32| {
            for k in (1..=steps).step_by(2) {
                let (a, a_far) = samples[k - 1];
                let (b, b_far) = samples[k];
                if (a_far || b_far) == far {
                    p.line_segment([a, b], egui::Stroke::new(1.0_f32, col));
                }
            }
        };
        draw_orbit(true, egui::Color32::from_rgb(38, 56, 80)); // 远半圈：先画，随后被不透明的地球盖住
        p.circle_filled(c, earth_r, egui::Color32::from_rgb(16, 67, 107));
        p.circle_stroke(c, earth_r, egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(60, 140, 200)));
        draw_orbit(false, egui::Color32::from_rgb(70, 110, 150)); // 近半圈：在地球前面，压在地球上是对的

        // 系绳：11 个节点的绝对地心坐标 = 主站绝对位置 + 相对偏移，z 按夸张因子放大后投影。
        // 被地球挡住的节点不画；跨地平线的段二分截到视界（8 次迭代 ≈ 段长的 0.4%），
        // 系绳在地平线处"沉下去"，而不是停在空中或压在地球上面。
        let abs = |i: usize| {
            Vec3::new(s.origin.x + s.pos[i].0, s.origin.y + s.pos[i].1, s.origin.z + s.z[i])
        };
        let nodes3: Vec<Vec3> = (0..NODES).map(abs).collect();
        let mut pts: Vec<egui::Pos2> =
            nodes3.iter().map(|&r| self.project(r, scale, c, OOP_EXAG)).collect();
        // 同一个遮挡判据：在视线远端，且投影落在地球圆内
        let blocked = |r: Vec3, q: egui::Pos2| self.depth(r) > 0.0 && (q - c).length() < earth_r;
        let mut hid = [false; NODES];
        for i in 0..NODES {
            hid[i] = blocked(nodes3[i], pts[i]);
        }
        // 100 km 在轨道比例尺上只有 ~6 px：末端可见时给最小可见长度（沿用 2D 版的做法），
        // 沿 hub→tip 方向整体放大，形状不变；末端被挡住时不放大（那是几何截断，不是尺寸问题）。
        let hub_p = pts[0];
        if !hid[NODES - 1] {
            let len = (pts[NODES - 1] - hub_p).length();
            if len > 1e-3 && len < MIN_TETHER_PX {
                let f = MIN_TETHER_PX / len;
                for q in pts.iter_mut().skip(1) {
                    *q = hub_p + (*q - hub_p) * f;
                }
            }
        }
        for i in 0..SEGS {
            if hid[i] && hid[i + 1] {
                continue; // 整段在地球后面
            }
            let (mut a2, mut b2) = (pts[i], pts[i + 1]);
            if hid[i] != hid[i + 1] {
                // 从可见端向不可见端二分，收敛到视界上的交点
                let (v3, h3, v2, h2) = if hid[i] {
                    (nodes3[i + 1], nodes3[i], pts[i + 1], pts[i])
                } else {
                    (nodes3[i], nodes3[i + 1], pts[i], pts[i + 1])
                };
                let (mut lo, mut hi) = (0.0f32, 1.0f32);
                for _ in 0..8 {
                    let m = 0.5 * (lo + hi);
                    let q3 = v3.scale(1.0 - m as f64).add(h3.scale(m as f64));
                    if blocked(q3, self.project(q3, scale, c, OOP_EXAG)) {
                        hi = m;
                    } else {
                        lo = m;
                    }
                }
                let edge = v2 + (h2 - v2) * lo;
                if hid[i] {
                    a2 = edge;
                } else {
                    b2 = edge;
                }
            }
            p.line_segment([a2, b2], egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(230, 200, 60)));
        }
        let tip = pts[NODES - 1];
        if !hid[NODES - 1] {
            text_in(tip + egui::vec2(6.0, -3.0), egui::Align2::LEFT_BOTTOM, "系绳 100 km".to_string(),
                    egui::FontId::proportional(10.0), egui::Color32::from_rgb(200, 190, 120));
            p.circle_filled(tip, 2.5, egui::Color32::from_rgb(90, 220, 140));
        }
        if !hid[0] {
            p.circle_filled(hub_p, 3.0, egui::Color32::from_rgb(255, 220, 90));
            // 推力箭头（只表达量级，方向沿屏幕切向近似；不参与 3D 投影）
            if s.thrust > 1.0 {
                let len = 14.0 + 26.0 * (s.thrust / 500.0).min(1.0) as f32;
                let start = hub_p + egui::vec2(2.0, 0.0);
                p.add(egui::Shape::line(
                    vec![start, start + egui::vec2(len, 0.0)],
                    egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(255, 160, 60)),
                ));
                // 标签放在箭头**下方**居中：箭头右侧正是系绳/末端的方位，压上去会看不清
                text_in(start + egui::vec2(len * 0.5, 16.0), egui::Align2::CENTER_TOP,
                        format!("F {:.0} N", s.thrust),
                        egui::FontId::monospace(11.0), egui::Color32::from_rgb(255, 180, 90));
            }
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

    /// 共转视口：以主站为原点的本地 **45° 等轴测**视图（RFC-0002 §3 Phase D）。
    /// 画的是**相对弦的偏离**，不是绝对位置——否则末端的面外摆动会把整幅图拧成一根竖刺：
    ///   x = 沿弦弧长 s_i（0 … 100 km，真实尺度）；
    ///   y = 面内法向偏离 dev_y = y_i（弦对齐已经去掉面内刚体倾斜）；
    ///   z = 面外偏离 dev_z = z_i − (s_i/s_tip)·z_tip（去掉面外刚体倾斜）；
    /// 于是未变形的弦就是 x 轴本身，成题带子 = 轴与曲线之间的面积。
    /// 夸张因子固定：Y ×300、Z ×2000，都印在轴上；真实米数在左下角块。
    /// 画法：三根带刻度的轴 → x-y / x-z 两条细投影 → **弦与系绳之间的半透明填充带**
    /// （"积分"：偏离量直接看面积）→ 未变形的弦 → 系绳本体（按 T/T_nom 上色，远→近排序）。
    /// 数字一律是真实米数（左下角块），只有画面长度被放大，因子印在轴上。
    fn draw_tether(&mut self, ui: &egui::Ui, rect: egui::Rect, s: &Snap) {
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));

        // 相机：主键拖动改 yaw/pitch（与宏观视口同一套公式），双击回到 45° 等轴测
        let resp = ui.interact(rect, ui.id().with("tether3d"), egui::Sense::click_and_drag());
        if resp.dragged() {
            let d = resp.drag_delta();
            self.tyaw += d.x as f64 * 0.0087;
            self.tpitch = (self.tpitch + d.y as f64 * 0.0087).clamp(-1.55, 1.55);
        }
        if resp.double_clicked() {
            self.tyaw = TYAW_DEFAULT;
            self.tpitch = TPITCH_DEFAULT;
        }
        // 逐段张力搬进 tooltip（曲线上不再写 kN：那个位置的读者要的是偏离，不是张力）
        let mut ten_tip = String::from("逐段张力（曲线颜色 = T/T_nom：灰 < 0.2 · 绿 0.2–1.3 · 红 > 1.3）");
        for i in 0..SEGS {
            let ratio = if s.t_nom > 0.0 { s.ten[i] / s.t_nom } else { 0.0 };
            ten_tip.push_str(&format!(
                "\n段 {}：T = {:.1} kN（{:.2} T_nom）",
                i + 1,
                s.ten[i] / 1e3,
                ratio
            ));
        }
        let _ = resp.clone().on_hover_text(ten_tip);
        let (tyaw, tpitch) = (self.tyaw, self.tpitch);

        // 弦对齐：把主站->末端旋转到水平，得到每个节点的 (沿弦米数, 面内法向米数)
        let (hx, hy) = s.pos[0];
        let (tx, ty) = s.pos[NODES - 1];
        let (dx, dy) = (tx - hx, ty - hy);
        let ang = -dy.atan2(dx);
        let (ca, sa) = (ang.cos(), ang.sin());
        let chord = ((tx - hx).hypot(ty - hy)).max(1.0);
        let nodes: Vec<(f64, f64)> = (0..NODES)
            .map(|i| {
                let (x, y) = (s.pos[i].0 - hx, s.pos[i].1 - hy);
                (x * ca - y * sa, (x * sa + y * ca).clamp(-chord, chord))
            })
            .collect();
        // 面外**偏离**：去掉末端刚体倾斜后的残差（和频谱用的 flex 是同一个量）
        let z_tip = s.z[NODES - 1];
        let dev_z: Vec<f64> = (0..NODES)
            .map(|i| s.z[i] - (nodes[i].0 / chord).clamp(0.0, 1.0) * z_tip)
            .collect();
        let world = |x: f64, y: f64, z: f64| Vec3::new(x, y * Y_EXAG, z * Z_EXAG);

        // 比例尺与原点：用**固定名义画幅**（弦 + 名义峰值偏离）来定，不用实测数据定。
        // 这样每帧形状不跳动，也保证整段运行的摆动都落在面板内（不会把带子/茎画出画外）。
        let mut bb = egui::Rect::NOTHING;
        for r in [
            Vec3::default(),
            world(NOM_CHORD_M, 0.0, 0.0),
            // Y / Z 取**对称**名义幅：两端都要挂真实刻度数字（±100 m / ±30 m），
            // 只留正方向的话负端标签会落到画幅外面。
            world(0.0, NOM_Y_M, 0.0),
            world(0.0, -NOM_Y_M, 0.0),
            world(0.0, 0.0, NOM_Z_M),
            world(0.0, 0.0, -NOM_Z_M),
        ] {
            bb.extend_with(ortho(tyaw, tpitch, r, 1.0, egui::Pos2::ZERO));
        }
        // 画幅边距 = "轴标签不许出面板"的硬预算：右 ≥100（X 的 "100 km"）、左 54（Y 的 "−100 m"）、
        // 上 22（Z 标题）、下 74（左下角数值块，5 行 ×13 px + 6 px）。曲线只在这块里画。
        let avail = egui::Rect::from_min_max(
            rect.min + egui::vec2(54.0, 22.0),
            rect.max - egui::vec2(100.0, 74.0),
        );
        let scale = (avail.width() as f64 / bb.width().max(1.0) as f64)
            .min(avail.height() as f64 / bb.height().max(1.0) as f64);
        // bb 是在 scale=1 下量的（单位=米），换成像素后再平移到可用区域中心
        let origin = avail.center() - bb.center().to_vec2() * scale as f32;
        let to_px = |x: f64, y: f64, z: f64| ortho(tyaw, tpitch, world(x, y, z), scale, origin);

        // 先算出弦（未变形）与系绳（实际）两串屏幕点，后面茎、带子、刻度碰撞检测都要用
        let chord_pts: Vec<egui::Pos2> = nodes.iter().map(|&(x, _)| to_px(x, 0.0, 0.0)).collect();
        let poly: Vec<egui::Pos2> = (0..NODES).map(|i| to_px(nodes[i].0, nodes[i].1, dev_z[i])).collect();
        let dist_to_curve = |q: egui::Pos2| -> f32 {
            let mut d = f32::INFINITY;
            for i in 0..SEGS {
                let (a, b) = (poly[i], poly[i + 1]);
                let ab = b - a;
                let t = if ab.length_sq() > 1e-6 {
                    ((q - a).dot(ab) / ab.length_sq()).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                d = d.min((q - (a + ab * t)).length());
            }
            d
        };

        // ---- 三根轴：箭头 + 刻度 + "真实 / 夸张"标签（标签一律放在轴的外端、朝画外）
        let axis_col = egui::Color32::from_rgb(88, 116, 150);
        let tick_col = egui::Color32::from_rgb(66, 88, 116);
        let label_col = egui::Color32::from_rgb(142, 170, 206);
        let arrow = |from: egui::Pos2, to: egui::Pos2| {
            p.line_segment([from, to], egui::Stroke::new(1.5_f32, axis_col));
            let d = (to - from).normalized();
            let n = egui::vec2(-d.y, d.x);
            p.line_segment([to, to - d * 6.0 + n * 3.0], egui::Stroke::new(1.5_f32, axis_col));
            p.line_segment([to, to - d * 6.0 - n * 3.0], egui::Stroke::new(1.5_f32, axis_col));
        };
        // 刻度画在轴的**一侧**（不横跨轴线），且落在系绳曲线上就干脆不画
        let tick = |at: egui::Pos2, d: egui::Vec2| {
            if dist_to_curve(at) < 5.0 {
                return;
            }
            let n = egui::vec2(-d.y, d.x) * 4.0;
            p.line_segment([at, at + n], egui::Stroke::new(1.0_f32, tick_col));
        };
        // 轴标题 / 刻度数字都走这一个口子：先按对齐算出贴图框，再整体挪回面板内
        // （上一版标签直接落在画幅外面，被面板边缘连曲线一起切掉了）
        let mut used: Vec<egui::Rect> = Vec::new();
        // 算好的文字统一压到队列里、**函数末尾再画**：带子/曲线是半透明的，字压在下面会发暗。
        let mut late: Vec<(egui::Pos2, std::sync::Arc<egui::Galley>, egui::Color32)> = Vec::new();
        // 位置 = 调用方给的锚点（只由画幅决定，绝不看当前数据）+ 对齐方式；
        // 返回 false = 已被先算的标签占了位置 —— 撞车只会"少一个"，绝不会"挪一下"。
        let mut label = |pos: egui::Pos2, align: egui::Align2, txt: String, col: egui::Color32| -> bool {
            let gal = p.layout_no_wrap(txt, egui::FontId::monospace(10.0), col);
            let r = align.anchor_size(pos, gal.size());
            let dx = (rect.left() + 2.0 - r.min.x).max(0.0) - (r.max.x - (rect.right() - 2.0)).max(0.0);
            let dy = (rect.top() + 2.0 - r.min.y).max(0.0) - (r.max.y - (rect.bottom() - 2.0)).max(0.0);
            let at = r.min + egui::vec2(dx, dy);
            let box_ = egui::Rect::from_min_size(at, gal.size());
            if used.iter().any(|u| u.expand(1.5).intersects(box_)) {
                return false;
            }
            used.push(box_);
            late.push((at, gal, col));
            true
        };
        // 三根轴：X 从 0 到弦长；Y / Z 对称到 ±名义幅（± 两端的数字才都在画幅里）
        let x_end = to_px(NOM_CHORD_M, 0.0, 0.0);
        let y_end = to_px(0.0, NOM_Y_M, 0.0);
        let y_neg = to_px(0.0, -NOM_Y_M, 0.0);
        let z_end = to_px(0.0, 0.0, NOM_Z_M);
        let z_neg = to_px(0.0, 0.0, -NOM_Z_M);
        arrow(origin, x_end);
        arrow(y_neg, y_end);
        arrow(z_neg, z_end);
        let xd = (x_end - origin).normalized();
        let yd = (y_end - origin).normalized();
        let zd = (z_end - origin).normalized();
        // 数字挂到轴的"画外"那一侧：X 在下右、Y 在下左、Z 在右侧
        let nx = egui::vec2(-xd.y, xd.x);
        let ny = egui::vec2(yd.y, -yd.x);
        // 画幅太窄（三视口并排 + 窗口窄时每块只有 ~310 px）时的取舍顺序，按重要性从高到低：
        //   轴标题 → Z 的 ±30 m（面外才是这个视口存在的理由）→ X 的两端 → Y 的 ±100 m
        //   → X 的中间刻度（画幅够宽才画）。宁可少几个数字，也不叠字、也不让 Z 消失。
        // 判据是画幅的像素宽度（只跟窗口宽度有关，不随数据跳）。
        let roomy = bb.width() as f32 * scale as f32 >= 240.0;
        // 三根轴共用同一个原点 ⇒ 0 只标一次（Y、Z 的 0 就是那个原点）
        // 轴标题：夸张因子只写在标题里，刻度数字一律是真实值
        label(
            x_end + xd * 9.0,
            egui::Align2::LEFT_TOP,
            format!("X 弦 {:.0} km（真实）", chord / 1e3),
            label_col,
        );
        label(
            y_end + yd * 7.0,
            egui::Align2::LEFT_BOTTOM,
            // 窄画幅用短标题：全称"Y 面内弯曲 ×300"正好盖住 +Z 半轴上的 "+30 m"（那是这个视口的重点）
            if roomy {
                format!("Y 面内弯曲 ×{:.0}", Y_EXAG)
            } else {
                format!("Y ×{:.0}", Y_EXAG)
            },
            label_col,
        );
        label(
            z_end + zd * 7.0,
            egui::Align2::CENTER_BOTTOM,
            format!("Z 面外 ×{:.0}", Z_EXAG),
            label_col,
        );
        // Z：±30 m —— 永远画（窄画幅下也不许丢）
        for v in [30.0f64, -30.0] {
            let at = to_px(0.0, 0.0, v);
            tick(at, zd);
            label(
                at + egui::vec2(7.0, 0.0),
                egui::Align2::LEFT_CENTER,
                format!("{}{:.0} m", if v > 0.0 { "+" } else { "−" }, v.abs()),
                label_col,
            );
        }
        // X：0 / 25 / 50 / 75 / 100 km —— 位置只由"弦的四等分 + 轴下方固定的 7 px"决定，
        // **绝不再看当前数据**：上一版按带子宽度推偏移，数字就跟着绳子的振荡一起抖。
        // 曲线压过来就让它压（带子是半透明的，两边都看得见）；挤不下只会"不画"，不会"挪位"。
        // 两端（0 / 100 km）永远画，中间三个只在画幅够宽时画。
        for k in [0usize, 4] {
            let f = k as f64 / 4.0;
            let at = origin + (x_end - origin) * f as f32;
            tick(at, xd);
            label(at + nx * 7.0, egui::Align2::LEFT_TOP, format!("{:.0} km", chord * f / 1e3), label_col);
        }
        // ---- 每个茎的偏离量（米）：节点到弦的 3D 距离，就是这个视口要回答的那个问题。
        // 排在 X 的两端之后、Y 和 X 中间刻度之前：挤的时候先丢的永远是中间刻度，不是它。
        // 偏移是**固定的屏幕常数**：奇节点挂下方（+5,-1，向下排）、偶节点挂上方（+5,+1，向上排）。
        // 相邻节点的字因此隔着整段弦高在上下两条带上，1…9 全部标得下，也不用缩字号；
        // 只有锚点跟着节点走，偏移永不重算。峰值节点若不是奇数也被标出来，
        // 这样左下角的"最大偏离"一定能对上某个标签。
        for i in 1..NODES - 1 {
            let d = nodes[i].1.hypot(dev_z[i]);
            let txt = if d < 100.0 {
                format!("{d:.1} m")
            } else {
                format!("{d:.0} m")
            };
            // ±14 px：字的框高 13 px，上下两档因此永远不叠（相邻节点的高差再小也一样）
            let (off, align) = if i % 2 == 1 {
                (egui::vec2(5.0, 14.0), egui::Align2::LEFT_TOP)
            } else {
                (egui::vec2(5.0, -14.0), egui::Align2::LEFT_BOTTOM)
            };
            label(poly[i] + off, align, txt, egui::Color32::from_rgb(205, 220, 235));
        }
        // Y：±100 m（画幅是 ±150 m，数字仍是真实米数）—— 固定挂在 Y 轴左下 7 px
        for v in [100.0f64, -100.0] {
            let at = to_px(0.0, v, 0.0);
            tick(at, yd);
            label(
                at + ny * 7.0,
                egui::Align2::RIGHT_CENTER,
                format!("{}{:.0} m", if v > 0.0 { "+" } else { "−" }, v.abs()),
                label_col,
            );
        }
        // X 的中间三档（25 / 50 / 75 km）：只在画幅够宽时画，而且排在最后 —— 挤就挤它
        if roomy {
            for k in [1usize, 2, 3] {
                let f = k as f64 / 4.0;
                let at = origin + (x_end - origin) * f as f32;
                tick(at, xd);
                label(at + nx * 7.0, egui::Align2::LEFT_TOP, format!("{:.0} km", chord * f / 1e3), label_col);
            }
        }

        // ---- 两条阴影投影（x-y 平面、x-z 平面）：细而暗，压在填充带与茎下面
        let shadow = egui::Color32::from_rgb(56, 76, 100);
        for i in 0..SEGS {
            let (x0, y0) = nodes[i];
            let (x1, y1) = nodes[i + 1];
            p.line_segment([to_px(x0, y0, 0.0), to_px(x1, y1, 0.0)], egui::Stroke::new(1.0_f32, shadow));
            p.line_segment([to_px(x0, 0.0, dev_z[i]), to_px(x1, 0.0, dev_z[i + 1])], egui::Stroke::new(1.0_f32, shadow));
        }

        // ---- 茎：每个节点从"弦上应该在哪"连到"实际在哪"。这就是偏离的方向与大小本身。
        let stem_col = egui::Color32::from_rgba_unmultiplied(150, 170, 200, 140); // ~55% alpha
        for i in 0..NODES {
            let (a, b) = (chord_pts[i], poly[i]);
            if (b - a).length() >= 2.0 {
                p.line_segment([a, b], egui::Stroke::new(1.0_f32, stem_col));
                p.circle_filled(a, 1.5, stem_col); // 弦上的"本该在这"标记
            }
        }

        // ---- "积分"填充带 + 弦
        // 弦按同样的弧长采样成 11 点，于是每一段 [弦_i, 弦_i+1, 绳_i+1, 绳_i] 就是一个凸四边形，
        // 10 块拼起来正好是弦与系绳之间的面积（比非凸多边形一次填充稳妥，不出伪影）。
        let ribbon = egui::Color32::from_rgba_unmultiplied(96, 156, 200, 112); // ~44% alpha
        for i in 0..SEGS {
            p.add(egui::Shape::convex_polygon(
                vec![chord_pts[i], chord_pts[i + 1], poly[i + 1], poly[i]],
                ribbon,
                egui::Stroke::NONE,
            ));
        }
        let chord_col = egui::Color32::from_rgb(150, 160, 180);
        p.line_segment([chord_pts[0], chord_pts[NODES - 1]], egui::Stroke::new(1.0_f32, chord_col));
        // 弦的标签：放在弦中点、沿弦的法向偏移（避开带子与茎）
        let chord_mid = chord_pts[0] + (chord_pts[NODES - 1] - chord_pts[0]) * 0.5;
        let cdir = (chord_pts[NODES - 1] - chord_pts[0]).normalized();
        let cnorm = egui::vec2(-cdir.y, cdir.x);
        // 标签固定在弦中线的同一侧（-12 px）：**不按数据换边**，否则它会跟着振荡左右跳
        label(chord_mid + cnorm * -12.0, egui::Align2::CENTER_BOTTOM,
              "弦（未变形）".to_string(), chord_col);

        // ---- 系绳本体：按 T/T_nom 上色，远→近排序后用画家顺序画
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
        let mut segs: Vec<(f64, egui::Pos2, egui::Pos2, usize)> = (0..SEGS)
            .map(|i| {
                let (x0, y0) = nodes[i];
                let (x1, y1) = nodes[i + 1];
                let d0 = ortho_depth(tyaw, tpitch, world(x0, y0, dev_z[i]));
                let d1 = ortho_depth(tyaw, tpitch, world(x1, y1, dev_z[i + 1]));
                (0.5 * (d0 + d1), poly[i], poly[i + 1], i)
            })
            .collect();
        segs.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
        for (_, a, b, i) in &segs {
            p.line_segment([*a, *b], egui::Stroke::new(2.0_f32, color_of(*i)));
        }
        p.circle_filled(origin, 4.0, egui::Color32::from_rgb(255, 220, 90));
        p.circle_filled(poly[NODES - 1], 3.5, egui::Color32::from_rgb(90, 220, 140));

        // ---- 标签统一最后画（曲线/带子之上，不会被半透明填充压暗）
        for (at, gal, col) in late {
            p.galley(at, gal, col);
        }
        // ---- 左下角数值块：真实米数 + 峰值偏离 + 轴因子 + 相机
        let max_y = nodes.iter().fold(0.0f64, |m, &(_, y)| m.max(y.abs()));
        let max_z = dev_z.iter().fold(0.0f64, |m, q| m.max(q.abs()));
        let max_dev = nodes.iter().zip(dev_z.iter()).fold(0.0f64, |m, (&(_, y), &z)| m.max(y.hypot(z)));
        p.text(rect.left_bottom() + egui::vec2(8.0, -6.0), egui::Align2::LEFT_BOTTOM,
               format!(
                   "面内 dev max|y| = {:.1} m（画面 ×{:.0}）\n\
                    面外 dev max|z| = {:.3} m（画面 ×{:.0}）\n\
                    最大偏离 = {:.1} m（弦到系绳的 3D 距离，填充带 = 积分）\n\
                    茎 = 节点偏离（1..9，奇下偶上）· 颜色 = T/T_nom（张力见悬停）\n\
                    yaw {:+.0}° pitch {:+.0}° · 拖拽旋转 / 双击回等轴测",
                   max_y, Y_EXAG, max_z, Z_EXAG, max_dev,
                   tyaw.to_degrees(), tpitch.to_degrees()
               ),
               egui::FontId::monospace(10.0), egui::Color32::from_rgb(150, 172, 200));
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

    /// 一个示波器面板（画在窗口的 `rect` 里）：说明 chip、参考虚线、曲线，底部一行读法说明。
    /// idx: 0 = T_hub, 1 = L0, 2 = e, 3 = 频谱。
    fn chart_panel(&mut self, ui: &mut egui::Ui, idx: usize, s: &Snap, size: egui::Vec2) {
        // 显式占一块固定高度的内容：否则窗口会缩到"内容自然大小"，第一次画时内容为空 → 窗口塌成一像素
        // 内容尺寸由布局给定：若用 available_*，窗口第一次画时会被"自然大小"反向撑大，
        // 于是四块并排就会互相压住
        let w = size.x.max(60.0);
        let h = size.y.max(10.0);
        let (outer, resp) = ui.allocate_exact_size(egui::vec2(w, h), egui::Sense::hover());
        let rect = outer.shrink2(egui::vec2(3.0, 3.0));
        let p = ui.painter_at(rect);
        p.rect_filled(rect, 2.0, egui::Color32::from_rgb(8, 12, 21));
        let dim = egui::Color32::from_rgb(120, 140, 170);
        if idx == 3 {
            // 频谱只留两行字（标题行 + 读数行），被删掉的说明全进 tooltip
            let sp = &self.sim.spec;
            let excited = sp.max_out > 1e-6;
            let out_txt = if excited {
                format!(
                    "面外峰 {:.2} mHz ({:.0} s)，峰幅 ≈ {:.2} m",
                    sp.peaks_out[0].0, sp.peaks_out[0].1, sp.amp_out
                )
            } else {
                "面外恒为零（面外未受激）".to_string()
            };
            let _ = resp.on_hover_text(format!(
                "中点有符号弦残差的 FFT（面内 / 面外）\n\
                 面内峰 {:.2} mHz ({:.0} s)，峰幅 ≈ {:.2} m\n\
                 {}\n\
                 参考虚线：自转 {:.2} mHz ({:.0} s) · Phase B 裸系绳 178 s（{:.2} mHz）\n\
                 量程 0–50 mHz · 1 s 采样（每 100 个物理步 = 1 s 仿真时间，与倍速无关）· 4096 点 · 分辨率 {:.3} mHz\n\
                 轴向呼吸模态（~13 s / 77 mHz）是纵向的，两条横向通道里都没有——看 T_hub 那条曲线的振荡",
                sp.peaks_in[0].0,
                sp.peaks_in[0].1,
                sp.amp_in,
                out_txt,
                F_ROT_MHZ,
                1e3 / F_ROT_MHZ,
                F_FLEX_MHZ,
                1e3 / FFT_N as f64,
            ));
            self.spectrum_panel(rect, ui.painter_at(rect));
            return;
        }
        let color = [egui::Color32::from_rgb(255, 170, 60),
                     egui::Color32::from_rgb(90, 210, 130),
                     egui::Color32::from_rgb(120, 170, 255),
                     egui::Color32::from_rgb(150, 220, 190),
                     egui::Color32::from_rgb(150, 220, 190)][idx];
        // ---- 表头只有一行：左 = 名字，右 = 当前值（量程、参考值、读法都进 tooltip）
        let top = rect.top();
        let (name, cur, note) = match idx {
            0 => (
                "T_hub (kN)",
                s.t_hub / 1e3,
                format!(
                    "主站张力（标称 t_nom {:.1} kN = 那条虚线）· ≥ t_nom 绞盘放绳卸力，< t_nom 有松弛风险",
                    s.t_nom / 1e3
                ),
            ),
            1 => (
                "L0 (m)",
                s.l0,
                format!(
                    "段 0 原长（绞盘放缆量；参考 L0_ref {:.2} m = 那条虚线）· 抬高 = 放缆，回落 = 小脑收回",
                    s.l0_ref
                ),
            ),
            2 => (
                "e",
                s.ecc,
                "质心偏心率 · 0 = 圆轨道；捕获/抛载各是一次冲量，会把它顶上去，大脑用 −k_e·e·r̂ 压回 0"
                    .to_string(),
            ),
            _ => (
                "a (km)",
                s.a_alt,
                "运营节拍下的质心半长轴（累计曲线）：每次捕获把它打下去，主站电推再把它推回来；\n\
                 锯齿的每一格 = 一件载荷，格宽 = 节拍（由复原速度决定）"
                    .to_string(),
            ),
        };
        let cur_txt = if cur.is_finite() {
            match idx {
                0 => format!("{cur:.1}"),
                1 => format!("{cur:.2}"),
                2 => format!("{cur:.5}"),
                _ => format!("{cur:.2}"),
            }
        } else {
            "—".to_string()
        };
        let header_col = egui::Color32::from_rgb(160, 180, 205);
        // 数据源：(x 键, 值)。idx 4 = 运营半长轴，横轴是**仿真时间**，取 App 自己的累计历史；
        // 其余三条是最近 240 帧的环（x 也是帧上的仿真时间）。
        let series: Vec<(f64, f64)> = if idx == 4 {
            self.a_hist.clone()
        } else {
            self.hist
                .iter()
                .map(|r| (r.0, match idx { 0 => r.1, 1 => r.2, _ => r.3 }))
                .collect()
        };
        if series.len() < 2 {
            p.text(rect.center(), egui::Align2::CENTER_CENTER, "等待采样…",
                   egui::FontId::monospace(11.0), egui::Color32::from_rgb(120, 140, 170));
            let _ = resp.on_hover_text(note);
            return;
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &(_, v) in &series {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        // 恒定信号也是数据：量程退化（hi−lo 小到没意义）时不能"什么都不画"，
        // 而是画一条**中线上的水平线** + 把值标在轴上 + 标题加「（恒定）」。
        let span = hi - lo;
        let degenerate = !(span > 1e-9 * hi.abs().max(1.0).max(lo.abs()));
        if !hi.is_finite() || !lo.is_finite() {
            let _ = resp.on_hover_text(note);
            return;
        }
        let (dec, mid_only) = if degenerate {
            let av = hi.abs().max(lo.abs());
            let d = if av < 1e-3 {
                6
            } else if av < 0.1 {
                5
            } else if av < 10.0 {
                3
            } else {
                2
            };
            (d, true)
        } else {
            (if span < 0.01 { 4 } else if span < 10.0 { 2 } else { 1 }, false)
        };
        if degenerate {
            // 对称展开 ±1：曲线正好落在中线（y = 50%），读数仍然是那个常数值
            let v = 0.5 * (lo + hi);
            lo = v - 1.0;
            hi = v + 1.0;
        }
        // 表头：左 = 名字（恒定信号加「（恒定）」），右 = 当前值
        let name_txt = if mid_only {
            format!("{name}（恒定）")
        } else {
            name.to_string()
        };
        p.text(egui::pos2(rect.left() + 8.0, top + 2.0), egui::Align2::LEFT_TOP, name_txt,
               egui::FontId::monospace(10.0), header_col);
        p.text(egui::pos2(rect.right() - 8.0, top + 2.0), egui::Align2::RIGHT_TOP, cur_txt,
               egui::FontId::monospace(10.0), color);
        let n = series.len();
        let (xs, xe) = (series[0].0, series[n - 1].0);
        let xspan = (xe - xs).max(1e-9);
        // 表头 16 px + 页脚 13 px，剩下全是曲线（面板是图，不是报告）
        const GUTTER: f32 = 46.0;
        let plot_l = rect.left() + GUTTER;
        let plot_r = rect.right() - 8.0;
        let plot_top = top + 16.0;
        let plot_bot = (rect.bottom() - 13.0).max(plot_top + 10.0);
        let ph = plot_bot - plot_top;
        // 左侧刻度栏：min / mid / max 三个**真实数值**贴在左边缘，曲线从刻度栏右边开始
        let y_of = |v: f64| plot_top + 3.0 + (ph - 6.0) * (1.0 - ((v - lo) / (hi - lo)) as f32);
        let mid = 0.5 * (lo + hi);
        let tick_labels: Vec<(f64, egui::Align2)> = if mid_only {
            vec![(mid, egui::Align2::RIGHT_CENTER)]
        } else {
            vec![
                (hi, egui::Align2::RIGHT_TOP),
                (mid, egui::Align2::RIGHT_CENTER),
                (lo, egui::Align2::RIGHT_BOTTOM),
            ]
        };
        for (v, align) in tick_labels {
            p.text(
                egui::pos2(plot_l - 4.0, y_of(v)),
                align,
                format!("{v:.dec$}"),
                egui::FontId::monospace(9.0),
                dim,
            );
        }
        // 中值虚线：点线（2 亮 3 暗），压在曲线下面；恒定信号时它和曲线重合，直接不画
        let mut xm = plot_l;
        while !mid_only && xm < plot_r {
            p.line_segment(
                [egui::pos2(xm, y_of(mid)), egui::pos2((xm + 2.0).min(plot_r), y_of(mid))],
                egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(56, 72, 96)),
            );
            xm += 5.0;
        }
        let pts: Vec<egui::Pos2> = series
            .iter()
            .map(|&(k, v)| {
                let x = plot_l + (plot_r - plot_l) * (((k - xs) / xspan) as f32);
                egui::pos2(x, y_of(v))
            })
            .collect();
        // 参考虚线：T_hub 对 t_nom、L0 对 l0_ref。超范围就贴到边上（灰色），绝不静默丢掉。
        // 文字标签放不下就不画——它的内容在 tooltip 里。
        let reference = match idx {
            0 => Some((s.t_nom / 1e3, format!("t_nom {:.1}", s.t_nom / 1e3), egui::Color32::from_rgb(150, 120, 60))),
            1 => Some((s.l0_ref, format!("L0_ref {:.2}", s.l0_ref), egui::Color32::from_rgb(70, 130, 95))),
            _ => None,
        };
        if let Some((v, label, col)) = reference {
            let inside = v >= lo && v <= hi;
            let y = if v > hi {
                plot_top + 3.0
            } else if v < lo {
                plot_bot - 3.0
            } else {
                y_of(v)
            };
            let col = if inside { col } else { egui::Color32::from_rgb(92, 92, 92) };
            let x_end = plot_r;
            let mut x = plot_l;
            while x < x_end {
                p.line_segment(
                    [egui::pos2(x, y), egui::pos2((x + 4.0).min(x_end), y)],
                    egui::Stroke::new(1.0_f32, col),
                );
                x += 9.0;
            }
            // 7 px 小标签贴在线的右端；曲线正好从那儿过就不画（内容在 tooltip 里）
            let ly = (y - 2.0).clamp(plot_top + 8.0, plot_bot - 1.0);
            let near_curve = pts
                .iter()
                .any(|q| (q.x - (plot_r - 24.0)).abs() < 30.0 && (q.y - y).abs() < 9.0);
            if inside && !near_curve {
                p.text(egui::pos2(plot_r - 2.0, ly), egui::Align2::RIGHT_BOTTOM, label,
                       egui::FontId::monospace(7.0), col);
            }
        }
        p.add(egui::Shape::line(pts, egui::Stroke::new(1.5_f32, color)));
        // 横轴就是历史环里那些样本的**仿真时间**（不是墙钟）
        let (t0, t1) = (xs, xe);
        let foot = if idx == 4 {
            format!("t = {t0:.0} … {t1:.0} s（{n} 点，累计）")
        } else if rect.width() < 560.0 {
            format!("t = {t0:.0} … {t1:.0} s（最近 {n} 帧）")
        } else {
            format!("独立自动量程 · t = {t0:.1} … {t1:.1} s（最近 {n} 帧，仿真时间）")
        };
        // 页脚从刻度栏右边起：不然会压到左下角那个 min 数字
        p.text(egui::pos2(plot_l, rect.bottom() - 3.0), egui::Align2::LEFT_BOTTOM,
               foot, egui::FontId::monospace(9.0), dim);
        let _ = resp.on_hover_text(format!(
            "{note}\n满量程 {lo:.3} … {hi:.3}（独立自动量程，高度不可跨条比较）\n\
             横轴 = 最近 {n} 帧的仿真时间 t = {t0:.1} … {t1:.1} s（不是墙钟）· 虚线 = 量程中点"
        ));
    }

    /// 频谱面板：中点挠曲 flex_rms 的 4096 点 FFT（1 s 采样、Hann 窗、手写 radix-2）。
    /// 只在缓冲前进过之后重算一次，不是每帧都算。
    ///
    /// 版面上它**只是一张图**：两行文字（标题行 + 读数行），其余全是曲线。
    /// 参考虚线（自转 2.39 mHz / Phase B 裸系绳 5.60 mHz）留着，但它们的名字、采样率、
    /// 分辨率这些说明都搬进了面板的 tooltip（见 `chart_panel` 里 idx == 3 的那支）。
    fn spectrum_panel(&mut self, rect: egui::Rect, p: egui::Painter) {
        let dim = egui::Color32::from_rgb(120, 140, 170);
        let chip_col = egui::Color32::from_rgba_unmultiplied(8, 12, 21, 190);
        let chip = |pos: egui::Pos2, text: String, col: egui::Color32| {
            let galley = p.layout_no_wrap(text, egui::FontId::monospace(10.0), col);
            let r = egui::Rect::from_min_size(pos, galley.size());
            p.rect_filled(r.expand(2.0), 2.0, chip_col);
            p.galley(r.min, galley, col);
        };
        if self.sim.spec.dirty {
            self.sim.spec.recompute();
        }
        let x0 = rect.left() + 8.0;
        let x1 = rect.right() - 8.0;
        // 两行字（各 13 px），下面整块归曲线
        let y0 = rect.top() + 30.0;
        let y1 = (rect.bottom() - 4.0).max(y0 + 12.0);
        let col_in = egui::Color32::from_rgb(120, 200, 255); // 面内
        let col_out = egui::Color32::from_rgb(180, 140, 255); // 面外
        let f_to_x = |f_mhz: f64| x0 + (x1 - x0) * (f_mhz / 50.0) as f32; // 0..50 mHz

        // ---- 第 1 行：标题 + 图例（同一行，标题截断到图例左边，绝不互相覆盖）
        let legend_w = 78.0;
        let cap = fit_text(&p, "频谱 0–50 mHz", egui::FontId::monospace(10.0),
                           (x1 - legend_w - 6.0) - x0);
        let cw = p.layout_no_wrap(cap.clone(), egui::FontId::monospace(10.0), dim).size().x;
        chip(egui::pos2(x0, rect.top() + 2.0), cap, dim);
        let lx = (x1 - legend_w).max(x0 + cw + 8.0);
        p.circle_filled(egui::pos2(lx + 4.0, rect.top() + 8.0), 3.0, col_in);
        p.text(egui::pos2(lx + 10.0, rect.top() + 3.0), egui::Align2::LEFT_TOP, "面内",
               egui::FontId::monospace(10.0), col_in);
        p.circle_filled(egui::pos2(lx + 44.0, rect.top() + 8.0), 3.0, col_out);
        p.text(egui::pos2(lx + 50.0, rect.top() + 3.0), egui::Align2::LEFT_TOP, "面外",
               egui::FontId::monospace(10.0), col_out);

        // ---- 第 2 行：读数（一句），面外没受激就写"未受激"
        let (fi1, ti1) = self.sim.spec.peaks_in[0];
        let (fo1, to1) = self.sim.spec.peaks_out[0];
        let excited = self.sim.spec.max_out > 1e-6;
        let txt_in = format!("面内 {fi1:.2} mHz ({ti1:.0} s)");
        let gal_in = p.layout_no_wrap(txt_in.clone(), egui::FontId::monospace(10.0), col_in);
        p.galley(egui::pos2(x0, rect.top() + 15.0), gal_in.clone(), col_in);
        let xo = x0 + gal_in.size().x + 14.0;
        let (txt_out, col_use) = if excited {
            (format!("面外 {fo1:.2} mHz ({to1:.0} s)"), col_out)
        } else {
            ("面外 未受激".to_string(), egui::Color32::from_rgb(140, 150, 170))
        };
        let txt_out = fit_text(&p, &txt_out, egui::FontId::monospace(10.0), (x1 - xo).max(24.0));
        p.text(egui::pos2(xo, rect.top() + 15.0), egui::Align2::LEFT_TOP, txt_out,
               egui::FontId::monospace(10.0), col_use);

        // ---- 曲线：0..50 mHz，底边一条轴线 + 10 mHz 刻度
        p.line_segment([egui::pos2(x0, y1), egui::pos2(x1, y1)],
                       egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(46, 62, 86)));
        for f in [10.0, 20.0, 30.0, 40.0, 50.0] {
            let x = f_to_x(f);
            p.line_segment([egui::pos2(x, y1 - 3.0), egui::pos2(x, y1)],
                           egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(46, 62, 86)));
        }
        for (mag, col) in [(&self.sim.spec.mag_in, col_in), (&self.sim.spec.mag_out, col_out)] {
            let n = mag.len().max(2);
            let pts: Vec<egui::Pos2> = (0..n)
                .map(|k| {
                    let f_mhz = k as f64 * 1e3 / FFT_N as f64;
                    egui::pos2(f_to_x(f_mhz), y1 - (y1 - y0) * mag[k].min(1.0))
                })
                .collect();
            p.add(egui::Shape::line(pts, egui::Stroke::new(1.5_f32, col)));
        }
        // 参考虚线留着（自转 / 裸系绳挠曲模态），名字进 tooltip；轴下只放 7 px 的两个数字，
        // 挤在一起就两个都不画——绝不为它们再占一行。
        let marks = [F_ROT_MHZ, F_FLEX_MHZ];
        for f_mhz in marks {
            let x = f_to_x(f_mhz);
            let mut y = y0;
            while y < y1 {
                p.line_segment([egui::pos2(x, y), egui::pos2(x, (y + 4.0).min(y1))],
                               egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(110, 110, 140)));
                y += 8.0;
            }
        }
        let lw_a = p.layout_no_wrap(format!("{F_ROT_MHZ:.2}"), egui::FontId::monospace(7.0), dim).size().x;
        let lw_b = p.layout_no_wrap(format!("{F_FLEX_MHZ:.2}"), egui::FontId::monospace(7.0), dim).size().x;
        if f_to_x(F_FLEX_MHZ) - f_to_x(F_ROT_MHZ) > 0.5 * (lw_a + lw_b) + 3.0 {
            p.text(egui::pos2(f_to_x(F_ROT_MHZ) + 1.0, y1 - 1.0), egui::Align2::LEFT_BOTTOM,
                   format!("{F_ROT_MHZ:.2}"), egui::FontId::monospace(7.0), dim);
            p.text(egui::pos2(f_to_x(F_FLEX_MHZ) + 1.0, y1 - 1.0), egui::Align2::LEFT_BOTTOM,
                   format!("{F_FLEX_MHZ:.2}"), egui::FontId::monospace(7.0), dim);
        }
    }

}

/// 逐字截断到给定宽度（CJK 也照截）：版面里绝不出现"字被面板边缘切掉"的样子。
fn fit_text(p: &egui::Painter, txt: &str, font: egui::FontId, maxw: f32) -> String {
    if p.layout_no_wrap(txt.to_string(), font.clone(), egui::Color32::WHITE).size().x <= maxw {
        return txt.to_string();
    }
    let mut cs: Vec<char> = txt.chars().collect();
    while !cs.is_empty() {
        cs.pop();
        let cand: String = cs.iter().chain(std::iter::once(&'…')).collect();
        if p.layout_no_wrap(cand.clone(), font.clone(), egui::Color32::WHITE).size().x <= maxw {
            return cand;
        }
    }
    "…".to_string()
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
    /// 只存四个面板开关（窗口位置/大小由 egui 自己的 memory 持久化）
    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        let mask: String = [self.p_t_hub, self.p_l0, self.p_e, self.p_spec, self.p_a]
            .iter()
            .map(|b| if *b { '1' } else { '0' })
            .collect();
        storage.set_string(SHOW_KEY, mask);
    }

    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.tick();
        self.frames += 1;
        ctx.request_repaint(); // 连续动画
        egui::CentralPanel::default().show(ctx, |ui| {
            ui.add_space(2.0);
            self.ui(ui);
        });
        self.show_panels(ctx);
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
共转系绳  以主站为原点的 **3D 轴测**视图：X = 沿弦（100 km，真实尺度）、Y = 面内法向弯曲、
          Z = 面外位移。三根轴都有刻度和标签——几何轴写真实长度，另外两根把夸张因子直接
          印在轴上（Y ×50、Z ×400）。系绳是 11 节点 3D 折线（按 T/T_nom 上色，隔段标 kN），
          另在 x-y / x-z 平面上各有一条细投影线：这两条线让「弯曲」和「面外」一眼分得开。
          左下角块给真实 max|y| / max|z|（米）。主键拖拽旋转，双击回到默认视角。
          面外模态关着时 z 恒为 0，块里写「面外 max|z| = 0.000 m」。
末端 2 km 绳尖居中、100 m 网格；最后一段 10 km 比视口大，所以斜着出画。
【运营节拍】控制栏「运营节拍（等补能恢复）」= CLI 的 `--campaign-duty`：
          默认 r = 2、Δv入 = **300 m/s**（兼容设施接力交付的入站，准静态）：这条入站
          与末端的速度差是几百米每秒量级，交接温和、张力留在正常带内。`Δv入 = 自动（−1）`
          是另一种工况——载荷坐在**末端半径的圆轨道**上（520 km 处 ≈ 1244 m/s），
          相对速度是 300 m/s 的四倍，系绳会被打到长时间贴近松弛（20 ks 里 T_hub 掉到
          1.4–70 kN），那是冲击对比用的，不适合当运营默认。抓一件 → tip-up 抛出 →
           **等**质心半长轴回到「目标 − 收敛带」以内（大脑层继续用主站电推增推）→ 下一个 tip-down 再抓。
          节奏因此由**复原速度**决定，而不是自转周期；等超过「最长等待」记一次「复原超时」。
          与「周期作业」互斥（同时只开一个）。HUD 多一行：件数 / 平均节拍 / t/天 / 状态 / 当前 Δa。
          「视图 → 运营半长轴 a」打开第 5 块面板，能看见「打下去—推回来」的锯齿（每格 = 一件载荷）。
          命令行：`--duty --mass 250 --thrust 500 --band 1.0 --max-wait 20000`。
【面外模态】控制栏「面外模态 --oop」/ CLI `--oop`：勾上即**重置到 t = 0**并注入 Phase B 的
          确定性扰动——末端 +n̂·1 m/s、主站 −n̂·1·m_tip/m_hub（n̂ = 初始角动量方向，
          零净动量 ⇒ 质心不动）。默认关闭：关着时 z ≡ 0，物理与数字与以前一致。
          命令行：`--selftest 60 --oop` 打印 max|z| 并在其为 0 时以非零码退出；
          `--shot out.ppm --oop --frames 120` 跑 120 帧后存 PPM 截图。
【底部三条曲线】与上方三视口同一时间轴。三条**各自自动量程**：只看形状/相对变化，
          高度不能跨条比较；横轴是最近 240 帧采样，不是墙钟。虚线是参考量。
T_hub(kN) 主站张力，虚线 = t_nom。≥t_nom 绞盘在放绳卸力，<t_nom 有松弛风险。捕获瞬间
          冲到 ~358 kN，之后按轴向呼吸模态振荡；脊髓泄压阀开着时几十秒收敛，关掉就一路振。
L0(m)     段 0 原长（绞盘放缆量），虚线 = L0_ref。只在 T_hub > 1.08·T_nom 时单向放绳；
          平静后小脑以 0.08 m/s 收回。
e         质心偏心率。0 = 圆轨道；捕获/抛载各是一次冲量，会把它顶上去；大脑用 −k_e·e·r̂ 压回 0。
【因果读法】e 阶跃 = 有冲量 → T_hub 尖峰 = 冲量传到顶部 → L0 抬升 = 泄压阀放绳卸力。
【时间尺度】短跑 300 s 只看捕获与快环；轨道恢复要几千秒（一次捕获丢 31 m/s，500 N 需
          ~80 分钟），所以圆化请切「长跑 25 ks」。";

fn main() -> eframe::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // `--oop`：面外场景（RFC-0002 §3 Phase B 的确定性扰动）。默认关闭 ⇒ z ≡ 0。
    let oop = args.iter().any(|a| a == "--oop");
    // `--bare`：Phase B 的原配置（不捕获载荷 + 控制器全关 + 同一个法向冲量）
    let bare = args.iter().any(|a| a == "--bare");
    // 负载/作业的实验入口：`--load 4000`（初始带载 + 捕获质量）、`--dz 5`、`--seq N`（每 N 圈作业）
    let mut load = Load::default();
    if let Some(i) = args.iter().position(|a| a == "--load") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.mass = v.clamp(0.0, 5000.0);
            load.initial = true;
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--dz") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.dz = v.clamp(-10.0, 10.0);
        }
    }
    // `--mass <kg>`：只设捕获质量（不像 --load 那样在 t = 0 就把载荷挂上去）
    if let Some(i) = args.iter().position(|a| a == "--mass") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.mass = v.clamp(0.0, 5000.0);
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--seq") {
        load.seq = true;
        load.duty = false; // 与运营节拍互斥
        load.seq_n = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(1u32).clamp(1, 10);
        load.auto = false;
        // 循环模式的默认载荷 250 kg（捕获与抛载都是它；显式给了 --mass / --load 就不动）
        if !args.iter().any(|a| a == "--mass") && !args.iter().any(|a| a == "--load") {
            load.mass = 250.0;
            load.rel_mass = 250.0;
        }
    }
    // `--duty`：运营节拍（等补能恢复）= CLI 的 `--campaign-duty`。与 `--seq` 互斥。
    if args.iter().any(|a| a == "--duty") {
        load.duty = true;
        load.seq = false;
        load.auto = false;
        // 运营节拍自己的默认值（与界面一致）：250 kg / r=2 / Δv入=自动。
        // 显式给了 --mass / --load / --exchange 就按给的来。
        if !args.iter().any(|a| a == "--mass") && !args.iter().any(|a| a == "--load") {
            load.mass = 250.0;
        }
        if !args.iter().any(|a| a == "--exchange") {
            load.exchange = 2.0;
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--band") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.duty_band_km = v.clamp(0.2, 20.0);
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--max-wait") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.duty_wait_s = v.max(1.0);
        }
    }
    // `--exchange <r>`：入站:出站质量比（0 = 单向）。`--inbound-dv <m/s>`：−1 = 自动（圆轨道推导）
    if let Some(i) = args.iter().position(|a| a == "--exchange") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.exchange = v.clamp(0.0, 4.0);
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--inbound-dv") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.inbound_dv = v.max(-1.0);
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--thrust") {
        if let Some(v) = args.get(i + 1).and_then(|v| v.parse::<f64>().ok()) {
            load.thrust_n = v.clamp(1.0, 1.0e5);
        }
    }
    // `--until <s>`：跑到指定仿真时刻就停（headless 对比用）
    let until = args
        .iter()
        .position(|a| a == "--until")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse::<f64>().ok());
    // `--panels 11111`：5 个面板的开关掩码（截图用；正常跑由 eframe 的存储决定）
    let panels_arg = args
        .iter()
        .position(|a| a == "--panels")
        .and_then(|i| args.get(i + 1).cloned());
    let selftest = args.iter().position(|a| a == "--selftest");
    if let Some(i) = selftest {
        let n: usize = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(60);
        let ctx = egui::Context::default();
        let font = install_cjk_font(&ctx);
        let mut app = App::new_dummy(oop, bare, load);
        if let Some(m) = &panels_arg {
            app.apply_panel_mask(m);
        }
        app.until = until;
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
            if let Some(u) = until {
                if app.sim.t >= u {
                    break;
                }
            }
            app.tick();
            // PANELSCREEN=WxH：用合成屏幕尺寸跑（布局自检不受显示器实际分辨率限制）
            let mut raw = egui::RawInput::default();
            if let Ok(spec) = std::env::var("PANELSCREEN") {
                if let Some((w, h)) = spec.split_once('x') {
                    if let (Ok(w), Ok(h)) = (w.parse::<f32>(), h.parse::<f32>()) {
                        raw.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(w, h)));
                    }
                }
            }
            let _ = ctx.run(raw, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| app.ui(ui));
                app.show_panels(ctx); // 与 update() 同一条路径：窗口也算自检的一部分
            });
        }
        if std::env::var("PANELRECTS").is_ok() {
            for k in 0..5 {
                let r = app.last_rects[k];
                println!("TEMP rect[{k}] = [{:.0},{:.0}]-[{:.0},{:.0}]  h = {:.0}  plot ≈ {:.0}",
                         r.min.x, r.min.y, r.max.x, r.max.y, r.height(), r.height() - 26.0 - 20.0);
            }
            let mut bad = 0;
            for i in 0..5 {
                for j in (i + 1)..5 {
                    if app.last_rects[i].intersects(app.last_rects[j]) {
                        bad += 1;
                    }
                }
            }
            println!("面板: {:?} 重叠对数={bad}", &app.last_rects);
        }
        // 控制栏两行的实测宽度 vs 窗口可用宽度：窄窗口（963 逻辑点）下也必须是"装得下"
        let scr = ctx.screen_rect();
        println!(
            "控制栏: 行1 {:.0} px · 行2 {:.0} px（窗口 {:.0}×{:.0}，可用宽 {:.0} px，两行都不溢出={}）",
            app.bar_w[0],
            app.bar_w[1],
            scr.width(),
            scr.height(),
            scr.width() - 16.0,
            app.bar_w[0] <= scr.width() - 16.0 && app.bar_w[1] <= scr.width() - 16.0
        );
        let s = app.sim.snap();
        // 数值一律过一遍"有限性"检查：塌陷时显示 — 而不是 NaN/天文数字
        let fnum = |v: f64, prec: usize| -> String {
            if v.is_finite() { format!("{v:.prec$}") } else { "—".to_string() }
        };
        let th = if (s.t_hub / 1e3).is_finite() { fnum(s.t_hub / 1e3, 1) } else { "—".to_string() };
        println!(
            "selftest: {} 帧, t = {:.1} s, T_hub = {} kN, a = {} km, e = {}, 载荷 {:.0} kg, 捕获={} 抛载={}",
            n, s.t, th, fnum(s.a_alt, 2), fnum(s.ecc, 5), s.payload, s.captured, s.released
        );
        // 面外自由度必须真的动起来：只打印不算验收
        println!(
            "面外: max|z| = {:.3} m（节点相对主站，峰值）{}",
            app.sim.max_abs_z,
            if oop || bare { "，已在 t = 0 注入 n̂·1 m/s 的零净动量冲量" } else { "，平面场景未注入" }
        );
        println!(
            "共转 3D 视口轴夸张：Y 面内 ×{:.0}，Z 面外 ×{:.0}",
            Y_EXAG, Z_EXAG
        );
        if bare {
            println!("配置: 裸系绳 --bare（不捕获载荷、控制器全关）= Phase B 原场景");
        }
        // 频谱（flex_rms，1 s 采样）也报一份，方便与 CLI 的 11.2 mHz / 89 s 对照
        if app.sim.spec.dirty {
            app.sim.spec.recompute();
        }
        println!(
            "频谱(面内): 峰1 f = {:.2} mHz (T = {:.1} s)  峰2 {:.2} mHz  幅 ≈ {:.2} m | 频谱(面外): 峰1 f = {:.2} mHz (T = {:.1} s)  峰2 {:.2} mHz  幅 ≈ {:.2} m",
            app.sim.spec.peaks_in[0].0,
            app.sim.spec.peaks_in[0].1,
            app.sim.spec.peaks_in[1].0,
            app.sim.spec.amp_in,
            app.sim.spec.peaks_out[0].0,
            app.sim.spec.peaks_out[0].1,
            app.sim.spec.peaks_out[1].0,
            app.sim.spec.amp_out,
        );
        // 运营节拍：抛了几件、节拍多少、吞吐多少 —— 与 CLI `--campaign-duty` 同一套口径
        if app.load.duty {
            let n = app.sim.duty_captures.len();
            let cadence = if n >= 2 {
                (app.sim.duty_captures[n - 1] - app.sim.duty_captures[0]) / (n - 1) as f64
            } else {
                0.0
            };
            let t_day = if cadence > 0.0 {
                app.load.mass * 86400.0 / cadence / 1000.0
            } else {
                0.0
            };
            let mean_wait = if app.sim.duty_waits.is_empty() {
                0.0
            } else {
                app.sim.duty_waits.iter().sum::<f64>() / app.sim.duty_waits.len() as f64
            };
            // 有复原超时 ⇒ 吞吐不可持续：t/天 打成 "-"（与 CLI 的 "-" 同一约定），并在行尾点名
            let t_day_txt = if app.sim.duty_timeouts > 0 {
                "-".to_string()
            } else {
                format!("{t_day:.2}")
            };
            let timeout_note = if app.sim.duty_timeouts > 0 {
                format!(" · 含 {} 次复原超时，节拍不可持续", app.sim.duty_timeouts)
            } else {
                String::new()
            };
            println!(
                "运营: 抛载 {} 件 · 平均节拍 {:.1} s · 吞吐 {} t/天 · 平均复原等待 {:.0} s · 复原超时 {} 次 · 载荷 {:.0} kg · 推力 {:.0} N · 收敛带 ±{:.1} km · 交换 {} · Δv入站 {}{}",
                app.sim.duty_delivered,
                cadence,
                t_day_txt,
                mean_wait,
                app.sim.duty_timeouts,
                app.load.mass,
                app.load.thrust_n,
                app.load.duty_band_km,
                ratio_label(app.load.exchange),
                if app.load.inbound_dv >= 0.0 { format!("{:.0} m/s", app.load.inbound_dv) } else { "自动".to_string() },
                timeout_note
            );
            let dv_mean = if app.sim.duty_dvs.is_empty() {
                0.0
            } else {
                app.sim.duty_dvs.iter().sum::<f64>() / app.sim.duty_dvs.len() as f64
            };
            println!("运营: 每件 Δv = {:.2} m/s/圈（捕获前 → 抛载后的质心半长轴差）", dv_mean);
            println!(
                "运营: T_hub {:.1} … {:.1} kN（标称 {:.1} kN；贴近 0 就是接近松弛那一段）",
                app.sim.ops_t_hub_min,
                app.sim.ops_t_hub_max,
                app.sim.sk.t_nominal / 1e3
            );

        }
        // 可持续性预警 + 末端高度门限的事件，都在自检里打一遍（便于无窗口复核）
        if app.load.duty || app.load.seq {
            match app.sustain_warning(&app.sim.snap()) {
                Some(w) => println!("{w}"),
                None => println!("运营: 预警 none（该配置在最长等待内能补回来）"),
            }
        }
        println!(
            "末端门限: 末端朝地最低 {:.1} km（设计门限 200 km 首次触发 t = {}）{}",
            app.sim.min_tip_km,
            app.sim
                .tip_warn_t
                .map(|t| format!("{t:.1} s"))
                .unwrap_or_else(|| "未触发".to_string()),
            if app.sim.min_tip_km < 120.0 { "，已跌破 120 km 硬底线" } else { "" }
        );
        if let Some(reason) = app.sim.fault.clone() {
            println!("系统失效：{reason}（t = {:.1} s 检测到）", app.sim.t);
            // 判词 + 最近 60 s 的质心轨迹：分得清"质心自己在掉"和"质心没事、某个节点炸了"
            app.sim.print_cm_trace();
            eprintln!("FAIL: 系统失效：{reason}");
            std::process::exit(1);
        }
        if (oop || bare) && app.sim.max_abs_z == 0.0 {
            eprintln!("FAIL: --oop 场景的 max|z| = 0 —— 面外自由度没有接进来");
            std::process::exit(1);
        }
        return Ok(());
    }
    // `--cam YAWxPITCH`（角度）：宏观视口的初始 yaw/pitch，用来复现任意视角的截图
    let cam_arg = args
        .iter()
        .position(|a| a == "--cam")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| {
            let (y, p) = v.split_once('x')?;
            Some((y.trim().parse::<f64>().ok()?, p.trim().parse::<f64>().ok()?))
        });
    // `--size WxH`：固定窗口尺寸（截图可复现；也给持久化尺寸一个干净的覆盖）
    let size_arg = args
        .iter()
        .position(|a| a == "--size")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| {
            let (w, h) = v.split_once('x')?;
            Some([w.trim().parse::<f32>().ok()?, h.trim().parse::<f32>().ok()?])
        });
    let shot = args.iter().position(|a| a == "--shot").and_then(|i| args.get(i + 1).cloned());
    let shot_frames = args
        .iter()
        .position(|a| a == "--frames")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(30usize);
    let mut options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size(size_arg.unwrap_or([1320.0, 860.0])),
        ..Default::default()
    };
    if size_arg.is_some() {
        options.persist_window = false; // 指定了尺寸就别让上次记住的尺寸盖掉它
    }
    eframe::run_native("Skyhook 3D", options, Box::new(move |cc| {
        let mut app = App::new(cc, Mode::Short, oop, bare, load);
        app.until = until;
        if let Some((y, p)) = cam_arg {
            app.yaw = y.to_radians();
            app.pitch = p.to_radians();
        }
        if let Some(m) = &panels_arg {
            app.apply_panel_mask(m);
        }
        app.shot = shot;
        app.shot_frames = shot_frames;
        Ok(Box::new(app))
    }))
}

impl App {
    fn new_dummy(oop: bool, bare: bool, load: Load) -> Self {
        Self {
            sim: Sim::new(Mode::Short, oop, bare, load),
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
            tyaw: TYAW_DEFAULT,
            tpitch: TPITCH_DEFAULT,
            p_t_hub: true,
            p_l0: true,
            p_e: true,
            p_spec: true,
            p_a: false, // 第 5 块默认关：自检/截图默认版面不变
            a_hist: Vec::new(),
            placed: [true; 5],
            last_screen: egui::Vec2::ZERO,
            view_area: egui::Rect::NOTHING,
            reserved_bottom: 0.0,
            panel_pos: [None; 5],
            load,
            until: None,
            prev_show: [true; 5],
            last_rects: [egui::Rect::NOTHING; 5],
            settle: 150,
            areas_reset: false,
            bar_w: [0.0; 2],
        }
    }
}
// layout v3
// v4
// v5
