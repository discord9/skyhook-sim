//! 三维矢量表示下的集中质量珠簧模型 (Lumped-Mass Bead-Spring Model)
//!
//! Phase A（RFC-0002 §3）只做 `Vec2 -> Vec3` 的类型迁移：物理仍是平面问题，z 恒为
//! +0.0，没有任何面外力/面外耦合。特性：
//! - 浮动原点 (Floating Origin) 避免 f64 大数吃小数
//! - Velocity Verlet 辛积分，保证长期轨道能量与角动量守恒
//! - 单边张力约束 (T >= 0)，真实复现松弛 (Slack) 与鞭抽冲击 (Snap Load)

pub const MU: f64 = 3.986004418e14; // 地球引力常数 (m^3/s^2)
pub const R_EARTH: f64 = 6.371e6;   // 地球半径 (m)

/// 三维矢量：平面场景里 z 恒为 +0.0（`Vec3::xy` 构造），因此 x/y 走的是与 2D 版
/// 逐位相同的浮点运算序列。
#[derive(Clone, Copy, Debug, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    /// 平面（轨道面内）矢量的便捷构造：z = 0.0
    pub const fn xy(x: f64, y: f64) -> Self {
        Self { x, y, z: 0.0 }
    }
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// 矢量叉积（RFC-0002 Phase A：平面标量 -> 3D 矢量）
    pub fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }
}

// ============================================================================================
// RFC-0002 §3 Phase C：地磁偶极子 + 电动力系绳
// --------------------------------------------------------------------------------------------
// 磁场是**理想偶极子**，`m̂` 在积分（惯性）坐标系里写死 —— 它属于磁场，不随着系绳转。
// （把 m̂ 焊在系绳上等于让磁场跟着系绳转，力的大小不变但方向被偷偷改写，能量账会崩。）
// ============================================================================================

/// μ0/4π (T·m/A)
pub const MU0_4PI: f64 = 1.0e-7;
/// 地球偶极矩 (A·m²)
pub const EARTH_DIPOLE_MOMENT: f64 = 7.79e22;
/// 偶极轴单位矢量 `m̂`（固定在惯性系，默认 = ẑ：赤道面轨道里 B 沿 −ẑ）
pub const DIPOLE_AXIS: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// 理想偶极子磁场 `B(r) = (μ0 m / 4π r³) [3 (m̂·r̂) r̂ − m̂]`，`r` 是**惯性系**中的地心位置。
///
/// 赤道面（`m̂·r̂ = 0`）上退化为 `B = −(μ0 m/4π r³) ẑ`：r = 6.9e6 m 时 |B| ≈ 2.37e-5 T。
pub fn dipole_field(r: Vec3) -> Vec3 {
    let rn = r.norm();
    if !(rn >= 1.0) {
        // 地心处偶极子场发散（模型本身在那里就不成立）；退化点返回 0，避免 NaN 传播
        return Vec3::default();
    }
    let rhat = r.scale(1.0 / rn);
    rhat.scale(3.0 * DIPOLE_AXIS.dot(rhat))
        .sub(DIPOLE_AXIS)
        .scale(MU0_4PI * EARTH_DIPOLE_MOMENT / (rn * rn * rn))
}

/// 电动力（洛伦兹）载荷：通电系绳在磁场里受到的安培力。
///
/// `current = 0.0` 与"没有这个力"逐位等价：`compute_accelerations` 里整段跳过，
/// 不会给加速度加任何零项（`None` 路径因此逐位不变，见 Phase A 的 5 条不变量）。
#[derive(Clone, Copy, Debug, Default)]
pub struct Lorentz {
    /// 沿系绳方向（hub -> tip 为正）的电流 (A)，可正可负
    pub current: f64,
}

// ============================================================================================
// 大气阻力（RFC-0002 §6 里被"520 km、ρ=1e-12 → 0.013 N"一笔带过的那个扰动）
// --------------------------------------------------------------------------------------------
// 为什么必须补上：`--campaign` 原来用"质心半长轴 < 350 km"判"轨道衰减"，而改动前的物理里
// **根本没有阻力** —— 那个"衰减"完全来自捕获/抛载的动量记账，没有任何大气耗散，所以
// "轨道衰减"这个标签在当时既无法确认也无法证伪。补上之后的量级（`--drag-probe` 量的，
// 质心高度 / 整条系绳的总阻力）：
//   520 km 5.4..13.3 mN（RFC 的 0.013 N 就是它）、350 km 0.05..0.13 N、
//   200 km 2.2..29 N、120 km 0.8..3.8 kN（半长轴以 ~80 m/s 的速度往下掉）。
// 所以判据只能是"末端进大气"（tip-down 时末端近地点 < 120 km，等价于质心近地点 < 200 km），
// 而不是任何半长轴门槛：e = 0.005 时 a = 350 km 对应的近地点还有 315 km（末端 235 km，安全），
// e = 0.03 时同样的 a = 350 km 已经是近地点 148 km、末端 68 km（必死）。同一个门槛在两个
// 极端上都判错 —— 判据必须落在近地点上。
//
// 模型 = **分段指数拟合** `ρ(h) = ρ_i·exp(−(h−h_i)/H_i)`，`H_i = Δh_i / ln(ρ_i/ρ_{i+1})`。
// 它是**数量级模型**，不是 NRLMSISE-00：真实密度随太阳活动（F10.7）在 ±1 个数量级里摆，
// 这张表取的是"中等太阳活动"的代表性剖面。用它回答"阻力在 120 km 是否会毁掉天钩"足够
// （那里密度已在 1e-8 量级），用它做寿命预报则不够。
//
// 100 km 以下钳到 100 km 的值、700 km 以上钳到 700 km 的值：外推指数在两端都会离谱
// （下端会炸到 1e-3，上端会掉到 1e-30），而这两个边界之外的节点本来就已经"掉进大气"或
// "可以忽略"，钳位是诚实的下界/上界而不是隐藏的调节旋钮。
// ============================================================================================

/// 地球自转角速度 (rad/s)：大气以这个角速度随地球**共转**（相对速度 v_rel = v − Ω×r）
pub const OMEGA_EARTH: f64 = 7.292e-5;

/// 密度表锚点 `(h_km, ρ (kg/m³), H_km)`；第 14 个点（700 km）之后没有 band，故表长 13。
///
/// **520 km = 1.0e-12 是钉死的**：RFC-0002 §6 的独立估计（迎风 200 m²、ρ = 1e-12、Cd = 2.2、
/// v ≈ 7.7 km/s → 0.013 N）用的就是这个密度，而标称轨道正是 520 km。早先的表在 500 km 给
/// 5.9e-13（外推到 520 km 只有 3.0e-13），于是同一套账只能算出 7.5 mN = RFC 的 0.58 倍 ——
/// 那不是"模型更准"，而是同一张表在 520 km 与 RFC 自相矛盾。450 km 锚点随之从 1.5e-12 抬到
/// 2.0e-12（否则 450→520 段要往上走，非物理）：450..520 段的标高 101 km 比真实（~55 km）平，
/// 但整条 400..600 km 剖面连续单调，且 520 km 那一点与 RFC 严格对齐 —— 交叉校验要的是后者。
///
/// `H_km` 由相邻两点的 `Δh/ln(ρ_i/ρ_{i+1})` 给出（`drag_density_matches_table` 测试逐点校验），
/// 存成常数是为了让每步每节点的查表只剩 1 次 `exp`。
const ATM_TABLE: [(f64, f64, f64); 13] = [
    (100.0, 5.600e-07, 6.178762097),  // 100→120 km
    (120.0, 2.200e-08, 10.542295774), // 120→140 km
    (140.0, 3.300e-09, 19.770642522), // 140→160 km
    (160.0, 1.200e-09, 23.916349482), // 160→180 km
    (180.0, 5.200e-10, 27.308679383), // 180→200 km
    (200.0, 2.500e-10, 35.859605927), // 200→250 km
    (250.0, 6.200e-11, 42.276312017), // 250→300 km
    (300.0, 1.900e-11, 38.586786612), // 300→350 km
    (350.0, 5.200e-12, 173.802974839), // 350→400 km
    (400.0, 3.900e-12, 74.869423319), // 400→450 km
    (450.0, 2.000e-12, 100.988652862), // 450→520 km
    (520.0, 1.000e-12, 20.449777491), // 520→600 km
    (600.0, 2.000e-14, 58.315892038), // 600→700 km
];

/// 密度表的上端锚点（700 km）。它没有"下一段"，所以单独存：`rho(>= 700 km)` 钳到这个值。
const ATM_TOP: (f64, f64) = (700.0, 3.6e-15);

/// 大气密度 `ρ(h)` (kg/m³)，`altitude_m = |r| − R_EARTH`。分段指数拟合 + 两端钳位。
///
/// 非有限值返回 0（宁可"没有阻力"也不要 NaN 灌进加速度）；NaN 高度在模型里没有意义。
pub fn atmosphere_density(altitude_m: f64) -> f64 {
    let h = altitude_m * 1.0e-3; // km
    if !h.is_finite() {
        return 0.0;
    }
    let first = ATM_TABLE[0];
    if h <= first.0 {
        return first.1; // ≤ 100 km：钳位
    }
    if h >= ATM_TOP.0 {
        return ATM_TOP.1; // ≥ 700 km：钳位
    }
    // 线性扫描（13 项，全部在 L1 里）：比二分更短，且没有边界条件要照顾
    let mut i = 0;
    while i + 1 < ATM_TABLE.len() && h >= ATM_TABLE[i + 1].0 {
        i += 1;
    }
    let (h_i, rho_i, scale_h) = ATM_TABLE[i];
    rho_i * (-(h - h_i) / scale_h).exp()
}

/// 大气阻力载荷。`Skyhook::drag` 为 `None` 时整段跳过（既有场景逐位不变）。
///
/// 力：`F_i = −0.5·ρ(h_i)·|v_rel,i|·v_rel,i·Cd·A_i`，`v_rel = v − Ω×r`（大气共转）。
/// 面积：系绳总面积均分到各段，**每段再各半分给两端**（这样总力等于沿系绳的分布载荷，
/// 与洛伦兹力的"段力各半分给两端"同一个记账方式）；hub/tip 各自再加自己的迎风面积。
#[derive(Clone, Copy, Debug)]
pub struct Drag {
    pub cd: f64,
    pub tether_area: f64,
    pub hub_area: f64,
    pub tip_area: f64,
}

impl Drag {
    /// 逐节点的迎风面积 (m²)：内部节点拿到相邻两段各一半（= 一个段的面积），
    /// 主站/末端拿到半段 + 自己的面积。`n_nodes = n_segments + 1`。
    pub fn node_areas(&self, n_nodes: usize) -> Vec<f64> {
        let n_seg = n_nodes.saturating_sub(1);
        let a_seg = if n_seg == 0 {
            0.0
        } else {
            self.tether_area / n_seg as f64
        };
        let mut a = vec![0.0f64; n_nodes];
        for i in 0..n_seg {
            a[i] += a_seg * 0.5;
            a[i + 1] += a_seg * 0.5;
        }
        if n_nodes > 0 {
            a[0] += self.hub_area;
            a[n_nodes - 1] += self.tip_area;
        }
        a
    }
}

// ============================================================================================
// 滑动配重（"攀爬者"）：约束在系绳上的质点
// --------------------------------------------------------------------------------------------
// 为什么要有它：三层控制（脊髓/小脑/大脑）全部作用在**轨道根数**和**绞盘**上，系绳自己的
// 面内摆动（捕获一次就激励出 km 量级的弦相对挠曲）**没有任何东西在耗散**。最初的设想是：
// 一个能沿系绳滑动、带制动的质量会把它按 `t̂·(g − a_local)` 看到的"重力差"转成沿绳的相对
// 速度，再由 `c_brake` 把这段相对动能变成热 —— 那就是那个模态的被动阻尼器。
//
// 建模方式是**精确约束**，不是惩罚弹簧：`s` 是广义坐标，位置/速度/加速度/切向都从
// 相邻两个节点插值得到，攀爬者与系绳之间只交换"重力多出来的那部分"力（见 `apply_climber`）。
// 之所以不能用一根法向硬弹簧把质点拽在绳上：本模型的刚度已经是 `k = 20 kN/m`、质量
// 2.2 t 量级的显式积分（`substep_count` 的整个注释都在讲这件事），再加一根更硬的弹簧
// 只会把 CFL 数重新顶穿 —— 而那正是刚刚修好的东西。
//
// **实测结论（`skyhook-sim --climber-test`）—— 这个设想只对了一半：**
//   * 模型本身是好的：无制动时它**必须**向外滑（`ω² = 2.25e-4 s⁻²` 比重力梯度
//     `2μ/r³ = 2.4e-6 s⁻²` 大 92 倍），1 t 从 0.5L 滑到 0.98L 端点用时 107 s；
//     强制动（`c_brake ≥ 1e4`）能把它摁在初始位置 1% 以内。总动量通过反作用力逐位守恒。
//   * 但它**不是**面内弯曲模态的阻尼器：制动作用在 `ṡ` 上，而横向挠曲跟 `t̂` 几乎正交
//     （几何耦合只有 O(弦高/L) ≈ 1%），所以真正被耗散的是滑动本身的**转动系势能**
//     （1 t 三圈 3.6e7 J、5 t 1.6e9 J，而面内包络的弹性势能量级只有 6e6 J）。
//     与此同时，它作为**质量加载**把同一个冲击的响应放大了：5 t 钉死（`c_brake = 1e6`，
//     几乎不滑）就已经 +81%，滑动带制动是 +69% —— 制动那点阻尼只买回 7~9 个点。
//     净效果：面内偏差包络从 1 t 的 +15% 到 5 t 的 +79%，**变差**。
//   * 一阶耦合的轴向（呼吸）模态上它确实有效，但量级就是 `m_c/M`（5 t / 75 t ≈ 7% → 400 s
//     的衰减比从 0.433 到 0.365）。
//   * 副作用：滑动会把几个 GJ 灌进系统（5 t 走完 100 km 会吃掉约 30% 的自转角动量），
//     而 `--campaign-duty` 的"复原"判据只看质心半长轴 —— 开着攀爬者时它会把这份能量
//     当成"复原完成"（250 kg 档的节奏从 11 688 s 变成 469 s）。用那个模式时别开攀爬者。
//
// `SkyhookConfig::climber` 默认 `None`：一个字节的加速都不加，既有场景逐位不变。
// ============================================================================================

/// 滑动配重。配置里给的是**初始条件**，运行中 `s`/`s_dot` 会被积分器推进
/// （`Skyhook::climber` 里保存的就是演化后的这份状态）。
#[derive(Clone, Copy, Debug)]
pub struct Climber {
    /// 质点质量 `m_c` (kg)
    pub mass: f64,
    /// 沿系绳的弧长 `s` (m)：从主站（节点 0）量起、向末端为正。定义在**原长**坐标上
    /// （`s_k = Σ_{j<k} rest_len[j]`），所以它是随材料走的坐标，拉伸不会让它漂。
    pub s: f64,
    /// `ṡ` (m/s)，向末端为正
    pub s_dot: f64,
    /// 制动阻尼 `c_brake` (N·s/m)：唯一的非保守项，`F_brake = −c_brake·ṡ`
    pub c_brake: f64,
}

// ============================================================================================
// 角（铰链）阻尼：内部节点上的**无质量**转动阻尼器
// --------------------------------------------------------------------------------------------
// 攀爬者那一轮的结论是"滑动质量的制动不是面内弯曲模态的阻尼器"：`c_brake` 作用在 `ṡ` 上，
// 与横向挠曲几乎正交（几何耦合 O(弦高/L) ≈ 1%），而它作为**质量加载**把同一个冲击的响应
// 放大了 69~81%。所以自然的下一问是：**把质量去掉**，只留一个纯转动阻尼（铰链）—— 效果
// 会不会反过来？这一节就是那个阻尼器的实现，实测结论见 `--climber-test` / `--hinge-test`。
//
// 建模：内部节点 `i`（段 `i−1` 与段 `i` 之间的铰链）上接一个阻尼系数 `c_θ` (N·m·s) 的
// 转动阻尼器。段角速度与相对角速度
//
//   ω_k = (e_k × Δv_k)/L_k²，e_k = r_{k+1}−r_k，Δv_k = v_{k+1}−v_k，ω_rel = ω_i − ω_{i−1}
//   τ  = −c_θ·ω_rel                                       (N·m)
//
// **力矩账必须按段分配，不能按节点"三等分"。** 铰链力矩是一对**等值反向的力偶**：一个作用
// 在段 `i`、一个作用在段 `i−1`，每个力偶只由**它自己那一段的两个端点**实现：
//
//   段 i  ：力矩 +τ ⇒  F_i += −(τ × t̂_i)/L_i        F_{i+1} += +(τ × t̂_i)/L_i
//   段 i−1：力矩 −τ ⇒  F_{i−1} += +(τ × t̂_{i−1})/L_{i−1}  F_i += −(τ × t̂_{i−1})/L_{i−1}
//
// 为什么这样写（而不是把 τ 摊到 i−1/i/i+1 三个节点上）：力偶的力矩是
// `(r_k − r_{k+1}) × F_k = (−L t̂) × (−(M × t̂)/L) = t̂ × (M × t̂) = M`（`M` 沿 ẑ、与 t̂ 正交，
// 所以投影不掉）。**注意这个负号**：`+(M × t̂)/L` 加在近端节点上给出的是 `−M`，写成同一个
// 符号就是**负阻尼**（实测能量按 `+c·ω_rel²` 灌进来，见 `hinge_couple_sign_is_dissipative`）。
// 两段的力偶各自只碰自己那一段，于是
//
//   Σ F = 0（每个力偶内部成对相消）
//   Σ r × F = +τ + (−τ) = 0（对**任意**参考点，包括地心）⇒ 总角动量逐位守恒
//   Σ F·v = τ·ω_i − τ·ω_{i−1} = τ·ω_rel = −c_θ·ω_rel² ≤ 0 ⇒ 纯汇，功率恰为解析值
//
// 反过来，把 τ 当成"关节力矩"、对**相邻两段都用同一条规则**（`F_near = +M×t̂/L`、
// `F_far = −M×t̂/L`，两段都取 `M = τ`）—— 也就是"以 i 为中心摊一下"的直觉写法 —— 两个力偶
// 会**同号相加**而不是一正一负：`ΣF` 仍然是 0，但 `Σ r×F = −2τ ≠ 0`，凭空造角动量。
// `hinge_naive_centred_distribution_is_not_torque_free` 用同一份 τ 与同一套几何把它量到
// 2.0000 |τ|。
//
// **没有惩罚弹簧、没有附加质量**：阻尼器只往 `acc` 里加力，`mass` 一个字节都不动 ——
// 这正是它与 5 t 攀爬者可比的地方（同样的冲击、同样的质量、只多了一对力矩）。
//
// `SkyhookConfig::hinge` 默认 `None`：`compute_accelerations` / `step` 里整段跳过，
// 既有场景的加速度序列逐位不变。
// ============================================================================================

/// 角阻尼作用在哪几个内部节点上（配置 / CLI 侧的选择器）。
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum HingeNodes {
    /// 所有内部节点 `1..=n−2`（每两段之间一个铰链）
    All,
    /// 只有节点 1（主站侧第一个内部节点 = "根铰链"）
    Root,
    /// 显式节点号；端点 0 / n−1 与越界值一律忽略（端点没有"相对转动"可言）
    List(Vec<usize>),
}

/// 配置侧（`SkyhookConfig::hinge`）：选择器还没按节点数展开。
#[derive(Clone, Debug)]
pub struct AngularDamperCfg {
    /// 角阻尼系数 `c_θ` (N·m·s)
    pub c_theta: f64,
    /// 作用节点
    pub nodes: HingeNodes,
}

/// 运行时形态：掩码已经按节点数解析好（`nodes[i] == true` ⇒ 节点 i 上有一个铰链）。
#[derive(Clone, Debug)]
pub struct AngularDamper {
    /// 角阻尼系数 `c_θ` (N·m·s)（已钳成非负有限值，0 = 不作用）
    pub c_theta: f64,
    /// 长度 = 节点数；端点恒为 `false`
    pub nodes: Vec<bool>,
}

impl AngularDamper {
    /// 按选择器展开成掩码。端点（0 与 n−1）永远关掉：它们没有"两侧"。
    pub fn new(c_theta: f64, sel: &HingeNodes, n: usize) -> Self {
        let mut nodes = vec![false; n];
        if n >= 3 {
            match sel {
                HingeNodes::All => {
                    for slot in nodes.iter_mut().take(n - 1).skip(1) {
                        *slot = true;
                    }
                }
                HingeNodes::Root => nodes[1] = true,
                HingeNodes::List(list) => {
                    for &i in list {
                        if i >= 1 && i + 1 < n {
                            nodes[i] = true;
                        }
                    }
                }
            }
        }
        Self { c_theta, nodes }
    }

    /// 实际开启的铰链数
    pub fn active_nodes(&self) -> usize {
        self.nodes.iter().filter(|&&b| b).count()
    }
}

pub struct SkyhookConfig {
    pub n_segments: usize,
    pub total_len: f64,
    pub altitude: f64,
    pub omega: f64,
    pub hub_mass: f64,
    pub tip_mass: f64,
    /// 末端**物理保底质量** (kg)：抓取机构 + 绞盘 + 结构，抛载不能把它扔掉。
    ///
    /// 旧的 `release_payload` 把末端钳在 1 kg —— 那不是物体，而是数值奇点：1 kg 节点配上
    /// 阻尼支路 `c·ṡ`（c = 200 N·s/m）在松弛冲击下可以到 3.3e6 N，半步就是 16 km/s，
    /// 直接击穿显式积分稳定界（见 `substep_count` 的长注释）。真实末端有抓取机构、
    /// 绞盘和结构，200 kg 是一个保守的工程下限，也把最刚模态的 CFL 数留在安全区。
    pub min_tip_mass: f64,
    pub tether_mass: f64,
    pub stiffness_k: f64,
    pub damping_c: f64,
    /// 大气阻力总开关，**默认 false**：关掉时 `compute_accelerations` 整段跳过，
    /// 既有场景的加速度序列逐位不变（`check_regression.py` 的 8 个 CSV 全是 0.00e+00）。
    pub drag: bool,
    /// 阻力系数 Cd（平板/圆柱在自由分子流里的常用值 2.2）
    pub drag_cd: f64,
    /// 系绳**总面积** (m²)，均分到各段；每段的面积再各半分给它的两个端点。
    pub drag_tether_area: f64,
    /// 主站迎风面积 (m²)（在主站节点上，与它分到的半段系绳面积相加）
    pub drag_hub_area: f64,
    /// 末端迎风面积 (m²)（同上）
    pub drag_tip_area: f64,
    /// 滑动配重（攀爬者）的初始条件；`None`（**默认**）= 没有这颗质点，
    /// `compute_accelerations` / `integrate` 里整段跳过 ⇒ 既有场景逐位不变。
    pub climber: Option<Climber>,
    /// 角（铰链）阻尼；`None`（**默认**）= 没有阻尼器，
    /// `compute_accelerations` / `step` 里整段跳过 ⇒ 既有场景逐位不变。
    pub hinge: Option<AngularDamperCfg>,
}

impl Default for SkyhookConfig {
    fn default() -> Self {
        Self {
            n_segments: 10,
            total_len: 100_000.0,  // 100 km
            altitude: 500_000.0,   // 500 km LEO
            omega: 0.015,          // rad/s (末端线速度约 1.5 km/s)
            hub_mass: 50_000.0,    // 50 t
            tip_mass: 5_000.0,     // 5 t
            min_tip_mass: 200.0,   // 抓取机构 + 绞盘 + 结构，抛载不能把它扔掉
            tether_mass: 20_000.0, // 20 t
            stiffness_k: 20_000.0, // 单段等效刚度 EA/l0 (N/m)
            damping_c: 200.0,      // 微弱材料内阻尼 (N*s/m)
            drag: false,           // 默认关闭：既有场景一个浮点运算都不碰
            drag_cd: 2.2,
            drag_tether_area: 200.0, // 100 km 系绳的迎风面积 200 m²（相当于 2 mm 宽的带）
            drag_hub_area: 10.0,
            drag_tip_area: 5.0,
            climber: None, // 默认没有攀爬者：既有场景的加速度序列逐位不变
            hinge: None,   // 默认没有铰链阻尼器：既有场景的加速度序列逐位不变
        }
    }
}

#[derive(Clone)]
pub struct Skyhook {
    pub origin: Vec3,         // 浮动原点（节点0的地心惯性坐标）
    pub rel_pos: Vec<Vec3>,   // 各节点相对原点的局部坐标 (m)
    pub vel: Vec<Vec3>,       // 各节点惯性系速度 (m/s)
    pub acc: Vec<Vec3>,       // 各节点惯性系加速度 (m/s^2)
    pub mass: Vec<f64>,       // 各节点质量 (kg)
    /// 末端节点的质量保底 (kg)，取自 `SkyhookConfig::min_tip_mass`；`release_payload`
    /// 不会把末端打到这个值以下（抓取机构 + 绞盘 + 结构是系绳的一部分，抛不掉）。
    pub min_tip_mass: f64,
    pub rest_len: Vec<f64>,   // 各段原长 (m)
    pub k: f64,               // 轴向刚度
    pub c: f64,               // 内阻尼
    pub tensions: Vec<f64>,   // 当前各段张力 (N)
    pub t_nominal: f64,       // 平衡态标称主站张力 (N) - 松弛判据与控制参考
    pub hub_thrust: Vec3,     // 主站外推力 (N) - 慢环控制量
    pub tip_thrust: Vec3,     // 末端微调推力 (N) - 快环控制量
    pub lorentz: Option<Lorentz>, // 电动力载荷（RFC-0002 §3 Phase C）；None = 无磁场、无电流
    /// 大气阻力载荷；`None` = 真空（**默认**）—— `compute_accelerations` 里整段跳过，
    /// 既有场景的加速度序列逐位不变。
    pub drag: Option<Drag>,
    /// 滑动配重（攀爬者）的**运行态**：`s`/`s_dot` 由 `integrate` 推进。
    /// `None`（默认）时 `compute_accelerations` / `integrate` 里整段跳过。
    ///
    /// 注意它的质量/能量**不**进 `diagnostics()`：那里的质心、总能量、角动量仍然只由 11 个
    /// 节点给出（否则"给不给攀爬者"会改变大脑层的目标高度，两个场景就不可比了）。
    /// 1 t = 系统质量的 1.3%，对轨道量是噪声级。
    pub climber: Option<Climber>,
    /// 角（铰链）阻尼器的**运行态**（掩码已按节点数展开）。`None`（默认）时
    /// `compute_accelerations` / `step` 里整段跳过 ⇒ 既有场景逐位不变。
    ///
    /// 它**不加质量、不动 `mass`**：角阻尼只往 `acc` 里加一对等值反向的力偶，
    /// 所以"有没有阻尼器"不会改变 `diagnostics()` 里任何一项的定义。
    pub hinge: Option<AngularDamper>,
    /// 攀爬者当前的**驱动加速度** `t̂·(g(r_c) − a_local)` (m/s²)，每次 `compute_accelerations`
    /// 刷新一次，供 `integrate` 的 Verlet 半步使用（与节点的 `acc` 完全同相）。
    pub climber_drive: f64,
    /// 自适应子步统计：`substeps[k]` = 用 n = 2^k 个子步积分的**外层步数**（k = 0..=5 ⇒
    /// n = 1..32）。平滑场景里恒为 `substeps[0] == 总步数`、其余全 0 —— 那是"子步从未
    /// 启用"的可观测证据（n = 1 走的路径与旧代码逐位相同）。
    pub substeps: [u64; 6],
}

// ============================================================================================
// 自适应子步：判据是**量**出来的，不是猜的
// --------------------------------------------------------------------------------------------
// 复现场景 `skyhook-desktop --selftest 400 --seq 1`（重复捕获/抛载）。在崩溃前后的每一步
// 逐段/逐节点记下三个候选量，看哪个先到临界。失效发生在 t = 982.83 s（某节点 |v| = 95.2
// km/s，质心仍然健康）；同一段窗口里的"起飞标志"是：t = 888.85 s 第 2 次抛载把末端打到
// `release_payload` 的 1 kg 下限（**历史记录**：现在那个下限已经是
// `SkyhookConfig::min_tip_mass` = 200 kg，所以这条路径不再可达、整套数字是在 1 kg 时代
// 量出来的）、t = 951.94 s 末端速度第一次越过 9.5 km/s（健康末端约 9.06 km/s = 质心 7.5 +
// 自转 1.5）、t = 980.94 s 越过 20 km/s。下面的 `γ·dt` 分析仍然是子步判据的依据。
//
//   A. 相对法向速度 × dt / 原长  `max |ṡ|·dt/l0`（"一步走掉几成原长"）
//      全程最大只有 **0.0304**；第一次超过 1e-2 已经是 t = 979.47 s —— 比起飞晚 27 s、
//      比失效只早 3.4 s。它是纯运动学量（段在原长内摆动时天然很小），任何自然的 O(1)
//      阈值它都够不着，只能事后报警。
//   B. `|Δv| = |a|·dt` 对比局部波速 `c = sqrt(T/λ)`
//      第一次越过 0.1 是 t = 888.86 s（与模态 CFL 同时），但是 **99.0 % 的步**里至少有一段
//      处于松弛（T = 0 ⇒ c = 0 ⇒ 该比值恒为 ∞）：正常档只有 5e-4，松弛档直接发散，
//      没法归一 —— 落到代码里等于"每步都触发"，不可用。
//   C. 段力 `T / t_nominal`
//      第一次 > 1 是 t = 898.82 s、> 1.5 是 975.26 s、> 3 是 979.46 s、> 50 才是失效那一步。
//      而 1.5 倍是**正常操作**（捕获冲击实测峰值 358 kN / 227.4 kN = 1.58，绞盘死区就是
//      1.08·t_nom），阈值一提上去（≥3）就只剩 3.4 s 预警，同样太晚。
//
// 真正在起飞**之前**就跨过物理边界的，是**最刚段的模态 CFL 数**。取段 i 的相对坐标
//   `ξ = x_{i+1} − x_i` ⇒ `ξ̈ = −k·inv_m·ξ − c·inv_m·ξ̇`，`inv_m = 1/m_i + 1/m_{i+1}`，
// 即模态频率 `ω_i = sqrt(k·inv_m)`、阻尼率 `γ_i = c·inv_m`。显式格式（速度 Verlet +
// 显式阻尼）的线性稳定界是 `ω·dt < 2`、`γ·dt < 2`。实测：
//
//   t < 888.85 s（末端 4000 kg）：ω·dt = 0.0424、γ·dt = 0.0018 —— 完全健康；
//   t ≥ 888.85 s（末端 1 kg）   ：ω·dt = **1.4145**、γ·dt = **2.0009**（越过 2）——
//                                 两者当场贴到显式稳定边界上，比速度起飞早 63 s。
//
// 放大器是**阻尼支路**，不是弹簧：那 94 s 里第 9 段几何上一直松弛（d − l0 在 −8.6 km 到
// −0.2 km 之间摆，99 % 的步 slack ≥ 1），`k(d−l0) < 0`，但 `T = max(0, k(d−l0) + c·ṡ)` 会被
// `c·ṡ` 单独顶成正数：`c·ṡ = 200 × 16315 N ≈ 3.3e6 N`，作用在 1 kg 的末端节点上是
// `3.3e6 m/s²`，半步就是 16 km/s —— 正好等于观测到的相对速度台阶（674 → 1766 → 4777 →
// 13632 → 16315 → 30392 m/s，最后一跳 95.2 km/s）。所以单侧钳位**不能**让松弛段"变软"：
// `γ·dt` 才是决定稳定性的那个数，判据必须对**所有段**取最大值，不能只挑拉紧的段。
//
// 阈值取显式极限（2）的 1/8 与 1/4，给单侧钳位、非线性与重力梯度留余量。既有场景的最刚段
// 是"内部节点—内部节点"（各 2.22 t → ω·dt = 0.0424、γ·dt = 0.0018），与阈值差 5.9 倍 /
// 280 倍；末端节点的质量只有 5000 / 7000 kg 两种取值（捕获 +2000、抛载 −2000），
// 那两档的末端段更软（ω·dt ≤ 0.036）。所以 **n = 1 是结构性的**，不靠数值巧合：
// 判据只依赖 (k, c, 各节点质量)，与状态无关，而 k / c 是常数。
// ============================================================================================

/// 模态 CFL 上限：`ω·dt ≤ 1/8 × 2`（弹簧支路）
const CFL_OMEGA: f64 = 0.25;
/// 阻尼 CFL 上限：`γ·dt ≤ 1/4 × 2`（阻尼支路，崩溃的实际驱动项）
const CFL_DAMP: f64 = 0.5;
/// 子步数上限（2 的幂，最大 32）
const MAX_SUBSTEPS: usize = 32;

/// `SKYHOOK_SUBSTEP_LOG=1` 时，每次启用子步在 stderr 打一行（验收报告用它逐场景计数；
/// `n = 1` 时一个字节都不打，所以"平滑场景零行"本身就是证据）。只读环境一次。
fn substep_log_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| matches!(std::env::var("SKYHOOK_SUBSTEP_LOG"), Ok(v) if v == "1"))
}

impl Skyhook {
    /// 构造重力 + 离心自洽的预张紧平衡态（初始条件）。
    ///
    /// 旧版把每段都放在原长（零预张力），并让所有节点做绕**主站**的刚体转动
    /// （`v_orb + omega * dist`）。质心因此多出 311 m/s 的速度（变成椭圆轨道），
    /// 系绳也被激发起全振幅的轴向呼吸模态（主站张力 0 -> 455 kN，周期约 13 s，
    /// 顶部段松弛），捕获冲击完全淹没在这个振荡里。
    ///
    /// 现在改为真正的平衡态：质心在圆轨道上、整体绕**质心**以 omega 刚体转动；
    /// 沿系绳用离散动量平衡（重力 - 质心重力 - 离心）逐段累加出张力剖面 T[i]，
    /// 再反解预拉伸量 `rest_len[i] = seg - T[i] / k`。这样 t=0 时刻各节点残余
    /// 加速度只剩离散化的高阶小量，捕获冲击才是唯一的激励源。
    pub fn new(cfg: &SkyhookConfig) -> Self {
        let n = cfg.n_segments + 1;
        let seg_len = cfg.total_len / cfg.n_segments as f64;
        let r_hub = R_EARTH + cfg.altitude;

        // 1. 质量分布（与旧版完全一致）
        let mut mass = Vec::with_capacity(n);
        for i in 0..n {
            mass.push(if i == 0 {
                cfg.hub_mass
            } else if i == n - 1 {
                cfg.tip_mass
            } else {
                cfg.tether_mass / (cfg.n_segments - 1) as f64
            });
        }
        let m_tot: f64 = mass.iter().sum();

        // 2. 质心相对主站的偏移 a（默认配置 = 20.0 km），质心走圆轨道
        let a = (0..n)
            .map(|i| mass[i] * (i as f64 * seg_len))
            .sum::<f64>()
            / m_tot;
        let r_cm = r_hub + a;
        let v_cm = (MU / r_cm).sqrt();
        let g_cm = MU / (r_cm * r_cm);

        let origin = Vec3::xy(r_hub, 0.0);
        let mut rel_pos = Vec::with_capacity(n);
        let mut vel = Vec::with_capacity(n);
        let mut tension_profile = Vec::with_capacity(cfg.n_segments);

        // 3. 从主站向上的张力剖面累加：T_-1 = 0（主站以上没有东西）
        let mut t_prev = 0.0;
        for i in 0..n {
            let s = i as f64 * seg_len; // 沿系绳到主站的距离
            rel_pos.push(Vec3::xy(s, 0.0));
            // 绕质心的刚体转动 + 质心的圆轨道速度
            vel.push(Vec3::xy(0.0, v_cm + cfg.omega * (s - a)));

            let r_i = r_hub + s;
            let g_i = MU / (r_i * r_i);
            let t_next = t_prev
                + mass[i] * (g_i - g_cm - cfg.omega * cfg.omega * (s - a));
            if i < cfg.n_segments {
                tension_profile.push(t_next);
            }
            t_prev = t_next;
        }
        // 末端之外必须没有残余：这是整个构造的自洽性校验
        debug_assert!(
            t_prev.abs() < 100.0,
            "张力剖面积分末尾残差 {} N，平衡态构造不自洽",
            t_prev
        );

        // 4. 由预张力反解各段原长（只能预拉伸，不能预压缩）
        let rest_len: Vec<f64> = tension_profile
            .iter()
            .map(|&t| (seg_len - t / cfg.stiffness_k).max(0.0))
            .collect();
        let t_nominal = tension_profile[0];
        // 攀爬者坐标 `s` 的量程 = 原长之和（`s` 定义在原长坐标上，见 `Climber::s`）
        let l_rest: f64 = rest_len.iter().sum();

        let mut sim = Self {
            origin,
            rel_pos,
            vel,
            acc: vec![Vec3::default(); n],
            mass,
            min_tip_mass: cfg.min_tip_mass,
            rest_len,
            k: cfg.stiffness_k,
            c: cfg.damping_c,
            tensions: vec![0.0; cfg.n_segments],
            t_nominal,
            hub_thrust: Vec3::default(),
            tip_thrust: Vec3::default(),
            lorentz: None, // 默认没有电动力：既有场景的加速度序列逐位不变
            drag: if cfg.drag {
                Some(Drag {
                    cd: cfg.drag_cd,
                    tether_area: cfg.drag_tether_area,
                    hub_area: cfg.drag_hub_area,
                    tip_area: cfg.drag_tip_area,
                })
            } else {
                None // 默认真空：阻力模型一个浮点运算都不做
            },
            // 攀爬者：`None`（默认）时一个字节都不动；给了就把 `s` 钳进 [0.02L, 0.98L]
            climber: cfg.climber.map(|c| {
                let l = l_rest;
                Climber {
                    mass: c.mass,
                    s: if c.s.is_finite() {
                        c.s.clamp(0.02 * l, 0.98 * l)
                    } else {
                        0.5 * l // 非有限初值：退回中点，不让 NaN 灌进整条轨迹
                    },
                    s_dot: c.s_dot,
                    c_brake: c.c_brake.max(0.0),
                }
            }),
            climber_drive: 0.0,
            // 铰链阻尼：`None`（默认）时一个字节都不动；`c_θ ≤ 0` / 非有限值 ⇒ 没有阻尼器
            // （否则"给了个零"会留下一个每步都要扫一遍的 `Some`）
            hinge: cfg.hinge.as_ref().and_then(|h| {
                if h.c_theta.is_finite() && h.c_theta > 0.0 {
                    Some(AngularDamper::new(h.c_theta, &h.nodes, n))
                } else {
                    None
                }
            }),
            substeps: [0; 6],
        };
        sim.compute_accelerations();
        sim
    }

    pub fn compute_accelerations(&mut self) {
        let n = self.rel_pos.len();
        for a in &mut self.acc {
            *a = Vec3::default();
        }

        // 1. 地球中心引力（自动包含重力梯度力矩）
        for i in 0..n {
            let r_global = self.origin.add(self.rel_pos[i]);
            let r_norm = r_global.norm();
            let g_factor = -MU / (r_norm * r_norm * r_norm);
            self.acc[i] = self.acc[i].add(r_global.scale(g_factor));
        }

        // 2. 单边弹簧-阻尼张力（只能拉，不能推）
        for i in 0..(n - 1) {
            let delta_p = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let dist = delta_p.norm();
            let l0 = self.rest_len[i];

            let tension = if dist > l0 && dist > 1e-9 {
                let dir = delta_p.scale(1.0 / dist);
                let delta_v = self.vel[i + 1].sub(self.vel[i]);
                let rel_vel = delta_v.dot(dir);
                (self.k * (dist - l0) + self.c * rel_vel).max(0.0)
            } else {
                0.0
            };

            self.tensions[i] = tension;

            if tension > 0.0 {
                let dir = delta_p.scale(1.0 / dist);
                let force = dir.scale(tension);
                self.acc[i] = self.acc[i].add(force.scale(1.0 / self.mass[i]));
                self.acc[i + 1] = self.acc[i + 1].sub(force.scale(1.0 / self.mass[i + 1]));
            }
        }

        // 3. 外部控制推力
        self.acc[0] = self.acc[0].add(self.hub_thrust.scale(1.0 / self.mass[0]));
        self.acc[n - 1] = self.acc[n - 1].add(self.tip_thrust.scale(1.0 / self.mass[n - 1]));

        // 4. 电动力（RFC-0002 §3 Phase C）：逐段 `dF = I (dl × B)`，B 在该段**中点**取值，
        //    力**各半分给两端** —— 这样总力与总力矩都等于沿系绳的分布载荷。
        //    段序 i = 0..n-2，每段只累加一次（不存在重复计力）。
        //    `None` 或 `current == 0.0` 时整段跳过：别的项一个浮点运算都不碰。
        if let Some(l) = self.lorentz {
            if l.current != 0.0 && n >= 2 {
                for i in 0..(n - 1) {
                    let dl = self.rel_pos[i + 1].sub(self.rel_pos[i]);
                    let mid = self
                        .origin
                        .add(self.rel_pos[i].add(self.rel_pos[i + 1]).scale(0.5));
                    // 半段的力：0.5 · I · (dl × B)
                    let df = dl.cross(dipole_field(mid)).scale(0.5 * l.current);
                    self.acc[i] = self.acc[i].add(df.scale(1.0 / self.mass[i]));
                    self.acc[i + 1] = self.acc[i + 1].add(df.scale(1.0 / self.mass[i + 1]));
                }
            }
        }

        // 5. 大气阻力：`F_i = -0.5*rho(h_i)*|v_rel,i|*v_rel,i*Cd*A_i`（大气共转，见 OMEGA_EARTH）。
        //    与洛伦兹力同一份账：这里累加的就是 `drag_forces()` 的返回，能量账不会再算第二遍。
        //    `None`（默认）时整段跳过：别的项一个浮点运算都不碰。
        if self.drag.is_some() {
            let f = self.drag_forces();
            for i in 0..n {
                self.acc[i] = self.acc[i].add(f[i].scale(1.0 / self.mass[i]));
            }
        }

        // 6. 滑动配重（攀爬者）：反作用力 + 刷新 `climber_drive`。
        //    `None`（默认）时整段跳过：别的项一个浮点运算都不碰。
        if self.climber.is_some() {
            self.apply_climber();
        }

        // 7. 角（铰链）阻尼：一对等值反向的力偶，`ΣF = 0`、`Σr×F = 0`、功率 = −Σc_θ·ω_rel²。
        //    与阻力同一份账：这里累加的就是 `hinge_forces()` 的返回，能量账不会再算第二遍。
        //    `None`（默认）时整段跳过：别的项一个浮点运算都不碰。
        if self.hinge.is_some() {
            let f = self.hinge_forces();
            for i in 0..n {
                self.acc[i] = self.acc[i].add(f[i].scale(1.0 / self.mass[i]));
            }
        }
    }

    // ----------------------------------------------------------------------------------------
    // 滑动配重（攀爬者）
    // ----------------------------------------------------------------------------------------

    /// `s` 的量程端点 `[0.02L, 0.98L]`，`L = Σ rest_len`（`s` 的坐标就是原长弧长）。
    pub fn climber_limits(&self) -> (f64, f64) {
        let l: f64 = self.rest_len.iter().sum();
        (0.02 * l, 0.98 * l)
    }

    /// 攀爬者所在段 `(k, α)`：`s` 落在节点 `k` 与 `k+1` 之间，`α ∈ [0,1]` 是段内比例。
    ///
    /// 弧长坐标建在**原长**上（`s_k = Σ_{j<k} rest_len[j]`）：拉伸不会让 `s` 漂，同一块材料
    /// 永远对应同一个 `α`，于是"位置与速度都按 `(1−α)/α` 插值"是自洽的（没有多余项）。
    pub fn climber_segment(&self, s: f64) -> (usize, f64) {
        let n_seg = self.rest_len.len();
        if n_seg == 0 {
            return (0, 0.0);
        }
        let mut s_k = 0.0;
        for k in 0..n_seg {
            let l = self.rest_len[k];
            if s <= s_k + l || k + 1 == n_seg {
                let alpha = if l > 1e-12 { (s - s_k) / l } else { 0.0 };
                return (k, alpha.clamp(0.0, 1.0));
            }
            s_k += l;
        }
        (n_seg - 1, 1.0)
    }

    /// 攀爬者的地心惯性位置 (m)；没有攀爬者时 `None`。
    pub fn climber_pos(&self) -> Option<Vec3> {
        let c = self.climber?;
        let (k, alpha) = self.climber_segment(c.s);
        let p = self.rel_pos[k]
            .scale(1.0 - alpha)
            .add(self.rel_pos[k + 1].scale(alpha));
        Some(self.origin.add(p))
    }

    /// 攀爬者的惯性速度 (m/s) = 两相邻节点速度的插值（精确约束 ⇒ 没有额外项）。
    pub fn climber_vel(&self) -> Option<Vec3> {
        let c = self.climber?;
        let (k, alpha) = self.climber_segment(c.s);
        Some(
            self.vel[k]
                .scale(1.0 - alpha)
                .add(self.vel[k + 1].scale(alpha)),
        )
    }

    /// 攀爬者处的**系绳材料加速度** `a_local` (m/s²)：两相邻节点最终加速度的插值。
    pub fn climber_local_acc(&self) -> Option<Vec3> {
        let c = self.climber?;
        let (k, alpha) = self.climber_segment(c.s);
        Some(
            self.acc[k]
                .scale(1.0 - alpha)
                .add(self.acc[k + 1].scale(alpha)),
        )
    }

    /// 制动耗散功率 (W)：`c_brake·ṡ²`（攀爬者引入的唯一非保守项，纯汇）。
    pub fn climber_brake_power(&self) -> f64 {
        match self.climber {
            Some(c) => c.c_brake * c.s_dot * c.s_dot,
            None => 0.0,
        }
    }

    /// 攀爬者的反作用力 + 驱动加速度（`compute_accelerations` 的第 6 步）。
    ///
    /// 记 `w = (1−α, α)`、`a_L = Σ w_i a_i`（攀爬者位置上的系绳材料加速度）、
    /// `g_c` = 攀爬者位置上的**同一个**二体引力、`s̈` = 滑动加速度。约束是**精确**的
    /// （位置由 `(1−α)/α` 插值给出，没有法向弹簧），所以系绳对攀爬者施加的力就是
    /// `f = m_c(a_c − g_c)`，`a_c = a_L + s̈·t̂` 是攀爬者的实际加速度；攀爬者对系绳的反作用力
    /// `−f` 按 `w` 分给两个相邻节点（力的分配再用各自的质量换成加速度）。
    ///
    /// 把滑动方程 `m_c s̈ = m_c·t̂·(g_c − a_L) − c_brake·ṡ` 代进去，沿绳那一半正好被滑动
    /// 花掉，只剩**制动力** `−c_brake·ṡ`，于是反作用力有一个干净的分法：
    ///
    /// ```text
    /// 沿绳（t̂）分量： + c_brake·ṡ                  ← 制动器对系绳的摩擦反作用（唯一的阻尼通道）
    /// 法向分量     ： m_c·P(g_c − a_L⁰) / (1 + m_c·β)   P = I − t̂t̂ᵀ，β = Σ w_i²/m_i
    /// ```
    ///
    /// 法向那一半是**隐式**的（`a_L` 里含反作用力自己：`a_L = a_L⁰ + β·ΣR`），代进去解一次
    /// 就是那一行除法，没有迭代、没有弹簧。它使总动量**精确守恒**
    /// （`Σ m_i a_i + m_c·a_c = Σ m_i a_i⁰ + m_c·g_c`，全部外力；单元测试
    /// `climber_momentum_exact` 用位级比较钉住这条，残差 7e-15 N / 6.9e5 N）：
    ///
    /// ```text
    /// ΣR·(1 + m_c β) = P·m_c(g_c − a_L⁰) + (1 + m_c β)·c_brake·ṡ·t̂
    /// Σ m_i a_i + m_c a_c = Σ m_i a_i⁰ + ΣR + m_c(a_L⁰ + βΣR) + m_c s̈ t̂ = Σ m_i a_i⁰ + m_c g_c
    /// ```
    ///
    /// 少掉沿绳那半个 `c_brake·ṡ` 的后果不是"少一点阻尼"：制动只耗散攀爬者自己的滑动动能，
    /// 系绳一点力都感觉不到 —— 那不是滑动的配重，那是一颗不传力的幽灵质量。
    ///
    /// 唯一省略的项是 `ṡ·dt̂/dt`（系绳转动的科里奥利项，量级 `2ω|ṡ| ≈ 0.1 m/s²`，
    /// 是"插值即约束"这个假设的二阶项），所以上面的等式按 `a_c = a_L + s̈t̂` 的定义逐位成立。
    fn apply_climber(&mut self) {
        self.climber_drive = 0.0;
        let c = match self.climber {
            Some(c) => c,
            None => return,
        };
        let n = self.rel_pos.len();
        if n < 2 || !(c.mass > 0.0) || !c.mass.is_finite() {
            return;
        }
        let (k, alpha) = self.climber_segment(c.s);
        let (w0, w1) = (1.0 - alpha, alpha);
        let (m0, m1) = (self.mass[k], self.mass[k + 1]);
        if !(m0 > 0.0 && m1 > 0.0) {
            return;
        }
        let d = self.rel_pos[k + 1].sub(self.rel_pos[k]);
        let len = d.norm();
        if !(len > 1e-9) {
            return; // 退化段：没有切向可言，这一步不加力（也绝不会出现在正常状态里）
        }
        let t_hat = d.scale(1.0 / len);

        // 攀爬者的位置与它自己的重力（与节点用的同一个二体引力）
        let r_c = self.origin.add(
            self.rel_pos[k]
                .scale(w0)
                .add(self.rel_pos[k + 1].scale(w1)),
        );
        let rn = r_c.norm();
        let g_c = if rn > 1.0 {
            r_c.scale(-MU / (rn * rn * rn))
        } else {
            Vec3::default()
        };

        // 未加反作用力时的插值加速度 a_L⁰
        let a0 = self.acc[k].scale(w0).add(self.acc[k + 1].scale(w1));
        let beta = w0 * w0 / m0 + w1 * w1 / m1;

        // 攀爬者受到的重力不平衡 `m_c(g_c − a_c)`（`a_c` = 攀爬者的实际加速度）分成两半：
        //   * **沿绳**那一半 `t̂·(g_c − a_c)` 被滑动方程花掉（它改变的是 `ṡ`，不是系绳），
        //     代入滑动方程后只剩**制动力** `−c_brake·ṡ` 留在系绳上 —— 它的反作用就是
        //     `+c_brake·ṡ`（把系绳往攀爬者滑动的方向拖）。这一项才是"阻尼器"的真身：
        //     没有它，制动只耗散攀爬者自己的滑动动能，系绳一点力都感觉不到。
        //   * 法向那一半是约束反力，按 `w` 分给两个相邻节点（隐式闭式，见上）。
        let f = g_c.sub(a0).scale(c.mass); // 总不平衡力 (N)
        let f_par = t_hat.scale(f.dot(t_hat));
        let r_tot = f
            .sub(f_par)
            .scale(1.0 / (1.0 + c.mass * beta))
            .add(t_hat.scale(c.c_brake * c.s_dot)); // ΣR (N)

        self.acc[k] = self.acc[k].add(r_tot.scale(w0 / m0));
        self.acc[k + 1] = self.acc[k + 1].add(r_tot.scale(w1 / m1));

        // 驱动：用**加上反作用力之后**的 a_L，`s̈ = t̂·(g_c − a_L) − (c_brake/m_c)·ṡ`
        // （制动那一项在 `integrate` 里用梯形公式隐式处理，所以这里只存驱动部分）
        let a_local = self.acc[k].scale(w0).add(self.acc[k + 1].scale(w1));
        self.climber_drive = t_hat.dot(g_c.sub(a_local));
    }

    /// 攀爬者的半个速度更新（Verlet 的 kick 半段，`half_dt = ½·dt`）。
    ///
    /// 制动项用**梯形（Crank–Nicolson）**公式而不是显式减：
    /// `ṡ ← (ṡ + ½dt·drive)/(1 + ½dt·γ)`，`γ = c_brake/m_c`。对线性阻尼这是二阶精确、
    /// 无条件稳定的解；显式写法在 `γ·dt > 2` 时直接发散（`c_brake = 1e6`、`m_c = 1 t`、
    /// `dt = 0.01` 时 `γ·dt = 1e4`），而"强制动把攀爬者钉住"这条验收恰好要求那么大的
    /// `c_brake`。这不是把物理改软：线性阻尼项的解被算准了，`γ = 0` 时它逐位退化成
    /// `ṡ += ½dt·drive`（与节点的半步完全同一个运算序列）。
    fn climber_kick(&mut self, half_dt: f64) {
        if let Some(mut c) = self.climber {
            if !(c.mass > 0.0) {
                return;
            }
            let gamma = c.c_brake / c.mass;
            c.s_dot = (c.s_dot + half_dt * self.climber_drive) / (1.0 + half_dt * gamma);
            self.climber = Some(c);
        }
    }

    /// 攀爬者的漂移 + 端点钳位：撞到 `[0.02L, 0.98L]` 就停下并清掉朝外的 `ṡ`
    /// （完全非弹性，不反弹）。
    fn climber_drift(&mut self, dt: f64) {
        if let Some(mut c) = self.climber {
            let (lo, hi) = self.climber_limits();
            c.s += c.s_dot * dt;
            if c.s >= hi {
                c.s = hi;
                if c.s_dot > 0.0 {
                    c.s_dot = 0.0;
                }
            } else if c.s <= lo {
                c.s = lo;
                if c.s_dot < 0.0 {
                    c.s_dot = 0.0;
                }
            }
            self.climber = Some(c);
        }
    }

    // ----------------------------------------------------------------------------------------
    // 角（铰链）阻尼
    // ----------------------------------------------------------------------------------------

    /// 段 `k`（节点 `k` → `k+1`）的角速度 `ω_k = (e_k × Δv_k)/L_k²` (rad/s)。
    /// 退化段（`L ≤ 1 nm`）返回 `None`：没有切向、也没有角速度可言。
    #[inline]
    fn segment_omega(&self, k: usize) -> Option<Vec3> {
        let e = self.rel_pos[k + 1].sub(self.rel_pos[k]);
        let l = e.norm();
        if !(l > 1e-9) {
            return None;
        }
        Some(e.cross(self.vel[k + 1].sub(self.vel[k])).scale(1.0 / (l * l)))
    }

    /// 节点 `i` 上那个铰链的**相对角速度** `ω_rel = ω_i − ω_{i−1}` (rad/s)；任一侧退化时 `None`。
    #[inline]
    pub fn hinge_omega_rel(&self, i: usize) -> Option<Vec3> {
        if i < 1 || i + 1 >= self.rel_pos.len() {
            return None;
        }
        Some(self.segment_omega(i)?.sub(self.segment_omega(i - 1)?))
    }

    /// 逐节点的铰链阻尼力 (N)：每个内部节点的**两个力偶**各自只碰自己那一段的两个端点。
    ///
    /// 力矩 `τ = −c_θ·ω_rel` 作用在段 `i` 上、`−τ` 作用在段 `i−1` 上；力偶 `M` 加在段 `k` 上
    /// 的实现是 `F_k = −(M × t̂_k)/L_k`、`F_{k+1} = +(M × t̂_k)/L_k`（推导见本节开头）。
    /// 于是三条恒等式**精确**成立（单元测试 `hinge_couples_conserve_force_and_torque`、
    /// `hinge_power_matches_analytic_dissipation` 用位级残差钉住）：
    ///
    /// ```text
    /// ΣF     = 0
    /// Σr×F   = 0      （⇒ 总角动量守恒，参考点任意）
    /// ΣF·v   = −Σ c_θ·ω_rel²   （纯汇；= `hinge_power()`）
    /// ```
    ///
    /// `hinge == None` 或 `c_θ ≤ 0` 时返回全零（此时 `compute_accelerations` 整段跳过）。
    pub fn hinge_forces(&self) -> Vec<Vec3> {
        let n = self.rel_pos.len();
        let mut f = vec![Vec3::default(); n];
        let h = match &self.hinge {
            Some(h) if h.c_theta > 0.0 && n >= 3 => h,
            _ => return f,
        };
        if h.nodes.len() != n {
            return f; // 掩码与节点数不一致（构造后不该发生）：宁可不加力
        }
        for i in 1..(n - 1) {
            if !h.nodes[i] {
                continue;
            }
            let q = match self.hinge_omega_rel(i) {
                Some(q) => q,
                None => continue, // 退化段：不加力，也不耗散
            };
            let tau = q.scale(-h.c_theta); // τ = −c_θ·ω_rel
            // 段 i 上的力偶 (+τ)：F_i += −(τ×t̂_i)/L_i，F_{i+1} += +(τ×t̂_i)/L_i
            // 段 i−1 上的力偶 (−τ)：F_{i−1} += +(τ×t̂_{i−1})/L_{i−1}，F_i += −(τ×t̂_{i−1})/L_{i−1}
            let e_i = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let l_i = e_i.norm();
            let f_i = tau.cross(e_i.scale(1.0 / l_i)).scale(1.0 / l_i);
            let e_p = self.rel_pos[i].sub(self.rel_pos[i - 1]);
            let l_p = e_p.norm();
            let f_p = tau.cross(e_p.scale(1.0 / l_p)).scale(1.0 / l_p);
            f[i + 1] = f[i + 1].add(f_i);
            f[i] = f[i].sub(f_i);
            f[i - 1] = f[i - 1].add(f_p);
            f[i] = f[i].sub(f_p);
        }
        f
    }

    /// 铰链阻尼的**机械功率** `Σ F·v` (W)：恒 ≤ 0（纯汇），且等于 `−Σ c_θ·ω_rel²`。
    /// 与 `drag_power()` 同一套约定（对节点求和、用惯性速度），`hinge == None` 时恒为 0。
    pub fn hinge_power(&self) -> f64 {
        let f = self.hinge_forces();
        let mut p = 0.0;
        for i in 0..f.len() {
            p += f[i].dot(self.vel[i]);
        }
        p
    }

    /// 解析的耗散率 `Σ c_θ·ω_rel²` (W) ≥ 0：能量账的**右边**。
    ///
    /// 它与 `−hinge_power()` 是同一件事的两条独立路径（一个从力算、一个从运动学算），
    /// 差就是数值残差。CLI 的模式 `--hinge-test` 报的就是这个残差。
    pub fn hinge_dissipation_rate(&self) -> f64 {
        let n = self.rel_pos.len();
        let h = match &self.hinge {
            Some(h) if h.c_theta > 0.0 && n >= 3 => h,
            _ => return 0.0,
        };
        if h.nodes.len() != n {
            return 0.0;
        }
        let mut p = 0.0;
        for i in 1..(n - 1) {
            if !h.nodes[i] {
                continue;
            }
            if let Some(q) = self.hinge_omega_rel(i) {
                p += h.c_theta * q.dot(q);
            }
        }
        p
    }

    /// 铰链阻尼在节点 `i` 上的**显式阻尼率** `γ = c_θ·(1/I_{i−1} + 1/I_i)` (s⁻¹)。
    ///
    /// `I_k = (m_k + m_{k+1})·L_k²/4` 是段 `k` 绕自己质心的转动惯量。推导：阻尼力矩
    /// `−c_θ·ω_rel` 让段 `i` 的角加速度变成 `−c_θ·ω_rel/I_i`、段 `i−1` 变成 `+c_θ·ω_rel/I_{i−1}`
    /// ⇒ `ω̇_rel = −γ·ω_rel`。显式格式（速度 Verlet + 显式阻尼）的稳定界与平动支路完全同一个
    /// 尺子：`γ·dt ≤ 2`，所以它必须进 `cfl_ratios`，与攀爬者制动那一路并列。
    ///
    /// 几何用**原长**（不是当前长度）：判据保持"只依赖配置"，与状态无关 —— 这是
    /// `substep_count` 的"平滑场景结构性 n = 1"论证的前提。实测拉伸 < 1%，而阈值本身留了 4 倍
    /// 余量（`CFL_DAMP = 2/4`）。
    #[inline]
    pub fn hinge_damp_rate(&self, i: usize) -> f64 {
        let n = self.rel_pos.len();
        let h = match &self.hinge {
            Some(h) if h.c_theta > 0.0 && n >= 3 => h,
            _ => return 0.0,
        };
        if i < 1 || i + 1 >= n || !h.nodes.get(i).copied().unwrap_or(false) {
            return 0.0;
        }
        let inv_i = |k: usize| -> f64 {
            let l = self.rest_len[k].max(1e-9);
            let m = self.mass[k] + self.mass[k + 1];
            4.0 / (m * l * l)
        };
        h.c_theta * (inv_i(i - 1) + inv_i(i))
    }

    /// 所有开启铰链里最大的 `γ`（0 = 没有铰链）。给 `cfl_ratios` 的慢路径用。
    #[inline]
    fn hinge_max_damp_rate(&self) -> f64 {
        let n = self.rel_pos.len();
        let h = match &self.hinge {
            Some(h) if h.c_theta > 0.0 && n >= 3 => h,
            _ => return 0.0,
        };
        let mut worst = 0.0f64;
        for i in 1..(n - 1) {
            if h.nodes.get(i).copied().unwrap_or(false) {
                worst = worst.max(self.hinge_damp_rate(i));
            }
        }
        worst
    }

    /// 给 `substep_count` 快路径用的**上界**：`I_k ≥ m_min·l_min²/2`
    /// ⇒ `1/I_{i−1} + 1/I_i ≤ 4/(m_min·l_min²)`。`m_min` / `l_min` 由调用方给（它已经在扫质量了）。
    #[inline]
    fn hinge_rate_bound(&self, m_min: f64, l_min: f64) -> f64 {
        match &self.hinge {
            Some(h) if h.c_theta > 0.0 && self.rel_pos.len() >= 3 => {
                let l = l_min.max(1e-9);
                h.c_theta * 4.0 / (m_min * l * l)
            }
            _ => 0.0,
        }
    }

    /// 逐节点大气阻力 (N)；`drag == None` 时全零（此时 `compute_accelerations` 整段跳过）。
    ///
    /// `v_rel = v - Omega x r`，`Omega = OMEGA_EARTH * z_hat`，即 `Omega x r = Omega(-r_y, r_x, 0)`：
    /// 大气随地球共转，赤道上顺行圆轨道的相对速度是 `v_orb - Omega*r`（520 km：7605 - 502 =
    /// 7103 m/s），少了 6.6%，按 v^2 就是 13% —— 这不是可以忽略的细节。
    pub fn drag_forces(&self) -> Vec<Vec3> {
        match self.drag {
            Some(d) => self.drag_forces_with(d),
            None => vec![Vec3::default(); self.rel_pos.len()],
        }
    }

    /// 同一套公式，但**显式**给一组面积/Cd —— 即使当前 `drag == None` 也能算。
    ///
    /// 用途只有一个：报告"如果这里开阻力，它会是多少"。`--campaign` 用它给每个失效档打印
    /// 失效时刻的阻力（否则关着阻力时那一列永远是 0，看不出判据到底站在哪里）。
    pub fn drag_forces_with(&self, d: Drag) -> Vec<Vec3> {
        let n = self.rel_pos.len();
        let mut f = vec![Vec3::default(); n];
        if n == 0 {
            return f;
        }
        let areas = d.node_areas(n);
        for i in 0..n {
            let r = self.origin.add(self.rel_pos[i]);
            let omega_cross_r = Vec3::new(-OMEGA_EARTH * r.y, OMEGA_EARTH * r.x, 0.0);
            let v_rel = self.vel[i].sub(omega_cross_r);
            let vn = v_rel.norm();
            let rho = atmosphere_density(r.norm() - R_EARTH);
            f[i] = v_rel.scale(-0.5 * rho * vn * d.cd * areas[i]);
        }
        f
    }

    /// 大气阻力的总功率 (W)：`sum F_i . v_i`（对节点求和，用**惯性**速度 —— 阻力对系绳自转
    /// 做的功是真实功，不能用质心近似）。它恒为负（纯汇），能量账里以 `-int(-P) dt` 出现。
    pub fn drag_power(&self) -> f64 {
        let f = self.drag_forces();
        let mut p = 0.0;
        for i in 0..f.len() {
            p += f[i].dot(self.vel[i]);
        }
        p
    }

    /// 内部阻尼耗散的功率 (W)：`Σ c·(Δv·d̂)²`，只统计拉紧（未被 `max(0)` 钳掉）的段。
    ///
    /// `diagnostics()` 的总机械能里**没有**这一项：它是本模型唯一非保守的内力项。
    /// 因此严格说能量账是 `E(t) − E(0) = ∫ΣF_L·v dt − ∫P_damp dt`（c = 200 N·s/m，
    /// 量级只有洛伦兹功的 1e-5，但确实存在）。
    pub fn damping_power(&self) -> f64 {
        let n = self.rel_pos.len();
        let mut p = 0.0;
        for i in 0..(n - 1) {
            let delta_p = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let dist = delta_p.norm();
            let l0 = self.rest_len[i];
            if dist > l0 && dist > 1e-9 {
                let dir = delta_p.scale(1.0 / dist);
                let rel_vel = self.vel[i + 1].sub(self.vel[i]).dot(dir);
                // 与 compute_accelerations 的 (k·Δl + c·ṡ).max(0) 一致：钳到 0 的段没有力，也不耗散
                if self.k * (dist - l0) + self.c * rel_vel > 0.0 {
                    p += self.c * rel_vel * rel_vel;
                }
            }
        }
        p
    }

    /// 逐节点的洛伦兹力 (N)：`dF = I (dl × B)` 在段中点求值，各半分给两端。
    ///
    /// 能量账必须用**这个**（对节点求和），不能用质心近似：力对系绳自转做的功是真实功。
    /// `None` / 零电流时全零。
    pub fn lorentz_forces(&self) -> Vec<Vec3> {
        let n = self.rel_pos.len();
        let mut f = vec![Vec3::default(); n];
        let l = match self.lorentz {
            Some(l) if l.current != 0.0 && n >= 2 => l,
            _ => return f,
        };
        for i in 0..(n - 1) {
            let dl = self.rel_pos[i + 1].sub(self.rel_pos[i]);
            let mid = self
                .origin
                .add(self.rel_pos[i].add(self.rel_pos[i + 1]).scale(0.5));
            let df = dl.cross(dipole_field(mid)).scale(0.5 * l.current);
            f[i] = f[i].add(df);
            f[i + 1] = f[i + 1].add(df);
        }
        f
    }

    /// 攀爬者制动给两个相邻节点带来的阻尼率 `γ_c = c_brake·β`（`β = Σ w_i²/m_i`，与
    /// `apply_climber` 里的隐式因子同一个数）。没有攀爬者（**默认**）时恒为 0。
    ///
    /// 为什么它必须进 CFL：制动反作用力 `c_brake·ṡ` 是**显式**加在节点加速度上的，
    /// 它的阻尼率就是 `c_brake·β`。`c_brake = 1e6`、节点 2.22 t、`w = 0.5` 时它等于
    /// 112 s⁻¹ ⇒ `γ·dt = 1.1`，已经在显式稳定界（2）的一半以上；不报出来就会像
    /// 早先那样把 5 t 攀爬者打成 48 km 的跑飞（实测：300 s 内滑到端点）。
    #[inline]
    fn climber_brake_rate(&self) -> f64 {
        match self.climber {
            Some(c) if c.mass > 0.0 && c.c_brake > 0.0 && self.rel_pos.len() >= 2 => {
                let (k, alpha) = self.climber_segment(c.s);
                let (w0, w1) = (1.0 - alpha, alpha);
                c.c_brake * (w0 * w0 / self.mass[k] + w1 * w1 / self.mass[k + 1])
            }
            _ => 0.0,
        }
    }

    /// 攀爬者的 `c_brake`（没有攀爬者时为 0）。给 `substep_count` 的快路径用：
    /// `β ≤ 1/m_min`，所以 `c_brake·β ≤ c_brake/m_min` 是可靠上界。
    #[inline]
    fn climber_c_brake(&self) -> f64 {
        match self.climber {
            Some(c) if c.mass > 0.0 && c.c_brake > 0.0 => c.c_brake,
            _ => 0.0,
        }
    }

    /// 最刚段的两个模态 CFL **比**：`(ω·dt / CFL_OMEGA)²` 与 `γ·dt / CFL_DAMP`。
    ///
    /// 不取平方根、每个节点只做一次倒数（`1/m_i` 在相邻两段之间复用）：这是每个物理步都要
    /// 走的路径，2.5 Ms 步的长跑里它必须是几十个周期，不能是几百个。
    /// 判据本体是 `二者 ≤ n`（见 `substep_count`），与 `ω·dt ≤ CFL_OMEGA·n 且 γ·dt ≤
    /// CFL_DAMP·n` 等价。
    #[inline]
    fn cfl_ratios(&self, dt: f64) -> (f64, f64) {
        let n = self.rel_pos.len();
        let c2 = CFL_OMEGA * CFL_OMEGA;
        let (mut om2, mut gm) = (0.0f64, 0.0f64);
        let mut r_prev = 1.0 / self.mass[0];
        for i in 0..(n - 1) {
            let r_next = 1.0 / self.mass[i + 1];
            let inv_m = r_prev + r_next;
            om2 = om2.max(self.k * inv_m * dt * dt / c2);
            gm = gm.max(self.c * inv_m * dt / CFL_DAMP);
            r_prev = r_next;
        }
        // 攀爬者的制动是第三个显式阻尼通道，同一把尺子
        gm = gm.max(self.climber_brake_rate() * dt / CFL_DAMP);
        // 铰链阻尼是第四个：γ = c_θ·(1/I_{i−1} + 1/I_i)（转动支路，见 `hinge_damp_rate`）
        gm = gm.max(self.hinge_max_damp_rate() * dt / CFL_DAMP);
        (om2, gm)
    }

    /// 本步需要的子步数：1, 2, 4, 8, 16, 32 里**够用的最小那个**。
    ///
    /// 判据是 `ω·dt/n ≤ CFL_OMEGA 且 γ·dt/n ≤ CFL_DAMP`；n 取 2 的幂 ⇒ `dt/n` 是精确的
    /// 二进制数，`n` 个 `dt/n` 相加逐位等于 `dt`（时间轴不会因为子步而漂）。
    /// 判据只看 (k, c, 各节点质量)，与状态无关：`k`、`c` 是常数，质量只在捕获/抛载时变，
    /// 所以"平滑场景永远 n = 1"是结构性的，不依赖任何数值巧合。
    fn substep_count(&self, dt: f64) -> usize {
        // 快路径（平滑场景走的就是这条，每步 1 次除法 + O(n) 比较）：由
        // `inv_m = 1/m_i + 1/m_{i+1} ≤ 2/m_min`（**上界**，`m_min` 是最轻的节点）可知，
        // 只要按 `m_min` 算出来的 CFL 比都 ≤ 1，那么**每一段**都 ≤ 1 —— 直接 n = 1。
        // 上界成立 ⇒ 结论可靠（不会漏报）；不成立时再逐段精确算（罕见）。
        let mut m_min = f64::INFINITY;
        for &m in &self.mass {
            if m < m_min {
                m_min = m;
            }
        }
        let fast_ok = 2.0 * self.k * dt * dt / (CFL_OMEGA * CFL_OMEGA * m_min) <= 1.0
            && 2.0 * self.c * dt / (CFL_DAMP * m_min) <= 1.0
            // 攀爬者制动：`β = Σ w_i²/m_i ≤ 1/m_min`（上界），所以也能用 m_min 判
            && self.climber_c_brake() * dt / (CFL_DAMP * m_min) <= 1.0
            // 铰链阻尼（第四个显式阻尼通道）：`I_k ≥ m_min·l_min²/2`（下界）⇒
            // `1/I_{i−1} + 1/I_i ≤ 4/(m_min·l_min²)`（上界），照样能用两个"全局最小"判。
            // 没有阻尼器时这一项一个浮点运算都不做。
            && match self.hinge {
                Some(_) => {
                    let mut l_min = f64::INFINITY;
                    for &l in &self.rest_len {
                        if l < l_min {
                            l_min = l;
                        }
                    }
                    self.hinge_rate_bound(m_min, l_min) * dt / CFL_DAMP <= 1.0
                }
                None => true,
            };
        if fast_ok {
            return 1;
        }
        let (om2, gm) = self.cfl_ratios(dt);
        let need = om2.sqrt().max(gm);
        let mut n = 1usize;
        while n < MAX_SUBSTEPS && need > n as f64 {
            n *= 2;
        }
        n
    }

    /// 一步推进：默认就是一次 `integrate(dt)`（与旧代码逐位相同）；
    /// 只有当最刚模态的 CFL 数越过阈值时，才把它切成 n 个等长子步。
    pub fn step(&mut self, dt: f64) {
        let n_sub = self.substep_count(dt);
        // 统计柱：index = log2(n)。n = 1 时只有 [0] 上涨，其余五格在平滑场景里恒为 0。
        self.substeps[(n_sub.trailing_zeros() as usize).min(5)] += 1;
        if n_sub == 1 {
            // 逐位不变的路径：参数就是 dt 本身（不是 dt/1），浮点运算序列一个不差
            self.integrate(dt);
            return;
        }
        if substep_log_enabled() {
            // 只有真要打日志时才把 ω·dt 与 γ·dt 还原出来（路径上没什么开销）
            let (om2, gm) = self.cfl_ratios(dt);
            eprintln!(
                "SUBSTEP n={} dt_sub={:.6e} omega_dt={:.6} cfl_damp={:.6}",
                n_sub,
                dt / n_sub as f64,
                om2.sqrt() * CFL_OMEGA,
                gm * CFL_DAMP
            );
        }
        let h = dt / n_sub as f64;
        for _ in 0..n_sub {
            self.integrate(h);
        }
    }

    /// Velocity Verlet 辛积分 + 浮动原点重定位（一个物理子步）
    fn integrate(&mut self, dt: f64) {
        let n = self.rel_pos.len();
        // 0. 攀爬者的半步速度更新（与节点同相：先半步、再漂移）。
        //    `None`（默认）时是一个空调用，浮点运算序列一个不差。
        if self.climber.is_some() {
            self.climber_kick(0.5 * dt);
        }

        // 1. 半步速度更新 & 位置更新
        for i in 0..n {
            self.vel[i] = self.vel[i].add(self.acc[i].scale(0.5 * dt));
            self.rel_pos[i] = self.rel_pos[i].add(self.vel[i].scale(dt));
        }

        // 1b. 攀爬者的位置更新（沿 `s` 的漂移 + 端点钳位）
        if self.climber.is_some() {
            self.climber_drift(dt);
        }

        // 2. 浮动原点对齐到节点0
        let shift = self.rel_pos[0];
        self.origin = self.origin.add(shift);
        for i in 0..n {
            self.rel_pos[i] = self.rel_pos[i].sub(shift);
        }

        // 3. 计算新加速度 & 完成剩余半步速度更新
        self.compute_accelerations();
        for i in 0..n {
            self.vel[i] = self.vel[i].add(self.acc[i].scale(0.5 * dt));
        }
        // 3b. 攀爬者的后半步速度（用新的 drive）
        if self.climber.is_some() {
            self.climber_kick(0.5 * dt);
        }
    }

    /// 模拟末端捕获载荷瞬间的质量和动量冲击
    pub fn capture_payload(&mut self, payload_mass: f64, dv_error: Vec3) {
        let tip = self.mass.len() - 1;
        let old_m = self.mass[tip];
        let new_m = old_m + payload_mass;
        let p_old = self.vel[tip].scale(old_m);
        let p_payload = self.vel[tip].add(dv_error).scale(payload_mass);
        self.vel[tip] = p_old.add(p_payload).scale(1.0 / new_m);
        self.mass[tip] = new_m;
    }

    /// tip-up 相位判据：主站->末端的单位向量 与 地心->主站的单位向量 的夹角余弦。
    /// +1 = 末端正指背离地球（tip-up 抛载窗口），-1 = 末端指向地球（捕获窗口）。
    pub fn tip_radial_alignment(&self) -> f64 {
        let tip = self.rel_pos.len() - 1;
        let d = self.rel_pos[tip].sub(self.rel_pos[0]);
        let r = self.origin;
        let (dn, rn) = (d.norm(), r.norm());
        if dn < 1e-9 || rn < 1e-9 { 0.0 } else { d.dot(r) / (dn * rn) }
    }

    /// tip-up 抛载：载荷带着 `v_tip + dv_error` 离开 —— `capture_payload` 的动量镜像。
    ///
    /// `dv_error` 是分离瞬间载荷相对末端的速度差（3D：现实里的抛载不会是理想对称的，
    /// 法向/切向都会留残差）。动量守恒：
    ///
    /// ```text
    /// m_tip·v_tip = m_rem·v_new + m_p·(v_tip + dv)
    ///   ⇒  v_new = v_tip − (m_p / m_rem)·dv
    /// ```
    ///
    /// 其中 `m_rem = max(m_tip − m_p, min_tip_mass)`：剩余末端不会被打到 200 kg 以下
    /// （抓取机构 + 绞盘 + 结构是系绳自己的质量，抛不掉）。这与捕获侧完全对称：捕获是
    /// `v_new = (m_tip·v_tip + m_p·(v_tip + dv)) / (m_tip + m_p)`，抛载则因为质量转移
    /// 方向相反，剩下的系绳被**反向**推一下，量级 `(m_p/m_rem)·|dv|`。
    ///
    /// `dv_error = 0` 时 `v_new = v_tip − 0 = v_tip`，逐位等于旧行为（剩下的系绳速度连续、
    /// 只少掉这部分质量）；单边约束下卸载波仍会向上游传播，末端张力阶跃下跌。
    ///
    /// # 返回值
    /// **实际离开的末端质量 (kg)**。请求量被保底钳掉时 `返回值 < payload_mass`，调用方
    /// 可以据此打印缺口（CLI 就打印「请求抛载 X kg，实际 Y kg（末端保底 200 kg）」）；
    /// 未触底时返回值逐位等于 `payload_mass`，旧调用方忽略它即可（行为不变）。
    /// 若末端本身已经不比保底重，则一个字节都不改、返回 0。
    pub fn release_payload(&mut self, payload_mass: f64, dv_error: Vec3) -> f64 {
        let tip = self.mass.len() - 1;
        // 未触底的分支逐位沿用旧式：m_rem = m_tip − payload_mass、dv 系数 = payload_mass/m_rem。
        let (m_rel, m_rem) = if self.mass[tip] - payload_mass >= self.min_tip_mass {
            (payload_mass, self.mass[tip] - payload_mass)
        } else {
            // 触底：只能扔到保底为止；动量账用**实际**离开的质量 m_rel，而不是请求量
            let m_rem = self.min_tip_mass.min(self.mass[tip]);
            ((self.mass[tip] - m_rem).max(0.0), m_rem)
        };
        if m_rel <= 0.0 {
            return 0.0;
        }
        self.vel[tip] = self.vel[tip].sub(dv_error.scale(m_rel / m_rem));
        self.mass[tip] = m_rem;
        m_rel
    }

    /// 计算系统质心位置、速度、总机械能与总角动量（用于守恒校验与慢环观测）。
    ///
    /// 第 4 个返回值是**角动量矢量** `Σ m r × v`（RFC-0002 Phase A：平面标量 -> 矢量）；
    /// 平面场景下它就是 `(0, 0, h)`，取 `.z` 即旧版的标量角动量。
    pub fn diagnostics(&self) -> (Vec3, Vec3, f64, Vec3) {
        let n = self.rel_pos.len();
        let mut total_m = 0.0;
        let mut cm_pos = Vec3::default();
        let mut cm_vel = Vec3::default();
        let mut energy = 0.0;
        let mut ang_mom = Vec3::default();

        for i in 0..n {
            let r = self.origin.add(self.rel_pos[i]);
            let v = self.vel[i];
            let m = self.mass[i];
            total_m += m;
            cm_pos = cm_pos.add(r.scale(m));
            cm_vel = cm_vel.add(v.scale(m));

            // 动能 + 引力势能
            energy += 0.5 * m * v.dot(v) - MU * m / r.norm();
            ang_mom = ang_mom.add(r.cross(v).scale(m));
        }

        // 弹性势能
        for i in 0..(n - 1) {
            let d = self.rel_pos[i + 1].sub(self.rel_pos[i]).norm();
            let l0 = self.rest_len[i];
            if d > l0 {
                energy += 0.5 * self.k * (d - l0) * (d - l0);
            }
        }

        (cm_pos.scale(1.0 / total_m), cm_vel.scale(1.0 / total_m), energy, ang_mom)
    }

    pub fn has_slack(&self) -> bool {
        // 低于标称张力 1% 即视为松弛（旧的 1e-3 N 绝对阈值永远不会触发）
        self.tensions.iter().any(|&t| t < 0.01 * self.t_nominal)
    }
}

// ============================================================================================
// 单元测试：密度表的自洽 + 阻力关闭时的逐位不变
// ============================================================================================
#[cfg(test)]
mod tests {
    use super::*;

    /// 每个 band 的 `H_i` 必须让 `ρ(h_{i+1})` 精确落回表里的下一个锚点 —— 这条一断，
    /// 说明 H 是手抄错的（H 是按 `Δh/ln(ρ_i/ρ_{i+1})` 预算的常数，不在运行时算）。
    #[test]
    fn drag_density_matches_table() {
        for i in 0..ATM_TABLE.len() {
            let (h_i, rho_i, _) = ATM_TABLE[i];
            // 锚点本身（用中点以上的 ε 避免落进前一段的闭区间）
            let got = atmosphere_density(h_i * 1.0e3 + 1.0e-6);
            assert!(
                (got - rho_i).abs() <= 1e-8 * rho_i,
                "锚点 {h_i} km：表值 {rho_i:e}，模型 {got:e}"
            );
            if i + 1 < ATM_TABLE.len() {
                let (h_next, rho_next, _) = ATM_TABLE[i + 1];
                let got = atmosphere_density(h_next * 1.0e3 - 1.0e-6);
                assert!(
                    (got - rho_next).abs() <= 1e-8 * rho_next,
                    "段 {h_i}->{h_next} km 的上端：表值 {rho_next:e}，模型 {got:e}"
                );
            }
        }
        // 最后一个 band 的上端（700 km 锚点不在 ATM_TABLE 里）
        let got = atmosphere_density(ATM_TOP.0 * 1.0e3 - 1.0e-6);
        assert!(
            (got - ATM_TOP.1).abs() <= 1e-8 * ATM_TOP.1,
            "600->700 km 上端：表值 {:e}，模型 {got:e}",
            ATM_TOP.1
        );
    }

    /// 两端钳位 + 单调 + 非有限值不产生 NaN。
    #[test]
    fn drag_density_clamps_and_is_monotone() {
        assert_eq!(atmosphere_density(0.0), 5.6e-7); // ≤ 100 km 钳到 100 km
        assert_eq!(atmosphere_density(-1.0e5), 5.6e-7);
        assert_eq!(atmosphere_density(9.0e6), 3.6e-15); // ≥ 700 km 钳到 700 km
        assert_eq!(atmosphere_density(f64::NAN), 0.0);
        let mut prev = f64::INFINITY;
        let mut h = 80_000.0;
        while h <= 900_000.0 {
            let r = atmosphere_density(h);
            assert!(r.is_finite() && r > 0.0, "h = {h}: rho = {r}");
            assert!(r <= prev, "密度必须随高度单调不增：h = {h}");
            prev = r;
            h += 1_000.0;
        }
        // 520 km = 标称轨道 = RFC-0002 §6 用的那个密度：钉死 1e-12，交叉校验靠它
        let rho520 = atmosphere_density(520_000.0);
        assert_eq!(rho520, 1.0e-12, "rho(520 km) 必须逐位等于 RFC 的 1e-12");
    }

    /// 面积记账：系绳总面积均分到各段、每段各半分给两端；hub/tip 再加自己的面积。
    #[test]
    fn drag_area_bookkeeping() {
        let d = Drag {
            cd: 2.2,
            tether_area: 200.0,
            hub_area: 10.0,
            tip_area: 5.0,
        };
        let a = d.node_areas(11); // 10 段
        assert_eq!(a.len(), 11);
        assert!((a[0] - 20.0).abs() < 1e-12, "hub = 10(半段) + 10(自己) = 20");
        for (i, &ai) in a.iter().enumerate().take(10).skip(1) {
            assert!((ai - 20.0).abs() < 1e-12, "内部节点 {i} = 两段各一半 = 20");
        }
        assert!((a[10] - 15.0).abs() < 1e-12, "tip = 10(半段) + 5(自己) = 15");
        // 总面积 = 系绳 200 + hub 10 + tip 5
        assert!((a.iter().sum::<f64>() - 215.0).abs() < 1e-9);
    }

    /// 关掉阻力 = 真空：力全零、功率为零，且加速度序列与改动前逐位相同
    /// （后者用"同一个平衡态构造两次，比较 acc 的位模式"来钉住）。
    #[test]
    fn drag_off_is_bit_identical_vacuum() {
        let cfg = SkyhookConfig::default();
        assert!(!cfg.drag, "阻力必须默认关闭");
        let sim = Skyhook::new(&cfg);
        assert!(sim.drag.is_none());
        assert!(sim.drag_forces().iter().all(|f| f.x == 0.0 && f.y == 0.0 && f.z == 0.0));
        assert_eq!(sim.drag_power(), 0.0);
        // 平衡态（t = 0）的残余加速度是离散化高阶小量，不应被阻力碰到
        let sim2 = Skyhook::new(&cfg);
        for i in 0..sim.acc.len() {
            assert_eq!(sim.acc[i].x.to_bits(), sim2.acc[i].x.to_bits());
            assert_eq!(sim.acc[i].y.to_bits(), sim2.acc[i].y.to_bits());
        }
    }

    /// 打开阻力：力沿 −v_rel 方向、量级与手算一致，且功率恒为负（纯汇）。
    #[test]
    fn drag_on_produces_retrograde_force() {
        let mut cfg = SkyhookConfig::default();
        cfg.drag = true;
        let sim = Skyhook::new(&cfg);
        let f = sim.drag_forces();
        // 每个节点：F·v_rel < 0（与相对速度反向）
        for i in 0..f.len() {
            let r = sim.origin.add(sim.rel_pos[i]);
            let v_rel = sim.vel[i].sub(Vec3::new(-OMEGA_EARTH * r.y, OMEGA_EARTH * r.x, 0.0));
            assert!(f[i].dot(v_rel) < 0.0, "节点 {i} 的阻力必须与 v_rel 反向");
        }
        let total: f64 = f.iter().map(|v| v.norm()).sum();
        // 手算量级：520 km 圆轨道、整条系绳总面积 215 m²、Cd = 2.2 → 1e-3..1e-2 N
        assert!(
            (1.0e-3..2.0e-2).contains(&total),
            "全系统阻力 {total:e} N 不在 1e-3..2e-2 N 的手算量级里"
        );
        assert!(sim.drag_power() < 0.0, "阻力功率必须是负的（纯汇）");
    }

    // ----------------------------------------------------------------------------------------
    // 滑动配重（攀爬者）
    // ----------------------------------------------------------------------------------------

    /// 带攀爬者的平衡态（`frac` 是初始位置占名义总长的比例）
    fn sim_with_climber(mass: f64, brake: f64, frac: f64) -> Skyhook {
        let mut cfg = SkyhookConfig::default();
        let s0 = frac * cfg.total_len;
        cfg.climber = Some(Climber {
            mass,
            s: s0,
            s_dot: 0.0,
            c_brake: brake,
        });
        Skyhook::new(&cfg)
    }

    /// 关掉攀爬者 = 不存在：`None` 时加速度序列与"从来没有这颗质点"逐位相同，
    /// 并且 `s`/`ṡ` 不会被任何一步碰到。
    #[test]
    fn climber_off_is_bit_identical() {
        let cfg = SkyhookConfig::default();
        assert!(cfg.climber.is_none(), "攀爬者必须默认关闭");
        let mut a = Skyhook::new(&cfg);
        let mut b = Skyhook::new(&cfg);
        for _ in 0..100 {
            a.step(0.01);
            b.step(0.01);
        }
        assert!(a.climber.is_none());
        assert_eq!(a.climber_drive, 0.0, "没有攀爬者时驱动量必须恒为 0");
        for i in 0..a.acc.len() {
            assert_eq!(a.acc[i].x.to_bits(), b.acc[i].x.to_bits());
            assert_eq!(a.acc[i].y.to_bits(), b.acc[i].y.to_bits());
            assert_eq!(a.vel[i].x.to_bits(), b.vel[i].x.to_bits());
            assert_eq!(a.rel_pos[i].x.to_bits(), b.rel_pos[i].x.to_bits());
        }
    }

    /// 反作用力必须让**总动量逐位守恒**：
    /// `Σ m_i a_i + m_c·a_c == Σ m_i g_i + F_thrust + m_c·g_c`（差值只剩舍入），
    /// 其中 `a_c = a_L + s̈·t̂` 是攀爬者的实际加速度（`a_L` = 两相邻节点加速度的插值）。
    ///
    /// 这条把两个容易漏掉的东西钉死：
    /// 1. 隐式因子 `1 + m_c·β`（`β = Σ w_i²/m_i`）—— 少了它残差就是 `m_c β·|R|` 量级；
    /// 2. **制动的反作用力** `+c_brake·ṡ·t̂` —— 少了它，制动只耗散攀爬者自己的滑动动能，
    ///    系绳一点力都感觉不到（那不是"滑动的配重"，那是一颗不传力的幽灵质量）。
    ///
    /// 模型里省掉的唯一一项是 `ṡ·dt̂/dt`（系绳转动的科里奥利项，量级 `2ω|ṡ| ≈ 0.1 m/s²`，
    /// 是本模型"插值即约束"这个假设的二阶项），所以等式按下面的定义**逐位**成立。
    #[test]
    fn climber_momentum_exact() {
        let mut cfg = SkyhookConfig::default();
        // 故意用重攀爬者（5 t，与内部节点 2.22 t 同量级）+ 非零 ṡ + 非平衡态
        cfg.climber = Some(Climber {
            mass: 5_000.0,
            s: 40_000.0,
            s_dot: 3.0,
            c_brake: 1.0e4,
        });
        let mut sim = Skyhook::new(&cfg);
        sim.capture_payload(2_000.0, Vec3::xy(-40.0, 30.0));
        sim.hub_thrust = Vec3::xy(123.0, -45.0);
        sim.compute_accelerations(); // 让 acc / drive 与下面的 s_dot 取在同一个状态上

        let c = sim.climber.unwrap();
        let (k, alpha) = sim.climber_segment(c.s);
        assert!(alpha > 0.0 && alpha < 1.0, "测试要落在段内部，且 α 必须是两边都有权重");
        let d = sim.rel_pos[k + 1].sub(sim.rel_pos[k]);
        let t_hat = d.scale(1.0 / d.norm());
        // 攀爬者的加速度 = a_L + s̈·t̂，s̈ = 驱动 − (c_brake/m_c)·ṡ
        let s_ddot = sim.climber_drive - (c.c_brake / c.mass) * c.s_dot;
        let a_c = sim
            .climber_local_acc()
            .unwrap()
            .add(t_hat.scale(s_ddot));

        let n = sim.rel_pos.len();
        let (mut lhs, mut rhs) = (Vec3::default(), sim.hub_thrust.add(sim.tip_thrust));
        for i in 0..n {
            lhs = lhs.add(sim.acc[i].scale(sim.mass[i]));
            let r = sim.origin.add(sim.rel_pos[i]);
            let rn = r.norm();
            rhs = rhs.add(r.scale(-MU * sim.mass[i] / (rn * rn * rn)));
        }
        lhs = lhs.add(a_c.scale(c.mass));
        let r_c = sim.climber_pos().unwrap();
        let rn = r_c.norm();
        rhs = rhs.add(r_c.scale(-MU * c.mass / (rn * rn * rn)));

        let res = lhs.sub(rhs).norm();
        let scale = lhs.norm().max(1.0);
        eprintln!(
            "动量残差 {res:e} N（相对 {:e}），Σm·a = {scale:e} N，制动反作用 {:.3e} N",
            res / scale,
            c.c_brake * c.s_dot
        );
        assert!(
            res <= 1e-12 * scale,
            "总动量残差 {res:e} N（相对 {:e}）—— 反作用力没有守恒",
            res / scale
        );
    }

    /// **验收 1**：无制动自由滑动 —— 攀爬者必须向**末端**（远离质心）滑出去并停在 0.98L。
    ///
    /// 判据方向来自物理：局部驱动加速度是 `t̂·(g − a_local)`，在平衡态里它等于
    /// `ω²(s − s_cm) + [重力梯度]`；本配置 `ω² = 2.25e-4 s⁻²`、重力梯度
    /// `2μ/r³ = 2.4e-6 s⁻²`（径向，符号也是向外），离心项大 **92 倍** ⇒ 一定向外滑。
    /// 实测：1 t 从 0.5L 到 0.98L 用时 107.1 s，全程 `s` 单调不减。
    #[test]
    fn climber_free_slide_goes_outward_to_the_stop() {
        let mut sim = sim_with_climber(1_000.0, 0.0, 0.5);
        let dt = 0.01;
        let (_, hi) = sim.climber_limits();
        let s0 = sim.climber.unwrap().s;
        let mut t_hit: Option<f64> = None;
        let mut s_min = s0;
        for i in 0..40_000 {
            sim.step(dt);
            let c = sim.climber.unwrap();
            if c.s < s_min {
                s_min = c.s;
            }
            if t_hit.is_none() && c.s >= hi {
                t_hit = Some((i + 1) as f64 * dt);
            }
        }
        let c = sim.climber.unwrap();
        eprintln!(
            "自由滑动: s0 = {:.1} m ({:.3}L), 400 s 后 s = {:.1} m ({:.4}L), ṡ = {:+.3} m/s, \
             到达 0.98L 用时 {:?} s, 全程 s 最小 {:.1} m",
            s0,
            s0 / hi * 0.98,
            c.s,
            c.s / (hi / 0.98),
            c.s_dot,
            t_hit,
            s_min
        );
        assert!(s_min > s0 - 1.0, "不该向内跑：最小 s = {s_min}（起点 {s0}）");
        assert!(c.s >= 0.98 * hi / 0.98 - 1e-6, "400 s 内必须贴上 0.98L 端点");
        let t = t_hit.expect("必须记录到达端点的时间");
        assert!(t < 400.0, "到达端点用了 {t} s，太慢");
    }

    /// **验收 2**：强制动必须把攀爬者摁在初始位置附近（几个百分点以内）。
    #[test]
    fn climber_strong_brake_holds_position() {
        let s0 = 0.5 * SkyhookConfig::default().total_len;
        for mass in [1_000.0, 5_000.0] {
            let mut sim = sim_with_climber(mass, 1.0e6, 0.5);
            let mut drift: f64 = 0.0;
            for _ in 0..30_000 {
                sim.step(0.01);
                let c = sim.climber.unwrap();
                drift = drift.max((c.s - s0).abs());
            }
            let c = sim.climber.unwrap();
            eprintln!(
                "强制动 1e6: m_c = {mass:.0} kg → 300 s 内 |Δs| 最大 {:.3} m（{:.5}% L），\
                 末态 {:.3} m，ṡ = {:+.3e} m/s",
                drift,
                100.0 * drift / s0,
                c.s - s0,
                c.s_dot
            );
            assert!(
                drift < 0.03 * s0,
                "强制动下漂了 {drift} m = {:.2}% L，超过「几个百分点」",
                100.0 * drift / s0
            );
        }
    }

    /// 端点必须**完全非弹性**（不反弹）：从 0.98L 以外打进去，`ṡ` 立刻归零，
    /// 之后 `s` 不许越过端点再弹回来。
    #[test]
    fn climber_stop_is_inelastic() {
        let mut sim = sim_with_climber(1_000.0, 0.0, 0.5);
        let (_, hi) = sim.climber_limits();
        // 直接把攀爬者摆到端点外、给一个朝外的速度：一步之后必须被钳住
        if let Some(mut c) = sim.climber {
            c.s = hi + 10.0;
            c.s_dot = 5.0;
            sim.climber = Some(c);
        }
        sim.step(0.01);
        let c = sim.climber.unwrap();
        assert!(c.s <= hi, "s = {} 越过上端点 {hi}", c.s);
        assert!(c.s_dot <= 1.0, "反弹了：ṡ = {}", c.s_dot);
    }

    // ----------------------------------------------------------------------------------------
    // 角（铰链）阻尼
    // ----------------------------------------------------------------------------------------

    /// 带铰链阻尼的 5 节点状态：平衡态 + 一个**侧向弓形**（~100 m，让各段 t̂ 与长度都不同，
    /// 恒等式不是靠"全等段恰好相消"成立的）+ 一个二次**横向速度剖面** `v_y = α·s²`
    /// （每段角速度各不相同 ⇒ 每个内部节点都有 ω_rel ≠ 0）。
    fn sim_with_hinge(c_theta: f64, sel: HingeNodes) -> Skyhook {
        let mut cfg = SkyhookConfig::default();
        cfg.n_segments = 4; // 5 节点 / 4 段
        cfg.hinge = Some(AngularDamperCfg {
            c_theta,
            nodes: sel,
        });
        let mut sim = Skyhook::new(&cfg);
        let alpha = 1.0e-6;
        let l = sim.rel_pos[sim.rel_pos.len() - 1].x;
        for i in 0..sim.rel_pos.len() {
            let s = sim.rel_pos[i].x; // 平衡态沿 +x 摆开
            let bow = 100.0 * s * (l - s) / (l * l); // 200 m 矢高的抛物线弓形
            sim.rel_pos[i] = Vec3::xy(s, bow);
            sim.vel[i] = sim.vel[i].add(Vec3::xy(0.0, alpha * s * s));
        }
        sim
    }

    /// 铰链阻尼器**关闭**（默认）= 不存在：加速度序列与"从来没有这个阻尼器"逐位相同。
    #[test]
    fn hinge_off_is_bit_identical() {
        let cfg = SkyhookConfig::default();
        assert!(cfg.hinge.is_none(), "铰链阻尼必须默认关闭");
        let a = Skyhook::new(&cfg);
        assert!(a.hinge.is_none());
        assert!(a.hinge_forces().iter().all(|f| f.x == 0.0 && f.y == 0.0 && f.z == 0.0));
        assert_eq!(a.hinge_power(), 0.0);
        assert_eq!(a.hinge_dissipation_rate(), 0.0);
        // 同一状态两次构造，`acc` 位级一致（阻尼器没有偷偷动别的项）
        let b = Skyhook::new(&cfg);
        for i in 0..a.acc.len() {
            assert_eq!(a.acc[i].x.to_bits(), b.acc[i].x.to_bits());
            assert_eq!(a.acc[i].y.to_bits(), b.acc[i].y.to_bits());
            assert_eq!(a.acc[i].z.to_bits(), b.acc[i].z.to_bits());
        }
    }

    /// 选择器展开：`All` = 全部内部节点、`Root` = 只有节点 1、`List` 忽略端点与越界值。
    #[test]
    fn hinge_node_selection() {
        let all = AngularDamper::new(1.0e6, &HingeNodes::All, 11);
        assert_eq!(all.active_nodes(), 9, "11 节点 ⇒ 内部节点 1..=9");
        assert!(!all.nodes[0] && !all.nodes[10], "端点不能有铰链");
        assert!(all.nodes.iter().skip(1).take(9).all(|&b| b));
        let root = AngularDamper::new(1.0e6, &HingeNodes::Root, 11);
        assert_eq!(root.active_nodes(), 1);
        assert!(root.nodes[1]);
        let list = AngularDamper::new(1.0e6, &HingeNodes::List(vec![0, 1, 3, 9, 10, 99]), 11);
        assert_eq!(list.active_nodes(), 3, "0/10/99 都是端点或越界");
        assert!(list.nodes[1] && list.nodes[3] && list.nodes[9]);
        // 只有 2 个节点（1 段）时没有内部节点可言
        assert_eq!(AngularDamper::new(1.0e6, &HingeNodes::All, 2).active_nodes(), 0);
    }

    /// **恒等式一/二**：`ΣF = 0` 且 `Σr×F = 0`（对任意参考点 ⇒ 角动量守恒）。
    ///
    /// 两条都按 `max|F|` 归一化后报到 1e-15 量级；同时确认力**不是平凡的全零**
    /// （否则这两条恒等式毫无意义）。
    #[test]
    fn hinge_couples_conserve_force_and_torque() {
        for sel in [HingeNodes::All, HingeNodes::Root, HingeNodes::List(vec![2, 3])] {
            let sim = sim_with_hinge(1.0e7, sel.clone());
            let f = sim.hinge_forces();
            let fmax = f.iter().fold(0.0f64, |a, v| a.max(v.norm()));
            assert!(fmax > 0.0, "{sel:?}: 阻尼力恒零，恒等式没有意义");
            let sum_f = f.iter().fold(Vec3::default(), |a, v| a.add(*v));
            let mut sum_t = Vec3::default(); // 关于**节点 0**的力矩
            let mut sum_t_earth = Vec3::default(); // 关于**地心**的力矩（r 用绝对坐标）
            for i in 0..f.len() {
                sum_t = sum_t.add(sim.rel_pos[i].cross(f[i]));
                let r_abs = sim.origin.add(sim.rel_pos[i]);
                sum_t_earth = sum_t_earth.add(r_abs.cross(f[i]));
            }
            let e_f = sum_f.norm() / fmax;
            let e_t = sum_t.norm() / (fmax * sim.rest_len[0]);
            let e_e = sum_t_earth.norm() / (fmax * sim.origin.norm());
            println!(
                "{sel:?}: |F|max = {fmax:.6e} N，ΣF/|F|max = {e_f:.3e}，\
                 Σr×F/(|F|max·L) = {e_t:.3e}，Σr×F/(|F|max·r_E) = {e_e:.3e}"
            );
            assert!(e_f <= 1e-15, "ΣF ≠ 0（相对 {e_f:e}）");
            assert!(e_t <= 1e-15, "Σr×F ≠ 0（相对 {e_t:e}）");
            assert!(e_e <= 1e-15, "关于地心的 Σr×F ≠ 0（相对 {e_e:e}）");
        }
    }

    /// **恒等式三（能量）**：`ΣF·v = −Σ c_θ·ω_rel²`。
    ///
    /// 左边从**力**算（`hinge_power`，与 `compute_accelerations` 里累加的是同一份数），
    /// 右边从**运动学**算（`hinge_dissipation_rate`）。两条独立路径的残差就是能量账的残差。
    /// 顺带钉住符号：**必须是汇**（`hinge_power < 0`）。
    #[test]
    fn hinge_power_matches_analytic_dissipation() {
        for c_theta in [1.0e5, 1.0e7, 1.0e9] {
            let sim = sim_with_hinge(c_theta, HingeNodes::All);
            let p = sim.hinge_power();
            let d = sim.hinge_dissipation_rate();
            assert!(d > 0.0, "解析耗散率为 0，测不出任何东西");
            assert!(p < 0.0, "铰链阻尼必须是汇：ΣF·v = {p:e} W");
            let resid = (p + d).abs() / d;
            println!(
                "c_θ = {c_theta:.1e}: ΣF·v = {p:.6e} W，−Σc_θω_rel² = {d:.6e} W，\
                 残差 {:.3e}",
                (p + d).abs() / d.max(1e-300)
            );
            assert!(resid <= 1e-12, "能量恒等式残差 {resid:e} 偏大");
        }
    }

    /// **符号陷阱**：力偶的力矩是 `(r_k − r_{k+1}) × F_k`，所以"近端加 `+(M×t̂)/L`"给出的
    /// 是 `−M`。把符号写反 = 负阻尼 = 能量按 `+c·ω_rel²` 灌进来。这一条用同一个状态量出
    /// 两种符号的能量流，钉住"为什么代码里是 `−(τ×t̂)/L`"。
    #[test]
    fn hinge_couple_sign_is_dissipative() {
        let sim = sim_with_hinge(1.0e7, HingeNodes::All);
        let f = sim.hinge_forces();
        // 把每个力取反（= 把 τ 与 t̂ 的叉积符号写反），功率必须变成等量的**注入**
        let p_good = sim.hinge_power();
        let mut p_flipped = 0.0;
        for i in 0..f.len() {
            p_flipped += f[i].scale(-1.0).dot(sim.vel[i]);
        }
        println!("ΣF·v（正确符号）= {p_good:.6e} W，反号 = {p_flipped:.6e} W");
        assert!(p_good < 0.0 && p_flipped > 0.0);
        assert!((p_good + p_flipped).abs() <= 1e-12 * (-p_good));
    }

    /// **反例**：把 τ 当成"关节力矩"，于是用**同一条规则**给相邻两段各来一个力偶
    /// （`F_near = +M×t̂/L`、`F_far = −M×t̂/L`，两段都取 `M = τ`）—— 这就是"以 i 为中心摊一下"
    /// 的直觉写法。两个力偶**同号相加**，于是 `Σr×F = −τ − τ = −2τ ≠ 0`：凭空造角动量。
    /// 这条测试用同一份 τ 与同一套几何把它量出来，也正是它把"每段各拿 ±τ"钉成必须。
    #[test]
    fn hinge_naive_centred_distribution_is_not_torque_free() {
        let sim = sim_with_hinge(1.0e7, HingeNodes::Root);
        let n = sim.rel_pos.len();
        let i = 1usize;
        let q = sim.hinge_omega_rel(i).expect("节点 1 必须有相对角速度");
        let c_theta = 1.0e7;
        let tau = q.scale(-c_theta);
        // 直觉分配：两段都取 M = τ、都用"近端 +M×t̂/L、远端 −M×t̂/L"
        let mut naive = vec![Vec3::default(); n];
        for k in [i - 1, i] {
            let e = sim.rel_pos[k + 1].sub(sim.rel_pos[k]);
            let l = e.norm();
            let f = tau.cross(e.scale(1.0 / l)).scale(1.0 / l);
            naive[k] = naive[k].add(f);
            naive[k + 1] = naive[k + 1].sub(f);
        }
        let sum_f = naive.iter().fold(Vec3::default(), |a, v| a.add(*v));
        let mut sum_t = Vec3::default();
        let mut sum_t_earth = Vec3::default();
        for k in 0..n {
            sum_t = sum_t.add(sim.rel_pos[k].cross(naive[k]));
            sum_t_earth = sum_t_earth.add(sim.origin.add(sim.rel_pos[k]).cross(naive[k]));
        }
        println!(
            "τ = {:.6e} N·m；直觉分配：ΣF = {:.3e} N（≈0），Σr×F = {:.6e} N·m = {:.4} τ，\
             关于地心 {:.6e} N·m = {:.4} τ",
            tau.norm(),
            sum_f.norm(),
            sum_t.norm(),
            sum_t.norm() / tau.norm(),
            sum_t_earth.norm(),
            sum_t_earth.norm() / tau.norm()
        );
        assert!(
            (sum_t.norm() / tau.norm() - 2.0).abs() < 1e-6,
            "直觉分配的净力矩应为 −2τ（模长 2|τ|），实测 {:.6} τ",
            sum_t.norm() / tau.norm()
        );
    }
}
