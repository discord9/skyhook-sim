// web/app.js — RFC-0001 Phase 3 浏览器演示：零构建 ES module，直接吃 skyhook-wasm 的裸 C ABI。
//
// 快照（67 个 f64，每次调用后刷新）—— 布局与 crates/skyhook-wasm/src/lib.rs 的模块文档一一对应：
//   [0] t  [1] T_hub  [2] T_nom  [3] L0  [4] l0_ref  [5,6] CM 位置  [7,8] CM 速度
//   [9] a_alt(km)  [10] e  [11] 末端速度  [12] captured  [13] released  [14] 载荷质量
//   [15] 主站推力  [16..38) 11 个节点 (x,y) 相对主站  [38..48) 10 段张力
//   [48] 主站半径  [49] 末端半径  [50] 末端角  [51] T_hub/T_nom  [52..55) 三层开关  [55] 末端质量
//   [56..67) 11 个节点 z（相对主站，米）—— RFC-0002 §3 Phase D 追加块
//
// 长度是契约：0..56 是历史前缀（逐位不变），z 追加在末尾。页面对长度做**显式校验**
// （`SNAPSHOT_LEN` vs wasm 的 `sim_snapshot_len`），不一致就把错误挂到 HUD/status 上并停帧，
// 绝不让 67 个元素的快照错位塞进 56 槽缓冲去画一张假的图。

const WASM_URL = 'skyhook_wasm.wasm';
const R_EARTH = 6.371e6;                 // 与 skyhook-core::physics 一致
const SPEEDS = { 1: 50, 5: 250, 20: 1000 }; // 每帧物理步数（dt = 10 ms/步）
const HISTORY_MS = 30_000;               // （保留）墙钟参考
const HISTORY_SAMPLES = 240;             // 图表保留的样本数（横轴按样本序号铺满）
const BEND_GAIN = 50;                    // 随动视角的法向弯曲放大倍数
const TAU = Math.PI * 2;
const NODES = 11, SEGS = 10;
const SNAPSHOT_LEN = 67;                 // 必须等于 wasm 的 SNAPSHOT_LEN（56 槽前缀 + 11 个 z）
const OFF_Z = 56;                        // 节点 z 块起始槽：[56, 67)
const OOP_VZ = 1.0;                      // 面外冲击的末端法向速度（m/s），与 CLI 缺省一致
const Z_GAIN = 3000;                     // 宏观视口的面外放大倍数（HUD 里印出来）
const CAM0 = { yaw: -0.45, pitch: 0.20 }; // 初始斜视角（弧度 ≈ -26°/11.5°），双击画布复位
const CAM3 = { yaw: 45 * Math.PI / 180, pitch: Math.atan(1 / Math.SQRT2) }; // 等轴测：45° / 35.26°
const Y_GAIN = 300;       // 面内法向 y 的放大倍数（画出来的 y = 真实 y × 300，与桌面端同一条law）
const Z_GAIN_T = 2000;    // 面外 z 的放大倍数（画出来的 z = 真实 z × 2000）
const Y_REF = 130;        // 取景框的 Y 参考（真实米）= 面内偏离峰值 ~121 m + 余量
const Z_REF = 22;         // 取景框的 Z 参考（真实米）：画的是"偏离弦"的量，实测 dev_z ≲ 15 m

const $ = (id) => document.getElementById(id);
const hudEl = $('hud'), statusEl = $('status');

const S = {
  ex: null, sim: 0, frames: 0, running: true, steps: 50,
  hist: [], errors: [], sendError: '',
  prevCap: 0, prevRel: 0, prevPay: 0, flash: null,
  cam: { yaw: CAM0.yaw, pitch: CAM0.pitch },    // 宏观视口的手写 yaw/pitch 相机
  cam3: { yaw: CAM3.yaw, pitch: CAM3.pitch },  // 系绳视口（三维坐标系）的相机
  oop: false,                                   // 面外场景开关（默认关 = 平面演示）
  zPeak: 0,                                     // 本次场景内的 max|z| 历史峰值（复位清零）
  noClip: false,                                // 验证钩子 ?noclip=1：关掉画家算法做 A/B 对照
  sampleBuf: new Float64Array(SNAPSHOT_LEN),
};

// ---------------------------------------------------------------- 错误收集（harness 会报回去）
const err = (kind, msg) => S.errors.push(kind + ': ' + msg);
addEventListener('error', (e) => err('error', e.message || e.type));
addEventListener('unhandledrejection', (e) => err('rejection', String((e.reason && e.reason.message) || e.reason)));
const consoleError = console.error.bind(console);
console.error = (...a) => { err('console', a.map(String).join(' ')); consoleError(...a); };

// ---------------------------------------------------------------- wasm 加载 + 画布
async function loadWasm() {
  const b64 = ($('wasm-b64')?.textContent || '').replace(/\s+/g, '');
  if (b64) {                                    // 单文件版：base64 内联，零网络请求
    const bin = atob(b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    return WebAssembly.instantiate(bytes, {});
  }
  const res = await fetch(WASM_URL);             // 服务式加载
  return WebAssembly.instantiate(await res.arrayBuffer(), {});
}

const views = {};
function fitViews() {
  const dpr = Math.min(devicePixelRatio || 1, 2);
  for (const v of Object.values(views)) {
    const r = v.canvas.getBoundingClientRect();
    v.W = Math.max(200, Math.round(r.width));
    v.H = Math.max(110, Math.round(r.height));
    v.canvas.width = Math.round(v.W * dpr);
    v.canvas.height = Math.round(v.H * dpr);
    v.g.setTransform(dpr, 0, 0, dpr, 0, 0);
  }
}
function initViews() {
  for (const name of ['macro', 'tether', 'scope', 'chart']) {
    const canvas = $('c-' + name);
    views[name] = { canvas, g: canvas.getContext('2d'), W: 0, H: 0 };
  }
  fitViews();
  addEventListener('resize', fitViews);
}

const snapshot = () => S.be.snapshot();

const nx = (s, i) => s[16 + 2 * i];
const ny = (s, i) => s[17 + 2 * i];
const nz = (s, i) => s[OFF_Z + i];                 // 相对主站的面外坐标（米）
const segRatio = (s, i) => (s[2] > 0 ? s[38 + i] / s[2] : 0);
const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
const maxAbsZ = (s) => {
  let m = 0;
  for (let i = 0; i < NODES; i++) m = Math.max(m, Math.abs(nz(s, i)));
  return m;
};

/** 快照长度校验：wasm 导出的长度必须与页面期望的 `SNAPSHOT_LEN` 相等。 */
function checkSnapLen(ex, sim) {
  const n = ex.sim_snapshot_len(sim);
  if (n !== SNAPSHOT_LEN) {
    throw new Error(`快照长度不符：wasm 导出 ${n} 个 f64，本页需要 ${SNAPSHOT_LEN} 个`
      + `（56 槽旧前缀 + 11 个节点 z）。skyhook_wasm.wasm 与 web/app.js 版本不一致，`
      + `先跑 python3 scripts/build_web.py —— 拒绝按错位布局画图。`);
  }
  return n;
}

/** 把快照拷进采样缓冲：长度不符就抛（`.set()` 本身在长度不足时才抛，长度富余会静默）。 */
function copySample(s) {
  if (s.length !== S.sampleBuf.length) {
    throw new Error(`快照长度 ${s.length} 与采样缓冲 ${S.sampleBuf.length} 不一致，拒绝拷贝`);
  }
  S.sampleBuf.set(s);
}

/** 主站地心坐标：CM 减去质量加权节点偏移（节点质量取自 core 的默认配置）。 */
function hubGeocentric(s) {
  const mHub = 5.0e4, mNode = 2.0e4 / 9, mTip = s[55];
  let mx = 0, my = 0;
  for (let i = 1; i < NODES - 1; i++) { mx += mNode * nx(s, i); my += mNode * ny(s, i); }
  mx += mTip * nx(s, NODES - 1); my += mTip * ny(s, NODES - 1);
  const m = mHub + mNode * (NODES - 2) + mTip;
  return { x: s[5] - mx / m, y: s[6] - my / m };
}

// ---------------------------------------------------------------- 张力配色
/** <0.2T_nom 灰虚线（松弛）；≈1.0 绿；>1.3 红。 */
function tensionStyle(ratio) {
  if (ratio < 0.2) return { color: '#6b7280', dash: [5, 5], width: 1.6 };
  const hue = ratio <= 1 ? 190 - 70 * (ratio - 0.2) / 0.8 : 120 - 120 * clamp((ratio - 1) / 0.3, 0, 1);
  return { color: `hsl(${hue.toFixed(0)}, 88%, 56%)`, dash: [], width: 1.6 + 3.4 * clamp(ratio - 0.4, 0, 1) };
}

function arrow(g, x0, y0, x1, y1, color, head = 7) {
  g.strokeStyle = color; g.fillStyle = color; g.lineWidth = 2;
  g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y1); g.stroke();
  const a = Math.atan2(y1 - y0, x1 - x0);
  g.beginPath();
  g.moveTo(x1, y1);
  g.lineTo(x1 - head * Math.cos(a - 0.4), y1 - head * Math.sin(a - 0.4));
  g.lineTo(x1 - head * Math.cos(a + 0.4), y1 - head * Math.sin(a + 0.4));
  g.closePath(); g.fill();
}

// ---------------------------------------------------------------- 宏观轨道视口（斜视 3D + 画家算法）
/**
 * 手写相机：主站局部系（right 轨道横向 / up 背离地心 / ẑ 轨道面法向，右手系）→ 屏幕。
 *
 * 旋转顺序 = 先 yaw（绕 up 轴），再 pitch（绕 right 轴），最后正交投影：
 *   a' =  a·cosψ + c·sinψ,  c' = −a·sinψ + c·cosψ      （ψ = yaw）
 *   b''=  b·cosθ − c'·sinθ,  d =  b·sinθ + c'·cosθ      （θ = pitch）
 * 屏幕只取 (a', b'')，深度 d 不参与成像，但正交投影下它仍然决定"谁挡谁"：斜视时 520 km 的
 * 轨道圈投影成椭圆，短半轴 (r·cosθ) 会小于地球半径，圈的一部落进地球圆盘里 —— 那一半必须
 * 被地球挡住，否则画面就变成"轨道从行星里穿过去"。所以 proj 把 d 一起返回，`drawMacro` 按
 * 远 → 地球 → 近 的顺序画（画家算法，不做逐像素深度缓冲，也不给地球加任何假阴影）。
 *
 * 面外分量先乘 Z_GAIN 再进 a'/c'（100 km 的系绳上 1 m/s 的冲击只有几十米的位移，同一比例尺
 * 下是 0.01 px 级别的，不放大在任何视野里都看不见）；**深度用真实 z**，放大倍数只该拉伸画面，
 * 不该左右遮挡判断。
 */
/** yaw/pitch 正交相机（宏观视口与系绳视口共用）：局部右手系 (a, b, c) → [屏幕 x, 屏幕 y, 深度]。 */
function orbitRot(cam) {
  const cy = Math.cos(cam.yaw), sy = Math.sin(cam.yaw);
  const cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch);
  return (a, b, c) => {
    const a1 = a * cy + c * sy, c1 = -a * sy + c * cy;
    return [a1, b * cp - c1 * sp, b * sp + c1 * cp];
  };
}

/** 通用拖拽轨道相机：pointer drag 改 cam.yaw/pitch（弧度），双击回到 cam0。 */
function wireOrbitDrag(canvas, cam, cam0) {
  let drag = null;
  canvas.addEventListener('pointerdown', (e) => {
    drag = { id: e.pointerId, x: e.clientX, y: e.clientY };
    if (canvas.setPointerCapture) canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!drag || e.pointerId !== drag.id) return;
    cam.yaw += (e.clientX - drag.x) * 0.008;
    cam.pitch = clamp(cam.pitch + (e.clientY - drag.y) * 0.008, -1.45, 1.45);
    drag.x = e.clientX; drag.y = e.clientY;
  });
  const end = (e) => { if (drag && e.pointerId === drag.id) drag = null; };
  canvas.addEventListener('pointerup', end);
  canvas.addEventListener('pointercancel', end);
  canvas.addEventListener('pointerleave', end);
  canvas.addEventListener('dblclick', () => { cam.yaw = cam0.yaw; cam.pitch = cam0.pitch; });
}

function macroProjector(s, W, H) {
  const hub = hubGeocentric(s);
  const hubR = Math.hypot(hub.x, hub.y) || 1;
  const down = { x: -hub.x / hubR, y: -hub.y / hubR };    // 指向地心
  const up = { x: -down.x, y: -down.y };
  const right = { x: -down.y, y: down.x };
  const span = 1100e3;                                    // 视口竖直覆盖 1100 km
  const sc = H / span;
  const rot3 = orbitRot(S.cam);                           // [屏幕 x, 屏幕 y, 相机深度 m]
  const [t0, t1] = rot3(0, -0.30 * span, 0);              // 相机目标 = 主站下方 0.30·span
  /** ECI (x, y) + 相对主站的 z（米）→ [画布 x, 画布 y, 相机深度 m]。 */
  const proj = (x, y, zRel = 0) => {
    const dx = x - hub.x, dy = y - hub.y;
    const a = dx * right.x + dy * right.y;
    const b = dx * up.x + dy * up.y;
    const [A, B] = rot3(a, b, zRel * Z_GAIN);             // 屏幕：面外位移放大 Z_GAIN 倍
    const depth = rot3(a, b, zRel)[2];                    // 深度：真实 z，不放大
    return [W / 2 + (A - t0) * sc, H / 2 - (B - t1) * sc, depth];
  };
  return { proj, sc, span, hub };
}

/** 一条屏幕折线按"是否被挡住"切成远/近若干段；翻转点用二分（8 步）细化到亚像素。 */
function splitHidden(pts, hidden) {
  const out = { far: [], near: [] };
  if (!pts.length) return out;
  let run = [pts[0]];
  let isFar = hidden(pts[0]);
  const flush = () => { if (run.length > 1) (isFar ? out.far : out.near).push(run); };
  for (let i = 1; i < pts.length; i++) {
    const a = pts[i - 1], b = pts[i];
    const hb = hidden(b);
    if (hb === isFar) { run.push(b); continue; }
    let lo = 0, hi = 1;                                   // 二分找 a→b 上的遮挡边界
    for (let k = 0; k < 8; k++) {
      const m = (lo + hi) / 2;
      const p = [a[0] + (b[0] - a[0]) * m, a[1] + (b[1] - a[1]) * m, a[2] + (b[2] - a[2]) * m];
      if (hidden(p) === isFar) lo = m; else hi = m;
    }
    const edge = [a[0] + (b[0] - a[0]) * hi, a[1] + (b[1] - a[1]) * hi, a[2] + (b[2] - a[2]) * hi];
    run.push(edge);
    flush();
    isFar = hb;
    run = [edge, b];
  }
  flush();
  return out;
}

/** 逐段 stroke 一串折线（每段独立 path，虚线样式因此不会跨段连起来）。 */
function strokeRuns(g, runs) {
  for (const run of runs) {
    g.beginPath();
    for (let i = 0; i < run.length; i++) {
      if (i) g.lineTo(run[i][0], run[i][1]); else g.moveTo(run[i][0], run[i][1]);
    }
    g.stroke();
  }
}

function drawMacro(s) {
  const { g, W, H } = views.macro;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#05070d'; g.fillRect(0, 0, W, H);

  const { proj, sc, span, hub } = macroProjector(s, W, H);

  // 地球：投影中心 + 圆盘半径 + 球心深度。正交投影下球的轮廓仍是圆，所以"被地球挡住"
  // 就近似成"屏幕点进了这个圆盘，且深度在球心之后"（平面近似，不逐像素求球面交点）。
  const [ex, ey, eDepth] = proj(0, 0, 0);
  const er = R_EARTH * sc;
  const hidden = S.noClip ? () => false
    : (p) => Math.hypot(p[0] - ex, p[1] - ey) < er && p[2] > eDepth;

  // ---- 轨道圈：先算全部采样点（带深度），再按遮挡切远/近
  const orbR = Math.hypot(s[5], s[6]);
  const ring = [];
  for (let k = 0; k <= 96; k++) {
    const th = (k / 96) * TAU;
    ring.push(proj(orbR * Math.cos(th), orbR * Math.sin(th), 0));
  }
  const ringRuns = splitHidden(ring, hidden);

  // (1) 远侧轨道弧：先画，落进圆盘的部分随后会被地球盖掉
  g.setLineDash([5, 5]); g.lineWidth = 1; g.strokeStyle = 'rgba(130,185,255,0.5)';
  strokeRuns(g, ringRuns.far);
  g.setLineDash([]);

  // (2) 地球圆盘 + 边缘
  const grad = g.createRadialGradient(ex, ey, er * 0.75, ex, ey, er);
  grad.addColorStop(0, '#0a2030'); grad.addColorStop(1, '#12436b');
  g.beginPath(); g.arc(ex, ey, er, 0, TAU); g.fillStyle = grad; g.fill();
  g.strokeStyle = '#4fa3d1'; g.lineWidth = 1.5; g.stroke();

  // (3) 近侧轨道弧：后画，正确地压在地球上（近半圈本来就该看得见）
  g.setLineDash([5, 5]); g.lineWidth = 1; g.strokeStyle = 'rgba(130,185,255,0.5)';
  strokeRuns(g, ringRuns.near);
  g.setLineDash([]);

  // (4) 系绳：只画没被挡住的部分，跨地平线处用二分插到边缘（消失在地平线上，不是停在半空）
  const nodes = [];
  for (let i = 0; i < NODES; i++) {
    nodes.push(proj(hub.x + nx(s, i), hub.y + ny(s, i), nz(s, i)));
  }
  const tetherRuns = splitHidden(nodes, hidden);
  g.lineJoin = 'round'; g.lineCap = 'round';
  g.strokeStyle = '#ffe08a'; g.lineWidth = 2;
  strokeRuns(g, tetherRuns.near);

  const tipP = nodes[NODES - 1], hubP = nodes[0];
  if (!hidden(tipP)) { g.fillStyle = '#7cf0a8'; g.beginPath(); g.arc(tipP[0], tipP[1], 3, 0, TAU); g.fill(); }
  if (!hidden(hubP)) { g.fillStyle = '#ffd166'; g.beginPath(); g.arc(hubP[0], hubP[1], 3.5, 0, TAU); g.fill(); }

  // 主站推力（量值来自 snapshot[15]，方向取质心速度方向，同样走斜视投影）
  const thrust = s[15];
  if (thrust > 0.5 && !hidden(hubP)) {
    const v = Math.hypot(s[7], s[8]) || 1;
    const [qx, qy] = proj(hub.x + (s[7] / v) * 1e3, hub.y + (s[8] / v) * 1e3, 0);
    const dl = Math.hypot(qx - hubP[0], qy - hubP[1]) || 1;
    const dx = (qx - hubP[0]) / dl, dy = (qy - hubP[1]) / dl;   // 屏幕上的单位方向
    const len = 16 + 30 * Math.min(thrust / 500, 1);
    arrow(g, hubP[0], hubP[1], hubP[0] + dx * len, hubP[1] + dy * len, '#ff9f43');
    g.fillStyle = '#ffb066'; g.font = '11px ui-monospace, monospace'; g.textAlign = 'left';
    g.fillText(`F ${thrust.toFixed(0)} N`,
      hubP[0] + dx * (len + 8) + (dx < 0 ? -34 : 2), hubP[1] + dy * (len + 8) + 4);
  }

  // 标注：高度 / 相机 / 面外放大倍数 + 比例尺
  const yawDeg = (S.cam.yaw * 180 / Math.PI).toFixed(0);
  const pitchDeg = (S.cam.pitch * 180 / Math.PI).toFixed(0);
  g.font = '11px ui-monospace, monospace'; g.textAlign = 'left'; g.fillStyle = '#9fd2ff';
  g.fillText(`主站高度 ${((s[48] - R_EARTH) / 1e3).toFixed(1)} km`, 8, 15);
  g.fillText(`质心 a ${s[9].toFixed(1)} km · e ${s[10].toFixed(5)}`, 8, 29);
  g.fillText(`斜视 yaw ${yawDeg}° pitch ${pitchDeg}° · 轨道圈 520 km（虚线）· 视野 ${(span / 1e3).toFixed(0)} km`, 8, 43);
  const barPx = 200e3 * sc;
  g.strokeStyle = '#9fd2ff'; g.lineWidth = 1;
  g.beginPath();
  g.moveTo(8, H - 10); g.lineTo(8 + barPx, H - 10);
  g.moveTo(8, H - 15); g.lineTo(8, H - 5); g.moveTo(8 + barPx, H - 15); g.lineTo(8 + barPx, H - 5);
  g.stroke();
  g.fillText('200 km', 8 + barPx + 6, H - 7);
  g.fillStyle = '#9fd2ff';
  g.fillText(`面外放大 ×${Z_GAIN} · max|z| ${maxAbsZ(s).toFixed(1)} m · 拖拽改视角（双击复位）`, 8, H - 22);
}

// ---------------------------------------------------------------- 随动系绳视口（等轴测·画"偏离弦"的量）
// 主站局部系：x 沿弦（主站 -> 末端）、y 面内法向、z 面外（snapshot 56..67 槽）。
// **画的是相对弦的偏离，不是绝对位置**：弦按弧长取
//     chord_i = hub + (s_i / s_tip)·(tip − hub)          s = 沿绳弧长（真实米）
//     dev_i   = node_i − chord_i  →  只取面内法向 / 面外两个分量
// 于是"未变形的弦"就是 x 轴本身（dev ≡ 0），曲线画在 (s_i, dev_y_i, dev_z_i) 上。
// 这样画面不随末端当时在哪而整体倾倒：任何相位都是"一条 x 轴 + 一条贴在它旁边的波浪线"。
// 放大倍数只作用在偏离轴上（Y ×Y_GAIN、Z ×Z_GAIN_T），x 保持真实弧长；三个轴各印各的倍数。
//
// 视觉结构（从下往上画）：
//   影子投影（x-y 面、x-z 面，细暗） -> 位移茎（弦上的 s_i -> 节点）
//   -> 弦与曲线之间的填充带（"积分"） -> x 轴（= 未变形的弦） -> 真实曲线（按 T/T_nom 上色）
//   -> 刻度/标签 -> 角上读数块。
function drawTether(s) {
  const { g, W, H } = views.tether;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#05070d'; g.fillRect(0, 0, W, H);

  // ---- 11 个节点在主站局部系里的真实坐标（米） + 沿绳弧长
  const ang = Math.atan2(ny(s, NODES - 1), nx(s, NODES - 1));
  const ca = Math.cos(-ang), sa = Math.sin(-ang);
  const L = Math.hypot(nx(s, NODES - 1), ny(s, NODES - 1)) || 1;
  const node = [];                                   // [沿弦投影, 面内法向, 面外]
  const arc = [0];
  for (let i = 0; i < NODES; i++) {
    const x = nx(s, i), y = ny(s, i);
    node.push([x * ca - y * sa, x * sa + y * ca, nz(s, i)]);
    if (i) {
      const a = node[i - 1], b = node[i];
      arc.push(arc[i - 1] + Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]));
    }
  }
  const sTip = arc[NODES - 1] || 1;

  // ---- 弦 = 两端点之间的直线；曲线的两个坐标就是相对弦的偏离分量
  const zTip = node[NODES - 1][2];
  const dev = node.map(([, y, z], i) => {
    const f = arc[i] / sTip;
    return [arc[i], y, z - zTip * f];                 // [s, dev_y, dev_z]
  });
  let maxAbsY = 0, maxAbsZ = 0, maxDev = 0;
  for (const [, dy, dz] of dev) {
    maxAbsY = Math.max(maxAbsY, Math.abs(dy));
    maxAbsZ = Math.max(maxAbsZ, Math.abs(dz));
    maxDev = Math.max(maxDev, Math.hypot(dy, dz));
  }

  // ---- 相机 + 定标：取景框 = x∈[0, s_tip] × dev_y ∈ ±Y_REF × dev_z ∈ ±Z_REF（固定参考值，
  //      不用瞬时值 —— 任何相位的缩放都一样，不会抽搐；偏离在两端恒为 0，所以框也包得住）
  const rot = orbitRot(S.cam3);
  const scene = (x, y, z) => rot(x, y * Y_GAIN, z * Z_GAIN_T);   // 真实米 -> 旋转后的夸张坐标
  const box = [];
  for (const bx of [0, sTip]) {
    for (const by of [-Y_REF, Y_REF]) {
      for (const bz of [-Z_REF, Z_REF]) box.push(scene(bx, by, bz));
    }
  }
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const [ax, ay] of box) {
    x0 = Math.min(x0, ax); x1 = Math.max(x1, ax);
    y0 = Math.min(y0, ay); y1 = Math.max(y1, ay);
  }
  const padX = 16, padY = 16;
  const sc = Math.min((W - 2 * padX) / Math.max(1, x1 - x0), (H - 2 * padY) / Math.max(1, y1 - y0));
  const midX = (x0 + x1) / 2, midY = (y0 + y1) / 2;
  /** 局部坐标（x=弧长, y=dev_y, z=dev_z）-> [画布 x, 画布 y, 深度]。 */
  const P = (x, y, z) => {
    const [A, B, d] = scene(x, y, z);
    return [W / 2 + (A - midX) * sc, H / 2 - (B - midY) * sc, d];
  };
  const N = (i) => P(...dev[i]);                     // 真实曲线上的点
  const A = (i) => P(arc[i], 0, 0);                  // 同一弧长处、弦（= x 轴）上的点

  // ---- (1) 影子投影（细、暗，画在填充带之下）：x-y 面 = 面内弯曲，x-z 面 = 面外
  const shadow = (pick, color) => {
    g.strokeStyle = color; g.lineWidth = 1; g.setLineDash([]);
    g.beginPath();
    for (let i = 0; i < NODES; i++) {
      const [px, py] = P(...pick(dev[i]));
      if (i) g.lineTo(px, py); else g.moveTo(px, py);
    }
    g.stroke();
  };
  shadow(([sv, dy]) => [sv, dy, 0], 'rgba(159,210,255,0.34)');   // x-y 面
  shadow(([sv, , dz]) => [sv, 0, dz], 'rgba(124,240,168,0.32)'); // x-z 面

  // ---- (1b) 位移茎（画在填充带之下）：从弦上的 s_i 连到节点本身，弦那一端加一个小点。
  //      "这个节点偏离多少、往哪个方向"直接读出来，不用对着色带估。
  {
    const stems = [];
    for (let i = 0; i < NODES; i++) {
      const a = A(i), b = N(i);
      if (Math.hypot(b[0] - a[0], b[1] - a[1]) >= 2) stems.push([a, b]);   // 太短的茎不画
    }
    g.setLineDash([]); g.lineWidth = 1;
    g.strokeStyle = 'rgba(159,210,255,0.55)';
    g.beginPath();
    for (const [a, b] of stems) { g.moveTo(a[0], a[1]); g.lineTo(b[0], b[1]); }
    g.stroke();
    g.fillStyle = 'rgba(159,210,255,0.75)';
    for (const [a] of stems) { g.beginPath(); g.arc(a[0], a[1], 1.1, 0, TAU); g.fill(); }
  }

  // ---- (2) 三维坐标轴（原点 = 主站）：X 就是弧长轴；Y / Z 是固定像素长的方向标
  const O = P(0, 0, 0);
  /** 带深色底的小标签：文字要压在线上，得有个底。 */
  const tag = (text, x, y, align = 'left', color = '#9fd2ff') => {
    g.font = '9px ui-monospace, monospace';
    const tw = g.measureText(text).width;
    let left = align === 'right' ? x - tw : align === 'center' ? x - tw / 2 : x;
    left = clamp(left, 3, Math.max(3, W - 3 - tw));
    g.fillStyle = 'rgba(5,7,13,0.75)';
    g.fillRect(left - 2, y - 8, tw + 4, 11);
    g.fillStyle = color; g.textAlign = 'left';
    g.fillText(text, left, y);
  };
  /** 从原点出发的屏幕单位方向 + 该方向上一段真实长度的投影长度。 */
  const dirOf = (x, y, z) => {
    const [ax, ay] = P(x, y, z);
    const dx = ax - O[0], dy = ay - O[1];
    const len = Math.hypot(dx, dy) || 1;
    return [dx / len, dy / len, len];
  };
  /** 一支带刻度的轴箭头（屏幕像素长度 pxLen）；标签默认在箭头尖，也可指定沿线比例 at 与垂距 perp。 */
  const axisArrow = (u, pxLen, label, at = 1, perp = 0) => {
    const [ux, uy] = u;
    const T = [O[0] + ux * pxLen, O[1] + uy * pxLen];
    g.setLineDash([]); g.strokeStyle = '#4d6a8c'; g.lineWidth = 1;
    g.beginPath(); g.moveTo(O[0], O[1]); g.lineTo(T[0], T[1]); g.stroke();
    arrow(g, T[0] - ux * 7, T[1] - uy * 7, T[0], T[1], '#4d6a8c', 6);
    g.strokeStyle = '#3d5a7c'; g.lineWidth = 1;
    for (const f of [0.25, 0.5, 0.75]) {
      const cx = O[0] + ux * pxLen * f, cy = O[1] + uy * pxLen * f;
      g.beginPath();
      g.moveTo(cx + uy * 3, cy - ux * 3);
      g.lineTo(cx - uy * 3, cy + ux * 3);
      g.stroke();
    }
    // 标签锚点：默认在箭头尖，沿线偏移 at（比例）与垂距 perp（px，正 = 方向左侧/下方）
    const ax0 = O[0] + ux * pxLen * at - uy * perp;
    const ay0 = O[1] + uy * pxLen * at + ux * perp;
    const align = at < 1 ? 'left' : ux > 0.35 ? 'left' : ux < -0.35 ? 'right' : 'center';
    tag(label, ax0 + (at < 1 ? 0 : ux * 10), ay0 + (at < 1 ? 0 : uy * 10 + 3), align);
  };
  const uX = dirOf(sTip, 0, 0);
  axisArrow(uX, uX[2] * 0.98, `X ${(sTip / 1e3).toFixed(1)} km（真实）`);   // 标签放在轴尖右侧（图外）
  axisArrow(dirOf(0, 1, 0), 34, `Y 面内弯曲 ×${Y_GAIN}`);
  axisArrow(dirOf(0, 0, 1), 52, `Z 面外 ×${Z_GAIN_T}`);
  tag('主站', O[0] - 4, O[1] + 16, 'right', '#7f9cbd');
  {   // x 轴就是未变形的弦：在中段、轴线下方标一句（色带主要在轴的另一侧）
    const [px, py] = P(sTip * 0.55, 0, 0);
    const d = dirOf(sTip, 0, 0);
    tag('弦 = x 轴（未变形）', px - d[1] * 18, py + d[0] * 18 + 3, 'left', '#7f9cbd');
  }

  // ---- (3) 弦（x 轴）与曲线之间的填充带（"积分"：偏离读成面积）
  g.beginPath();
  for (let i = 0; i < NODES; i++) {
    const [px, py] = A(i);
    if (i) g.lineTo(px, py); else g.moveTo(px, py);
  }
  for (let i = NODES - 1; i >= 0; i--) {
    const [px, py] = N(i);
    g.lineTo(px, py);
  }
  g.closePath();
  g.fillStyle = 'rgba(255,224,138,0.30)';             // 半透明：底下的影子和茎还看得见
  g.fill();

  // ---- (4) x 轴（未变形的弦）：一条直线，细、灰
  g.strokeStyle = 'rgba(159,210,255,0.55)'; g.lineWidth = 1; g.setLineDash([]);
  g.beginPath();
  g.moveTo(A(0)[0], A(0)[1]);
  g.lineTo(A(NODES - 1)[0], A(NODES - 1)[1]);
  g.stroke();

  // ---- (5) 真实曲线：按张力上色，按深度从远到近画（近侧压住远侧）
  const segs = [];
  for (let i = 0; i < SEGS; i++) {
    const a = N(i), b = N(i + 1);
    segs.push({ i, a, b, depth: (a[2] + b[2]) / 2 });
  }
  segs.sort((p, q) => q.depth - p.depth);
  g.lineCap = 'round'; g.lineJoin = 'round';
  for (const { i, a, b } of segs) {
    const st = tensionStyle(segRatio(s, i));
    g.setLineDash(st.dash); g.strokeStyle = st.color; g.lineWidth = st.width;
    g.beginPath(); g.moveTo(a[0], a[1]); g.lineTo(b[0], b[1]); g.stroke();
  }
  g.setLineDash([]);

  // 节点
  for (let i = 0; i < NODES; i++) {
    const [x, y] = N(i);
    g.fillStyle = i === 0 ? '#ffd166' : i === NODES - 1 ? '#7cf0a8' : '#9fd2ff';
    g.beginPath(); g.arc(x, y, i === 0 || i === NODES - 1 ? 4 : 2.4, 0, TAU); g.fill();
  }

  // ---- (6) 数值标注：每段 kN（画布窄时隔段标；太挤就不标，真值在折线颜色/HUD/快照里）
  g.font = '9px ui-monospace, monospace'; g.textAlign = 'center'; g.fillStyle = '#c8dcf5';
  const step = W >= 380 ? 1 : 2;
  let lastLabel = null;
  for (let i = 0; i < SEGS; i += step) {
    const a = N(i), b = N(i + 1);
    if (Math.hypot(b[0] - a[0], b[1] - a[1]) < 16) continue;
    const lx = (a[0] + b[0]) / 2, ly = (a[1] + b[1]) / 2 - 6;
    if (lastLabel && Math.hypot(lx - lastLabel[0], ly - lastLabel[1]) < 26) continue;
    g.fillText((s[38 + i] / 1e3).toFixed(1), lx, ly);
    lastLabel = [lx, ly];
  }
  g.textAlign = 'left';

  // ---- (7) 角上的读数块（真实米；关掉面外场景时 dev_z 恒为 0，这里就是 0.000 m）
  const lines = [
    `面内 max|y| = ${maxAbsY.toFixed(3)} m`,
    `面外 max|z| = ${maxAbsZ.toFixed(3)} m`,
    `最大偏离 = ${maxDev.toFixed(3)} m`,
    `X 真实 · Y ×${Y_GAIN} · Z ×${Z_GAIN_T}`,
  ];
  g.font = '10px ui-monospace, monospace';
  const bw = Math.max(...lines.map((t) => g.measureText(t).width)) + 12;
  const bh = lines.length * 12 + 8;
  g.fillStyle = 'rgba(5,7,13,0.72)';
  g.fillRect(4, 4, bw, bh);
  g.strokeStyle = 'rgba(90,130,180,0.35)'; g.lineWidth = 1;
  g.strokeRect(4.5, 4.5, bw - 1, bh - 1);
  g.fillStyle = '#9fd2ff';
  lines.forEach((t, k) => g.fillText(t, 10, 16 + k * 12));
}

// ---------------------------------------------------------------- 末端 2 km 视场
function drawScope(s, now) {
  const { g, W, H } = views.scope;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#05070d'; g.fillRect(0, 0, W, H);

  const ang = Math.atan2(ny(s, NODES - 1), nx(s, NODES - 1));
  const ca = Math.cos(-ang), sa = Math.sin(-ang);
  const L = Math.hypot(nx(s, NODES - 1), ny(s, NODES - 1)) || 1;
  const half = 1000;                                  // 半宽 1 km -> 2 km × 2 km
  const sc = Math.min(W, H) / (2 * half);
  const P = (i) => {
    const x = nx(s, i), y = ny(s, i);
    const rx = x * ca - y * sa, ry = x * sa + y * ca;
    return [W / 2 + (rx - L) * sc, H / 2 - ry * sc];   // 末端居中
  };

  // 100 m 网格（每 500 m 加重）
  for (let d = -half; d <= half; d += 100) {
    const heavy = d % 500 === 0;
    g.strokeStyle = heavy ? 'rgba(110,165,225,0.28)' : 'rgba(90,140,200,0.13)';
    g.lineWidth = 1;
    g.beginPath();
    g.moveTo(W / 2 + d * sc, 0); g.lineTo(W / 2 + d * sc, H);
    g.moveTo(0, H / 2 + d * sc); g.lineTo(W, H / 2 + d * sc);
    g.stroke();
  }

  // 最后两段（裁剪到窗口内）
  g.save();
  g.beginPath(); g.rect(0, 0, W, H); g.clip();
  g.lineCap = 'round';
  for (let i = NODES - 3; i < NODES - 1; i++) {
    const st = tensionStyle(segRatio(s, i));
    const [x0, y0] = P(i), [x1, y1] = P(i + 1);
    g.strokeStyle = st.color; g.lineWidth = 2.4;
    g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y1); g.stroke();
  }
  for (let i = NODES - 3; i < NODES; i++) {
    const [x, y] = P(i);
    g.fillStyle = i === NODES - 1 ? '#7cf0a8' : '#9fd2ff';
    g.beginPath(); g.arc(x, y, i === NODES - 1 ? 4.5 : 3, 0, TAU); g.fill();
  }
  g.restore();

  // 末端十字准星
  g.strokeStyle = 'rgba(124,240,168,0.55)'; g.lineWidth = 1;
  g.beginPath();
  g.moveTo(W / 2 - 10, H / 2); g.lineTo(W / 2 + 10, H / 2);
  g.moveTo(W / 2, H / 2 - 10); g.lineTo(W / 2, H / 2 + 10);
  g.stroke();

  // 捕获/抛载闪光
  if (S.flash) {
    const e = (now - S.flash.t) / 1400;
    if (e < 1) {
      g.strokeStyle = `rgba(255,214,102,${(1 - e).toFixed(3)})`;
      g.lineWidth = 2 + 3 * (1 - e);
      g.beginPath(); g.arc(W / 2, H / 2, 14 + 70 * e, 0, TAU); g.stroke();
      g.fillStyle = `rgba(255,235,180,${(1 - e).toFixed(3)})`;
      g.font = 'bold 12px ui-monospace, monospace'; g.textAlign = 'center';
      g.fillText(S.flash.kind, W / 2, H / 2 - 26 - 10 * e);
    } else {
      S.flash = null;
    }
  }

  g.textAlign = 'left'; g.font = '10px ui-monospace, monospace'; g.fillStyle = '#7f9cbd';
  g.fillText(`末端 2 km × 2 km · 网格 100 m`, 6, 14);
  g.textAlign = 'right';
  g.fillStyle = '#c8dcf5';
  g.fillText(`T ${(s[38 + SEGS - 1] / 1e3).toFixed(1)} / ${(s[38 + SEGS - 2] / 1e3).toFixed(1)} kN`, W - 6, 14);
}

// ---------------------------------------------------------------- 滚动图表
const STRIPS = [
  { title: 'T_hub', unit: 'kN', note: '主站张力',
    val: (r) => r.thub / 1e3, fmt: (v) => v.toFixed(1), color: '#ffd166',
    ref: (s) => s[2] / 1e3, refFmt: (v) => `t_nom ${v.toFixed(1)}`, refColor: 'rgba(255,209,102,0.55)' },
  { title: 'L0', unit: 'm', note: '段 0 原长（放缆量）',
    val: (r) => r.l0, fmt: (v) => v.toFixed(2), color: '#7cf0a8',
    ref: (s) => s[4], refFmt: (v) => `l0_ref ${v.toFixed(1)}`, refColor: 'rgba(124,240,168,0.55)' },
  { title: 'e 偏心率', unit: '', note: '0 = 圆轨道；捕获后会跳一档',
    val: (r) => r.ecc, fmt: (v) => v.toFixed(5), color: '#9fd2ff',
    ref: () => 0, refFmt: () => '0（圆轨道）', refColor: 'rgba(159,210,255,0.5)' },
];

function drawCharts(now, s) {
  const { g, W, H } = views.chart;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#080c15'; g.fillRect(0, 0, W, H);
  // 按“样本序号”铺满整条 strip，而不是按墙钟窗口：演示里速度可 1×/5×/20×，
  // 每帧推进的仿真时间差 20 倍，用墙钟做横轴会把曲线挤成右侧一撮竖线。
  const n = S.hist.length;
  const xAt = (i) => 8 + (W - 16) * (n > 1 ? i / (n - 1) : 1);
  const HDR = 15;                                   // 顶部说明带
  const hStrip = (H - HDR) / STRIPS.length;
  g.font = '10px ui-monospace, monospace';

  // 顶部一行：这张图怎么读（横轴是采样帧数，不是墙钟）
  g.textAlign = 'left';
  g.fillStyle = '#7f9cbd';
  g.fillText(`示波器 · 三条独立自动量程（只看形状/相对变化，高度不可跨条比较）· 横轴 = 最近 ${n} 帧采样（不是墙钟）`, 8, 11);
  g.strokeStyle = '#152238'; g.lineWidth = 1;
  g.beginPath(); g.moveTo(4, HDR - 0.5); g.lineTo(W - 4, HDR - 0.5); g.stroke();

  STRIPS.forEach((st, k) => {
    const top = HDR + k * hStrip, h = hStrip - 4;
    let lo = Infinity, hi = -Infinity;
    for (const r of S.hist) {
      const v = st.val(r);
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
    if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
    if (hi - lo < 1e-9) { const m = Math.abs(hi) || 1; lo -= m * 1e-3; hi += m * 1e-3; }
    const pad = (hi - lo) * 0.12;
    lo -= pad; hi += pad;

    g.strokeStyle = '#152238'; g.lineWidth = 1;
    g.strokeRect(4.5, top + 0.5, W - 9, h);

    // 参考线（t_nom / l0_ref / 圆轨道 0）：落在量程外就贴边画成灰色并注明
    const ref = st.ref ? st.ref(s) : null;
    if (ref !== null && Number.isFinite(ref)) {
      const inRange = ref >= lo && ref <= hi;
      const yRef = top + 4 + (h - 8) * (1 - (clamp(ref, lo, hi) - lo) / (hi - lo));
      g.save();
      g.setLineDash([3, 4]); g.lineWidth = 1;
      g.strokeStyle = inRange ? st.refColor : 'rgba(127,156,189,0.6)';
      g.beginPath(); g.moveTo(8, yRef); g.lineTo(W - 8, yRef); g.stroke();
      g.restore();
      g.font = '10px ui-monospace, monospace';
      g.textAlign = 'left';
      const txt = st.refFmt(ref) + (inRange ? '' : '（超出量程）');
      const ly = yRef < top + 13 ? yRef + 10 : yRef - 3;              // 贴顶时标到线下
      g.fillStyle = 'rgba(8,12,21,0.82)';                            // 参考线标签也给个底片
      g.fillRect(10, ly - 9, g.measureText(txt).width + 4, 12);
      g.fillStyle = inRange ? st.refColor : 'rgba(127,156,189,0.85)';
      g.fillText(txt, 12, ly);
    }
    g.setLineDash([]);

    // 折线（按像素抽稀）
    g.strokeStyle = st.color; g.lineWidth = 1.5;
    g.beginPath();
    let lastX = -1e9, isFirst = true;
    for (let i = 0; i < n; i++) {
      const r = S.hist[i];
      const x = xAt(i);
      if (x - lastX < 1 && !isFirst) continue;
      const y = top + 4 + (h - 8) * (1 - (st.val(r) - lo) / (hi - lo));
      if (isFirst) { g.moveTo(x, y); isFirst = false; } else g.lineTo(x, y);
      lastX = x;
    }
    g.stroke();

    // 标题 + 一句话含义 / 当前值 / min-max 标签（画在折线之上）
    const cur = S.hist.length ? st.val(S.hist[S.hist.length - 1]) : lo;
    g.font = '10px ui-monospace, monospace';
    g.textAlign = 'left';
    const name = `${st.title} ${st.unit} ${st.note}`;
    const nowTxt = `now ${st.fmt(cur)}`;
    // 说明行可能压在曲线上：先铺一块和面板同色的底片（"chip"），别让曲线穿过文字
    g.fillStyle = 'rgba(8,12,21,0.82)';
    g.fillRect(6, top + 2, g.measureText(name).width + g.measureText(nowTxt).width + 16, 12);
    g.fillStyle = '#7f9cbd';
    g.fillText(name, 8, top + 11);
    g.fillStyle = st.color;
    g.fillText(nowTxt, 8 + g.measureText(name).width + 10, top + 11);
    g.textAlign = 'right';
    g.fillStyle = 'rgba(127,156,189,0.85)';
    g.fillText(`max ${st.fmt(hi)}`, W - 8, top + 11);
    g.fillText(`min ${st.fmt(lo)}`, W - 8, top + h - 4);
    g.fillStyle = '#4d6a8c';
    // 横轴按样本序号铺满，这里标注窗口里保留了多少帧
    g.fillText(`${n} 帧`, W - 8, top + h / 2 + 3);
    g.textAlign = 'left';
  });
}

// ---------------------------------------------------------------- 数据记录 / HUD
function record(now, s) {
  S.zPeak = Math.max(S.zPeak, maxAbsZ(s));            // 面外峰值：HUD 会印，重置清零
  S.hist.push({ w: now, t: s[0], thub: s[1], l0: s[3], ecc: s[10] });
  // 只按样本数裁剪：墙钟裁剪会让高倍速下的曲线被清空（20× 时一帧 = 10 s 仿真）
  while (S.hist.length > HISTORY_SAMPLES) S.hist.shift();
}

function hudText(s) {
  let tmin = Infinity, tmax = 0;
  for (let i = 0; i < SEGS; i++) { tmin = Math.min(tmin, s[38 + i]); tmax = Math.max(tmax, s[38 + i]); }
  return `t = ${s[0].toFixed(2)} s   T_hub = ${(s[1] / 1e3).toFixed(1)} kN (${s[51].toFixed(3)} T_nom)   `
    + `T_min = ${(tmin / 1e3).toFixed(1)} kN   T_max = ${(tmax / 1e3).toFixed(1)} kN\n`
    + `payload = ${s[14].toFixed(0)} kg   captured = ${s[12] ? '是' : '否'}   released = ${s[13] ? '是' : '否'}   `
    + `主站高度 = ${((s[48] - R_EARTH) / 1e3).toFixed(1)} km   a_alt = ${s[9].toFixed(2)} km   e = ${s[10].toFixed(5)}   `
    + `F_hub = ${s[15].toFixed(0)} N   v_tip = ${s[11].toFixed(1)} m/s   L0 = ${s[3].toFixed(2)} m\n`
    + `面外场景 = ${S.oop ? `开（法向冲击 ${OOP_VZ.toFixed(1)} m/s）` : '关'}   `
    + `max|z| = ${maxAbsZ(s).toFixed(2)} m（本次峰值 ${S.zPeak.toFixed(2)} m）   z_tip = ${nz(s, NODES - 1).toFixed(2)} m   `
    + `面外放大 = ×${Z_GAIN}   yaw/pitch = ${(S.cam.yaw * 180 / Math.PI).toFixed(0)}°/${(S.cam.pitch * 180 / Math.PI).toFixed(0)}°`;
}

function detectEvents(s, now) {
  if ((s[12] && !S.prevCap) || s[14] > S.prevPay + 1) {
    S.flash = { kind: `捕获 (${(s[14] / 1e3).toFixed(1)} t)`, t: now };
  } else if (s[13] && !S.prevRel) {
    S.flash = { kind: `抛载 (${((S.prevPay - s[14]) / 1000).toFixed(1)} t)`, t: now };
  }
  S.prevCap = s[12]; S.prevRel = s[13]; S.prevPay = s[14];
}

// ---------------------------------------------------------------- 控制 + 自动化 API
function applyControls() {
  S.be.setControls($('chk-spinal').checked, $('chk-cerebellum').checked, $('chk-brain').checked);
}

function sampleNow() {
  const s = S.sampleBuf;
  let tmin = Infinity, tmax = 0;
  for (let i = 0; i < SEGS; i++) { tmin = Math.min(tmin, s[38 + i]); tmax = Math.max(tmax, s[38 + i]); }
  return {
    f: S.frames, t: +s[0].toFixed(2), thub: +(s[1] / 1e3).toFixed(2), tnom: +(s[2] / 1e3).toFixed(2),
    tmin: +(tmin / 1e3).toFixed(2), tmax: +(tmax / 1e3).toFixed(2),
    alt: +((s[48] - R_EARTH) / 1e3).toFixed(2), a_alt: +s[9].toFixed(2), ecc: +s[10].toFixed(5),
    tipv: +s[11].toFixed(1), payload: Math.round(s[14]), captured: s[12], released: s[13],
    thrust: Math.round(s[15]),
    zmax: +maxAbsZ(s).toFixed(2), zpeak: +S.zPeak.toFixed(2),
    ztip: +nz(s, NODES - 1).toFixed(2), oop: S.oop ? 1 : 0,
  };
}

const shots = () => Object.fromEntries(Object.entries(views).map(([k, v]) => [k, v.canvas.toDataURL('image/png')]));

// ---------------------------------------------------------------- 后端：wasm 直读 / 原生 SSE
function wasmBackend(ex, sim) {
  return {
    kind: 'wasm',
    step(n) { if (S.running) ex.sim_step_n(sim, n); },
    // 每次取快照前都过一次长度校验（很便宜）：长度漂了就立刻抛，而不是画错位的量
    snapshot: () => new Float64Array(ex.memory.buffer, ex.sim_snapshot_ptr(sim) >>> 0, checkSnapLen(ex, sim)),
    capture: (m, dx, dy) => ex.sim_capture(sim, m, dx, dy),
    release: (m) => ex.sim_release(sim, m),
    setControls: (sp, ce, br) => ex.sim_set_controls(sim, sp ? 1 : 0, ce ? 1 : 0, br ? 1 : 0),
    setAutoCapture: (on) => ex.sim_set_auto_capture(sim, on ? 1 : 0),
    setSpeed: () => {},
    setPaused: () => {},
    reset: () => ex.sim_reset(sim),
    // 面外场景：复位到平衡态 + 零净动量法向冲击（vz = 0 就是纯复位）
    kickOutOfPlane: (vz) => ex.sim_kick_out_of_plane(sim, vz),
    free: () => { try { ex.sim_free(sim); } catch { /* 卸载时忽略 */ } },
  };
}

/** 场景重开（重置 / 切面外开关）时要一起清掉的页内状态。 */
function clearSceneState() {
  S.hist.length = 0; S.flash = null; S.prevCap = S.prevRel = S.prevPay = 0; S.zPeak = 0;
}

const api = {
  frames: () => S.frames,
  hud: () => hudEl.textContent,
  sample: sampleNow,
  shots,
  errors: () => S.errors,
  setRunning(on) {
    S.running = !!on;
    $('btn-play').textContent = on ? '暂停' : '播放';
    S.be?.setPaused?.(!S.running);
  },
  setSpeed(x) {
    S.steps = SPEEDS[x] || 50;
    $('sel-speed').value = String(x);
    S.be?.setSpeed?.(Number(x) || 1);
  },
  setControls(patch) {
    for (const k of ['spinal', 'cerebellum', 'brain']) {
      if (k in patch) $('chk-' + k).checked = !!patch[k];
    }
    applyControls();
  },
  setAutoCapture(on) { S.be.setAutoCapture(on); },
  capture(kg = 2000, dvx = 0, dvy = 0) { S.be.capture(kg, dvx, dvy); },
  release(kg = 2000) { S.be.release(kg); },
  /**
   * 面外场景开关：复位到平衡态；`on` 时再施加与 CLI `--out-of-plane` 一致的零净动量法向冲击
   * （末端 +1 m/s、主站 −1 m/s·m_tip/m_hub）。关掉就是回到平面演示。默认关。
   */
  setOutOfPlane(on) {
    S.oop = !!on;
    $('chk-oop').checked = S.oop;
    clearSceneState();
    S.be.kickOutOfPlane(S.oop ? OOP_VZ : 0);      // vz = 0 就是纯复位（回到平面演示）
  },
  reset() {
    clearSceneState();
    // 面外场景下“重置”要回到同一条面外初值（sim_reset 不含冲击，所以这里按开关补一次）
    if (S.oop) S.be.kickOutOfPlane(OOP_VZ); else S.be.reset();
  },
};
window.__skyhook = api;

function wireControls() {
  $('btn-play').addEventListener('click', () => api.setRunning(!S.running));
  $('sel-speed').addEventListener('change', (e) => api.setSpeed(Number(e.target.value)));
  $('btn-capture').addEventListener('click', () => api.capture(2000, -40, 30));
  $('btn-rel2').addEventListener('click', () => api.release(2000));
  $('btn-rel5').addEventListener('click', () => api.release(5000));
  $('btn-reset').addEventListener('click', () => api.reset());
  $('chk-oop').addEventListener('change', (e) => api.setOutOfPlane(e.target.checked));
  for (const k of ['spinal', 'cerebellum', 'brain']) $('chk-' + k).addEventListener('change', applyControls);
  wireOrbitDrag(views.macro.canvas, S.cam, CAM0);
  wireOrbitDrag(views.tether.canvas, S.cam3, CAM3);
}

// ---------------------------------------------------------------- headless 验证钩子
// 只在使用 ?verify=<报告地址> 打开时生效：跑固定帧数 -> 采 HUD/时间序列/各视口 PNG -> POST 回服务端。
let harnessTick = () => {};

function installHarness() {
  const q = new URLSearchParams(location.search);
  const url = q.get('verify');
  if (!url) return;
  const label = q.get('label') || q.get('scenario') || 'run';
  const scenario = q.get('scenario') || 'default';
  const frames = Math.max(6, Number(q.get('frames')) || 45);
  if (q.get('speed')) api.setSpeed(Number(q.get('speed')));

  const PRESETS = { brain_off: { brain: false }, spinal_off: { spinal: false }, cerebellum_off: { cerebellum: false } };
  if (PRESETS[scenario]) api.setControls(PRESETS[scenario]);
  if (scenario === 'capture_now') api.setAutoCapture(false);   // 手动捕获前不要自动捕获

  // 场景动作表：按帧预算的比例点触发，走真实控件（ui_click 就是点 DOM 按钮）
  const CLICK = (id) => () => $(id).click();
  const ACTIONS = {
    release: [[0.55, () => api.release(2000)]],
    capture_now: [[0.5, () => api.capture(2000, -40, 30)]],
    oop: [[0.05, CLICK('chk-oop')]],                               // 面外场景：复位 + 法向 1 m/s 冲击
    ui_click: [
      [0.3, CLICK('btn-play')],                                    // 暂停
      [0.4, CLICK('btn-play')],                                    // 继续
      [0.5, CLICK('btn-capture')],                                 // 立即捕获 2 t
      [0.65, CLICK('btn-rel2')],                                   // 抛载 2 t
      [0.8, () => { $('sel-speed').value = '5'; $('sel-speed').dispatchEvent(new Event('change')); }],
      [0.9, CLICK('btn-reset')],                                   // 重置
    ],
  };
  const queue = (ACTIONS[scenario] || []).map(([f, fn]) => [Math.round(frames * f), fn]);

  const samples = [];
  const marks = [0.2, 0.4, 0.55, 0.7, 0.85].map((f) => Math.max(1, Math.round(frames * f)));
  let done = false;

  harnessTick = () => {
    if (done) return;
    while (marks.length && S.frames >= marks[0]) { marks.shift(); samples.push(sampleNow()); }
    while (queue.length && S.frames >= queue[0][0]) queue.shift()[1]();
    if (S.frames < frames) return;
    done = true;
    samples.push(sampleNow());
    const body = JSON.stringify({
      label, scenario, frames: S.frames, hud: hudEl.textContent, samples,
      errors: S.errors, shots: shots(),
    });
    fetch(url, { method: 'POST', mode: 'no-cors', body })
      .then(() => {
        statusEl.textContent = `harness: posted ${label} (${body.length} B)`;
        parent.postMessage('verify:' + label, '*');
      })
      .catch((e) => { S.sendError = String(e); err('harness-post', String(e)); });
  };
}

// ---------------------------------------------------------------- 主循环
function frame(now) {
  try {
    S.be.step(S.steps);
    const s = snapshot();
    S.frames++;
    copySample(s);                              // 长度不符就抛（见 copySample）
    detectEvents(s, now);
    record(now, s);
    drawMacro(s);
    drawTether(s);
    drawScope(s, now);
    drawCharts(now, s);   // 参考线要读当前 t_nom / l0_ref
    hudEl.textContent = hudText(s);
    statusEl.textContent = `#${S.frames} · ${S.steps} 步/帧 · ${S.running ? '运行' : '暂停'} · wasm`;
    harnessTick(now);
  } catch (e) {
    statusEl.textContent = 'ERROR: ' + (e && e.message ? e.message : e);
    statusEl.className = 'err';
    err('loop', (e && e.stack) || String(e));
    return;                                   // 出错后停帧，避免刷屏
  }
  requestAnimationFrame(frame);
}

async function boot() {
  {
    const { instance } = await loadWasm();
    const ex = instance.exports;
    for (const k of ['sim_new', 'sim_free', 'sim_reset', 'sim_step_n', 'sim_capture', 'sim_release',
      'sim_set_controls', 'sim_set_auto_capture', 'sim_snapshot_ptr', 'sim_snapshot_len',
      'sim_kick_out_of_plane']) {
      if (typeof ex[k] !== 'function') throw new Error('wasm 缺少导出 ' + k);
    }
    S.ex = ex;
    S.sim = ex.sim_new();
    if (!S.sim) throw new Error('sim_new 返回空句柄');
    // 先校验快照长度（56 槽旧前缀 + 11 个节点 z = 67），再谈后面的采样缓冲
    checkSnapLen(ex, S.sim);
    S.be = wasmBackend(ex, S.sim);
    addEventListener('pagehide', () => S.be.free());
  }

  initViews();
  wireControls();
  applyControls();
  api.setRunning(true);
  api.setSpeed(Number($('sel-speed').value) || 1);
  const q = new URLSearchParams(location.search);
  if (q.get('oop')) api.setOutOfPlane(true);    // ?oop=1：一开局就是面外场景（默认关）
  // 验证钩子（正常浏览用不到）：?cam=<yaw>,<pitch>（度）给定初始相机，
  // ?noclip=1 关掉画家算法，用来对同一帧做"有/无遮挡排序"的像素 A/B。
  const camArg = (q.get('cam') || '').split(',').map(Number);
  if (camArg.length === 2 && camArg.every(Number.isFinite)) {
    S.cam.yaw = camArg[0] * Math.PI / 180;
    S.cam.pitch = camArg[1] * Math.PI / 180;
  }
  S.noClip = !!q.get('noclip');
  installHarness();
  requestAnimationFrame(frame);               // 先画一帧再等 rAF 节奏
}

boot().catch((e) => {
  const msg = (e && e.message) ? e.message : String(e);
  hudEl.textContent = 'ERROR: ' + msg;
  hudEl.style.color = '#ff7f7f';
  statusEl.textContent = '引导失败: ' + msg;
  statusEl.className = 'err';
  err('boot', (e && e.stack) || String(e));
  consoleError(e);
});
