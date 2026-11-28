// web/app.js — RFC-0001 Phase 3 浏览器演示：零构建 ES module，直接吃 skyhook-wasm 的裸 C ABI。
//
// 快照（56 个 f64，每次调用后刷新）：
//   [0] t  [1] T_hub  [2] T_nom  [3] L0  [4] l0_ref  [5,6] CM 位置  [7,8] CM 速度
//   [9] a_alt(km)  [10] e  [11] 末端速度  [12] captured  [13] released  [14] 载荷质量
//   [15] 主站推力  [16..38) 11 个节点 (x,y) 相对主站  [38..48) 10 段张力
//   [48] 主站半径  [49] 末端半径  [50] 末端角  [51] T_hub/T_nom  [52..55) 三层开关  [55] 末端质量

const WASM_URL = 'skyhook_wasm.wasm';
// 数据源：缺省走浏览器内 wasm（发布物/单文件版）；?src=native 时由 skyhook-serve 推流。
const QS = new URLSearchParams(location.search);
const SRC = QS.get('src') === 'native' ? 'native' : 'wasm';
const NATIVE_MODE = QS.get('mode') === 'long' ? 'long' : 'short';
const R_EARTH = 6.371e6;                 // 与 skyhook-core::physics 一致
const SPEEDS = { 1: 50, 5: 250, 20: 1000 }; // 每帧物理步数（dt = 10 ms/步）
const HISTORY_MS = 30_000;               // （保留）墙钟参考
const HISTORY_SAMPLES = 240;             // 图表保留的样本数（横轴按样本序号铺满）
const BEND_GAIN = 50;                    // 随动视角的法向弯曲放大倍数
const TAU = Math.PI * 2;
const NODES = 11, SEGS = 10;

const $ = (id) => document.getElementById(id);
const hudEl = $('hud'), statusEl = $('status');

const S = {
  ex: null, sim: 0, frames: 0, running: true, steps: 50,
  hist: [], errors: [], sendError: '',
  prevCap: 0, prevRel: 0, prevPay: 0, flash: null,
  sampleBuf: new Float64Array(56),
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

function hexToF64(hex) {
  const n = hex.length >> 1;
  if (n !== 56 * 8) throw new Error('快照长度不对: ' + n + ' 字节');
  const bytes = new Uint8Array(n);
  for (let i = 0; i < n; i++) bytes[i] = parseInt(hex.substr(i * 2, 2), 16);
  return new Float64Array(bytes.buffer);
}

const nx = (s, i) => s[16 + 2 * i];
const ny = (s, i) => s[17 + 2 * i];
const segRatio = (s, i) => (s[2] > 0 ? s[38 + i] / s[2] : 0);
const clamp = (v, a, b) => Math.min(b, Math.max(a, v));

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

// ---------------------------------------------------------------- 宏观轨道视口
function drawMacro(s) {
  const { g, W, H } = views.macro;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#05070d'; g.fillRect(0, 0, W, H);

  const hub = hubGeocentric(s);
  const hubR = Math.hypot(hub.x, hub.y) || 1;
  const down = { x: -hub.x / hubR, y: -hub.y / hubR };   // 指向地心
  const up = { x: -down.x, y: -down.y };
  const right = { x: -down.y, y: down.x };
  const span = 1100e3;                                   // 视口竖直覆盖 1100 km
  const sc = H / span;
  const cam = { x: hub.x + down.x * 0.30 * span, y: hub.y + down.y * 0.30 * span };
  const proj = (x, y) => {
    const dx = x - cam.x, dy = y - cam.y;
    return [W / 2 + (dx * right.x + dy * right.y) * sc, H / 2 - (dx * up.x + dy * up.y) * sc];
  };

  // 地球（同一比例尺）+ 520 km 轨道圈；地心就是地心惯性系原点
  const [ex, ey] = proj(0, 0);
  const er = R_EARTH * sc;
  const grad = g.createRadialGradient(ex, ey, er * 0.75, ex, ey, er);
  grad.addColorStop(0, '#0a2030'); grad.addColorStop(1, '#12436b');
  g.beginPath(); g.arc(ex, ey, er, 0, TAU); g.fillStyle = grad; g.fill();
  g.strokeStyle = '#4fa3d1'; g.lineWidth = 1.5; g.stroke();

  const orbR = Math.hypot(s[5], s[6]) * sc;
  g.setLineDash([5, 5]); g.lineWidth = 1; g.strokeStyle = 'rgba(130,185,255,0.5)';
  g.beginPath(); g.arc(ex, ey, orbR, 0, TAU); g.stroke(); g.setLineDash([]);

  // 系绳（11 节点折线，同一比例尺）
  g.lineJoin = 'round'; g.lineCap = 'round';
  g.strokeStyle = '#ffe08a'; g.lineWidth = 2;
  g.beginPath();
  for (let i = 0; i < NODES; i++) {
    const [px, py] = proj(hub.x + nx(s, i), hub.y + ny(s, i));
    if (i) g.lineTo(px, py); else g.moveTo(px, py);
  }
  g.stroke();
  const [tx, ty] = proj(hub.x + nx(s, NODES - 1), hub.y + ny(s, NODES - 1));
  const [hx, hy] = proj(hub.x, hub.y);
  g.fillStyle = '#7cf0a8'; g.beginPath(); g.arc(tx, ty, 3, 0, TAU); g.fill();
  g.fillStyle = '#ffd166'; g.beginPath(); g.arc(hx, hy, 3.5, 0, TAU); g.fill();

  // 主站推力（量值来自 snapshot[15]，方向取质心速度方向）
  const thrust = s[15];
  if (thrust > 0.5) {
    const v = Math.hypot(s[7], s[8]) || 1;
    const vx = s[7] / v, vy = s[8] / v;
    const len = 16 + 30 * Math.min(thrust / 500, 1);
    const dx = (vx * right.x + vy * right.y), dy = -(vx * up.x + vy * up.y);
    arrow(g, hx, hy, hx + dx * len, hy + dy * len, '#ff9f43');
    g.fillStyle = '#ffb066'; g.font = '11px ui-monospace, monospace'; g.textAlign = 'left';
    g.fillText(`F ${thrust.toFixed(0)} N`, hx + dx * (len + 8) + (dx < 0 ? -34 : 2), hy + dy * (len + 8) + 4);
  }

  // 标注：高度 / 比例尺
  g.font = '11px ui-monospace, monospace'; g.textAlign = 'left'; g.fillStyle = '#9fd2ff';
  g.fillText(`主站高度 ${((s[48] - R_EARTH) / 1e3).toFixed(1)} km`, 8, 15);
  g.fillText(`质心 a ${s[9].toFixed(1)} km · e ${s[10].toFixed(5)}`, 8, 29);
  g.fillText(`轨道圈 520 km（虚线）· 视野 ${(span / 1e3).toFixed(0)} km`, 8, 43);
  const barPx = 200e3 * sc;
  g.strokeStyle = '#9fd2ff'; g.lineWidth = 1;
  g.beginPath();
  g.moveTo(8, H - 10); g.lineTo(8 + barPx, H - 10);
  g.moveTo(8, H - 15); g.lineTo(8, H - 5); g.moveTo(8 + barPx, H - 15); g.lineTo(8 + barPx, H - 5);
  g.stroke();
  g.fillText('200 km', 8 + barPx + 6, H - 7);
}

// ---------------------------------------------------------------- 随动系绳视口
function drawTether(s) {
  const { g, W, H } = views.tether;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#05070d'; g.fillRect(0, 0, W, H);

  // 旋转到「弦水平」：把主站→末端连线转到 +x 轴
  const ang = Math.atan2(ny(s, NODES - 1), nx(s, NODES - 1));
  const ca = Math.cos(-ang), sa = Math.sin(-ang);
  const pts = [];
  let maxBend = 0;
  for (let i = 0; i < NODES; i++) {
    const x = nx(s, i), y = ny(s, i);
    const rx = x * ca - y * sa, ry = x * sa + y * ca;
    const bend = BEND_GAIN * ry;                 // 法向偏移 ×50
    pts.push([rx, bend]);
    maxBend = Math.max(maxBend, Math.abs(bend));
  }
  const L = Math.hypot(nx(s, NODES - 1), ny(s, NODES - 1)) || 1;
  const padX = 40, padY = 26;
  const sx = (W - 2 * padX) / L;
  const yHalf = Math.max(maxBend, 60);           // 纵向自适应；至少 ±60（=实际 ±1.2 m ×50）
  const sy = (H / 2 - padY) / yHalf;
  const P = ([rx, bend]) => [padX + rx * sx, H / 2 - bend * sy];

  // 弦参考线
  const [ax, ay] = P([0, 0]), [bx, by] = P([L, 0]);
  g.setLineDash([4, 6]); g.strokeStyle = 'rgba(120,160,210,0.45)'; g.lineWidth = 1;
  g.beginPath(); g.moveTo(ax, ay); g.lineTo(bx, by); g.stroke(); g.setLineDash([]);

  // 段（按 T/T_nom 上色）
  g.lineCap = 'round';
  for (let i = 0; i < SEGS; i++) {
    const st = tensionStyle(segRatio(s, i));
    g.setLineDash(st.dash); g.strokeStyle = st.color; g.lineWidth = st.width;
    const [x0, y0] = P(pts[i]), [x1, y1] = P(pts[i + 1]);
    g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y1); g.stroke();
  }
  g.setLineDash([]);

  // 节点 + 张力标注
  g.font = '9px ui-monospace, monospace'; g.textAlign = 'center';
  for (let i = 0; i < NODES; i++) {
    const [x, y] = P(pts[i]);
    g.fillStyle = i === 0 ? '#ffd166' : i === NODES - 1 ? '#7cf0a8' : '#9fd2ff';
    g.beginPath(); g.arc(x, y, i === 0 || i === NODES - 1 ? 4.5 : 2.8, 0, TAU); g.fill();
  }
  for (let i = 0; i < SEGS; i++) {
    const [x0, y0] = P(pts[i]), [x1, y1] = P(pts[i + 1]);
    const above = (y0 + y1) / 2 <= H / 2;
    g.fillStyle = '#c8dcf5';
    g.fillText((s[38 + i] / 1e3).toFixed(1), (x0 + x1) / 2, (y0 + y1) / 2 + (above ? -6 : 12));
  }
  g.textAlign = 'left';
  g.fillStyle = '#7f9cbd';
  g.font = '10px ui-monospace, monospace';
  g.fillText(`主站`, 6, 14);
  g.textAlign = 'right';
  g.fillText(`末端 ${(L / 1e3).toFixed(2)} km`, W - 6, 14);
  g.textAlign = 'left';
  g.fillStyle = '#9fd2ff';
  g.fillText(`弯曲 ×${BEND_GAIN} · 纵轴 ±${(yHalf / BEND_GAIN).toFixed(1)} m · 每段标注 kN`, 6, H - 6);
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
  { title: 'T_hub', unit: 'kN', val: (r) => r.thub / 1e3, fmt: (v) => v.toFixed(1), color: '#ffd166' },
  { title: 'L0', unit: 'm', val: (r) => r.l0, fmt: (v) => v.toFixed(2), color: '#7cf0a8' },
  { title: '偏心率 e', unit: '', val: (r) => r.ecc, fmt: (v) => v.toFixed(5), color: '#9fd2ff' },
];

function drawCharts(now) {
  const { g, W, H } = views.chart;
  g.clearRect(0, 0, W, H);
  g.fillStyle = '#080c15'; g.fillRect(0, 0, W, H);
  // 按“样本序号”铺满整条 strip，而不是按墙钟窗口：演示里速度可 1×/5×/20×，
  // 每帧推进的仿真时间差 20 倍，用墙钟做横轴会把曲线挤成右侧一撮竖线。
  const n = S.hist.length;
  const xAt = (i) => 8 + (W - 16) * (n > 1 ? i / (n - 1) : 1);
  const hStrip = H / STRIPS.length;
  g.font = '10px ui-monospace, monospace';

  STRIPS.forEach((st, k) => {
    const top = k * hStrip, h = hStrip - 4;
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

    // 标题 / 当前值 / min-max 标签（画在折线之上）
    const cur = S.hist.length ? st.val(S.hist[S.hist.length - 1]) : lo;
    g.textAlign = 'left';
    g.fillStyle = '#7f9cbd'; g.fillText(`${st.title} ${st.unit}`, 8, top + 11);
    g.fillStyle = st.color; g.fillText(`now ${st.fmt(cur)}`, 74, top + 11);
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
    + `F_hub = ${s[15].toFixed(0)} N   v_tip = ${s[11].toFixed(1)} m/s   L0 = ${s[3].toFixed(2)} m`;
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
  };
}

const shots = () => Object.fromEntries(Object.entries(views).map(([k, v]) => [k, v.canvas.toDataURL('image/png')]));

// ---------------------------------------------------------------- 后端：wasm 直读 / 原生 SSE
function wasmBackend(ex, sim) {
  return {
    kind: 'wasm',
    step(n) { if (S.running) ex.sim_step_n(sim, n); },
    snapshot: () => new Float64Array(ex.memory.buffer, ex.sim_snapshot_ptr(sim) >>> 0, ex.sim_snapshot_len(sim)),
    capture: (m, dx, dy) => ex.sim_capture(sim, m, dx, dy),
    release: (m) => ex.sim_release(sim, m),
    setControls: (sp, ce, br) => ex.sim_set_controls(sim, sp ? 1 : 0, ce ? 1 : 0, br ? 1 : 0),
    setAutoCapture: (on) => ex.sim_set_auto_capture(sim, on ? 1 : 0),
    setSpeed: () => {},
    setPaused: () => {},
    reset: () => ex.sim_reset(sim),
    free: () => { try { ex.sim_free(sim); } catch { /* 卸载时忽略 */ } },
  };
}

function nativeBackend() {
  let snap = new Float64Array(56);
  const ctl = (body) => fetch('/control', {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
  }).catch((e) => err('control', String(e)));
  const speedX = () => Number($('sel-speed')?.value) || 20;
  const es = new EventSource(`/stream?mode=${NATIVE_MODE}&speed=${speedX()}`);
  es.onmessage = (ev) => { try { snap = hexToF64(ev.data); } catch (e) { err('sse', String(e)); } };
  es.onerror = () => { /* EventSource 自己会重连；断线时页面保持最后一帧 */ };
  return {
    kind: 'native',
    step() {},                                     // 服务端推进，页面只渲染
    snapshot: () => snap,
    capture: (m, dx, dy) => ctl({ cmd: 'capture', mass: m, dvx: dx, dvy: dy }),
    release: (m) => ctl({ cmd: 'release', mass: m }),
    setControls: (sp, ce, br) => ctl({ cmd: 'layers', spinal: sp, cerebellum: ce, brain: br }),
    setAutoCapture: (on) => ctl({ cmd: 'auto_capture', on: !!on }),
    setSpeed: (x) => ctl({ cmd: 'speed', speed: x }),
    setPaused: (p) => ctl({ cmd: p ? 'pause' : 'resume' }),
    reset: () => ctl({ cmd: 'reset' }),
    free: () => es.close(),
  };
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
  reset() { S.be.reset(); S.hist.length = 0; S.flash = null; S.prevCap = S.prevRel = S.prevPay = 0; },
};
window.__skyhook = api;

function wireControls() {
  $('btn-play').addEventListener('click', () => api.setRunning(!S.running));
  $('sel-speed').addEventListener('change', (e) => api.setSpeed(Number(e.target.value)));
  $('btn-capture').addEventListener('click', () => api.capture(2000, -40, 30));
  $('btn-rel2').addEventListener('click', () => api.release(2000));
  $('btn-rel5').addEventListener('click', () => api.release(5000));
  $('btn-reset').addEventListener('click', () => api.reset());
  for (const k of ['spinal', 'cerebellum', 'brain']) $('chk-' + k).addEventListener('change', applyControls);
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
    S.sampleBuf.set(s);
    detectEvents(s, now);
    record(now, s);
    drawMacro(s);
    drawTether(s);
    drawScope(s, now);
    drawCharts(now);
    hudEl.textContent = hudText(s);
    statusEl.textContent = `#${S.frames} · ${S.steps} 步/帧 · ${S.running ? '运行' : '暂停'} · ${S.be.kind === 'native' ? '原生 SSE' + (NATIVE_MODE === 'long' ? '/long' : '/short') : 'wasm'}`;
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
  if (SRC === 'native') {
    if (!('EventSource' in window)) throw new Error('浏览器不支持 EventSource');
    S.be = nativeBackend();
  } else {
    const { instance } = await loadWasm();
    const ex = instance.exports;
    for (const k of ['sim_new', 'sim_free', 'sim_reset', 'sim_step_n', 'sim_capture', 'sim_release',
      'sim_set_controls', 'sim_set_auto_capture', 'sim_snapshot_ptr', 'sim_snapshot_len']) {
      if (typeof ex[k] !== 'function') throw new Error('wasm 缺少导出 ' + k);
    }
    S.ex = ex;
    S.sim = ex.sim_new();
    if (!S.sim) throw new Error('sim_new 返回空句柄');
    S.be = wasmBackend(ex, S.sim);
    addEventListener('pagehide', () => S.be.free());
  }

  initViews();
  wireControls();
  applyControls();
  api.setRunning(true);
  api.setSpeed(Number($('sel-speed').value) || 1);
  installHarness();
  requestAnimationFrame(frame);               // 先画一帧再等 rAF 节奏
}

boot().catch((e) => {
  hudEl.textContent = 'ERROR: ' + (e && e.message ? e.message : e);
  hudEl.style.color = '#ff7f7f';
  err('boot', (e && e.stack) || String(e));
  consoleError(e);
});
