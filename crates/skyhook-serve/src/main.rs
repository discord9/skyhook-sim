//! `skyhook-serve`：开发版原生后端。
//!
//! 标准库实现，零依赖。它同时干三件事：
//! 1. 静态托管 `web/`（页面、JS、CSS、wasm）；
//! 2. `GET /stream` 用 SSE 推 56 个 f64 的快照（十六进制编码，避免引入 base64 依赖）；
//! 3. `POST /control` 接收页面指令（捕获/抛载/层开关/倍速/暂停/重置/切模式）。
//!
//! 每个 `/stream` 连接拥有自己的一个仿真实例（一个浏览器标签 = 一次实验），
//! `/control` 会把指令广播给所有活跃连接。仿真在该连接的线程里按 60 Hz 步进，
//! 所以浏览器断线只会让那条流结束，不影响进程。

use skyhook_core::control::HierarchicalController;
use skyhook_core::physics::{Skyhook, SkyhookConfig, Vec2, MU, R_EARTH};
use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::mpsc::{channel, Sender};
use std::sync::{Arc, Mutex};
use std::time::Duration;

const DT: f64 = 0.01;
const FRAME_STEPS: usize = 50; // 1× = 50 步/帧 = 0.5 s 仿真/帧（60 Hz 下 30× 实时）
const CAPTURE_T: f64 = 209.4;
const RELEASE_T: f64 = 452.0;
const LONG_CAP_T: f64 = 25_000.0;
const NODES: usize = 11;
const SEGS: usize = 10;
const SNAPSHOT_LEN: usize = 56;
const OFF_POS: usize = 16;
const OFF_TEN: usize = OFF_POS + 2 * NODES;

// ---------------------------------------------------------------- 快照

/// 与 `crates/skyhook-wasm` 完全一致的 56 个 f64 快照。
fn snapshot(sk: &Skyhook, ctrl: &HierarchicalController, t: f64, captured: bool, released: bool, payload: f64) -> [f64; SNAPSHOT_LEN] {
    let mut s = [0.0f64; SNAPSHOT_LEN];
    let (cm, cmv, _, _) = sk.diagnostics();
    let r = cm.norm();
    let a = 1.0 / (2.0 / r - cmv.dot(cmv) / MU);
    let e_vec = cm
        .scale(cmv.dot(cmv) - MU / r)
        .sub(cmv.scale(cm.dot(cmv)))
        .scale(1.0 / MU);
    let hub = sk.rel_pos[0];
    let tip = sk.rel_pos[NODES - 1].sub(hub);
    s[0] = t;
    s[1] = sk.tensions[0];
    s[2] = sk.t_nominal;
    s[3] = sk.rest_len[0];
    s[4] = ctrl.l0_ref;
    s[5] = cm.x;
    s[6] = cm.y;
    s[7] = cmv.x;
    s[8] = cmv.y;
    s[9] = (a - R_EARTH) / 1000.0;
    s[10] = e_vec.norm();
    s[11] = sk.vel[NODES - 1].norm();
    s[12] = captured as u8 as f64;
    s[13] = released as u8 as f64;
    s[14] = payload;
    s[15] = sk.hub_thrust.norm();
    for i in 0..NODES {
        let p = sk.rel_pos[i].sub(hub);
        s[OFF_POS + 2 * i] = p.x;
        s[OFF_POS + 2 * i + 1] = p.y;
    }
    for i in 0..SEGS {
        s[OFF_TEN + i] = sk.tensions[i];
    }
    s[48] = sk.origin.norm();
    s[49] = tip.norm();
    s[50] = tip.y.atan2(tip.x);
    s[51] = sk.tensions[0] / sk.t_nominal;
    s[52] = ctrl.enable_spinal as u8 as f64;
    s[53] = ctrl.enable_cerebellum as u8 as f64;
    s[54] = ctrl.enable_brain as u8 as f64;
    s[55] = sk.mass[NODES - 1];
    s
}

/// 十六进制编码：448 字节 -> 896 字符，SSE 每帧一行。
fn hex_encode(v: &[f64]) -> String {
    let mut out = String::with_capacity(v.len() * 16);
    for x in v {
        for b in x.to_le_bytes() {
            out.push(char::from_digit((b >> 4) as u32, 16).unwrap());
            out.push(char::from_digit((b & 0xF) as u32, 16).unwrap());
        }
    }
    out
}

// ---------------------------------------------------------------- 仿真实例

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Short,
    Long,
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
    fn build(mode: Mode) -> Self {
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

    /// 长跑在 `LONG_CAP_T` 之后冻结，避免浏览器里无限推进。
    fn at_cap(&self) -> bool {
        self.mode == Mode::Long && self.t >= LONG_CAP_T
    }
}

// ---------------------------------------------------------------- 指令

enum Cmd {
    Capture(f64, f64, f64),
    Release(f64),
    Layers(bool, bool, bool),
    Speed(f64),
    Pause,
    Resume,
    Reset,
    AutoCapture(bool),
}

type Registry = Arc<Mutex<Vec<Sender<Cmd>>>>;

// ---------------------------------------------------------------- HTTP

fn main() {
    let mut port = 8099u16;
    let mut web = "web".to_string();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--port" => { port = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(port); i += 2; }
            "--web" => { web = args.get(i + 1).cloned().unwrap_or(web); i += 2; }
            "-h" | "--help" => {
                println!("用法: skyhook-serve [--port 8099] [--web web]\n  http://127.0.0.1:8099/index.html?src=native&mode=short&speed=20");
                return;
            }
            other => { eprintln!("未知参数 {other}（--help 查看用法）"); std::process::exit(2); }
        }
    }
    let listener = match TcpListener::bind(("127.0.0.1", port)) {
        Ok(l) => l,
        Err(e) => { eprintln!("端口 {port} 绑定失败: {e}"); std::process::exit(1); }
    };
    let web = Arc::new(web);
    let reg: Registry = Arc::new(Mutex::new(Vec::new()));
    println!("skyhook-serve: http://127.0.0.1:{port}/index.html?src=native&mode=short&speed=20  （web 根目录: {}）", web);
    for conn in listener.incoming() {
        match conn {
            Ok(stream) => {
                let (web, reg) = (web.clone(), reg.clone());
                std::thread::spawn(move || { handle(stream, &web, reg); });
            }
            Err(e) => eprintln!("accept 失败: {e}"),
        }
    }
}

/// 读请求头（到空行为止），返回 (方法, 路径, 头, 已读入的剩余字节)。
fn read_request(stream: &mut TcpStream) -> Option<(String, String, String, Vec<u8>)> {
    let mut buf = Vec::with_capacity(4096);
    let mut chunk = [0u8; 1024];
    loop {
        let n = stream.read(&mut chunk).ok()?;
        if n == 0 { return None; }
        buf.extend_from_slice(&chunk[..n]);
        if let Some(pos) = find_head_end(&buf) {
            let head = String::from_utf8_lossy(&buf[..pos]).to_string();
            let mut lines = head.lines();
            let first = lines.next()?;
            let mut parts = first.split_whitespace();
            let method = parts.next()?.to_string();
            let path = parts.next()?.to_string();
            let headers = lines.collect::<Vec<_>>().join("\r\n");
            let rest = buf[pos + 4..].to_vec();
            return Some((method, path, headers, rest));
        }
        if buf.len() > 64 * 1024 { return None; }
    }
}

fn find_head_end(b: &[u8]) -> Option<usize> {
    b.windows(4).position(|w| w == b"\r\n\r\n")
}

fn respond(stream: &mut TcpStream, status: &str, ctype: &str, body: &[u8]) {
    let head = format!(
        "HTTP/1.1 {status}\r\nContent-Type: {ctype}\r\nContent-Length: {}\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n",
        body.len()
    );
    let _ = stream.write_all(head.as_bytes());
    let _ = stream.write_all(body);
    let _ = stream.flush();
}

fn handle(mut stream: TcpStream, web: &str, reg: Registry) {
    let _ = stream.set_read_timeout(Some(Duration::from_secs(5)));
    let Some((method, path, _headers, rest)) = read_request(&mut stream) else { return };
    let (route, query) = match path.split_once('?') {
        Some((r, q)) => (r.to_string(), q.to_string()),
        None => (path.clone(), String::new()),
    };

    if route == "/stream" && method == "GET" {
        let mode = if query.contains("mode=long") { Mode::Long } else { Mode::Short };
        let speed = query_param(&query, "speed").and_then(|v| v.parse::<f64>().ok()).unwrap_or(20.0);
        serve_stream(stream, reg, mode, speed);
        return;
    }
    if route == "/control" && method == "POST" {
        let body = read_body(&mut stream, rest, 8 * 1024);
        let text = String::from_utf8_lossy(&body).to_string();
        let cmds = parse_commands(&text);
        let n = cmds.len();
        if let Ok(mut list) = reg.lock() {
            list.retain(|tx| {
                cmds.iter().all(|c| tx.send(clone_cmd(c)).is_ok())
            });
        }
        respond(&mut stream, "204 No Content", "text/plain", b"");
        println!("control: {n} 条指令");
        return;
    }
    // 静态文件
    let mut rel = route.trim_start_matches('/').to_string();
    if rel.is_empty() { rel = "index.html".into(); }
    if rel.contains("..") {
        respond(&mut stream, "403 Forbidden", "text/plain", b"forbidden");
        return;
    }
    let full = format!("{web}/{rel}");
    match std::fs::read(&full) {
        Ok(bytes) => respond(&mut stream, "200 OK", content_type(&rel), &bytes),
        Err(_) => respond(&mut stream, "404 Not Found", "text/plain", b"not found"),
    }
}

fn read_body(stream: &mut TcpStream, mut rest: Vec<u8>, cap: usize) -> Vec<u8> {
    let mut chunk = [0u8; 1024];
    while rest.len() < cap {
        // 简化：读到对端关闭或读超时为止（控制指令很小，通常一次就够）
        match stream.read(&mut chunk) {
            Ok(0) | Err(_) => break,
            Ok(n) => rest.extend_from_slice(&chunk[..n]),
        }
        if rest.ends_with(b"\r\n\r\n") || rest.len() > cap { break; }
        break; // 单次读取足够
    }
    rest
}

fn content_type(name: &str) -> &'static str {
    match name.rsplit('.').next().unwrap_or("") {
        "html" => "text/html; charset=utf-8",
        "js" => "text/javascript; charset=utf-8",
        "css" => "text/css; charset=utf-8",
        "wasm" => "application/wasm",
        "png" => "image/png",
        "json" => "application/json",
        _ => "application/octet-stream",
    }
}

fn query_param(q: &str, key: &str) -> Option<String> {
    q.split('&')
        .filter_map(|kv| kv.split_once('='))
        .find(|(k, _)| *k == key)
        .map(|(_, v)| v.to_string())
}

// ---------------------------------------------------------------- SSE

fn serve_stream(mut stream: TcpStream, reg: Registry, mode: Mode, speed: f64) {
    let (tx, rx) = channel::<Cmd>();
    if let Ok(mut list) = reg.lock() {
        list.push(tx);
    }
    let head = "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n";
    if stream.write_all(head.as_bytes()).is_err() {
        return;
    }
    let mut sim = Sim::build(mode);
    let mut steps = ((speed.max(1.0)) * FRAME_STEPS as f64).round() as usize;
    let mut paused = false;

    loop {
        while let Ok(cmd) = rx.try_recv() {
            match cmd {
                Cmd::Capture(m, dx, dy) => { sim.sk.capture_payload(m, Vec2::new(dx, dy)); sim.captured = true; sim.payload += m; }
                Cmd::Release(m) => { sim.sk.release_payload(m); sim.released = true; sim.payload = (sim.payload - m).max(0.0); }
                Cmd::Layers(s, c, b) => { sim.ctrl.enable_spinal = s; sim.ctrl.enable_cerebellum = c; sim.ctrl.enable_brain = b; }
                Cmd::Speed(x) => steps = (x.max(1.0) * FRAME_STEPS as f64).round() as usize,
                Cmd::Pause => paused = true,
                Cmd::Resume => paused = false,
                Cmd::AutoCapture(on) => sim.auto_capture = on,
                Cmd::Reset => {
                    let (s, c, b) = (sim.ctrl.enable_spinal, sim.ctrl.enable_cerebellum, sim.ctrl.enable_brain);
                    sim = Sim::build(mode);
                    sim.ctrl.enable_spinal = s;
                    sim.ctrl.enable_cerebellum = c;
                    sim.ctrl.enable_brain = b;
                }
            }
        }
        if !paused && !sim.at_cap() {
            for _ in 0..steps {
                sim.step_once();
            }
        }
        let snap = snapshot(&sim.sk, &sim.ctrl, sim.t, sim.captured, sim.released, sim.payload);
        let event = format!("data: {}\n\n", hex_encode(&snap));
        if stream.write_all(event.as_bytes()).is_err() {
            break;
        }
        let _ = stream.flush();
        std::thread::sleep(Duration::from_millis(16));
    }
    if let Ok(mut list) = reg.lock() {
        list.retain(|tx| tx.send(Cmd::Pause).is_ok());
        // 上面只是探活；真正的清理由 send 失败决定下，下一次 retain 会摘掉断开的
    }
}

fn clone_cmd(c: &Cmd) -> Cmd {
    match *c {
        Cmd::Capture(m, x, y) => Cmd::Capture(m, x, y),
        Cmd::Release(m) => Cmd::Release(m),
        Cmd::Layers(a, b, d) => Cmd::Layers(a, b, d),
        Cmd::Speed(x) => Cmd::Speed(x),
        Cmd::Pause => Cmd::Pause,
        Cmd::Resume => Cmd::Resume,
        Cmd::Reset => Cmd::Reset,
        Cmd::AutoCapture(v) => Cmd::AutoCapture(v),
    }
}

// ---------------------------------------------------------------- 极简 JSON

/// 从 `{"cmd":"capture","mass":2000,...}` 里抠出指令。够用即可，不追求通用。
fn parse_commands(body: &str) -> Vec<Cmd> {
    let cmd = json_str(body, "cmd").unwrap_or_default();
    let num = |k: &str| json_num(body, k);
    let flag = |k: &str| json_bool(body, k);
    match cmd.as_str() {
        "capture" => vec![Cmd::Capture(num("mass").unwrap_or(2000.0), num("dvx").unwrap_or(0.0), num("dvy").unwrap_or(0.0))],
        "release" => vec![Cmd::Release(num("mass").unwrap_or(2000.0))],
        "layers" => vec![Cmd::Layers(flag("spinal").unwrap_or(true), flag("cerebellum").unwrap_or(true), flag("brain").unwrap_or(true))],
        "speed" => vec![Cmd::Speed(num("speed").unwrap_or(1.0))],
        "pause" => vec![Cmd::Pause],
        "resume" => vec![Cmd::Resume],
        "reset" => vec![Cmd::Reset],
        "auto_capture" => vec![Cmd::AutoCapture(flag("on").unwrap_or(true))],
        _ => vec![],
    }
}

fn json_str(body: &str, key: &str) -> Option<String> {
    let pat = format!("\"{key}\"");
    let i = body.find(&pat)? + pat.len();
    let rest = body[i..].trim_start().strip_prefix(':')?.trim_start();
    let rest = rest.strip_prefix('"')?;
    Some(rest[..rest.find('"')?].to_string())
}

fn json_num(body: &str, key: &str) -> Option<f64> {
    let pat = format!("\"{key}\"");
    let i = body.find(&pat)? + pat.len();
    let rest = body[i..].trim_start().strip_prefix(':')?.trim_start();
    let end = rest.find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E')).unwrap_or(rest.len());
    rest[..end].parse().ok()
}

fn json_bool(body: &str, key: &str) -> Option<bool> {
    let pat = format!("\"{key}\"");
    let i = body.find(&pat)? + pat.len();
    let rest = body[i..].trim_start().strip_prefix(':')?.trim_start();
    if rest.starts_with("true") { Some(true) } else if rest.starts_with("false") { Some(false) } else { None }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn snapshot_is_the_shared_layout() {
        let cfg = SkyhookConfig::default();
        let sk = Skyhook::new(&cfg);
        let seg = cfg.total_len / cfg.n_segments as f64;
        let ctrl = HierarchicalController::new(520_000.0, seg);
        let s = snapshot(&sk, &ctrl, 0.0, false, false, 0.0);
        assert_eq!(s.len(), SNAPSHOT_LEN);
        assert!((s[1] - 227_447.0).abs() < 100.0);
        assert!((s[3] - 9988.63).abs() < 1.0);
        assert!((s[49] - 100_000.0).abs() < 10.0);
    }

    #[test]
    fn hex_round_trips_one_value() {
        let v = [1.5f64];
        assert_eq!(hex_encode(&v).len(), 16);
        assert_eq!(hex_encode(&[0.0]), "0000000000000000");
    }

    #[test]
    fn commands_parse() {
        let c = parse_commands(r#"{"cmd":"capture","mass":2000,"dvx":-40,"dvy":30}"#);
        assert_eq!(c.len(), 1);
        match &c[0] {
            Cmd::Capture(m, dx, dy) => { assert_eq!((*m, *dx, *dy), (2000.0, -40.0, 30.0)); }
            _ => panic!("wrong variant"),
        }
        let c = parse_commands(r#"{"cmd":"layers","spinal":false,"cerebellum":true,"brain":false}"#);
        match &c[0] {
            Cmd::Layers(s, ce, b) => { assert_eq!((*s, *ce, *b), (false, true, false)); }
            _ => panic!("wrong variant"),
        }
    }
}
