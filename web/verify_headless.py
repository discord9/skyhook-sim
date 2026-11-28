#!/usr/bin/env python3
"""Headless-Firefox 验证台：不动截图时机，让页面自己把证据回传。

页面侧（web/app.js 的 `?verify=` 钩子）跑满固定帧数后，把
  (a) HUD 文本 + 逐帧采样的时间序列
  (b) 三个视口 + 图表的 canvas.toDataURL()
  (c) 页面捕获到的 console / error / rejection
序列化成 JSON，POST 到本脚本起的 http.server 的 `/report`。因此证据与 Firefox 何时截图无关。

用法:
  # 1) 服务式：index.html 三个场景（默认 / 关大脑 / 抛载）
  python3 web/verify_headless.py --runs default,brain_off,release

  # 2) 单文件版：file:// 直接加载，唯一一次网络请求就是回传
  python3 web/verify_headless.py --url file:///abs/path/web/skyhook_demo.html

  python3 web/verify_headless.py --url http://127.0.0.1:8955/index.html --frames 45 --speed 20
"""
import argparse
import base64
import http.server
import json
import os
import shutil
import socket
import subprocess
import sys
import threading
import time
import urllib.parse
from pathlib import Path

WEB_DIR = Path(__file__).resolve().parent
FIREFOX = shutil.which("firefox") or "/usr/bin/firefox"
USER_JS = """\
user_pref("privacy.file_unique_origin", false);
user_pref("browser.shell.checkDefaultBrowser", false);
user_pref("datareporting.policy.dataSubmissionEnabled", false);
user_pref("toolkit.telemetry.reportingpolicy.firstRun", false);
user_pref("browser.aboutwiz.enabled", false);
user_pref("dom.disable_open_during_load", false);
user_pref("toolkit.startup.max_resumed_crashes", 999);
"""


class Harness:
    """静态服务 + /report 收集 + 请求日志。"""

    def __init__(self, port, timeout):
        self.port = port
        self.deadline = time.time() + timeout
        self.reports = []
        self.requests = []
        self.lock = threading.Lock()
        harness = self

        class Handler(http.server.SimpleHTTPRequestHandler):
            def __init__(self, *a, **kw):
                super().__init__(*a, directory=str(WEB_DIR), **kw)

            def end_headers(self):
                self.send_header("Cache-Control", "no-store, must-revalidate")
                super().end_headers()

            def do_GET(self):
                if self.path.startswith("/favicon.ico"):  # 别让浏览器图标请求污染「零网络请求」证据
                    self.send_response(204)
                    self.end_headers()
                    return
                super().do_GET()

            def do_POST(self):
                n = int(self.headers.get("Content-Length", "0"))
                raw = self.rfile.read(n)
                path = urllib.parse.urlsplit(self.path).path
                with harness.lock:
                    harness.requests.append(f"POST {path} ({n} B)")
                if path == "/report":
                    try:
                        report = json.loads(raw.decode("utf-8", "replace"))
                        with harness.lock:
                            harness.reports.append(report)
                        code, body = 200, b"ok"
                    except Exception as exc:  # noqa: BLE001 - 回传畸形时只想看到原因
                        with harness.lock:
                            harness.requests.append(f"BAD REPORT {exc}")
                        code, body = 400, str(exc).encode()
                else:
                    code, body = 404, b"no"
                self.send_response(code)
                self.send_header("Content-Type", "text/plain")
                self.send_header("Content-Length", str(len(body)))
                self.send_header("Access-Control-Allow-Origin", "*")
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, fmt, *a):
                msg = fmt % a
                if "favicon" in msg:
                    return
                with harness.lock:
                    harness.requests.append(msg)

        class Server(http.server.ThreadingHTTPServer):
            allow_reuse_address = True
            daemon_threads = True

        self.httpd = Server(("127.0.0.1", port), Handler)
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)

    @property
    def base(self):
        return f"http://127.0.0.1:{self.port}"

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.httpd.shutdown()
        self.httpd.server_close()

    def wait(self, expect):
        while time.time() < self.deadline:
            with self.lock:
                if len(self.reports) >= expect:
                    return True
            time.sleep(0.05)
        return False


def free_port(preferred):
    for port in [preferred] + list(range(preferred + 1, preferred + 40)):
        with socket.socket() as s:
            try:
                s.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    sys.exit("找不到空闲端口")


def with_query(url, params):
    parts = urllib.parse.urlsplit(url)
    query = dict(urllib.parse.parse_qsl(parts.query))
    query.update({k: str(v) for k, v in params.items()})
    return urllib.parse.urlunsplit(parts._replace(query=urllib.parse.urlencode(query)))


def prepare_profile(path):
    if path.exists():
        shutil.rmtree(path, ignore_errors=True)
    path.mkdir(parents=True, exist_ok=True)
    (path / "user.js").write_text(USER_JS, encoding="utf-8")
    return path


def save_shots(report, out_dir, index):
    saved = []
    label = report.get("label") or f"run{index}"
    for name, data_url in (report.get("shots") or {}).items():
        if "base64," not in data_url:
            continue
        blob = base64.b64decode(data_url.split("base64,", 1)[1])
        path = out_dir / f"shot_{label}_{name}.png"
        path.write_bytes(blob)
        saved.append((path, len(blob)))
    return saved


def print_report(report, saved):
    label = report.get("label", "?")
    print(f"\n=== report: {label} (scenario={report.get('scenario')}, frames={report.get('frames')}) ===")
    print("HUD:")
    for line in (report.get("hud") or "").splitlines():
        print("  " + line)
    samples = report.get("samples") or []
    if samples:
        print("时间序列（页内采样）:")
        # zmax/zpeak/ztip 来自 Phase D 追加的 56..67 槽（面外场景的非零证据就在这里）
        keys = ["f", "t", "thub", "tmin", "tmax", "a_alt", "ecc", "payload", "captured", "released",
                "thrust", "oop", "zmax", "zpeak", "ztip"]
        print("  " + " ".join(k.rjust(8) for k in keys))
        for s in samples:
            print("  " + " ".join(str(s.get(k)).rjust(8) for k in keys))
    errors = report.get("errors") or []
    print(f"console/JS 错误: {len(errors)}")
    for e in errors:
        print("  ! " + str(e)[:300])
    if report.get("sendError"):
        print("  回传通道错误: " + str(report["sendError"])[:300])
    for path, size in saved:
        print(f"  PNG {path}  {size} bytes")


def main(argv):
    ap = argparse.ArgumentParser(description="headless Firefox 验证：页面回传 HUD/PNG/错误")
    ap.add_argument("--url", help="目标页 URL（file:// 或 http://）；缺省用本机服务的 index.html")
    ap.add_argument("--runs", default="default", help="逗号分隔的场景列表（走 verify.html 逐个跑）")
    ap.add_argument("--frames", type=int, default=45, help="每跑等待的 rAF 帧数")
    ap.add_argument("--speed", default="20", help="初速度档 1/5/20")
    ap.add_argument("--expect", type=int, default=0, help="期望回传数（默认 = 场景数）")
    ap.add_argument("--timeout", type=float, default=90.0, help="等待秒数")
    ap.add_argument("--port", type=int, default=8955)
    ap.add_argument("--out", default="/tmp/skyhook-verify", help="PNG 落地目录")
    ap.add_argument("--profile", default="/tmp/ffp-verify", help="全新 Firefox profile（必须独占）")
    ap.add_argument("--window", default="1400,900")
    args = ap.parse_args(argv)

    runs = [r.strip() for r in args.runs.split(",") if r.strip()]
    expect = args.expect or len(runs)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    port = free_port(args.port)

    with Harness(port, args.timeout) as h:
        report_url = f"{h.base}/report"
        common = {"frames": args.frames, "speed": args.speed}
        if args.url:
            target = with_query(args.url, dict(common, verify=report_url, scenario=runs[0], label=runs[0]))
            if len(runs) > 1:
                print("!! --url 只跑单页；多场景请省略 --url")
                runs, expect = runs[:1], 1
        else:
            driver = with_query(f"{h.base}/verify.html", dict(common, report=report_url, runs=",".join(runs)))
            target = driver
        print(f"firefox : {FIREFOX}")
        print(f"profile : {args.profile} (fresh)")
        print(f"url     : {target}")
        print(f"expect  : {expect} report(s) on {report_url}")

        profile = prepare_profile(Path(args.profile))
        log = out_dir / "firefox.log"
        with open(log, "wb") as fh:
            proc = subprocess.Popen(
                [FIREFOX, "--headless", "--no-remote", "--profile", str(profile),
                 "--window-size", args.window, target],
                stdout=fh, stderr=subprocess.STDOUT)
        try:
            ok = h.wait(expect)
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=8)
            except subprocess.TimeoutExpired:
                proc.kill()

        elapsed = args.timeout - max(0.0, h.deadline - time.time())
        print(f"\nreports : {len(h.reports)}/{expect} after {elapsed:.1f} s")

        all_saved, failures = [], 0
        for i, report in enumerate(h.reports, 1):
            saved = save_shots(report, out_dir, i)
            all_saved += saved
            print_report(report, saved)
            failures += len(report.get("errors") or [])

        with h.lock:
            reqs = list(h.requests)
        print(f"\n请求日志（harness server 看到的，共 {len(reqs)} 条）:")
        for r in reqs or ["(无)"]:
            print("  " + r)
        print(f"\nfirefox 日志: {log}")

    if not ok:
        print(f"\nFAIL 超时：只收到 {len(h.reports)}/{expect} 份回传")
        tail = log.read_text(encoding="utf-8", errors="replace").splitlines()[-12:]
        for line in tail:
            print("  ff| " + line)
        return 2
    if failures:
        print(f"\nFAIL 页面报告了 {failures} 条 console/JS 错误")
        return 1
    print(f"\nOK：{len(h.reports)} 份回传，0 条 console 错误，{len(all_saved)} 张 PNG -> {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
