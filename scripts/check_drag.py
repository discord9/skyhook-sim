#!/usr/bin/env python3
"""`--drag`（大气阻力）验收：密度表 + 共转 + 面积、纯汇能量账、以及 `--thrust` 参数。

为什么有这个门禁：`--campaign` 曾经用"质心半长轴 < 350 km"判"轨道衰减"（那条判据与大气
毫无关系：e = 0.005 时近地点还有 315 km，e = 0.03 时已经只剩 148 km），而改动前的物理里
**根本没有阻力** —— 那个"衰减"完全来自捕获/抛载的动量记账。补上阻力之后必须证明：

  1. 标称 520 km 圆轨道上整条系绳的总阻力落在 RFC-0002 §6 的独立估计附近（0.013 N：
     迎风 200 m²、ρ = 1e-12、Cd = 2.2、v ≈ 7.7 km/s）。这一条是**交叉校验**：表、共转、
     面积三者只要有一个写错，它立刻就会偏出好几倍。
  2. 低轨的放大倍数：200 km ≥ 1000×、120 km ≥ 1e5×。这是"520 km 的 0.013 N 不能外推"
     的定量说法 —— campaign 的失效发生在低轨，那里才是阻力真正起作用的地方。
     （1e5 而不是 1e6：密度表 120/520 km 只差 7.3e4 倍，1e6 需要整条系绳都掉到 100 km 以下。）
  3. 纯汇：无推力时半长轴单调下降，且能量账多出 `-∫ΣF_drag·v dt` 这一项，残差 < 1%。
  4. `--thrust`：**不是**"载荷 ∝ 推力"。campaign 的边界由大脑层增益决定（`k_a = 0.01 N/m`
     让指令推力在 ~3 kN 处就饱和），所以判据是"限幅 ≥ ~3 kN 之后表格逐位不变"，
     并打印每一档的**峰值指令推力**把这条增益限幅直接露出来。

用法（会自己跑二进制；先 `cargo build --release` 可以省一次编译）：
    python3 scripts/check_drag.py
"""

import csv
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "target", "release", "skyhook-sim")
SINK_CSV = os.path.join(ROOT, "telemetry_drag_sink.csv")

# ---- 验收阈值（写死在这里，别在代码里悄悄放水）
NOMINAL_KM = 520.0
ALTS_KM = [520.0, 200.0, 120.0]
PHASES = ["tip-up", "horizontal", "tip-down"]
RFC_FORCE_N = 0.013  # RFC-0002 §6：迎风 200 m²、ρ = 1e-12、Cd = 2.2、v ≈ 7.7 km/s
C1_WINDOW_N = (0.010, 0.020)
C2_RATIO_200 = 1.0e3
C2_RATIO_120 = 1.0e5
C3_RESIDUAL = 0.01  # 能量账残差 < 1%
C4_THRUST = (500.0, 5000.0)  # 报告用：500 N（默认）vs 5000 N
C4_SATURATED = (5000.0, 20000.0)  # 判据用：限幅再抬 4 倍，表格必须逐位不变
C4_CAP_FRACTION = 0.25  # 指令推力峰值必须远低于限幅，才能说"限幅不生效"

# campaign 的默认 6 档载荷最小间距就是 2.5 倍，用它量边界等于量网格：这里用一条更密的档位
C4_GRID = "100,150,200,250,300,400,500,600,700,800,1000"

fails = []


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def run(args):
    cmd = [BIN] + args if os.path.exists(BIN) else ["cargo", "run", "-q", "--release", "--"] + args
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("运行失败: %s\n%s" % (" ".join(cmd), out.stderr[-2000:]))
    return out.stdout


def kv(line):
    """把 `TAG a=1 b=2.5e-3` 解析成 (TAG, {a: 1.0, b: 0.0025})。"""
    parts = line.split()
    tag = parts[0]
    d = {}
    for p in parts[1:]:
        if "=" in p:
            k, v = p.split("=", 1)
            try:
                d[k] = float(v)
            except ValueError:
                d[k] = v
    return tag, d


def parse_probe(stdout):
    """--drag-probe 的机器可读行：DRAG_PROBE / DRAG_RFC / DRAG_SINK。"""
    probe = {}
    rfc = {}
    sinks = []
    for line in stdout.splitlines():
        s = line.strip()
        if s.startswith("DRAG_PROBE "):
            _, d = kv(s)
            probe[(int(d["cm_km"]), d["phase"])] = d["total_n"]
        elif s.startswith("DRAG_RFC "):
            _, rfc = kv(s)
        elif s.startswith("DRAG_SINK "):
            _, d = kv(s)
            sinks.append(d)
    if not probe or not rfc or not sinks:
        sys.exit("--drag-probe 输出解析失败（缺 DRAG_PROBE / DRAG_RFC / DRAG_SINK）")
    return probe, rfc, sinks


def campaign(thrust, drag, grid=None):
    """跑一次 campaign，返回 (表格行, 可持续载荷 kg/圈, 结论行原文)。"""
    args = ["--campaign", "--thrust", "%.0f" % thrust]
    if drag:
        args.append("--drag")
    if grid:
        args += ["--campaign-masses", grid]
    out = run(args)
    rows, headline, boundary = [], None, None
    for line in out.splitlines():
        s = line.strip()
        if s.startswith("可持续载荷"):
            headline = s
            # 节拍由补能恢复决定（见 --campaign-duty）；--campaign 的"每圈一件"只是上界参考
            boundary = float(s.split("≈")[1].split("kg")[0].strip())
            continue
        if "|" not in s or "质量kg" in s:
            continue
        f = [x.strip() for x in s.split("|")]
        if len(f) != 14:  # 战役表 14 列（见 check_campaign.py 的 COLS）
            continue
        rows.append(
            {
                "mass": float(f[0]),
                "cycles": int(f[1]),
                "end_a_km": float(f[4]),
                "perigee_km": float(f[5]),
                "tip_down_km": float(f[6]),
                "max_thrust_n": float(f[10]),
                "mode": f[13],
            }
        )
    if headline is None:
        sys.exit("campaign 输出里没有结论行")
    return rows, boundary, headline


def check_energy_csv():
    """独立核对 telemetry_drag_sink.csv：残差 = (E−E0) − (W_drag − W_damp)。"""
    if not os.path.exists(SINK_CSV):
        return None
    worst = 0.0
    with open(SINK_CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    for alt in sorted({r["cm_km"] for r in rows}):
        sub = [r for r in rows if r["cm_km"] == alt]
        e0 = float(sub[0]["energy_gj"])
        e1 = float(sub[-1]["energy_gj"])
        wd = float(sub[-1]["w_drag_gj"])
        wm = float(sub[-1]["w_damp_gj"])
        resid = abs((e1 - e0) - (wd - wm))
        rel = resid / max(1e-30, abs(wd))
        worst = max(worst, rel)
        check(
            "CSV 能量账 %s km" % alt,
            rel < C3_RESIDUAL,
            "E %.6f → %.6f GJ, ∫P_drag %.6f GJ, ∫P_damp %.6f GJ, 残差 %.3e GJ = 阻力功的 %.2e"
            % (e0, e1, wd, wm, resid, rel),
        )
        # 半长轴：末态必须低于初态
        a0, a1 = float(sub[0]["a_km"]), float(sub[-1]["a_km"])
        check("CSV 半长轴下降 %s km" % alt, a1 < a0, "%.3f → %.3f km" % (a0, a1))
    return worst


def main():
    print("=== 大气阻力验收 (scripts/check_drag.py) ===")
    print("二进制: %s" % (BIN if os.path.exists(BIN) else "cargo run --release"))
    stdout = run(["--drag-probe"])
    probe, rfc, sinks = parse_probe(stdout)

    # ---------------------------------------------------------------- 1. 标称高度的绝对量级
    print("\n--- 1. 标称 %.0f km 圆轨道：全系统总阻力 vs RFC-0002 §6 的 %.3f N" % (NOMINAL_KM, RFC_FORCE_N))
    for ph in PHASES:
        print("       %-10s %.6e N" % (ph, probe[(int(NOMINAL_KM), ph)]))
    print("       %-10s %.6e N" % ("rotation-avg", probe[(int(NOMINAL_KM), "rotation-avg")]))
    print(
        "       RFC 自己的输入: ρ = %.1e kg/m³、A = %.0f m²、Cd = 2.2、v = %.0f m/s ⇒ %.4f N"
        % (rfc["rho"], rfc["area_m2"], rfc["v_ms"], rfc["force_n"])
    )
    print("       模型: ρ(%.0f km) = %.4e kg/m³（RFC 的 1e-12 的 %.2f 倍）"
          % (NOMINAL_KM, rfc["rho520_model"], rfc["rho520_model"] / rfc["rho"]))
    nominal = probe[(int(NOMINAL_KM), "tip-down")]  # 最坏朝向 = campaign 捕获时刻的朝向
    ok = C1_WINDOW_N[0] <= nominal <= C1_WINDOW_N[1]
    check(
        "520 km 全系统总阻力 ∈ [%.3f, %.3f] N" % C1_WINDOW_N,
        ok,
        "实测 %.3e N（tip-down 峰值；tip-up %.3e、一圈平均 %.3e）= RFC 的 %.2f 倍"
        % (nominal, probe[(520, "tip-up")], probe[(520, "rotation-avg")], nominal / RFC_FORCE_N),
    )
    print(
        "       交叉校验: 模型 tip-down / RFC = %.3f；换成 RFC 的迎风面积 200 m²、无共转（v = %.0f）"
        "就是 RFC 那个数 —— 剩下的差别只有朝向（100 km 系绳横跨 440..540 km）"
        % (nominal / rfc["force_n"], rfc["v_ms"])
    )
    if not ok:
        print(
            "      FINDING: ρ(520 km) = %.3e 与 RFC 的 1e-12 不一致（%.2f 倍）时，同一套账给 %.3e N。"
            "锚点必须钉在 RFC 的值上，否则这条交叉校验测的是密度表，不是共转/面积/公式。"
            % (rfc["rho520_model"], rfc["rho"] / rfc["rho520_model"], nominal)
        )

    # ---------------------------------------------------------------- 2. 低轨放大倍数
    print("\n--- 2. 低轨放大倍数（同一朝向相比；粗体 = 判据用的 tip-down）")
    for alt in ALTS_KM:
        vals = {ph: probe[(int(alt), ph)] for ph in PHASES}
        print(
            "       %3.0f km: tip-up %.4e | horizontal %.4e | tip-down %.4e | 一圈平均 %.4e"
            % (alt, vals["tip-up"], vals["horizontal"], vals["tip-down"], probe[(int(alt), "rotation-avg")])
        )
    r200 = probe[(200, "tip-down")] / nominal
    r120 = probe[(120, "tip-down")] / nominal
    check(
        "200 km ≥ %.0e× 标称" % C2_RATIO_200,
        r200 >= C2_RATIO_200,
        "%.3e N / %.3e N = %.3e×" % (probe[(200, "tip-down")], nominal, r200),
    )
    check(
        "120 km ≥ %.0e× 标称" % C2_RATIO_120,
        r120 >= C2_RATIO_120,
        "%.3e N / %.3e N = %.3e×" % (probe[(120, "tip-down")], nominal, r120),
    )
    ceil = 0.5 * 5.6e-7 * 7600.0 ** 2 * 2.2 * 215.0  # 215 m² 全部钳在 100 km 密度时的上限
    if r120 < C2_RATIO_120:
        print(
            "      FINDING: 120/520 km 的密度比只有 %.2e，而整条系绳仍横跨 40..140 km；模型的**上限**"
            "（215 m² 全部落在 100 km 钳位、v = 7600 m/s）是 %.4f N = %.2e× 标称 —— 1e6× 要求整条"
            "系绳都在 100 km 以下。"
            % (2.2e-8 / 1.0e-12, ceil, ceil / nominal)
        )

    # ---------------------------------------------------------------- 3. 纯汇 + 能量账
    print("\n--- 3. 纯汇：无推力，只有阻力 + 内部阻尼（半长轴趋势按 %.0f s 窗口均值判）" % 452.0)
    for d in sinks:
        print(
            "       CM %3.0f km: a %.4f → %.4f km (Δ %.1f m), 窗口 %d 个、其中上升 %d 次；"
            "残差 %.3e J = 阻力功的 %.2e、总能量的 %.2e"
            % (
                d["cm_km"],
                d["a0_km"],
                d["a1_km"],
                d["da_m"],
                d["sec_windows"],
                d["sec_rises"],
                d["residual_j"],
                d["residual_rel_w"],
                d["residual_rel_e"],
            )
        )
        check(
            "半长轴单调下降 (CM %.0f km)" % d["cm_km"],
            d["sec_rises"] == 0 and d["a1_km"] < d["a0_km"],
            "窗口均值上升 %d 次（逐点采样上升 %d 次是 ±40 m 的拍频摆动，不是阻力）"
            % (d["sec_rises"], d["a_rises"]),
        )
        check(
            "能量账残差 < %.0f%% (CM %.0f km)" % (100 * C3_RESIDUAL, d["cm_km"]),
            d["residual_rel_w"] < C3_RESIDUAL,
            "%.3e J = 阻力功的 %.2e" % (d["residual_j"], d["residual_rel_w"]),
        )
    check_energy_csv()

    # ---------------------------------------------------------------- 4. --thrust：限幅在哪、谁在限
    print("\n--- 4. --thrust：campaign 的可持续载荷与**峰值指令推力**（档位 %s）" % C4_GRID)
    print("       （默认 6 档网格的最小间距就是 2.5 倍，量不出边界；这里用更密的档位）")
    runs = {}
    for t in (C4_THRUST[0], C4_SATURATED[0], C4_SATURATED[1]):
        rows, boundary, headline = campaign(t, drag=False, grid=C4_GRID)
        runs[t] = (rows, boundary)
        surv = [r["mass"] for r in rows if r["cycles"] >= 20]
        print(
            "       thrust %5.0f N: 可持续 %5.0f kg/圈；存活档 %s；峰值指令推力 %.0f N（= 限幅的 %.0f%%）"
            % (t, boundary, surv, max(r["max_thrust_n"] for r in rows), 100 * max(r["max_thrust_n"] for r in rows) / t)
        )
    lo, hi = C4_SATURATED
    rows_lo, b_lo = runs[lo]
    rows_hi, b_hi = runs[hi]
    same = b_lo == b_hi and [(r["mass"], r["cycles"]) for r in rows_lo] == [(r["mass"], r["cycles"]) for r in rows_hi]
    check(
        "限幅 %.0f N 与 %.0f N 的战役表格逐位相同" % (lo, hi),
        same,
        "边界 %.0f vs %.0f kg/圈，圈数 %s vs %s"
        % (
            b_lo,
            b_hi,
            [(r["mass"], r["cycles"]) for r in rows_lo],
            [(r["mass"], r["cycles"]) for r in rows_hi],
        ),
    )
    peak_hi = max(r["max_thrust_n"] for r in rows_hi)
    check(
        "峰值指令推力 < %.0f%% 限幅（增益限幅，不是推力限幅）" % (100 * C4_CAP_FRACTION),
        peak_hi < C4_CAP_FRACTION * hi,
        "峰值 %.0f N / 限幅 %.0f N = %.0f%%，f_t = k_a·(a_t−a) − k_e·e·r̂ 在 a 误差 ~1.5e5 m 时就到顶"
        % (peak_hi, hi, 100 * peak_hi / hi),
    )
    b500, b5000 = runs[C4_THRUST[0]][1], runs[C4_SATURATED[0]][1]
    print(
        "      FINDING: 载荷**不随**推力线性增长：%.0f → %.0f N（×%.1f）只把边界从 %.0f 抬到 %.0f kg/圈（×%.1f）。"
        % (C4_THRUST[0], C4_SATURATED[0], C4_SATURATED[0] / C4_THRUST[0], b500, b5000, b5000 / b500)
    )
    print(
        "               机制：大脑层是比例律，指令推力 = k_a·(a_target−a) − k_e·(e·r̂)，"
        "在 a 误差 1.5e5 m 时只有 ~2.7 kN —— 限幅抬到 20 kN 也不多给一牛顿（见上两行判据）。"
    )

    # ---------------------------------------------------------------- 5. 四张战役表（drag × thrust）
    print("\n--- 5. 战役表结论行 + tip-down 末端高度（默认 6 档网格；--drag × --thrust）")
    for drag in (False, True):
        for t in C4_THRUST:
            rows, boundary, headline = campaign(t, drag=drag)
            modes = sorted({r["mode"] for r in rows})
            tips = ["%.0f" % r["tip_down_km"] if r["mode"] != "存活" else "存活" for r in rows]
            print(
                "       drag=%-3s thrust %4.0f N: %s | 失效模式 %s | 末端朝地 %s km"
                % ("on" if drag else "off", t, headline, modes, tips)
            )

    print("\n%d 项失败" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
