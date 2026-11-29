#!/usr/bin/env python3
"""`--campaign`（吞吐量战役）验收：表格自洽 + 边界存在 + 失效模式是分类好的物理失效。

判据（全部对着二进制自己的输出，不另算一遍物理）：

  1. 表格 6 档载荷 = {100, 250, 500, 1000, 2000, 4000} kg，每档 0 ≤ 圈数 ≤ 20；
  2. 通过量只在"存活"的行里有值，且等于 mass × 86400/419（t/天），失效行写 `-`；
  3. 至少一档跑满 20 圈（存活）、至少一档失效 —— 否则说明边界根本没被扫到；
  4. 失效模式必须落在分类集合 {大气进入, 松弛超时, 张力超限, 数值失稳} 里；
     **数值失稳是要被报告的发现**，不是可以藏起来的东西（这里会单独打一行 FINDING）；
  5. 结论行 `可持续载荷 ≈ X kg/圈（Y t/天），受限于 Z` 的 X 必须是最大的存活档、
     Y 必须等于该档的通过量、Z 必须是它上面第一个失效档的失效模式；
  6. `telemetry_campaign.csv` 的表头逐字一致，每行对应表格里的一圈：
     逐质量的圈号必须是 1..n 连续，行数与表格的圈数一致；数值有限、非负；
  7. **判据是"tip-down 时末端的近地点高度 < 120 km"**，不是半长轴：判 `大气进入` 的那一档
     末端朝地高度必须真的低于 120 km，存活的必须还在上面；并且
     `末端朝地高度 = 近地点高度 − 80 km`（系绳 100 km、质心在主站上方 20 km）必须逐行自洽，
     `近地点高度 ≤ 半长轴高度`（近地点不可能高于 a）。半长轴只是**报告列**；
  8. 物理单调性：轻载荷撑的圈数不能比重载荷少（否则表格自相矛盾）。

用法（先跑一次二进制，或直接跑本脚本——它会自己跑）：
    ./target/release/skyhook-sim --campaign
    python3 scripts/check_campaign.py
"""

import csv
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "target", "release", "skyhook-sim")
CSV = os.path.join(ROOT, "telemetry_campaign.csv")

MASSES = [100.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0]
CYCLES = 20
TURN_S = 419.0
ENTRY_KM = 120.0  # tip-down 时末端的近地点高度判据
TIP_DROP_KM = 80.0  # 末端比质心低多少（系绳 100 km，质心在主站上方 20 km）
# 表格列序（11 个 | 分隔的字段 = 12 列）
COLS = [
    "mass", "cycles", "throughput", "end_cm_km", "end_a_km", "perigee_km",
    "tip_down_km", "peak_hub_kn", "max_thrust_n", "slack_s", "dv_ms", "fail",
]
FAIL_LABELS = ["大气进入", "松弛超时", "张力超限", "数值失稳"]
SURVIVED = "存活"
HEADLINE = "可持续载荷 ≈"
CSV_COLS = ["mass_kg", "cycle", "t_cm_alt_km", "t_hub_max_kn", "slack_s", "dv_required_ms"]

fails = []


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def run_campaign():
    """跑战役模式并拿回 stdout（优先用已构建的 release 二进制）。"""
    if os.path.exists(BIN):
        cmd = [BIN, "--campaign"]
    else:
        cmd = ["cargo", "run", "-q", "--release", "--", "--campaign"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("运行失败: %s\n%s" % (" ".join(cmd), out.stderr[-2000:]))
    return out.stdout


def parse_table(stdout):
    """返回 [{质量: float, 圈数: int, 通过量: str, 末CM: float, 末a: float, 峰值T: float,
             松弛: float, dv: float, 模式: str}, ...]（按质量升序）与结论行。"""
    rows, headline = [], None
    for line in stdout.splitlines():
        s = line.strip()
        if s.startswith(HEADLINE):
            headline = s
            continue
        if "|" not in s or "质量kg" in s:
            continue
        f = [x.strip() for x in s.split("|")]
        if len(f) != len(COLS):
            continue
        try:
            d = {
                "mass": float(f[0]),
                "cycles": int(f[1]),
                "throughput": f[2],
                "end_cm_km": float(f[3]),
                "end_a_km": float(f[4]),
                "perigee_km": float(f[5]),
                "tip_down_km": float(f[6]),
                "peak_hub_kn": float(f[7]),
                "max_thrust_n": float(f[8]),
                "slack_s": float(f[9]),
                "dv_ms": float(f[10]),
                "fail": f[11],
            }
        except ValueError:
            continue
        rows.append(d)
    rows.sort(key=lambda r: r["mass"])
    return rows, headline


def load_csv():
    if not os.path.exists(CSV):
        return None, None
    with open(CSV, newline="") as fh:
        rd = csv.DictReader(fh)
        return rd.fieldnames, list(rd)


def main():
    stdout = run_campaign()
    rows, headline = parse_table(stdout)

    print("--- 表格（%d 行）" % len(rows))
    check("战役表格有 6 档载荷", len(rows) == 6, "实际 %d 行" % len(rows))
    check(
        "载荷质量就是 100/250/500/1000/2000/4000 kg",
        [r["mass"] for r in rows] == MASSES,
        "实际 %s" % [r["mass"] for r in rows],
    )

    for r in rows:
        tag = "%.0f kg" % r["mass"]
        check(
            "%s 圈数 ≤ 20" % tag,
            0 <= r["cycles"] <= CYCLES,
            "cycles=%d" % r["cycles"],
        )
        if r["fail"] == SURVIVED:
            want = r["mass"] * 86400.0 / TURN_S / 1000.0
            try:
                got = float(r["throughput"])
            except ValueError:
                got = float("nan")
            check(
                "%s 存活：通过量 = mass×86400/%.0f = %.2f t/天" % (tag, TURN_S, want),
                r["cycles"] == CYCLES and abs(got - want) <= 0.01,
                "表格写 %s, 应 %.2f, 圈数 %d" % (r["throughput"], want, r["cycles"]),
            )
        else:
            check(
                "%s 失效：通过量不定义（写 `-`）" % tag,
                r["throughput"] == "-",
                "表格写 %s" % r["throughput"],
            )

    survived = [r for r in rows if r["fail"] == SURVIVED]
    failed = [r for r in rows if r["fail"] != SURVIVED]
    check("至少一档跑满 20 圈", len(survived) >= 1, "存活 %d 档" % len(survived))
    check("至少一档失效（否则边界没扫到）", len(failed) >= 1, "失效 %d 档" % len(failed))

    bad = [r for r in rows if r["fail"] not in FAIL_LABELS and r["fail"] != SURVIVED]
    check(
        "失效模式都是分类好的物理失效",
        not bad,
        ("越界标签 %s" % [(r["mass"], r["fail"]) for r in bad]) if bad
        else "全部落在 %s（或存活）里" % FAIL_LABELS,
    )
    numeric = [r for r in rows if r["fail"] == "数值失稳"]
    if numeric:
        print(
            "FINDING  数值失稳出现在 %s —— 这是要报告的数值发现，不是物理边界"
            % ["%.0f kg (第 %d 圈)" % (r["mass"], r["cycles"]) for r in numeric]
        )

    # 单调性：越重越早死
    mono = all(
        failed[i]["cycles"] >= failed[i + 1]["cycles"] for i in range(len(failed) - 1)
    ) if len(failed) > 1 else True
    check("重载荷不会比轻载荷撑得久", mono, "圈数 %s" % [(r["mass"], r["cycles"]) for r in failed])

    # 近战场/近地点几何自洽
    for r in rows:
        tag = "%.0f kg" % r["mass"]
        check(
            "%s 末端朝地高度 = 近地点 − %.0f km" % (tag, TIP_DROP_KM),
            abs((r["perigee_km"] - r["tip_down_km"]) - TIP_DROP_KM) <= 0.2,
            "近地点 %.1f, 末端 %.1f" % (r["perigee_km"], r["tip_down_km"]),
        )
        check(
            "%s 近地点高度 ≤ 半长轴高度" % tag,
            r["perigee_km"] <= r["end_a_km"] + 0.2,
            "近地点 %.1f ≤ a %.1f" % (r["perigee_km"], r["end_a_km"]),
        )

    # 大气进入判据：判的是 tip-down 时末端的近地点，不是半长轴
    for r in rows:
        tag = "%.0f kg" % r["mass"]
        if r["fail"] == "大气进入":
            check(
                "%s 判大气进入时末端朝地高度 < %.0f km" % (tag, ENTRY_KM),
                r["tip_down_km"] < ENTRY_KM,
                "末端朝地 %.1f km（a = %.1f km 只是报告列）" % (r["tip_down_km"], r["end_a_km"]),
            )
        elif r["fail"] == SURVIVED:
            check(
                "%s 存活且末端仍在 %.0f km 以上" % (tag, ENTRY_KM),
                r["tip_down_km"] >= ENTRY_KM,
                "末端朝地 %.1f km" % r["tip_down_km"],
            )

    # 结论行
    print("--- 结论行")
    m = re.match(r"可持续载荷 ≈ ([-0-9.]+) kg/圈（([-0-9.]+) t/天），受限于 (.+)$", headline or "")
    check("有结论行 `可持续载荷 ≈ X kg/圈（Y t/天），受限于 Z`", m is not None,
          "实际: %s" % headline)
    if m:
        best = max(survived, key=lambda r: r["mass"]) if survived else None
        check(
            "X = 最大存活档",
            best is not None and abs(float(m.group(1)) - best["mass"]) < 1e-6,
            "结论 %s kg/圈，表格最大存活 %s"
            % (m.group(1), "无" if best is None else "%.0f kg" % best["mass"]),
        )
        if best is not None:
            want = best["mass"] * 86400.0 / TURN_S / 1000.0
            check("Y = 该档通过量 %.2f t/天" % want, abs(float(m.group(2)) - want) <= 0.05,
                  "结论 %s t/天" % m.group(2))
            above = [r for r in failed if r["mass"] > best["mass"]]
            if above:
                first = min(above, key=lambda r: r["mass"])
                check("Z = 上一档（%.0f kg）的失效模式" % first["mass"],
                      m.group(3) == first["fail"], "结论写 %s，表格写 %s" % (m.group(3), first["fail"]))
            else:
                check("Z 说明没有更重的档失效", "试验上限" in m.group(3), "结论写 %s" % m.group(3))

    # ---- CSV
    print("--- telemetry_campaign.csv")
    cols, data = load_csv()
    check("telemetry_campaign.csv 存在", cols is not None, CSV)
    if cols is None:
        print("\n%d 项失败" % len(fails))
        return 1
    check("表头逐字一致", cols == CSV_COLS, "实际 %s" % cols)

    per_mass = {}
    ok_rows = True
    for d in data:
        try:
            mass = float(d["mass_kg"])
            cyc = int(d["cycle"])
            vals = [float(d[k]) for k in CSV_COLS[2:]]
        except (TypeError, ValueError):
            ok_rows = False
            continue
        if not all(v == v and abs(v) < 1e12 for v in vals) or vals[1] < 0 or vals[2] < 0:
            ok_rows = False
        per_mass.setdefault(mass, []).append(cyc)
    check("每一行的数值都有限、松弛/Δv 非负", ok_rows, "%d 行" % len(data))
    check(
        "CSV 的质量集合就是表格的 6 档",
        sorted(per_mass.keys()) == MASSES,
        "实际 %s" % sorted(per_mass.keys()),
    )
    for r in rows:
        cyc = sorted(per_mass.get(r["mass"], []))
        check(
            "%.0f kg: CSV 有 %d 行 = 表格的圈数, 圈号 1..%d" % (r["mass"], r["cycles"], r["cycles"]),
            cyc == list(range(1, r["cycles"] + 1)),
            "实际圈号 %s" % (cyc if len(cyc) <= 21 else cyc[:5] + ["..."]),
        )

    print("\n%d 项失败" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
