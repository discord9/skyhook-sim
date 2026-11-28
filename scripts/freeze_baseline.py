#!/usr/bin/env python3
"""【排查工具，非验收门禁】冻结 2D 基线：把三种模式的物理量写进 scripts/baseline-2d.json。

用途：当某个物理量突然变化时，定位是哪一列、从哪一步开始偏。**它不是 RFC-0002 的验收判据**
（见 RFC-0002 §2：2D 回放证明不了 3D 正确，且会误伤 `hypot`、求和重排、加列这类合法改写）。

  * 2D 场景的**数值**必须与冻结值一致到 1e-9（相对）——同一套物理，允许舍入量级的差异；
  * 3D 的正确性由 3D 自己的守恒量/模态检验负责（见 RFC-0002 §2）。

本脚本跑三种模式，按**列**记录 (sum, min, max) 与若干定点采样行，足以捕捉任何真实变化，
又不会因为一个舍入差异或加一列就整体失败。

用法：
    python3 scripts/freeze_baseline.py            # 重新冻结（会覆盖 JSON）
    python3 scripts/check_regression.py           # 对照 JSON 校验当前代码
"""

import csv
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "scripts", "baseline-2d.json")

CSVS = [
    "telemetry_baseline.csv", "telemetry_spinal.csv", "telemetry_full.csv",
    "telemetry_baseline_long.csv", "telemetry_spinal_long.csv", "telemetry_full_long.csv",
    "telemetry_rdv_off.csv", "telemetry_rdv_on.csv",
]


def run(args):
    cmd = ["cargo", "run", "-q", "--release", "--"] + args
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("运行失败: %s\n%s" % (" ".join(cmd), out.stderr[-2000:]))
    return out.stdout


def summarise(path):
    """把一个 CSV 压成 (列统计, 定点采样行)，不含时间戳之类易变字段。"""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    cols = list(rows[0].keys())
    stats = {}
    for c in cols:
        vals = [float(r[c]) for r in rows]
        stats[c] = [sum(vals), min(vals), max(vals)]
    # 定点采样：按时间取 10 个等距样本，保留全精度字符串
    n = len(rows)
    samples = []
    for k in range(10):
        r = rows[min(n - 1, round(k * (n - 1) / 9))]
        samples.append({c: r[c] for c in cols})
    return {"cols": cols, "stats": stats, "samples": samples}


def collect():
    """跑三种模式（短、长、交会），返回物理量字典。"""
    run([])                      # 短跑：写 3 个 CSV
    run(["--long"])              # 长跑：写 3 个 _long CSV
    rdv = run(["--rendezvous"])  # 交会：写 rdv_off/on，并打印九点扫描

    data = {}
    for name in CSVS:
        data[name] = summarise(os.path.join(ROOT, name))

    sweep = [line.strip() for line in rdv.splitlines() if line.startswith("RDV_SWEEP")]
    if len(sweep) != 9:
        sys.exit("预期 9 行 RDV_SWEEP，实际 %d 行" % len(sweep))
    return {"csv": data, "sweep": sweep}


def main():
    data = collect()
    data["note"] = "RFC-0002 2D 回归基线：Vec2→Vec3 迁移前后必须逐位一致"
    with open(OUT, "w") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")
    print("已冻结 %d 个 CSV 的物理量 + %d 行扫描 -> %s" % (len(data["csv"]), len(data["sweep"]), OUT))


if __name__ == "__main__":
    main()
