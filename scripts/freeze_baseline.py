#!/usr/bin/env python3
"""冻结 2D 基线：把三种模式的全部产物指纹写进 scripts/baseline-2d.json。

RFC-0002 承诺"Vec2→Vec3 迁移后 2D 场景逐位不变"，这个承诺需要一个**先于迁移存在**的
参照物。本脚本跑三种模式，记录：

  * 8 个遥测 CSV 的 sha256（短跑/长跑 × baseline/spinal/full）
  * 交会模式的两个 CSV（rdv_off / rdv_on）
  * 九点扫描的 RDV_SWEEP 行（去掉时间戳等易变字段，只留数值）

用法：
    python3 scripts/freeze_baseline.py            # 重新冻结（会覆盖 JSON）
    python3 scripts/check_regression.py           # 对照 JSON 校验当前代码
"""

import hashlib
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


def collect():
    """跑三种模式（短、长、交会），返回指纹字典。"""
    run([])                      # 短跑：写 3 个 CSV
    run(["--long"])              # 长跑：写 3 个 _long CSV
    rdv = run(["--rendezvous"])  # 交会：写 rdv_off/on，并打印九点扫描

    digests = {}
    for name in CSVS:
        path = os.path.join(ROOT, name)
        with open(path, "rb") as f:
            digests[name] = hashlib.sha256(f.read()).hexdigest()

    sweep = [line.strip() for line in rdv.splitlines() if line.startswith("RDV_SWEEP")]
    if len(sweep) != 9:
        sys.exit("预期 9 行 RDV_SWEEP，实际 %d 行" % len(sweep))
    return {"csv_sha256": digests, "sweep": sweep}


def main():
    data = collect()
    data["note"] = "RFC-0002 2D 回归基线：Vec2→Vec3 迁移前后必须逐位一致"
    with open(OUT, "w") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")
    print("已冻结 %d 个 CSV + %d 行扫描 -> %s" % (len(data["csv_sha256"]), len(data["sweep"]), OUT))


if __name__ == "__main__":
    main()
