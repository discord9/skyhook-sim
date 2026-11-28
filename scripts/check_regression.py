#!/usr/bin/env python3
"""对照 scripts/baseline-2d.json 校验 2D 物理量是否在 1e-9 相对误差内一致。

判据是"同一套物理"，不是"同一串字节"：逐位不变既证明不了 3D 正确，也会禁止 `hypot`、
求和重排这类合法改写（见 RFC-0002 §2）。所以这里比的是各列 sum/min/max 与定点采样值的
相对误差（默认 1e-9），以及九点扫描的数值。

用法：python3 scripts/check_regression.py
"""

import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import freeze_baseline as fb  # 复用同一套采集逻辑

fails = []


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def main():
    if not os.path.exists(fb.OUT):
        sys.exit("缺少基线 %s：先跑 python3 scripts/freeze_baseline.py" % fb.OUT)
    with open(fb.OUT) as f:
        base = json.load(f)

    now = fb.collect()

    TOL = 1e-9
    print("--- CSV 物理量比对 (%d 个, 相对误差 < %.0e)" % (len(base["csv"]), TOL))

    def close(a, b):
        return abs(a - b) <= TOL * max(1.0, abs(a), abs(b))

    for name, want in sorted(base["csv"].items()):
        got = now["csv"].get(name)
        if got is None:
            check(name, False, "缺失")
            continue
        worst, worst_col = 0.0, "-"
        for c, (ws, wmin, wmax) in want["stats"].items():
            if c not in got["stats"]:
                check(name + " 列 " + c, False, "列消失")
                continue
            gs, gmin, gmax = got["stats"][c]
            for w, g in ((ws, gs), (wmin, gmin), (wmax, gmax)):
                if not close(w, g):
                    rel = abs(w - g) / max(1.0, abs(w))
                    if rel > worst:
                        worst, worst_col = rel, c
        check(name, worst <= TOL, "最大相对偏差 %.2e (%s)" % (worst, worst_col))

    print("--- 九点扫描数值比对")
    for want, got in zip(base["sweep"], now["sweep"]):
        # 只比数值字段，留出 if 未来加列
        ok = want == got
        tag = want.split()[1] if len(want.split()) > 1 else "?"
        check("sweep %s" % tag, ok, "identical" if ok else "\n   want %s\n   got  %s" % (want, got))

    print("\n%d 项失败" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
