#!/usr/bin/env python3
"""对照 scripts/baseline-2d.json 校验 2D 行为是否逐位不变。

RFC-0002 的迁移前提：把 Vec2 换成 Vec3 之后，2D 场景必须仍然产生**完全相同**的
遥测字节与九点扫描数值。任何一位变化都要有解释（运算顺序/常数/优化），否则视为回归。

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

    print("--- CSV 逐字节比对 (%d 个)" % len(base["csv_sha256"]))
    for name, want in sorted(base["csv_sha256"].items()):
        got = now["csv_sha256"].get(name)
        check(name, got == want, "sha256 %s" % (got or "-")[:16])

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
