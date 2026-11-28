#!/usr/bin/env python3
"""Acceptance checks for the short-run skyhook demo telemetry (stdlib only).

Run from the package root after `cargo run --release`:
    python3 scripts/check_short.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
CAPTURE = 209.4
fails = []


def load(name):
    with open(HERE + name) as f:
        return list(csv.DictReader(f))


def num(rows, key):
    return [(float(r["t"]), float(r[key])) for r in rows]


def window(series, t0, t1):
    return [v for t, v in series if t0 <= t < t1]


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def main():
    runs = {n: load("telemetry_%s.csv" % n) for n in ("baseline", "spinal", "full")}
    for name, rows in runs.items():
        th = num(rows, "t_hub_kn")
        tt = num(rows, "t_tip_kn")
        alt = num(rows, "cm_alt_km")
        l0 = num(rows, "l0_m")
        en = num(rows, "energy_gj")
        print("\n--- %s  (%d rows, 0..%.0f s)" % (name, len(rows), th[-1][0]))
        print("    t=0: T_hub=%.1f kN  T_tip=%.1f kN  cm_alt=%.3f km  L0=%.1f m"
              % (th[0][1], tt[0][1], alt[0][1], l0[0][1]))
        if name == "baseline":
            check("baseline starts at the equilibrium tension",
                  225.0 <= th[0][1] <= 230.0, "T_hub(0)=%.1f kN (expect 227.4)" % th[0][1])
            check("baseline tip tension", 88.0 <= tt[0][1] <= 94.0,
                  "T_tip(0)=%.1f kN (expect 91.0)" % tt[0][1])
        pre = window(th, 0.0, CAPTURE)
        check("%s pre-capture tension is flat (no breathing)" % name,
              min(pre) > 200.0 and max(pre) < 245.0,
              "min=%.1f max=%.1f kN" % (min(pre), max(pre)))
        a0, a1 = window(alt, 0.0, 0.6)[0], window(alt, CAPTURE - 1.0, CAPTURE)[0]
        check("%s CM stays on its orbit before capture" % name, abs(a1 - a0) < 0.05,
              "cm_alt %.3f -> %.3f km over %.0f s" % (a0, a1, CAPTURE))
        e0 = window(en, 0.0, 0.6)[0]
        e1 = window(en, CAPTURE - 1.0, CAPTURE)[0]
        check("%s energy conserved before capture" % name, abs(e1 - e0) / abs(e0) < 2e-5,
              "E %.4f -> %.4f GJ (rel %.1e)" % (e0, e1, abs(e1 - e0) / abs(e0)))
        post = window(th, CAPTURE, CAPTURE + 20.0)
        check("%s capture shock is visible" % name, max(post) > 320.0,
              "peak %.1f kN in the 20 s after capture" % max(post))
        if name != "baseline":
            late = window(th, CAPTURE + 60.0, CAPTURE + 82.0)
            check("%s winch damps the shock within ~60 s" % name,
                  225.0 < min(late) and max(late) < 275.0,
                  "t+60..82 s: min=%.1f max=%.1f kN" % (min(late), max(late)))
            check("%s winch only pays out" % name, l0[-1][1] >= l0[0][1] - 1e-6,
                  "L0 %.1f -> %.1f m" % (l0[0][1], l0[-1][1]))
        if "slack" in rows[0]:
            check("%s slack flag is clear" % name,
                  all(r["slack"] == "0" for r in rows),
                  "%d slack samples" % sum(1 for r in rows if r["slack"] != "0"))
    print("\n%d checks failed" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
