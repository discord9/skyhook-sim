#!/usr/bin/env python3
"""Acceptance checks for the long-horizon (--long) skyhook demo: capture + tip-up release,
eccentricity damping, orbit recovery, cable re-trim (stdlib only).

Run from the package root after `cargo run --release -- --long`:
    python3 scripts/check_long.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
CAPTURE, RELEASE = 209.4, 452.0
fails = []


def load(name):
    with open(HERE + name) as f:
        return list(csv.DictReader(f))


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def win(rows, key, t0, t1):
    return [float(r[key]) for r in rows if t0 <= float(r["t"]) < t1]


def at(rows, key, t):
    return float(min(rows, key=lambda r: abs(float(r["t"]) - t))[key])


def main():
    runs = {n: load("telemetry_%s_long.csv" % n) for n in ("baseline", "spinal", "full")}
    for name, rows in runs.items():
        t_end = float(rows[-1]["t"])
        print("\n--- %s (%d rows, 0..%.0f s, sample %.0f s)"
              % (name, len(rows), t_end, float(rows[1]["t"]) - float(rows[0]["t"])))
        check("%s covers 25000 s at 10 s sampling" % name,
              abs(t_end - 25000.0) < 1.0 and 2000 < len(rows) < 3000,
              "t_end=%.0f rows=%d" % (t_end, len(rows)))
        check("%s has no slack (incl. after the release)" % name,
              all(r["slack"] == "0" for r in rows),
              "%d slack samples" % sum(1 for r in rows if r["slack"] != "0"))
        check("%s telemetry is finite" % name,
              all(abs(float(r[k])) < 1e9 for r in rows for k in ("a_alt_km", "ecc", "cm_alt_km")),
              "a/ecc/cm_alt all finite")

    full, spinal, base = runs["full"], runs["spinal"], runs["baseline"]

    # 抛载：末端张力在 452 s 附近阶跃下跌
    tip_before = win(full, "t_tip_kn", RELEASE - 20, RELEASE)
    tip_after = win(full, "t_tip_kn", RELEASE, RELEASE + 30)
    check("release drops the tip tension (unloading wave)",
          min(tip_after) < 0.75 * sum(tip_before) / len(tip_before),
          "tip %.1f -> min %.1f kN (-%.0f%%)"
          % (sum(tip_before) / len(tip_before), min(tip_after),
             100 * (1 - min(tip_after) / (sum(tip_before) / len(tip_before)))))

    # 圆化：偏心率从捕获+抛载后的峰值降到 <0.002
    e_peak = max(win(full, "ecc", CAPTURE, 5000))
    e_end = at(full, "ecc", 25000)
    check("brain damps the eccentricity", e_end < 0.002 and e_end < 0.2 * e_peak,
          "e %.4f (peak after capture %.4f) -> %.4f" % (at(full, "ecc", 0), e_peak, e_end))
    swing = lambda rows, t0, t1: max(win(rows, "cm_alt_km", t0, t1)) - min(win(rows, "cm_alt_km", t0, t1))
    check("altitude swing collapses", swing(full, 23000, 25000) < 15.0,
          "last 2 ks swing %.1f km vs %.0f km for the uncontrolled runs"
          % (swing(full, 23000, 25000), swing(spinal, 23000, 25000)))

    # 轨道恢复
    check("semi-major axis comes back to the design altitude",
          abs(at(full, "a_alt_km", 25000) - 520.0) < 3.0,
          "a %.1f km at 25 ks (%.1f km right after the release)"
          % (at(full, "a_alt_km", 25000), at(full, "a_alt_km", 460)))
    check("uncontrolled runs stay low", at(spinal, "a_alt_km", 25000) < 420.0,
          "spinal a = %.1f km" % at(spinal, "a_alt_km", 25000))

    # 小脑：全分层回到标称长度，只开脊髓的单向棘轮
    l0_ref = float(full[0]["l0_m"])
    check("cerebellum returns the cable to nominal",
          abs(float(full[-1]["l0_m"]) - l0_ref) < 1.0,
          "L0 %.2f -> %.2f m" % (l0_ref, float(full[-1]["l0_m"])))
    check("spinal-only ratchets out", float(spinal[-1]["l0_m"]) - float(spinal[0]["l0_m"]) > 10.0,
          "L0 %.1f -> %.1f m" % (float(spinal[0]["l0_m"]), float(spinal[-1]["l0_m"])))
    check("no brain in baseline/spinal", max(win(base, "hub_thrust_n", 0, 25000)) == 0.0,
          "baseline thrust max %.0f N" % max(win(base, "hub_thrust_n", 0, 25000)))

    print("\n%d checks failed" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
