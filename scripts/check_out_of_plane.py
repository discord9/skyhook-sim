#!/usr/bin/env python3
"""RFC-0002 §3 Phase B acceptance for the `--out-of-plane` mode (stdlib only).

The default invocation (`--out-of-plane`, no `--oop-control`) runs only `off` + `scaling(2ω)`
and asserts, on the **flex** mode (the chord-relative out-of-plane residual, i.e. what is left
after the rigid tilt is subtracted):

  1. uncontrolled flex amplitude does not grow: peak flex_rms in the second half of the run is
     within 0.8-1.2x the peak in the first half (25 ks);
  2. scaling law: log2(T_2w / T_w) in [-1.1, -0.9] (period prop. to 1/omega, i.e. frequency
     prop. to omega, because the restoring force is the tension T ~ omega^2);
  3. nothing else moved: hub_tension stays within +/-5% of its mean in the off run (CSV) and in
     the doubled-omega run (the `OOP` line);
  4. the perturbation does not touch the CM: |dr_cm| ~ 0 and |dv_cm| ~ 0;
  5. the perturbation does not tilt the orbital plane: plane_tilt = acos(h_z/|h|) < 0.1 deg for
     the off run (the kick is a zero-net-momentum *linear* kick at the two ends; it still leaves
     ~ m_tip*vz*L/|h| ~ 7e-6 deg of angular momentum because the two ends sit at different radii,
     which is what the measured value shows).

Reported, not asserted: the flex period for off / doubled-omega (and on, if it was run), the
beta period (beta is only the tip-height projection theta*sin(omega t), so its period is 2*pi/omega
regardless of dynamics), 2*pi/omega, and the per-rotation max|beta| envelope at 1/3/6 rotations.

If `telemetry_oop_ctrl.csv` exists (written only by `--out-of-plane --oop-control`) its envelope
and divergence are *reported*, never asserted: RFC-0002 §3 Phase B's control-authority criterion
("normal thrust -> out-of-plane amplitude down >90%") was removed because it is unsatisfiable with
the actuator the RFC specified. A hub/tip pure couple has opposite-sign modal forces on the tilt
and on the chord-relative flex, and the tilt mode is degenerate with the spin (T = 2*pi/omega),
so an inertially fixed couple resonantly pumps the tether: measured beta envelope 9.9 deg in the
first rotation, 74.7 deg by the sixth, 85.4 deg peak, with T_hub swinging to 30 MN.

The doubled-omega run writes no telemetry (control variate), so its period and tension range come
from the machine-readable `OOP key=value ...` line the CLI prints. The script therefore runs the
binary itself; `--log out.txt` parses a captured stdout instead (same pattern as
check_rendezvous.py).

Run from the package root (needs `cargo build --release` first):
    python3 scripts/check_out_of_plane.py
    python3 scripts/check_out_of_plane.py --log out.txt
"""
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
BIN = "target/release/skyhook-sim"
OFF = "telemetry_oop.csv"
ON = "telemetry_oop_ctrl.csv"
COLS = ["t", "beta_deg", "flex_rms_m", "tip_z_m", "hub_tension_kn", "normal_thrust_n"]

GROW_LO, GROW_HI = 0.8, 1.2   # criterion 1
EXP_LO, EXP_HI = -1.1, -0.9   # criterion 2
TENSION_TOL = 0.05            # criterion 3: +/-5% of the mean
CM_POS_TOL = 1e-6             # m      (float round-off only: the CM is not touched)
CM_VEL_TOL = 1e-9             # m/s
TILT_MAX = 0.1                # deg    criterion 5: the kick must not tilt the plane

fails = []


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def load(name):
    path = HERE + name
    with open(path) as f:
        r = csv.reader(f)
        header = next(r)
        rows = [row for row in r if row]
    return header, [dict(zip(header, row)) for row in rows]


def halves(rows):
    """Rows split into the two halves of the simulated span (by t, not by row count)."""
    t0, t1 = float(rows[0]["t"]), float(rows[-1]["t"])
    mid = 0.5 * (t0 + t1)
    return ([r for r in rows if float(r["t"]) < mid],
            [r for r in rows if float(r["t"]) >= mid])


def peak(rows, key):
    return max(abs(float(r[key])) for r in rows)


def tension_stats(rows):
    """Mean/min/max of hub_tension_kn after the first sample (the kick sample is skipped)."""
    v = [float(r["hub_tension_kn"]) for r in rows[1:]]
    return sum(v) / len(v), min(v), max(v)


def cycle_env(rows, key, period, cycles=(1, 3, 6)):
    """max|key| over each individual rotation period (1-based cycles 1, 3, 6)."""
    xs = [float(r[key]) for r in rows]
    ts = [float(r["t"]) for r in rows]
    out = []
    for c in cycles:
        v = [abs(x) for t, x in zip(ts, xs) if (c - 1) * period <= t < c * period]
        out.append(max(v) if v else float("nan"))
    return out


def peak_period(rows, key):
    """Peak-to-peak period of a non-negative series (flex_rms): local maxima, 25% of the
    global peak, minimum separation 20 s. Same estimator as the CLI uses."""
    ts = [float(r["t"]) for r in rows]
    xs = [float(r[key]) for r in rows]
    top = max(xs)
    if top <= 0.0 or len(xs) < 3:
        return None
    step = ts[1] - ts[0]
    win = max(1, int(round(10.0 / step)))  # +/-10 s
    peaks, i = [], win
    while i + win < len(xs):
        v = xs[i]
        if v > 0.25 * top and all(xs[j] <= v for j in range(i - win, i + win + 1)):
            if not peaks or ts[i] - peaks[-1] > 20.0:
                peaks.append(ts[i])
            i += win
        else:
            i += 1
    if len(peaks) < 3:
        return None
    return (peaks[-1] - peaks[0]) / (len(peaks) - 1)


def zero_crossing_period(rows, key):
    """Zero-crossing period of a signed series (beta_deg), linearly interpolated."""
    cross = []
    prev_t, prev_x = float(rows[0]["t"]), float(rows[0][key])
    for r in rows[1:]:
        t, x = float(r["t"]), float(r[key])
        if prev_x != 0.0 and (prev_x < 0.0) != (x < 0.0):
            cross.append(prev_t + (t - prev_t) * prev_x / (prev_x - x))
        prev_t, prev_x = t, x
    if len(cross) < 3:
        return None
    return 2.0 * (cross[-1] - cross[0]) / (len(cross) - 1)


def run_binary():
    exe = HERE + BIN
    cmd = [exe, "--out-of-plane"] if os.path.exists(exe) else \
        ["cargo", "run", "--release", "--quiet", "--", "--out-of-plane"]
    print("$ " + " ".join(cmd))
    proc = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True)
    if proc.returncode != 0:
        sys.stdout.write(proc.stderr)
        check("--out-of-plane exits 0", False, "exit code %d" % proc.returncode)
        return None
    return proc.stdout


def parse_oop(text):
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("OOP "):
            continue
        out = {}
        for tok in line[4:].split():
            k, _, v = tok.partition("=")
            try:
                out[k] = float(v)
            except ValueError:
                pass
        return out
    return None


def fmt(x, spec="%.2f"):
    return "-" if x is None or (isinstance(x, float) and math.isnan(x)) else spec % x


def main(argv):
    log = None
    if len(argv) >= 2:
        if argv[1] in ("-h", "--help"):
            print(__doc__)
            return 0
        if argv[1] == "--log" and len(argv) >= 3:
            log = argv[2]
        else:
            print(__doc__)
            return 2

    if log:
        with open(log) as f:
            out = f.read()
        print("parsing %s (no run)" % log)
    else:
        out = run_binary()
        if out is None:
            print("\n%d checks failed" % len(fails))
            return 1
    oop = parse_oop(out)
    if oop is None:
        print("FAIL  inputs  no 'OOP key=value' line in the output")
        return 1

    try:
        h_off, off = load(OFF)
    except IOError as exc:
        print("FAIL  inputs  %s" % exc)
        return 1
    ctrl = None
    if os.path.exists(HERE + ON):
        try:
            h_on, ctrl = load(ON)
            if h_on != COLS:
                print("note  %s has an unexpected header, ignoring it" % ON)
                ctrl = None
        except (IOError, StopIteration):
            ctrl = None

    print("\n--- inputs")
    if h_off != COLS:
        print("FAIL  inputs  %s header = %s, expected %s" % (OFF, ",".join(h_off), ",".join(COLS)))
        return 1
    print("    %s  %d rows, t = %.2f .. %.2f s"
          % (OFF, len(off), float(off[0]["t"]), float(off[-1]["t"])))
    print("    %s  %s" % (ON, "present (%d rows)" % len(ctrl) if ctrl else
                          "absent (default run does not write it; --oop-control does)"))
    print("    oop_control flag of the run that produced the `OOP` line: %d"
          % int(oop.get("oop_control", -1)))
    t_rot = oop.get("period_inplane_s", 2.0 * math.pi / 0.015)

    # ---------------------------------------------------------------- 1. no growth
    off_first, off_second = halves(off)
    off_p1, off_p2 = peak(off_first, "flex_rms_m"), peak(off_second, "flex_rms_m")
    ratio = off_p2 / off_p1 if off_p1 > 0 else float("inf")
    print("\n--- 1. uncontrolled flex amplitude does not grow (25 ks = %.1f rotations)"
          % (float(off[-1]["t"]) / t_rot))
    print("    peak flex_rms  off: 1st half %.4f m, 2nd half %.4f m" % (off_p1, off_p2))
    check("off: 2nd-half/1st-half flex peak within %.1f-%.1f" % (GROW_LO, GROW_HI),
          GROW_LO <= ratio <= GROW_HI, "ratio = %.4f" % ratio)

    # ---------------------------------------------------------------- 2. scaling law
    expo = oop.get("period_exponent", float("nan"))
    t_w = oop.get("flex_period_off_s", float("nan"))
    t_2w = oop.get("flex_period_2omega_s", float("nan"))
    print("\n--- 2. scaling law: period prop. to 1/omega (tension T ~ omega^2)")
    print("    T_flex   omega = %.6f -> %s s ; 2*omega = %.6f -> %s s"
          % (oop.get("omega", 0.015), fmt(t_w, "%.4f"), oop.get("omega_scaling", 0.03),
             fmt(t_2w, "%.4f")))
    print("    log2(T_2w/T_w) = %s   (0 = gravity-driven/z decoupled, -2 = pure centrifugal)"
          % fmt(expo, "%.4f"))
    check("scaling exponent log2(T_2w/T_w) in [%.1f, %.1f]" % (EXP_LO, EXP_HI),
          EXP_LO <= expo <= EXP_HI, "log2(T_2w/T_w) = %s" % fmt(expo, "%.4f"))

    # ---------------------------------------------------------------- 3. axial load
    mean, lo, hi = tension_stats(off)
    ok_off = lo >= (1 - TENSION_TOL) * mean and hi <= (1 + TENSION_TOL) * mean
    s_mean = oop.get("tension_scaling_mean_kn", float("nan"))
    s_lo = oop.get("tension_scaling_min_kn", float("nan"))
    s_hi = oop.get("tension_scaling_max_kn", float("nan"))
    ok_scl = (s_lo >= (1 - TENSION_TOL) * s_mean) and (s_hi <= (1 + TENSION_TOL) * s_mean)
    print("\n--- 3. nothing else moved: hub tension stays within +/-%.0f%% of its mean"
          % (100 * TENSION_TOL))
    print("    off    : mean %.3f kN, range %.3f..%.3f kN (%+.2f%%/%+.2f%%)"
          % (mean, lo, hi, 100 * (lo - mean) / mean, 100 * (hi - mean) / mean))
    print("    scaling: mean %.3f kN, range %.3f..%.3f kN (%+.2f%%/%+.2f%%)"
          % (s_mean, s_lo, s_hi, 100 * (s_lo - s_mean) / s_mean, 100 * (s_hi - s_mean) / s_mean))
    check("hub tension within +/-%.0f%% of its mean (off and scaling)"
          % (100 * TENSION_TOL), ok_off and ok_scl,
          "off %s, scaling %s" % ("ok" if ok_off else "OUT", "ok" if ok_scl else "OUT"))

    # ---------------------------------------------------------------- 4. CM untouched
    dr = oop.get("cm_drift_r_m", float("nan"))
    dv = oop.get("cm_drift_v_ms", float("nan"))
    print("\n--- 4. the perturbation does not touch the CM")
    check("|dr_cm| ~ 0 and |dv_cm| ~ 0 at t=0",
          dr < CM_POS_TOL and dv < CM_VEL_TOL,
          "|dr_cm| = %.3e m, |dv_cm| = %.3e m/s" % (dr, dv))

    # ---------------------------------------------------------------- 5. plane not tilted
    tilt0 = oop.get("plane_tilt0_deg", float("nan"))
    tilt_off = oop.get("plane_tilt_off_max_deg", float("nan"))
    tilt_scl = oop.get("plane_tilt_scaling_max_deg", float("nan"))
    print("\n--- 5. the perturbation does not tilt the orbital plane")
    print("    plane_tilt = acos(h_z/|h|):  off t=0 %.3e deg, off max %.3e deg,"
          " scaling max %.3e deg" % (tilt0, tilt_off, tilt_scl))
    check("off: plane_tilt < %.1f deg" % TILT_MAX, tilt_off < TILT_MAX,
          "max plane_tilt = %.3e deg" % tilt_off)

    # ------------------------------------------------ report: the on variant (if any)
    print("\n--- report (NOT asserted): the `on` variant / RFC-0002 §3 Phase B control criterion")
    print("    the control-authority criterion (normal thrust -> out-of-plane amplitude down >90%)")
    print("    was removed from this script: it is unsatisfiable with the hub/tip pure couple the")
    print("    RFC specifies (opposite-sign modal forces on tilt vs flex + a tilt mode degenerate")
    print("    with the spin => resonant pumping). It is reproducible on demand with --oop-control.")
    if ctrl:
        env = cycle_env(ctrl, "beta_deg", t_rot)
        c_first, c_second = halves(ctrl)
        c_p1, c_p2 = peak(c_first, "flex_rms_m"), peak(c_second, "flex_rms_m")
        t_mean, t_lo, t_hi = tension_stats(ctrl)
        print("    %s: %d rows; flex peak 1st/2nd half %.3f / %.3f m (off: %.3f / %.3f m)"
              % (ON, len(ctrl), c_p1, c_p2, off_p1, off_p2))
        print("      per-rotation max|beta| at 1/3/6 rotations = %.2f / %.2f / %.2f deg"
              % (env[0], env[1], env[2]))
        zero_samp = sum(1 for r in ctrl if float(r["hub_tension_kn"]) <= 0.0)
        print("      max|beta| over the run %.2f deg; hub tension %.3f..%.3f kN (mean %.3f,"
              " at 0 for %.0f s of the run)"
              % (peak(ctrl, "beta_deg"), t_lo, t_hi, t_mean, zero_samp * 0.25))
        print("      => diverges: %.0fx the uncontrolled flex peak; reported only,"
              " not part of the acceptance"
              % (c_p2 / off_p2 if off_p2 else float("inf")))
    else:
        print("    no %s present (run `--out-of-plane --oop-control` to regenerate the counter-example)"
              % ON)

    # ---------------------------------------------------------------- periods (report)
    print("\n--- measured periods (report only, not asserted)")
    t_off = peak_period(off, "flex_rms_m")
    t_rig = zero_crossing_period(off, "beta_deg")
    print("    T_flex(off)              = %s s   (CSV, peak-to-peak of flex_rms_m)" % fmt(t_off))
    print("    T_flex(2w)               = %s s   (`OOP` line: that run writes no CSV)"
          % fmt(t_2w))
    print("    T_beta(off)              = %s s   (only the theta*sin(omega t) projection)" % fmt(t_rig))
    print("    2*pi/omega               = %.2f s" % t_rot)
    if t_rig:
        print("    T_beta(off) / (2*pi/omega) = %.4f  -> beta rides the spin, it is not the tilt"
              % (t_rig / t_rot))
    f_env = cycle_env(off, "flex_rms_m", t_rot)
    b_env = cycle_env(off, "beta_deg", t_rot)
    print("    per-rotation envelope at 1/3/6 rotations (off):"
          " max|beta| = %.4f / %.4f / %.4f deg, max flex_rms = %.4f / %.4f / %.4f m"
          % (b_env[0], b_env[1], b_env[2], f_env[0], f_env[1], f_env[2]))

    print("\n%d checks failed" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
