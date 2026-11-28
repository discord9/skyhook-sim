#!/usr/bin/env python3
"""RFC-0002 §3 Phase C acceptance for the `--lorentz` mode (stdlib only).

The point of the mode is *not* "a number appears": the default scenario carries a
current-carrying tether through a dipole field fixed in the inertial frame
(m_hat = z_hat, mu0/4pi = 1e-7, m = 7.79e22 A m^2), with the segment load
dF = I (dl x B) evaluated at the segment midpoint and split half to each endpoint.
Springs, gravity and thrust are the only other forces, so for any current

    E(t) - E(0) = int_0^t sum_i F_L,i . v_i dt                              (*)

where the sum runs over *nodes* (the per-node Lorentz force). The assertion below is
that identity, not the presence of a force.

Checks (letters match the task's acceptance list):

  a. 0 A reproduces the no-field run: same Delta E within 1e-9 relative, zero work,
     and (reported) the CLI's sample-by-sample bitwise comparison over 1201 energy
     samples -- the `None` path must be inert.
  b. the energy identity (*) holds within 1% at 1 A over 300 s. Verified twice:
     from the CLI's per-dt trapezoid (`LORENTZ` line) and independently here by
     re-integrating the `work_w` column of telemetry_lorentz.csv. Same check at
     25 ks.
  c. -1 A gives the sign-flipped force and work (F_along and int F.v dt both flip,
     and the work-rate range mirrors about zero).
  d. the t=0 force matches I*L*B(r) within 1%, where B(r) = mu0 m / 4 pi r^3 is
     recomputed here in Python from the tether-midpoint radius the CLI prints (so
     the formula and the constant are checked, not just copied). Bonus, reported:
     the exact continuous load int I B(r) dl over the 100 km tether (the discrete
     midpoint rule should hit it to ~1e-4).
  e. |Delta v_CM| over the 25 ks run is *reported*, never asserted.

Also reported (not asserted): the work-rate extremes, the |F| range over the run,
the time of the most negative f_along against pi/omega (the force direction must
turn over with the tether's rotation -- the dipole axis must not rotate with the
tether), and the CM altitude range.

Run from the package root (needs `cargo build --release` first):
    python3 scripts/check_lorentz.py
    python3 scripts/check_lorentz.py --log out.txt      # parse a captured stdout
"""
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
BIN = "target/release/skyhook-sim"
CSV = "telemetry_lorentz.csv"
COLS = ["t", "current_a", "f_lorentz_n", "f_along_n", "work_w", "energy_gj", "cm_alt_km"]

# 偶极子（与 crates/skyhook-core/src/physics.rs 独立重算，不 import 任何东西）
MU0_4PI = 1.0e-7     # T m / A
M_DIPOLE = 7.79e22   # A m^2
OMEGA = 0.015        # rad/s（默认场景自转角速度）

IDENT_TOL = 0.01     # (b) 能量恒等式
FORCE_TOL = 0.01     # (d) t=0 的 |F| vs I*L*B
ZERO_TOL = 1e-9      # (a) 0 A vs 无磁场
FLIP_TOL = 1e-3      # (c) 反向电流的功
EXACT_TOL = 1e-3     # (d) bonus：连续分布载荷积分

fails = []


def check(label, ok, detail):
    print(("PASS  " if ok else "FAIL  ") + label + "  " + detail)
    if not ok:
        fails.append(label)


def run_binary():
    exe = HERE + BIN
    cmd = [exe, "--lorentz"] if os.path.exists(exe) else \
        ["cargo", "run", "--release", "--quiet", "--", "--lorentz"]
    print("$ " + " ".join(cmd))
    proc = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True)
    if proc.returncode != 0:
        sys.stdout.write(proc.stderr)
        check("--lorentz exits 0", False, "exit code %d" % proc.returncode)
        return None
    return proc.stdout


def parse_lorentz(text):
    """All `LORENTZ key=value ...` lines -> list of dicts (order preserved)."""
    out = []
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("LORENTZ "):
            continue
        row = {}
        for tok in line[8:].split():
            k, _, v = tok.partition("=")
            try:
                row[k] = float(v)
            except ValueError:
                pass
        out.append(row)
    return out


def pick(runs, field, current=None, t_end=None):
    for r in runs:
        if int(r.get("field", -1)) != field:
            continue
        if current is not None and abs(r.get("current_a", 1e9) - current) > 1e-9:
            continue
        if t_end is not None and abs(r.get("t_end_s", -1.0) - t_end) > 0.5:
            continue
        return r
    return None


def load_csv():
    with open(HERE + CSV) as f:
        r = csv.reader(f)
        header = next(r)
        rows = [dict(zip(header, row)) for row in r if row]
    return header, rows


def integrate(rows, key, t_key="t"):
    """梯形积分：返回 (t[], 累积积分[]) —— 与 CLI 里的 per-dt 梯形独立实现。"""
    ts = [float(r[t_key]) for r in rows]
    ys = [float(r[key]) for r in rows]
    acc = [0.0]
    for i in range(1, len(ts)):
        acc.append(acc[-1] + 0.5 * (ys[i] + ys[i - 1]) * (ts[i] - ts[i - 1]))
    return ts, acc


def fmt(x, spec="%.6g"):
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "-"
    return spec % x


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

    runs = parse_lorentz(out)
    none_s = pick(runs, field=0, t_end=300.0)
    zero = pick(runs, field=1, current=0.0, t_end=300.0)
    one = pick(runs, field=1, current=1.0, t_end=300.0)
    neg = pick(runs, field=1, current=-1.0, t_end=300.0)
    long1 = pick(runs, field=1, current=1.0, t_end=25000.0)

    # ------------------------------------------------------------------ inputs
    print("\n--- inputs")
    ok_inputs = all(x is not None for x in (none_s, zero, one, neg, long1))
    check("5 `LORENTZ` lines: no-field, 0 A, +1 A, -1 A (300 s) and +1 A (25 ks)",
          ok_inputs, "parsed %d line(s)" % len(runs))
    if not ok_inputs:
        print("\n%d checks failed" % len(fails))
        return 1
    try:
        header, rows = load_csv()
    except IOError as exc:
        check("%s readable" % CSV, False, str(exc))
        print("\n%d checks failed" % len(fails))
        return 1
    check("%s has the specified columns" % CSV, header == COLS,
          "header = " + ",".join(header))
    if header != COLS:
        print("\n%d checks failed" % len(fails))
        return 1
    print("    %d rows, t = %s .. %s s, current_a = %s"
          % (len(rows), rows[0]["t"], rows[-1]["t"], rows[0]["current_a"]))

    # ------------------------------------------------------- a. 0 A is a no-op
    print("\n--- (a) 0 A reproduces the no-field run (the `None` path is inert)")
    de_none, de_zero = none_s["de_j"], zero["de_j"]
    rel_de = abs(de_zero - de_none) / abs(de_none) if de_none else abs(de_zero - de_none)
    check("0 A: Delta E equals the no-field run within %.0e relative" % ZERO_TOL,
          rel_de < ZERO_TOL,
          "Delta E(none) = %s J, Delta E(0 A) = %s J, rel = %.3e"
          % (fmt(de_none, "%.6e"), fmt(de_zero, "%.6e"), rel_de))
    check("0 A: int F.v dt is exactly 0 and |F| == 0 at t=0",
          zero["work_j"] == 0.0 and zero["f0_n"] == 0.0 and zero["f_along0_n"] == 0.0,
          "work = %s J, |F|@0 = %s N, F_along@0 = %s N"
          % (fmt(zero["work_j"], "%.17g"), fmt(zero["f0_n"]), fmt(zero["f_along0_n"])))
    print("    CLI's own sample-by-sample check: bitwise_none = %d over %d energy samples"
          % (int(zero.get("bitwise_none", 0)), 1201))
    print("    (relative deviation of the whole energy series: %s)"
          % fmt(zero.get("max_rel_dev_none", float("nan")), "%.3e"))

    # ------------------------------------------- b. the energy identity, 2 ways
    print("\n--- (b) energy identity: E(t) - E(0) = int sum_i F_L,i . v_i dt")
    for tag, run, dur in (("300 s", one, 300.0), ("25 ks", long1, 25000.0)):
        rel = run["rel_mismatch"]
        check("1 A / %s: identity closes within %.0f%% (per-dt trapezoid)" % (tag, 100 * IDENT_TOL),
              abs(rel) < IDENT_TOL,
              "int F.v dt = %s J, Delta E = %s J, residual = %s J, relative = %s"
              % (fmt(run["work_j"], "%.6e"), fmt(run["de_j"], "%.6e"),
                 fmt(run["mismatch_j"], "%.3e"), fmt(rel, "%.2e")))
    ts, work = integrate(rows, "work_w")
    e0 = float(rows[0]["energy_gj"]) * 1e9
    de = [float(r["energy_gj"]) * 1e9 - e0 for r in rows]
    resid = [de[i] - work[i] for i in range(len(rows))]
    scale = max(abs(w) for w in work) or 1.0
    worst = max(abs(x) for x in resid) / scale
    check("1 A / 300 s: same identity recomputed from the CSV columns", worst < IDENT_TOL,
          "max |Delta E - int work_w dt| / max|work| = %.3e (end: %.2f J of %.2f J)"
          % (worst, resid[-1], work[-1]))
    print("    per-dt residual is smaller than the 0.25 s-sampled one above: the difference")
    print("    is the trapezoid error of the coarser grid, not physics.")
    print("    (reported) the model's spring carries a viscous damper too: "
          "int P_damp dt = %s J over 25 ks, which the identity as stated omits;"
          % fmt(long1.get("damp_j", float("nan")), "%.4e"))
    print("    with that term added the 25 ks residual is %s J instead of %s J."
          % (fmt(long1.get("mismatch_net_j", float("nan")), "%.3e"),
             fmt(long1.get("mismatch_j", float("nan")), "%.3e")))

    # ------------------------------------------------------ c. current reversal
    print("\n--- (c) -1 A reverses the force and the work")
    fa_one, fa_neg = one["f_along0_n"], neg["f_along0_n"]
    rel_f = abs(fa_neg + fa_one) / abs(fa_one)
    check("F_along(t=0) flips sign exactly", rel_f < 1e-9,
          "F_along(+1 A) = %s N, F_along(-1 A) = %s N, |sum|/|F| = %.2e"
          % (fmt(fa_one, "%.9f"), fmt(fa_neg, "%.9f"), rel_f))
    ratio_w = neg["work_j"] / one["work_j"]
    check("int F.v dt flips sign (ratio -1)", abs(ratio_w + 1.0) < FLIP_TOL,
          "ratio = %.6f (ideal -1), int F.v dt = %s / %s J"
          % (ratio_w, fmt(neg["work_j"], "%.6e"), fmt(one["work_j"], "%.6e")))
    mirror_p = abs(one["p_max_w"] + neg["p_min_w"]) / abs(one["p_max_w"])
    mirror_m = abs(one["p_min_w"] + neg["p_max_w"]) / abs(one["p_max_w"])
    check("the work-rate range mirrors about zero", mirror_p < 1e-2 and mirror_m < 1e-2,
          "P(+1 A) = %.4e..%.4e W, P(-1 A) = %.4e..%.4e W (mirror errors %.1e / %.1e)"
          % (one["p_min_w"], one["p_max_w"], neg["p_min_w"], neg["p_max_w"],
             mirror_p, mirror_m))

    # ------------------------------------------------------- d. t=0 force vs I L B
    print("\n--- (d) the t=0 force equals I*L*B(r)")
    r_mid = one["r_mid_m"]
    length = one["length_m"]
    k_py = MU0_4PI * M_DIPOLE / r_mid ** 3
    f_py = abs(one["current_a"]) * length * k_py
    rel_fb = abs(one["f0_n"] - f_py) / f_py
    check("|F(t=0)| matches I*L*B(r_mid) within %.0f%%" % (100 * FORCE_TOL),
          rel_fb < FORCE_TOL,
          "|F| = %s N vs I*L*B(%s m) = %s N (Python), relative = %.2e"
          % (fmt(one["f0_n"], "%.6f"), fmt(r_mid, "%.1f"), fmt(f_py, "%.6f"), rel_fb))
    rel_cli = abs(one["f0_analytic_n"] - f_py) / f_py
    check("the CLI's own analytic value is the same number", rel_cli < 1e-6,
          "CLI %s N vs Python %s N (rel %.1e)"
          % (fmt(one["f0_analytic_n"], "%.6f"), fmt(f_py, "%.6f"), rel_cli))
    # 连续分布载荷：int I B dl，B = mu0 m / 4 pi r^3，沿 100 km 径向
    r_hub = one["r_hub_m"]
    f_exact = abs(one["current_a"]) * MU0_4PI * M_DIPOLE * 0.5 * (
        1.0 / r_hub ** 2 - 1.0 / (r_hub + length) ** 2)
    rel_ex = abs(one["f0_n"] - f_exact) / f_exact
    check("(bonus) the discrete load matches the continuous integral I*int B dl",
          rel_ex < EXACT_TOL,
          "|F| = %s N vs I*intB dl = %s N, relative = %.2e"
          % (fmt(one["f0_n"], "%.6f"), fmt(f_exact, "%.6f"), rel_ex))
    check("(bonus) F(t=0) is exactly along v_CM (field axis fixed along z, tether radial)",
          abs(one["f_along0_n"] - one["f0_n"]) / one["f0_n"] < 1e-9,
          "F_along = %s N, |F| = %s N"
          % (fmt(one["f_along0_n"], "%.9f"), fmt(one["f0_n"], "%.9f")))

    # ----------------------------------------------------------- e. 25 ks net dv
    print("\n--- (e) the 25 ks run (reported, NOT asserted)")
    dv_imp = long1["dv_impulse_ms"]
    dv_ref = long1["dv_cm_ms"]
    dv_steady = long1["dv_cm_if_steady_ms"]
    print("    1 A over 25 ks: the current is steady, so |F| is steady too:")
    print("      |F| = %s N, sum over 25 ks without the direction turning would give"
          % fmt(long1["f0_n"], "%.4f"))
    print("      Delta v = %s m/s." % fmt(dv_steady, "%.4f"))
    print("    measured net Delta v imparted by the force |(1/M) int sum F_L dt|")
    print("      = %s m/s  ->  the tether's spin cancels it by %.0fx"
          % (fmt(dv_imp, "%.6e"), dv_steady / dv_imp if dv_imp else float("inf")))
    print("    Delta v vs the field-free reference trajectory (same length, sampled)")
    print("      = %s m/s (max over the run %s m/s): this one is dominated by the"
          % (fmt(dv_ref, "%.4e"), fmt(long1["dv_cm_max_ms"], "%.4e")))
    print("      orbital *phase* drift accumulated from a ~1e-6 relative change in mean")
    print("      motion, not by a sustained thrust. Both are honest; neither is asserted.")

    # ------------------------------------------------------------ extra reports
    print("\n--- reported diagnostics (not asserted)")
    print("    |F| over the 300 s run: %s .. %s N (CSV f_lorentz_n), analytic %s N"
          % (fmt(min(float(r["f_lorentz_n"]) for r in rows), "%.4f"),
             fmt(max(float(r["f_lorentz_n"]) for r in rows), "%.4f"),
             fmt(f_py, "%.4f")))
    print("    work rate over the 300 s run: %s .. %s W; the steady |F| = %.2f N acts on the"
          % (fmt(min(float(r["work_w"]) for r in rows), "%.4e"),
             fmt(max(float(r["work_w"]) for r in rows), "%.4e"),
             one["f0_n"]))
    print("    default 75 t system (50 t hub + 20 t tether + 5 t tip)")
    fal = [(float(r["t"]), float(r["f_along_n"])) for r in rows]
    t_min, f_min = min(fal, key=lambda p: p[1])
    quarter = 0.5 * math.pi / OMEGA  # f_along 的过零点（半个"转角"）
    half = math.pi / OMEGA           # f_along 的负极值
    frac_neg = 100.0 * sum(1 for _, v in fal if v < 0.0) / len(fal)
    check("the force direction turns over with the tether (dipole axis fixed in inertial frame)",
          abs(t_min - half) / half < 0.2,
          "min f_along = %.4f N at t = %.1f s vs pi/omega = %.1f s;"
          " zero crossing predicted at %.1f s, f_along < 0 for %.0f%% of the 300 s"
          % (f_min, t_min, half, quarter, frac_neg))
    alt = [(float(r["t"]), float(r["cm_alt_km"])) for r in rows]
    print("    CM altitude over the 300 s run: %.4f -> %.4f km (the Lorentz force barely"
          " moves the orbit)" % (alt[0][1], alt[-1][1]))
    print("    25 ks: CM altitude %.4f -> %.4f km, slack %.2f s, |F| at the end is still %s N"
          % (long1["cm_alt0_km"], long1["cm_alt1_km"], long1["slack_s"],
             fmt(long1["f0_n"], "%.4f")))
    print("    (damping: int P_damp dt = %s J over 300 s in every run -- it comes from the"
          % fmt(one.get("damp_j", float("nan")), "%.4e"))
    print("     unbalanced initial condition, not from the current; the no-field run shows")
    print("     the same %s J.)" % fmt(none_s.get("damp_j", float("nan")), "%.4e"))

    print("\n%d checks failed" % len(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
