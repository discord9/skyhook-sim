# Rotating Skyhook — 2D dynamics, hierarchical control and rendezvous

A zero-dependency Rust simulation of a 100 km rotating skyhook tether in low Earth orbit
(11 lumped masses, 10 unilateral spring/damper segments, velocity-Verlet + floating origin),
plus a four-layer control stack and three experiment scenarios. It grew out of a small
hand-over package; the physics engine stayed, the test rig around it was rebuilt.

Everything runs in **fractions of a second** and needs nothing beyond `cargo` and
`python3` (the plotting scripts use Pillow only, never matplotlib).

```text
crates/skyhook-core/   # zero-dependency library
├── physics.rs         # bead-spring engine, equilibrium initialisation, capture / release
├── control.rs         # spinal valve, cerebellar re-trim, brain orbit control, phase controller
└── rendezvous.rs      # nominal pre-scan, ballistic payload, online shooting solver
crates/skyhook-cli/    # scenario driver: short / --long / --rendezvous, CSV telemetry
scripts/               # plotting and acceptance checks
docs/                  # HANDOVER.md (formulas, acceptance tables), rfcs/
```

## Quick start

```bash
cargo run --release                 # 300 s: capture shock, spinal vs full stack
cargo run --release -- --long       # 25 000 s: capture + tip-up release + circularisation
cargo run --release -- --rendezvous # ballistic payload, nine-point phase sweep

python3 scripts/plot_png.py            # skyhook_comparison.png
python3 scripts/plot_png.py long       # skyhook_comparison_long.png
python3 scripts/plot_rendezvous.py     # rendezvous.png

# run each mode first, then its checker (checkers read the CSVs from the repo root)
python3 scripts/check_short.py         # 22 acceptance checks on the short run
python3 scripts/check_long.py          # 15 acceptance checks on the long run
python3 scripts/check_rendezvous.py    # RFC-0001 2.3: nine-point sweep + no side effects
python3 scripts/check_out_of_plane.py  # RFC-0002 Phase B: flex mode, scaling law, plane tilt
python3 scripts/check_lorentz.py       # RFC-0002 Phase C: energy identity of the Lorentz work

./target/release/skyhook-sim --out-of-plane          # RFC-0002 Phase B
./target/release/skyhook-sim --lorentz               # RFC-0002 Phase C
```

### Desktop app (native, no browser)

```bash
cargo run -p skyhook-desktop --release            # 1280x860 window
cargo run -p skyhook-desktop --release -- --selftest 60   # headless smoke test
```

eframe/egui window with the same three viewports (macro orbit / chord-aligned tether with
50x bending / 2 km end-game scope), live charts, and the control bar. It drives
`skyhook-core` directly — no wasm, no IPC. This is the day-to-day build; the browser page is
the shareable one.

### Browser demo (wasm, no JS dependencies)

```bash
python3 scripts/build_web.py          # cargo build -> web/skyhook_wasm.wasm (58 KB)
python3 -m http.server 8801 --directory web   # open http://127.0.0.1:8801/index.html
python3 scripts/bundle_single_html.py # -> web/skyhook_demo.html (single file, file:// safe)
python3 web/verify_headless.py --url http://127.0.0.1:8801/index.html --frames 90 --speed 20
```

## What each scenario shows

**Short run (300 s).** The tether starts in the gravity+centrifugal equilibrium
(hub 227.4 kN, tip 91.0 kN, pre-stretched) and stays flat — no start-up transient. At
t = 209.4 s (tether tip pointing at Earth) a 2 t payload is captured with a 50 m/s
velocity error: hub tension spikes to 357.9 kN, the passive winch damps it back to
~240 kN within a minute, and a conventional baseline keeps ringing.

**Long run (25 000 s, ~4.4 orbits).** Capture at 209.4 s, tip-up release at 452 s, then
the slow layers do their work: the brain recovers the semi-major axis from 405 km back to
519.9 km and damps the eccentricity from 0.0162 to 0.0011 (altitude swing 196 km → 9.8 km),
the cerebellum returns the cable to its nominal length. One capture+release costs ~95 m/s;
at the 500 N thruster level that alone is 14 ks of full thrust, which is exactly why the
run has to be that long.

**Rendezvous.** A ballistic payload is launched from 100 km 515 s before the tip-down
crossing at 7949.8 s. With the tether 20° out of phase the tip misses by 18.3 km; the
cerebellum's phase mode trims the cable (fed by an online secant solver on the signed
along-track miss) and brings the tip to the crossing. A second stage then aims the payload:
a dry run of the same deterministic trajectory gives the tip's actual arrival point, and a
3-iteration Newton solve spends **0.03 m/s of injection Δv** to land the payload there.
Nine offsets (−30…30°) all capture with **0.000 m miss** (perfect state knowledge, so this is
the mechanism limit, not the engineering one) and 0.7–3.5 m/s of closing speed, which the
coupled reach envelope absorbs. A navigation-noise sweep makes the gap explicit: over the
7 949 s prediction horizon the pointing error is amplified **×25 in position and 21.9 m per
mm/s in velocity**, i.e. a 120 m capture envelope needs the tip's state estimated to ~2 m and
~2 mm/s.

## Browser demo

`crates/skyhook-wasm` exposes the core through a raw C ABI (no wasm-bindgen, zero imports) and a
single flat `Float64Array` snapshot per frame. `web/` is a zero-build ES-module page with three
viewports that solve the five-orders-of-magnitude scale problem:

* **macro orbit** — Earth, the 520 km orbit circle and the 100 km tether at true scale, plus the
  hub thrust arrow (so the brain's prograde/retrograde switching is visible);
* **co-rotating tether** — camera locked to the hub→tip chord, segments heat-coloured by
  `T / T_nom`, normal bending exaggerated 50x;
* **2 km end-game scope** — the tip on a 100 m grid, with capture/release markers;
* **charts** — rolling `T_hub`, `L0` and eccentricity strips;
* controls for speed (1x/5x/20x), capture now, release 2 t / 5 t and the three control layers.

The page loads the wasm module (dev: `fetch`, release: inlined base64).
`scripts/bundle_single_html.py` inlines it as base64 into one 104 KB HTML that runs from
`file://` with zero network requests. The headless harness (`web/verify_headless.py`) drives real
Firefox, posts the HUD text and canvas PNGs back, and fails on any console error.

## Design notes worth knowing

* **Equilibrium initialisation.** `Skyhook::new` integrates the tension profile from the
  discrete force balance (`T_i = T_{i-1} + m_i(g_i - g_cm - w^2(s_i - a))`) and sets
  `rest_len_i = seg - T_i/k`. Skipping this excites a full-amplitude axial breathing mode
  (0 ↔ 455 kN, 13 s period) that buries the capture shock completely.
* **The spinal winch is passive and preloaded.** It only pays cable out above
  `1.08 * t_nom`, so injected power `P = -T * dl0/dt <= 0` always. Without the preload the
  ~14 kN permanent over-tension after a capture ratchets the cable out forever (1.5 km in
  2 h) and no slow re-trim can ever win.
* **The cerebellum is quiet-gated.** It reels the paid-out cable back at <= 0.08 m/s only
  while the 10 s low-passed tension ripple is below 10 % of nominal, so it never pumps
  energy back during a shock wave.
* **The brain needs both terms.** A pure semi-major-axis law cannot circularise: prograde
  thrust helps at apogee and hurts at perigee. The eccentricity-vector term
  `-k_e (e . r_hat)` is what flattens the orbit, and `k_a` has to stay soft or the clamped
  square-wave thrust starves that term of authority.
* **Rendezvous accuracy.** The phase is driven to < 0.01°, but 40–160 m of miss remains
  from the elastic transient of the cable-return leg. Terminal guidance on the payload is
  the honest next step; the repository does not pretend otherwise.

## Out-of-plane (RFC-0002 Phase A/B)

The core is `Vec3`: planar scenes keep `z` bitwise zero and are unchanged, but the third
dimension is genuinely coupled. `--out-of-plane` kicks the tip 1 m/s along the orbit normal
(zero net momentum, CM drift measured at 0) and reports two distinct things:

* the **flex** mode (the residual after subtracting the chord) at **177.93 s**, versus the
  tether's rotation period 418.88 s — non-degenerate, so it is a real elastic mode, not a
  projection of the spin. (An earlier version reported 88.98 s: that was the *rectified*
  `flex_rms` signal, whose |sin| halves the period. A 5.60 mHz |sin| peaks at 11.23 mHz, exactly
  the number that was quoted; the period must be measured on the signed residual.)
* doubling ω gives 88.78 s, i.e. period exponent **−log2(T₂ω/T_ω) = −1.0030**. A taut tether's
  restoring force is its tension (`T ∝ ω²`), so 1.0 is the tension-restored answer; 0 would be
  gravity-driven "fake 3D" and −2 centrifugal. The equilibrium hub tension going 223.7 → 898.8 kN
  under the same doubling confirms `T ∝ ω²`.

`β = asin(ê·ẑ)` is **not** a tilt: for a rigid tilt θ it equals `θ·sin(ωt)`, which is why the
off run reports `T_β = 418.95 s` — exactly `2π/ω`. The real tilt is `acos(h_z/|h|)`, reported as
`plane_tilt` (7.3e-6°, matching the 1.3e-7 rad the kick imprints because the two ends sit at
different radii).

**Negative result, kept on purpose.** A hub/tip normal force couple cannot damp this. Twelve
parameter sets diverge; the tilt envelope goes 9.9° → 67.5° within one rotation, while a 500 N
couple's free drift is 1.8°/rotation — resonant pumping, not a gain problem. The couple's axis
rotates with the tether at ω and the tilt has no restoring stiffness at ω/n ≈ 13, so any DC
component pumps it; the flex mode is non-degenerate but the same couple has opposite
generalized-force signs on the two modes. Real damping needs two independent actuators or an
inertial one. Reproduce with `--oop-control` (opt-in; the default run is clean).

## Electrodynamics (RFC-0002 Phase C, C2)

`--lorentz` puts the tether in a dipole field (`m̂ = ẑ`, fixed in the inertial frame) and carries a
current. The acceptance is an energy identity, not a force printout: `E(t) − E(0) = ∫Σ F_L·v dt −
∫P_damp dt`, closed to 3.5e-7 over 300 s and 2.1e-5 over 25 ks. Two corrections came out of it: the
model's segment force has a viscous term (`c = 200 N·s/m`), so "springs are conservative" was wrong;
and the analytic anchor must be the tether *midpoint* radius (the mass CM is +1.3 %, which would
fail a 1 % test).

`--lorentz-lib` asks whether **current modulation** can damp in-plane libration, as the EDT
literature does. Answer: no, in this configuration, for three independent reasons.
1. The law keys on `sign(θ̇·τ_N)`; measured `θ̇ > 0` and `τ_N > 0` always, 0 switchings in 60
   attitude turns, so the current sits at `(1−k)·I₀`.
2. My "constant current averages to zero work" control was wrong: the net work is **+5.28e7 J**
   (8 % of the path). The Lorentz load is uniform per unit *length* but the mass is not (the CM is
   20 km from the hub), giving a constant-sign torque `I·B·(1/2 − a/L)·L² = 7.14e4 N·m` that spins
   the tether up by 0.33 % in 57 ks.
3. The load cycle is dominated by *launch*, not by the 2 t mass step: carrying a payload from
   tip-down to tip-up takes ~3.9e10 J out of the tether's 2.2e12 J per cycle, so the CM altitude
   falls 520 → −684 km in 10 cycles.

The scripted regression test now asserts that refutation, so if current modulation ever starts
working, the suite says so.

## 3D rendezvous (Phase E): the solver is sound, the budget is not

The 3×3 injection solve closes to 1e-5 m at φ = 1° when the budget is lifted, so the solver is not
what fails. The budget is: the payload's launch velocity is ~6.87 km/s from 100 km away, so tilting
the launch out of plane by φ puts `|v|·sinφ` of normal velocity into the injection. Measured
`required Δv / (|v|sinφ) = 1.0003 / 1.0009`, i.e. it *is* the launch's normal component, not aiming
error. With the same 5 m/s budget the two-dimensional sweep passes 9/9 at φ = 0 (miss ≤ 8.7e-6 m,
Δv 0.005–0.047 m/s) and the out-of-plane limit is **φ ≤ 0.0417°**. The measured cliff sits exactly
there (0.040° passes, 0.045° fails), and the Jacobian is not the problem: `cond₁ = 1.2514` for both
the 2×2 and the 3×3, with all three levers ≈ the 515 s time of flight.

## Throughput: what this skyhook can actually move

`--campaign` and `--campaign-duty` answer the operational question rather than a nominal one. The
first assumption to discard is "one payload per rotation" — the pace is set by how fast the reboost
can put the orbit back, not by the rotation period.

| case | cadence | throughput |
| --- | --- | --- |
| one-way, 250 kg, 500 N, paced by reboost | 11 837 s per payload | 1.83 t/day |
| one-way, 1 000 kg, 1.5 kN | 5 370 s | 16.1 t/day |
| two-way 2:1, 100 kg, 500 N | **868.6 s** (the capture-phase floor) | **9.95 t/day** |
| two-way 2:1, 250 kg, 500 N | 2 456 s | 8.80 t/day |

The per-cycle cost of a one-way lift is `2*(m/M)*w*L` = 0.032 m/s per kg — the payload goes from
`v_cm − wL` at tip-down to `v_cm + wL` at tip-up and the tether pays the difference. Grapple error
contributes ≤ 2 % and does not even add systematically (`--grapple-dv 0/5/50` moves the 1 t cost from
31.83 to 31.19 m/s), so it was never the bill.

**A skyhook that only throws upward is always draining its orbit**, and no thruster size fixes an
unbounded bill. Adding an inbound catch at the bottom collapses it: 250 kg costs 7.077 → 2.548 → 0.552
m/s per cycle at inbound:outbound = 1:0 → 1:1 → 2:1, and the secular drift goes −10.05 → −2.18 →
−0.09 km per cycle. Neutrality sits at **≈2.3:1**, not 1:1 (a pure angular-momentum estimate says
1.18:1; the 2× gap is spin exchange plus the CM shift from carrying the payload at the tip for half a
rotation, which is not isolated).

At 2:1 the residual is the *inelastic catch* and nothing else: `0.5*m_red*Δv_rel²` = 3.5e8 J per
payload = 1.11 km of semi-major axis = 0.61 m/s equivalent against 0.552 measured. Holding 1 t per
rotation therefore costs about **160 N of the existing 500 N budget**.

So the limiter is no longer propulsion, it is **the catch**: above 500 kg the exchange fails on a
1 244 m/s overtake — 60 s of slack and 683 kN peak tension (3.0× nominal). The engineering levers are
a longer-stroke damper or an inbound delivered at a compatible relative velocity, not a bigger engine.

Also worth knowing: the reboost itself is *gain* limited, not thrust limited. `k_a = 0.01 N/m`
commands 100 N at a 10 km error — a fifth of the 500 N cap — so recovery is first-order with
`τ = M*v/(2*a*k_a)` = 4 139 s regardless of payload and cap. `--ka-schedule on` (0.01 inside 5 km,
0.05 outside 20 km) plus `--ke-reserve 0.4` halves the 250 kg cadence; the reservation is what keeps
the eccentricity term from being starved by the shared clamp, and it restores circularisation at
1.5 kN (`e_end` 0.00067 vs 0.00113 baseline) though not at 500 N, where `ρ·cap` = 200 N is too small.

## Known limitations

* Planar scenes only in the desktop/web views; the out-of-plane mode is CLI-only for now.
* No skip-rope mode, no J2, no aerodynamics.
* The capture box is 200 m / 5 m/s — coarse for a real grapple.
* A 2 t release does not produce slack; 4–5 t does (verified separately, not shipped).
* No license file yet.

Full details, formulas and acceptance tables: [`docs/HANDOVER.md`](docs/HANDOVER.md).
Design proposals: [`RFC-0001`](docs/rfcs/RFC-0001.md) (workspace/wasm/full-range rendezvous, done)
and [`RFC-0002`](docs/rfcs/RFC-0002.md) (3D extension: Vec3 core, out-of-plane modes, electrodynamic tether).
