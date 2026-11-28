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

* the **flex** mode (the residual after subtracting the chord) at **88.98 s**, versus the
  tether's rotation period 418.88 s — non-degenerate, so it is a real elastic mode, not a
  projection of the spin;
* doubling ω gives 44.41 s, i.e. period exponent **−log2(T₂ω/T_ω) = −1.0026**. A taut tether's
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

## Known limitations

* Planar scenes only in the desktop/web views; the out-of-plane mode is CLI-only for now.
* No skip-rope mode, no J2, no aerodynamics.
* The capture box is 200 m / 5 m/s — coarse for a real grapple.
* A 2 t release does not produce slack; 4–5 t does (verified separately, not shipped).
* No license file yet.

Full details, formulas and acceptance tables: [`docs/HANDOVER.md`](docs/HANDOVER.md).
Design proposals: [`RFC-0001`](docs/rfcs/RFC-0001.md) (workspace/wasm/full-range rendezvous, done)
and [`RFC-0002`](docs/rfcs/RFC-0002.md) (3D extension: Vec3 core, out-of-plane modes, electrodynamic tether).
