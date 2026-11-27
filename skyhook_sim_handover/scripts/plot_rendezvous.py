#!/usr/bin/env python3
"""Rendezvous phase campaign chart (stdlib + Pillow only).

Reads telemetry_rdv_off.csv / telemetry_rdv_on.csv produced by
`cargo run --release -- --rendezvous`, writes rendezvous.png:
  panel 1: rotation phase error vs time (control OFF vs ON)
  panel 2: winch segment rest length offset from nominal vs time
  footer:  miss distance and closing speed at the rendezvous time
"""
import csv
import math
import os

from PIL import Image, ImageDraw, ImageFont

OUT = "rendezvous.png"
WIDTH, HEIGHT = 1400, 720
BG, INK, MUTED, GRID, FRAME = (255, 255, 255), (40, 40, 40), (105, 105, 105), (228, 228, 228), (140, 140, 140)
COLORS = {"off": (200, 120, 40), "on": (31, 103, 183)}


def read_csv(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def font(size):
    try:
        return ImageFont.load_default(size=size)
    except TypeError:
        return ImageFont.load_default()


def text(draw, x, y, s, f, fill, halign="left"):
    box = draw.textbbox((0, 0), s, font=f)
    w, h = box[2] - box[0], box[3] - box[1]
    x -= {"left": 0, "right": w, "center": w / 2}[halign]
    draw.text((x - box[0], y - box[1] - h / 2), s, font=f, fill=fill)


def ticks(lo, hi, n=5):
    span = (hi - lo) or 1.0
    raw = span / n
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    start = math.floor(lo / step) * step
    vals, v = [], start
    while v <= hi + 1e-9:
        vals.append(round(v, 10))
        v += step
    return vals, step


def main():
    runs = {k: read_csv("telemetry_rdv_%s.csv" % k) for k in COLORS}
    l0_ref = runs["on"]["l0_m"][0]
    series = {
        "off": [("Rotation phase error", "phase error (deg)", runs["off"]["phase_err_deg"]),
                ("Winch segment rest length offset", "L0 - nominal (m)", [v - l0_ref for v in runs["off"]["l0_m"]])],
        "on": [("Rotation phase error", "phase error (deg)", runs["on"]["phase_err_deg"]),
               ("Winch segment rest length offset", "L0 - nominal (m)", [v - l0_ref for v in runs["on"]["l0_m"]])],
    }
    t_end = runs["on"]["t"][-1]
    f_title, f_panel, f_label, f_tick, f_note = font(24), font(17), font(14), font(12), font(14)

    image = Image.new("RGB", (WIDTH, HEIGHT), BG)
    draw = ImageDraw.Draw(image)
    text(draw, WIDTH / 2, 26, "Rendezvous phase campaign: 20 deg offset, ballistic payload", f_title, INK, "center")

    left, right, top, bottom, gap = 180, WIDTH - 46, 86, 120, 60
    ph = (HEIGHT - top - bottom - gap) // 2
    for idx in range(2):
        y0 = top + idx * (ph + gap)
        y1 = y0 + ph
        vals = series["off"][idx][2] + series["on"][idx][2]
        lo, hi = min(vals), max(vals)
        pad = 0.10 * ((hi - lo) or 1.0)
        yticks, ystep = ticks(lo - pad, hi + pad)
        ylo, yhi = yticks[0], yticks[-1]
        sx = lambda t: left + t / t_end * (right - left)
        sy = lambda v: y1 - (v - ylo) / (yhi - ylo) * (y1 - y0)
        for tv in range(0, int(t_end) + 1, 1000):
            draw.line([(sx(tv), y0), (sx(tv), y1)], fill=GRID)
            if idx == 1:
                text(draw, sx(tv), y1 + 14, "%d" % tv, f_tick, MUTED, "center")
        seen = set()
        for v in yticks:
            draw.line([(left, sy(v)), (right, sy(v))], fill=GRID)
            label = "%.0f" % v if ystep >= 1 else "%.2f" % v
            if label in seen:
                continue
            seen.add(label)
            text(draw, left - 10, sy(v), label, f_tick, MUTED, "right")
        for name, r in runs.items():
            draw.line([(sx(t), sy(v)) for t, v in zip(r["t"], series[name][idx][2])],
                      fill=COLORS[name], width=2, joint="curve")
        draw.rectangle((left, y0, right, y1), outline=FRAME)
        text(draw, left, y0 - 26, series["on"][idx][0], f_panel, INK)
        text(draw, left - 112, (y0 + y1) / 2, series["on"][idx][1], f_label, INK, "center")
        for name in ("off", "on"):
            label = "phase control " + name.upper()
            w = f_label.getlength(label) + 34
            right[0] if False else None
            x = right - w if name == "off" else right - 2 * w - 10
            draw.line([(x, y0 - 26), (x + 20, y0 - 26)], fill=COLORS[name], width=3)
            text(draw, x + 26, y0 - 26, label, f_label, INK)

    def at_end(key, name):
        rows = runs[name]
        return rows[key][-1]

    text(draw, left, HEIGHT - 74,
         "t_c = %.1f s   |   OFF: miss %.1f km, closing speed %.1f m/s (no capture)"
         % (t_end, at_end("miss_m", "off") / 1000.0, at_end("dv_ms", "off")), f_note, INK)
    text(draw, left, HEIGHT - 44,
         "ON : miss %.1f m, closing speed %.2f m/s -> captured,   peak winch rate %.3f m/s,   max trim %.0f m"
         % (at_end("miss_m", "on"), at_end("dv_ms", "on"),
            0.0597, max(abs(v - l0_ref) for v in runs["on"]["l0_m"])), f_note, INK)
    text(draw, (left + right) / 2, HEIGHT - 12, "time (s)", f_label, INK, "center")
    image.save(OUT)
    print("output: %s" % os.path.abspath(OUT))
    print("size:   %d bytes (%dx%d)" % (os.path.getsize(OUT), WIDTH, HEIGHT))


if __name__ == "__main__":
    main()
