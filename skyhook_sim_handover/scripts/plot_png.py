#!/usr/bin/env python3
"""
Render the Rust skyhook telemetry CSVs with stdlib + Pillow only
(no numpy / matplotlib / pandas).

Reads telemetry_baseline.csv, telemetry_spinal.csv and telemetry_full.csv from
the current directory, writes skyhook_comparison.png (1400x1200, RGB) with four
stacked panels sharing a 0..300 s time axis: hub tension, tip tension, winch
rest length and capture-mass altitude.

Run from the package root:  python3 scripts/plot_png.py
"""

import csv
import math
import os
import sys

from PIL import Image, ImageDraw, ImageFont

MODE = sys.argv[1] if len(sys.argv) > 1 else "short"
SUFFIX = "" if MODE == "short" else "_long"
OUT = "skyhook_comparison.png" if MODE == "short" else "skyhook_comparison_long.png"
WIDTH, HEIGHT = 1400, 1200
BACKGROUND, INK, MUTED = (255, 255, 255), (40, 40, 40), (105, 105, 105)
GRID, FRAME, CAPTURE_COLOR = (228, 228, 228), (140, 140, 140), (200, 40, 40)
CAPTURE_TIME = 209.4  # pi / omega: tether tip pointing at Earth (design capture phase)
COLORS = {"baseline": (128, 128, 128), "spinal": (31, 103, 183), "full": (230, 126, 34)}

# title, y-axis label, CSV column, runs to draw
PANELS = (
    ("Hub Tension", "Hub tension (kN)", "t_hub_kn", ("baseline", "spinal", "full")),
    ("Tip Tension", "Tip tension (kN)", "t_tip_kn", ("baseline", "spinal", "full")),
    ("Winch Segment Rest Length", "Rest length l0 (m)", "l0_m", ("spinal", "full")),
    ("Capture Mass Altitude", "CM altitude (km)", "cm_alt_km", ("baseline", "spinal", "full")),
)


def read_csv(path):
    """Return {column: [floats]} for one telemetry file."""
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {name: [float(row[name]) for row in rows] for name in rows[0]}


def make_fonts():
    def font(size):
        try:
            return ImageFont.load_default(size=size)
        except TypeError:  # very old Pillow: only the fixed bitmap font
            return ImageFont.load_default()

    return {"title": font(24), "panel": font(17), "label": font(14),
            "legend": font(13), "tick": font(12)}


def nice_ceil(value):
    """Smallest 'round' number (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8 x 10^k) >= value."""
    magnitude = 10.0 ** math.floor(math.log10(value) + 1e-12)
    for mult in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0):
        if mult * magnitude >= value - 1e-12:
            return mult * magnitude
    return 10.0 * magnitude


def tick_values(lo, hi, step):
    value, values = math.ceil(lo / step - 1e-9) * step, []
    while value <= hi + 1e-9 * max(1.0, abs(hi)):
        values.append(round(value, 10))
        value += step
    return values


def y_axis(vmin, vmax, target=5):
    """Return (bottom, top, ticks, step): small margins, 5-6 round tick values."""
    span = (vmax - vmin) or abs(vmax) or 1.0
    lo, hi = vmin - 0.04 * span, vmax + 0.04 * span
    if vmin >= 0.0:  # keep non-negative quantities from dipping below zero
        lo = max(lo, 0.0)

    step = nice_ceil((hi - lo) / target)
    ticks = tick_values(lo, hi, step)
    if len(ticks) < 5:  # snap the frame to round bounds when that buys a tick
        low = math.floor(lo / step + 1e-9) * step
        high = math.ceil(hi / step - 1e-9) * step
        high = max(high, 0.0) if vmin >= 0.0 else high
        snapped = tick_values(low, high, step)
        if 5 <= len(snapped) <= 6:
            lo, hi, ticks = low, high, snapped
    return lo, hi, ticks, step


def tick_text(value, step):
    decimals = 0 if step >= 1.0 else min(4, max(0, int(-math.floor(math.log10(step)))))
    return f"{value:.{decimals}f}"


def draw_text(draw, x, y, text, font, fill, halign="left", valign="top"):
    left, top, right, bottom = draw.textbbox((0, 0), text, font=font)
    x -= {"left": 0, "right": right - left, "center": (right - left) / 2}[halign]
    y -= {"top": 0, "bottom": bottom - top, "middle": (bottom - top) / 2}[valign]
    draw.text((x - left, y - top), text, font=font, fill=fill)


def draw_rotated_text(image, x, y, text, font, fill):
    """Paste text rotated 90 degrees CCW, centred on (x, y)."""
    left, top, right, bottom = font.getbbox(text)
    layer = Image.new("RGBA", (right - left + 2, bottom - top + 2), (0, 0, 0, 0))
    ImageDraw.Draw(layer).text((1 - left, 1 - top), text, font=font, fill=fill + (255,))
    layer = layer.rotate(90, expand=True)
    image.paste(layer, (int(x - layer.width / 2), int(y - layer.height / 2)), layer)


def dashed_line(draw, p0, p1, color, width=2, dash=9.0, gap=6.0):
    x0, y0 = p0
    x1, y1 = p1
    length = math.hypot(x1 - x0, y1 - y0)
    ux, uy = (x1 - x0) / length, (y1 - y0) / length
    pos = 0.0
    while pos < length:
        end = min(pos + dash, length)
        draw.line([(x0 + ux * pos, y0 + uy * pos), (x0 + ux * end, y0 + uy * end)],
                  fill=color, width=width)
        pos = end + gap


def draw_legend(draw, entries, x_right, y_center, font):
    """Entries are (label, color, dashed); drawn right-aligned above the frame."""
    widths = [30 + font.getlength(label) + 22 for label, _, _ in entries]
    x = x_right - (sum(widths) - 22)
    for (label, color, dashed), width in zip(entries, widths):
        if dashed:
            dashed_line(draw, (x, y_center), (x + 24, y_center), color, 2, 7.0, 4.0)
        else:
            draw.line([(x, y_center), (x + 24, y_center)], fill=color, width=3)
        draw_text(draw, x + 30, y_center, label, font, INK, "left", "middle")
        x += width


def plot_panel(image, draw, rect, panel, runs, xlim, fonts, bottom_panel):
    title, ylabel, key, names = panel
    x0, y0, x1, y1 = rect

    values = [v for name in names for v in runs[name][key]]
    ylo, yhi, yticks, ystep = y_axis(min(values), max(values))
    sx = lambda t: x0 + (t - xlim[0]) / (xlim[1] - xlim[0]) * (x1 - x0)
    sy = lambda v: y1 - (v - ylo) / (yhi - ylo) * (y1 - y0)

    span = xlim[1] - xlim[0]
    xstep = 50 if span <= 400 else (600 if span <= 8000 else 2500)
    xticks = list(range(int(xlim[0]), int(xlim[1]) + 1, xstep))
    for value in xticks:
        draw.line([(sx(value), y0), (sx(value), y1)], fill=GRID)
        draw.line([(sx(value), y1), (sx(value), y1 + 4)], fill=MUTED)
        if bottom_panel:
            draw_text(draw, sx(value), y1 + 8, f"{value:.0f}", fonts["tick"], MUTED, "center")
    for value in yticks:
        draw.line([(x0, sy(value)), (x1, sy(value))], fill=GRID)
        draw.line([(x0 - 4, sy(value)), (x0, sy(value))], fill=MUTED)
        draw_text(draw, x0 - 9, sy(value), tick_text(value, ystep), fonts["tick"], MUTED,
                  "right", "middle")

    for name in names:
        draw.line([(sx(t), sy(v)) for t, v in zip(runs[name]["t"], runs[name][key])],
                  fill=COLORS[name], width=2, joint="curve")
    draw.rectangle(rect, outline=FRAME, width=1)

    capture_x = sx(CAPTURE_TIME)
    dashed_line(draw, (capture_x, y0), (capture_x, y1), CAPTURE_COLOR, 2, 9.0, 6.0)

    draw_text(draw, x0, y0 - 34, title, fonts["panel"], INK)
    draw_rotated_text(image, x0 - 64, (y0 + y1) / 2, ylabel, fonts["label"], INK)
    if bottom_panel:
        draw_text(draw, (x0 + x1) / 2, y1 + 30, "Time (s)", fonts["label"], INK, "center")

    entries = [(name, COLORS[name], False) for name in names]
    entries.append(("capture", CAPTURE_COLOR, True))
    draw_legend(draw, entries, x1, y0 - 26, fonts["legend"])


def main():
    runs = {name: read_csv(f"telemetry_{name}{SUFFIX}.csv") for name in COLORS}
    panels = list(PANELS)
    if "a_alt_km" in runs["full"]:  # 慢环的观测量：等效半长轴高度，不受残余偏心率干扰
        panels[3] = ("Orbit Semi-major Axis", "Semi-major axis (km)", "a_alt_km",
                     ("baseline", "spinal", "full"))
    if MODE != "short":  # 长跑再看瞬时高度摆动和偏心率
        panels.append(("CM Altitude", "CM altitude (km)", "cm_alt_km",
                       ("baseline", "spinal", "full")))
        if "ecc" in runs["full"]:
            panels.append(("Eccentricity", "e", "ecc", ("baseline", "spinal", "full")))
    fonts = make_fonts()

    height = HEIGHT + (len(panels) - 4) * 150
    image = Image.new("RGB", (WIDTH, height), BACKGROUND)
    draw = ImageDraw.Draw(image)
    title = "Skyhook Telemetry Comparison" + (" - long horizon (25 ks, capture + tip-up release)" if MODE != "short" else "")
    draw_text(draw, WIDTH / 2, 24, title, fonts["title"], INK, "center")

    left, right, top, bottom, gap = 112, WIDTH - 46, 96, 62, 52
    panel_height = (height - top - bottom - (len(panels) - 1) * gap) // len(panels)
    times = [t for name in COLORS for t in runs[name]["t"]]
    xlim = (min(times), max(times))

    for index, panel in enumerate(panels):
        y0 = top + index * (panel_height + gap)
        plot_panel(image, draw, (left, y0, right, y0 + panel_height), panel, runs, xlim,
                   fonts, index == len(panels) - 1)

    image.save(OUT)
    print(f"output: {os.path.abspath(OUT)}")
    print(f"size:   {os.path.getsize(OUT)} bytes ({WIDTH}x{image.height} RGB)")


if __name__ == "__main__":
    main()
