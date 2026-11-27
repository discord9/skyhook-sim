#!/usr/bin/env python3
"""
读取 Rust 仿真导出的 telemetry_*.csv 并绘制对比图。
依赖: matplotlib, pandas (pip install matplotlib pandas)
"""
import pandas as pd
import matplotlib.pyplot as plt

def main():
    base = pd.read_csv("telemetry_baseline.csv")
    spinal = pd.read_csv("telemetry_spinal.csv")

    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True)

    # 1. 主站端张力对比
    axes[0].plot(base["t"], base["t_hub_kn"], label="Baseline (OFF)", alpha=0.75)
    axes[0].plot(spinal["t"], spinal["t_hub_kn"], label="Spinal Damper (ON)", linewidth=1.8)
    axes[0].axvline(100.0, color="red", linestyle="--", alpha=0.6, label="Capture Shock")
    axes[0].set_ylabel("Hub Tension (kN)")
    axes[0].set_title("Skyhook Capture Shock Response: Baseline vs. Passive Winch Damper")
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    # 2. 末端张力对比
    axes[1].plot(base["t"], base["t_tip_kn"], label="Baseline (OFF)", alpha=0.75)
    axes[1].plot(spinal["t"], spinal["t_tip_kn"], label="Spinal Damper (ON)", linewidth=1.8)
    axes[1].axvline(100.0, color="red", linestyle="--", alpha=0.6)
    axes[1].set_ylabel("Tip Tension (kN)")
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)

    # 3. 绞盘收放长度
    axes[2].plot(spinal["t"], spinal["l0_m"], color="green", label="Winch Segment L0 (m)")
    axes[2].axvline(100.0, color="red", linestyle="--", alpha=0.6)
    axes[2].set_xlabel("Time (s)")
    axes[2].set_ylabel("L0 Length (m)")
    axes[2].legend()
    axes[2].grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig("skyhook_comparison.png", dpi=150)
    print("已生成对比图: skyhook_comparison.png")
    plt.show()

if __name__ == "__main__":
    main()
