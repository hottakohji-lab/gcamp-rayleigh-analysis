"""
rayleigh.csv の全チャンネルの平均ベクトルを1枚の極座標図に重ねる。

使い方:
    python rayleigh_overlay.py <rayleigh.csv があるフォルダ> [--ref 5] [--alpha 0.05]

出力: 同じフォルダに rayleigh_overlay.png
    左 = バーストの立ち上がり位相、右 = バースト内の速い振動の位相
    矢印の向き = 平均位相、長さ = R (1 に近いほど毎回同じ位相)
    青の実線 = Rayleigh p < alpha、灰色の破線 = 有意差なし
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, GRAY, INK, MUTED, SURFACE = "#2a78d6", "#9a998f", "#0b0b0b", "#52514e", "#fcfcfb"


def spread(angles, min_sep):
    """ラベル同士が重ならないよう、角度を最小間隔 min_sep[deg] まで押し広げる"""
    order = np.argsort(angles)
    a = np.asarray(angles, float)[order].copy()
    for _ in range(50):
        moved = False
        for i in range(1, len(a)):
            gap = a[i] - a[i - 1]
            if gap < min_sep:
                push = (min_sep - gap) / 2
                a[i - 1] -= push
                a[i] += push
                moved = True
        if not moved:
            break
    out = np.empty_like(a)
    out[order] = a
    return out


def panel(ax, d, title, alpha):
    ax.set_facecolor(SURFACE)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.32)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["", "0.5", "", "R = 1"], fontsize=7.5, color=MUTED)
    ax.set_rlabel_position(135)
    ax.set_xticks(np.deg2rad(np.arange(0, 360, 45)))
    ax.set_xticklabels(["0°", "45°", "90°", "135°", "±180°", "-135°", "-90°", "-45°"], fontsize=9, color=MUTED)
    ax.grid(color="#e2e1dc", lw=0.6)
    ax.spines["polar"].set_visible(False)
    ax.plot(np.linspace(0, 2 * np.pi, 361), np.ones(361), color="#cfcec8", lw=0.8)

    d = d.dropna(subset=["mean_deg", "R"])
    lab_deg = spread(d.mean_deg.to_numpy(), 11.0)
    for (_, row), ld in zip(d.iterrows(), lab_deg):
        sig = row.p_rayleigh < alpha
        th = np.deg2rad(row.mean_deg)
        ax.annotate("", xy=(th, row.R), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", lw=2 if sig else 1.4, color=BLUE if sig else GRAY,
                                    linestyle="-" if sig else (0, (3, 2)), shrinkA=0, shrinkB=0, mutation_scale=12))
        # 先端からラベルまでの引き出し線
        ax.plot([th, np.deg2rad(ld)], [row.R + 0.03, 1.17], color="#cfcec8", lw=0.6, zorder=1)
        ax.text(np.deg2rad(ld), 1.24, str(int(row.channel)), ha="center", va="center", fontsize=10,
                color=INK if sig else MUTED, fontweight="bold" if sig else "normal")
    ax.set_title(title, color=INK, fontsize=12, pad=26)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--ref", default="5")
    ap.add_argument("--alpha", type=float, default=0.05)
    args = ap.parse_args()

    folder = Path(args.folder)
    ray = pd.read_csv(folder / "rayleigh.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12, 6.6), subplot_kw={"projection": "polar"})
    panel(axes[0], ray[ray.phase == "burst"], "Burst onset phase", args.alpha)
    panel(axes[1], ray[ray.phase == "fast"], "Fast oscillation phase (~120 ms)", args.alpha)

    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=BLUE, lw=2, label=f"Rayleigh p < {args.alpha}"),
               Line2D([], [], color=GRAY, lw=1.4, ls=(0, (3, 2)), label="n.s.")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=9.5, labelcolor=MUTED)
    fig.suptitle(f"Mean phase vectors of all channels vs ch{args.ref}   "
                 "(direction = mean phase, length = R, number = channel)", color=INK, fontsize=11.5)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.savefig(folder / "rayleigh_overlay.png", dpi=150, facecolor=SURFACE)
    print(f"保存: {folder / 'rayleigh_overlay.png'}")


if __name__ == "__main__":
    main()
