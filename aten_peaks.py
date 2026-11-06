"""
GCaMP トレース (ATEN1, ATEN2, ...) のバースト単位のピーク検出と、基準チャンネルとの位相差の算出。

使い方:
    python aten_peaks.py <データ.xlsx または .csv> [--ref 5] [--sheet f_f0]

解析の考え方:
    1. 基準チャンネルでバースト (約2.4 s 間隔のまとまった発火) を検出
    2. バーストごとに各チャンネルの「ピーク時刻」と「半値立ち上がり時刻」を求め、基準との差を位相差とする
       (位相[deg] = 時間差 / バースト周期 × 360)
    3. バースト内の速い振動 (約0.15 s 周期) について、バーストごとの相互相関で時間差を求める

出力: 入力ファイルと同じ場所の <ファイル名>_analysis/ フォルダ
    data_renamed.csv     列名を数字だけにして番号順に並べたデータ
    burst_peaks.csv      バースト × チャンネルごとのピーク時刻・高さ・半値立ち上がり時刻・時間差
    phase_summary.csv    チャンネルごとの位相差のまとめ
    rayleigh.csv         バースト位相・速い振動位相それぞれの Rayleigh 検定 (と 0° 方向への V 検定)
    rayleigh_burst.png   バースト位相のローズ図
    rayleigh_fast.png    速い振動位相のローズ図
    rayleigh_overlay.png 全チャンネルの平均ベクトルを重ねた図 (rayleigh_overlay.py で作成)
    traces.png           トレース・バースト区間・ピークの図
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import percentile_filter
from scipy.signal import butter, find_peaks, savgol_filter, sosfiltfilt
from scipy.stats import norm


def load(path: Path, sheet: str) -> pd.DataFrame:
    if path.suffix.lower() in (".xlsx", ".xls"):
        df = pd.read_excel(path, sheet_name=sheet)
    else:
        df = pd.read_csv(path)
    # ATEN1 -> "1" に改名し、番号順に並べる
    rename = {c: re.sub(r"^\s*ATEN\s*", "", str(c)) for c in df.columns if re.match(r"^\s*ATEN\s*\d+", str(c))}
    df = df.rename(columns=rename)
    chans = sorted(rename.values(), key=int)
    df = df[["time_s"] + chans].apply(pd.to_numeric, errors="coerce").dropna()
    return df.reset_index(drop=True)


def slow(y, fs):
    """退色成分を除き、速い振動を均した信号 (バースト検出用)"""
    base = percentile_filter(y, 5, size=int(4.0 * fs))
    return savgol_filter(y - base, int(0.15 * fs) | 1, 2)


def fast(y, fs):
    """バースト内の速い振動だけを取り出す (3–20 Hz)"""
    sos = butter(3, [3, 20], btype="band", fs=fs, output="sos")
    return sosfiltfilt(sos, y)


def detect_bursts(t, s, fs):
    noise = 1.4826 * np.median(np.abs(np.diff(s))) / np.sqrt(2)
    idx, _ = find_peaks(s, prominence=max(10 * noise, 0.3 * np.ptp(s) * 0.1), distance=int(1.5 * fs))
    return idx


def half_rise(t, s, i0, ip, base, peak):
    """i0〜ip の間で、初めて base + 0.5*(peak-base) を超えた時刻 (線形補間)"""
    thr = base + 0.5 * (peak - base)
    seg = s[i0:ip + 1]
    above = np.nonzero(seg >= thr)[0]
    if len(above) == 0 or above[0] == 0:
        return t[i0 + (above[0] if len(above) else 0)]
    k = i0 + above[0]
    return t[k - 1] + (thr - s[k - 1]) / (s[k] - s[k - 1]) * (t[k] - t[k - 1])


def xcorr_lag(a, b, fs, max_lag):
    a = (a - a.mean()) / (a.std() + 1e-12)
    b = (b - b.mean()) / (b.std() + 1e-12)
    n = int(round(max_lag * fs))
    lags = np.arange(-n, n + 1)
    cc = np.array([np.mean(a[max(0, -k):len(a) - max(0, k)] * b[max(0, k):len(b) - max(0, -k)]) for k in lags])
    j = int(np.argmax(np.abs(cc)))
    sub = 0.0
    if 0 < j < len(cc) - 1:  # 放物線補間でサンプル間隔より細かく
        y0, y1, y2 = np.abs(cc[j - 1:j + 2])
        den = y0 - 2 * y1 + y2
        sub = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    return (lags[j] + sub) / fs, cc[j]  # 正 = b が a より遅れる


def wrap(deg):
    """角度を -180〜180° に収める"""
    return (np.asarray(deg) + 180) % 360 - 180


def rayleigh(deg):
    """Rayleigh 検定 (位相が一様か、どこかに偏っているか) と、0° 方向への V 検定"""
    deg = np.asarray(deg, float)
    deg = deg[~np.isnan(deg)]
    n = len(deg)
    if n < 3:
        return {"n": n, "mean_deg": np.nan, "R": np.nan, "z": np.nan, "p_rayleigh": np.nan, "p_v_test_0deg": np.nan}
    a = np.deg2rad(deg)
    C, S = np.cos(a).sum(), np.sin(a).sum()
    Rn = np.hypot(C, S)
    R = Rn / n
    z = n * R ** 2
    # Zar (Biostatistical Analysis) の近似式
    p = float(np.clip(np.exp(np.sqrt(1 + 4 * n + 4 * (n ** 2 - Rn ** 2)) - (1 + 2 * n)), 0, 1))
    # V 検定: 「基準と同時 (0°)」に揃っているか
    u = C * np.sqrt(2 / n)  # V = Rn*cos(mean - 0°) = C
    p_v = float(1 - norm.cdf(u))
    return {"n": n, "mean_deg": float(np.rad2deg(np.arctan2(S, C))), "R": R, "z": z,
            "p_rayleigh": p, "p_v_test_0deg": p_v}


def rose_plot(bp, ray, kind, chans, title, path):
    blue, ink, muted = "#2a78d6", "#0b0b0b", "#52514e"
    ncol = 4
    nrow = int(np.ceil(len(chans) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 3.4 * nrow), subplot_kw={"projection": "polar"})
    for ax in np.ravel(axes)[len(chans):]:
        ax.set_visible(False)
    for ax, c in zip(np.ravel(axes), chans):
        d = bp[(bp.channel == c) & bp.valid][f"{kind}_phase_deg"].dropna()
        st = ray[ray.channel == c].iloc[0]
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_ylim(0, 1.15)
        ax.set_yticks([0.5, 1.0])
        ax.set_yticklabels([])
        ax.set_xticks(np.deg2rad([0, 90, 180, 270]))
        ax.set_xticklabels(["0°", "90°", "±180°", "-90°"], fontsize=8, color=muted)
        ax.grid(color="#dddddd", lw=0.6)
        ax.spines["polar"].set_color("#cccccc")
        ax.plot(np.deg2rad(d), np.ones(len(d)), "o", ms=8, color=blue, mec="white", mew=1.5, alpha=0.9)
        if st.n >= 3:
            ax.annotate("", xy=(np.deg2rad(st.mean_deg), st.R), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="-|>", color=ink, lw=2))
            p = st.p_rayleigh
            ptxt = "p<0.001" if p < 0.001 else f"p={p:.3f}"
            sub = f"n={int(st.n)}  R={st.R:.2f}  {ptxt}\nmean {st.mean_deg:+.0f}°"
        else:
            sub = f"n={int(st.n)} (too few)"
        ax.set_title(f"ch{c}", fontsize=11, color=ink, fontweight="bold", pad=14)
        ax.text(0.5, -0.2, sub, transform=ax.transAxes, ha="center", va="top", fontsize=8.5, color=muted)
    fig.suptitle(title + "  (dot = one burst, arrow = mean vector)", color=ink, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor="#fcfcfb")
    plt.close(fig)


def circ_mean_deg(deg):
    r = np.deg2rad(deg)
    return np.rad2deg(np.arctan2(np.mean(np.sin(r)), np.mean(np.cos(r))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--ref", default="5", help="位相差の基準チャンネル番号")
    ap.add_argument("--sheet", default="f_f0", help="Excel のシート名")
    args = ap.parse_args()

    path = Path(args.path)
    out = path.with_name(path.stem + "_analysis")
    out.mkdir(exist_ok=True)

    df = load(path, args.sheet)
    df.to_csv(out / "data_renamed.csv", index=False, encoding="utf-8-sig")
    t = df["time_s"].to_numpy()
    fs = 1.0 / np.median(np.diff(t))
    chans = [c for c in df.columns if c != "time_s"]
    ref = args.ref

    S = {c: slow(df[c].to_numpy(), fs) for c in chans}
    F = {c: fast(df[c].to_numpy(), fs) for c in chans}

    bpk = detect_bursts(t, S[ref], fs)
    # 各バーストの立ち上がり点 (基準チャンネルのピーク前の谷)
    onsets = []
    for n, ip in enumerate(bpk):
        lo = ip - int(1.5 * fs)
        if n > 0:
            lo = max(lo, (bpk[n - 1] + ip) // 2)
        onsets.append(lo + int(np.argmin(S[ref][lo:ip])))
    # 各バーストの区間: 立ち上がりの 0.3 s 前 〜 次バーストの立ち上がりの 0.3 s 前
    win = []
    for n, on in enumerate(onsets):
        i0 = max(0, on - int(0.3 * fs))
        i1 = onsets[n + 1] - int(0.3 * fs) if n + 1 < len(onsets) else min(len(t) - 1, on + int(2.5 * fs))
        win.append((i0, i1))
    burst_period = float(np.median(np.diff(t[bpk]))) if len(bpk) > 1 else np.nan

    # 速い振動の周期 (基準チャンネルの自己相関の最初の山)
    seg = np.concatenate([F[ref][a:b] for a, b in win])
    ac = np.correlate(seg - seg.mean(), seg - seg.mean(), "full")[len(seg) - 1:]
    pk, _ = find_peaks(ac[: int(0.5 * fs)])
    fast_period = pk[0] / fs if len(pk) else np.nan

    rows = []
    for b, (i0, i1) in enumerate(win, start=1):
        for c in chans:
            s = S[c]
            ip = i0 + int(np.argmax(s[i0:i1]))
            base = float(np.min(s[i0:ip + 1]))
            amp = float(s[ip] - base)
            raw_peak = float(df[c].iloc[ip])
            lag_fast, r_fast = xcorr_lag(F[ref][i0:i1], F[c][i0:i1], fs, 0.6 * fast_period)
            rows.append({
                "burst": b, "channel": c,
                "peak_s": t[ip], "peak_f_f0": raw_peak, "amp": amp,
                "half_rise_s": half_rise(t, s, i0, ip, base, s[ip]),
                "fast_lag_s": lag_fast, "fast_r": r_fast,
            })
    bp = pd.DataFrame(rows)
    r = bp[bp.channel == ref].set_index("burst")
    bp["peak_lag_s"] = bp.peak_s - bp.burst.map(r.peak_s)
    bp["rise_lag_s"] = bp.half_rise_s - bp.burst.map(r.half_rise_s)

    # 振幅がノイズに埋もれているバーストは除外 (基準振幅の 15% 未満)
    bp["valid"] = bp.amp >= 0.15 * bp.burst.map(r.amp)

    # バーストごとの位相 [deg]
    #   burst_phase: 立ち上がりのずれ / そのバーストの周期 (次のバーストまでの間隔) × 360
    #   fast_phase : 速い振動のずれ / 速い振動の周期 × 360 (逆向きの相関なら +180)
    rise = r.half_rise_s.sort_index().to_numpy()
    local_T = np.append(np.diff(rise), np.diff(rise)[-1]) if len(rise) > 1 else np.array([np.nan])
    bp["burst_period_s"] = bp.burst.map(dict(zip(r.sort_index().index, local_T)))
    bp["burst_phase_deg"] = wrap(bp.rise_lag_s / bp.burst_period_s * 360)
    bp["fast_phase_deg"] = wrap(bp.fast_lag_s / fast_period * 360 + np.where(bp.fast_r < 0, 180, 0))
    bp.to_csv(out / "burst_peaks.csv", index=False, encoding="utf-8-sig")

    ray = []
    for kind in ("burst", "fast"):
        for c in chans:
            if c == ref:
                continue
            d = bp[(bp.channel == c) & bp.valid]
            ray.append({"phase": kind, "channel": c, **rayleigh(d[f"{kind}_phase_deg"].to_numpy())})
    ray = pd.DataFrame(ray)
    ray.to_csv(out / "rayleigh.csv", index=False, encoding="utf-8-sig")
    for kind, title in (("burst", f"Burst onset phase vs ch{ref}"), ("fast", f"Fast oscillation phase vs ch{ref}")):
        rose_plot(bp, ray[ray.phase == kind], kind, [c for c in chans if c != ref], title, out / f"rayleigh_{kind}.png")
    # 全チャンネルの平均ベクトルを重ねた図 (rayleigh_overlay.png)
    import subprocess, sys
    subprocess.run([sys.executable, str(Path(__file__).with_name("rayleigh_overlay.py")), str(out), "--ref", ref], check=True)

    summ = []
    for c in chans:
        d = bp[(bp.channel == c) & bp.valid]
        # 相関が負 (逆向きに振れる) のときは半周期 (180°) ずれとして扱う
        fdeg = d.fast_lag_s / fast_period * 360 + np.where(d.fast_r < 0, 180, 0)
        summ.append({
            "channel": c,
            "n_bursts": len(d),
            "rise_lag_ms": 1000 * d.rise_lag_s.median(),
            "rise_lag_sd_ms": 1000 * d.rise_lag_s.std(),
            "rise_phase_deg": d.rise_lag_s.median() / burst_period * 360,
            "peak_lag_ms": 1000 * d.peak_lag_s.median(),
            "peak_lag_sd_ms": 1000 * d.peak_lag_s.std(),
            "fast_lag_ms": 1000 * d.fast_lag_s.median(),
            "fast_phase_deg": circ_mean_deg(fdeg) if len(d) else np.nan,
            "fast_r": d.fast_r.median(),
        })
    summ = pd.DataFrame(summ)
    summ.to_csv(out / "phase_summary.csv", index=False, encoding="utf-8-sig")

    fig, axes = plt.subplots(len(chans), 1, figsize=(14, 1.3 * len(chans)), sharex=True)
    for ax, c in zip(axes, chans):
        ax.plot(t, df[c], lw=0.5, color="0.35")
        for (i0, i1) in win:
            ax.axvspan(t[i0], t[i1], color="tab:blue", alpha=0.06, lw=0)
        d = bp[bp.channel == c]
        ax.plot(d.peak_s[d.valid], d.peak_f_f0[d.valid], "v", ms=5, color="crimson")
        ax.plot(d.peak_s[~d.valid], d.peak_f_f0[~d.valid], "v", ms=5, mfc="none", color="0.6")
        ax.set_ylabel(c, rotation=0, labelpad=12, fontweight="bold" if c == ref else None)
    axes[-1].set_xlabel("time [s]")
    fig.tight_layout()
    fig.savefig(out / "traces.png", dpi=150)

    print(f"基準: {ref}  バースト数 {len(bpk)}  バースト周期 {burst_period:.2f} s  速い振動の周期 {fast_period*1000:.0f} ms")
    print("バースト時刻(基準のピーク):", ", ".join(f"{x:.2f}" for x in t[bpk]))
    print(summ.to_string(index=False, float_format=lambda v: f"{v:.1f}"))
    print(f"\n出力先: {out}")


if __name__ == "__main__":
    main()
