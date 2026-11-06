# gcamp-rayleigh-analysis

ホヤ幼生（NGN>GCaMP6f）のカルシウムイメージングで得た複数 ROI のトレースから、
バーストを検出し、基準 ROI に対する位相差を求めて円周統計（Rayleigh 検定・V 検定）を行うスクリプト。

## 必要なもの

- Python 3.12
- `pip install -r requirements.txt`

## 使い方

```
python aten_peaks.py <データ.xlsx または .csv> [--ref 5] [--sheet f_f0]
```

- 入力：列 `time_s` と、ROI ごとの F/F0 の列（`ATEN1`, `ATEN2`, … ）を含む表。Excel の場合は `--sheet` でシート名を指定（既定 `f_f0`）。
- `--ref`：位相の基準にする ROI 番号（既定 5）。
- 出力は入力ファイルと同じ場所の `<ファイル名>_analysis/` に保存される。

重ね合わせ図だけを作り直す場合：

```
python rayleigh_overlay.py <rayleigh.csv があるフォルダ> [--ref 5] [--alpha 0.05]
```

## 出力ファイル

| ファイル | 内容 |
|---|---|
| `data_renamed.csv` | ROI 名を番号だけにし、番号順に並べたデータ |
| `burst_peaks.csv` | バースト × ROI ごとのピーク時刻・振幅・半値立ち上がり時刻・時間差・位相 |
| `phase_summary.csv` | ROI ごとの時間差・位相のまとめ |
| `rayleigh.csv` | 各 ROI の n、平均位相、平均ベクトル長 R、z、Rayleigh 検定の P 値、0° 方向への V 検定の P 値 |
| `rayleigh_burst.png` / `rayleigh_fast.png` | ROI ごとのローズ図（バースト位相 / バースト内の速い振動の位相） |
| `rayleigh_overlay.png` | 全 ROI の平均ベクトルを重ねた極座標図 |
| `traces.png` | トレース、バースト区間、検出したピーク |

## 解析の流れ

1. **前処理**：4 s 幅の移動 5 パーセンタイルを基線として差し引き、Savitzky–Golay フィルタ（0.15 s、2 次）で平滑化（バースト検出用）。別に 3–20 Hz の Butterworth 帯域通過フィルタ（3 次、ゼロ位相）をかけた信号を作る（速い振動用）。
2. **バースト検出**：基準 ROI でピーク間隔 1.5 s 以上、プロミネンスがノイズの 10 倍または振れ幅の 3% を超えるピークを検出。ピーク前の最小点を開始点とし、開始点の 0.3 s 前から次のバースト開始点の 0.3 s 前までを 1 バーストの区間とする。
3. **バースト位相**：各 ROI の半値立ち上がり時刻と基準 ROI との差 Δt を、そのバーストの周期で割って 360° を掛ける。振幅が基準 ROI の 15% 未満のバーストは除外。
4. **速い振動の位相**：基準 ROI の自己相関から振動周期を求め、バーストごとに相互相関（±0.6 周期、放物線補間）で時間差を求めて位相に変換。相関が負なら 180° を加える。
5. **円周統計**：ROI ごとに平均位相・平均ベクトル長 R を求め、Rayleigh 検定（P 値は Zar 2010 の近似式）と 0° 方向への V 検定を行う（n < 3 は除外）。多重比較の補正は行っていない。

## 参考文献

Zar, J. H. (2010). *Biostatistical Analysis* (5th ed.). Pearson Prentice Hall.
