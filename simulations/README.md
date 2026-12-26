# Simulations / 数値計算

Units: 1/m_A = 1, F = 1. All code was written by a generative AI (Claude) and has not been independently verified.

単位は 1/m_A = 1、F = 1。コードはすべて生成AI（Claude）が書いたもので、独立した検証は受けていない。

## Estimates and figures / 概算と図

Requires Python 3 with numpy, scipy, and matplotlib. Run the scripts from this directory.
Python 3 と numpy、scipy、matplotlib が必要。このディレクトリで実行する。

| File | Contents | 内容 |
|---|---|---|
| `estimates.py` | Recomputes the estimates in the text | 本文の概算値の再計算 |
| `bond_model.py` | Bond model for elastic moduli; work from the Debye model | 結合模型による弾性率、Debye 模型による仕事 |
| `magic_stone.py` | Free energy of magnet-type magic stones (Fig. 5) | 磁石型魔石の自由エネルギー（図5） |
| `figures.py` | Draws all figures from `../data` (takes a few minutes; `python3 figures.py en` for English labels) | 全図の作成（数分かかる。`en` を付けると英語版） |
| `growth_rate.py` | Growth rates on oscillating and rotating backgrounds | 振動・回転する背景での成長率 |
| `mass_zero_crossing.py` | Growth rates when the effective mass crosses zero | 実効質量がゼロを切る場合の成長率 |

## Second edition / 第2版

| File | Contents | 内容 |
|---|---|---|
| `estimates_v2.py` | Recomputes the estimates in the text | 本文の概算値の再計算 |
| `figures_v2.py` | Draws all figures (`python3 figures_v2.py en` for English labels) | 全図の作成（`en` を付けると英語版） |
| `water_v1.py` | Boiling point of water in the theory of the first edition (Fig. 1) | 第1版の理論による水の沸点（図1） |
| `lump_leak.py` | Leakage from a rotating lump in 3D (Fig. 2); needs PyTorch and a CUDA GPU, about an hour per run. `--test` is a quick check | 回転する塊からの漏れ、3次元（図2）。PyTorch と CUDA 対応の GPU が必要で、1通り約1時間。`--test` は動作確認 |
| `ghost_count.py` | Counts degrees of freedom in uniform matter (Sec. 3.5) | 一様な物質中の自由度の数（3.5節） |

`../data/lump_leak_results.json` is the output of `lump_leak.py`. The four runs with `NaN` (`c` = 0.0125, `p` <= 0.80) diverged with an early version of the solver and were not repeated. The current script runs only `c` = 0.
`../data/lump_leak_results.json` は `lump_leak.py` の結果。`NaN` の4通り（`c` = 0.0125、`p` <= 0.80）は初期の解法で発散したもので、計算し直していない。今のスクリプトが計算するのは `c` = 0 だけである。

The sections below belong to the first edition, as do the files listed above this section.
この節より上と下の表は、第1版のもの。

## Field simulations / 場の数値計算

Compile with `gcc -O3 -march=native -ffast-math -fopenmp X.c -lm -o X`.

| File | Contents | 内容 | Arguments |
|---|---|---|---|
| `lump_radial.c` | Spherical symmetry, two amplitudes | 球対称、振幅2つ | p mS c A R T swap |
| `lump_barrier_axisym.c` | Axisymmetric lump against a wall (Fig. 3) | 軸対称、塊と壁の衝突（図3） | v H W T z0 omega |
| `barrier_threshold.py` | Finds the reflection threshold; needs the program above compiled as `b` | 反射の境目の探索。上のプログラムを `b` という名前で置く | none |
| `lump3d.c` | 3D, three-component field (Fig. 2) | 3次元、3成分の場（図2） | mode p c A R deformation roughness polarization T N h |
| `lump3d_wall.c` | Same, with a static wall | 同上、静的な壁つき | as above, then c*phi |
| `lump3d_target.c` | Same, with a spherical target (Fig. 4) | 同上、球形の標的つき（図4） | as above, then Gamma and target position |

`polarization` is 1 for a rotating lump and 0 for a linearly oscillating one. / 偏りは 1 が回転、0 が直線。

```sh
# rotating lump, Fig. 2, p = 0.93, deformed
./lump3d 1 0.93 0.0125 12 5.3 1.25 0.08 1 140 66 0.65
# target, Fig. 4
./lump3d_target 1 0.7 0.05 2.4 4.2 1 0 1 230 60 0.6 -0.025 0.31 5
```

`nan` in `../data/lin_*` marks the breakdown of runs with linearly oscillating lumps.
`../data/lin_*` の `nan` は、直線振動の塊で計算が破綻したことを示す。
