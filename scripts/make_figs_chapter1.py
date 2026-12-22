"""第1章スライド用の図を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter1.py
出力: assets/ts0-*.svg（本書の全体像）, assets/ts1-*.svg

教科書のデータ (economicdata.xls) は配布元が閉鎖されているため,
1.1.1 の図 (ts1-8, ts1-9) は statsmodels 同梱の米国マクロデータ
(macrodata, 1959Q1-2009Q3, 出所: FRED), それ以外はシミュレーションデータを使う.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from statsmodels.datasets import macrodata

OUT = Path(__file__).resolve().parent.parent / "assets"
OUT.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "svg.fonttype": "none",  # 文字を SVG テキストのまま残す（ブラウザのフォントで描画）
        "font.family": ["Hiragino Sans", "Hiragino Kaku Gothic ProN", "Noto Sans CJK JP", "sans-serif"],
        "font.size": 12,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.3,
    }
)
BLUE = "#2f5597"
RED = "#8a2b2b"
GREEN = "#2e7d32"
ORANGE = "#e67e22"


def sample_acf(y, nlags):
    """教科書 (1.10) の標本自己相関（分母は常に T）."""
    y = np.asarray(y, dtype=float)
    T = len(y)
    d = y - y.mean()
    g0 = d @ d / T
    return np.array([(d[k:] @ d[: T - k]) / T / g0 for k in range(1, nlags + 1)])


def ljung_box(y, m):
    """教科書 (1.11) の Ljung-Box 統計量と P 値."""
    T = len(y)
    r = sample_acf(y, m)
    Q = T * (T + 2) * np.cumsum(r**2 / (T - np.arange(1, m + 1)))
    return Q, stats.chi2.sf(Q, np.arange(1, m + 1))


# ---------------------------------------------------------------- 本書の全体像（章のつながり）
def fig_book_map():
    W, H, bw, bh = 1180, 480, 262, 88
    fig, ax = plt.subplots(figsize=(11.8, 4.8))
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    # 章: (左端 x, 中心 y, 題名, 説明, 色)
    boxes = {
        1: (4, 300, "第1章 基礎概念", "定常性・自己相関", BLUE),
        2: (306, 300, "第2章 ARMA 過程", "基本となるモデル", BLUE),
        3: (306, 130, "第3章 予測", "モデルを使って将来を予測", BLUE),
        4: (612, 430, "第4章 VAR モデル", "① 1変数 → 複数の変数", GREEN),
        5: (612, 305, "第5章 単位根過程", "② 定常 → 非定常", RED),
        6: (914, 367, "第6章 共和分", "非定常な変数どうしの関係", RED),
        7: (612, 180, "第7章 GARCH モデル", "③ 分散が一定 → 変動", ORANGE),
        8: (612, 55, "第8章 状態変化モデル", "④ 係数が一定 → 状態で変化", ORANGE),
    }
    for x, y, ttl, sub, c in boxes.values():
        ax.add_patch(matplotlib.patches.FancyBboxPatch(
            (x, y - bh / 2), bw, bh, boxstyle="round,pad=0,rounding_size=8", fc=c + "18", ec=c, lw=2))
        ax.text(x + bw / 2, y + 17, ttl, ha="center", va="center", fontsize=15, fontweight="bold", color=c)
        ax.text(x + bw / 2, y - 19, sub, ha="center", va="center", fontsize=12.5, color="#222222")

    def arrow(p, q):
        ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", lw=1.8, color="#555555",
                                                       shrinkA=2, shrinkB=2, mutation_scale=16))

    left = lambda k: (boxes[k][0], boxes[k][1])
    right = lambda k: (boxes[k][0] + bw, boxes[k][1])
    arrow(right(1), left(2))
    arrow((306 + bw / 2, 300 - bh / 2), (306 + bw / 2, 130 + bh / 2))
    for k in (4, 5, 7, 8):
        arrow(right(2), left(k))
    arrow(right(4), (914, 385))
    arrow(right(5), (914, 349))
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(OUT / "ts0-1-book-map.svg")
    plt.close(fig)


# ---------------------------------------------------------------- 1.1.1: 時系列データの例（実データ）
def fig_ts_examples():
    d = macrodata.load_pandas().data
    x = d["year"] + (d["quarter"] - 1) / 4
    items = [
        ("realgdp", "実質 GDP（10億ドル）", BLUE),
        ("unemp", "失業率（%）", RED),
        ("infl", "インフレ率（前期比年率 %）", GREEN),
        ("tbilrate", "短期金利（3か月 T-bill, %）", ORANGE),
    ]
    fig, ax = plt.subplots(2, 2, figsize=(12, 5.2), sharex=True)
    for a, (col, ttl, c) in zip(ax.ravel(), items):
        a.plot(x, d[col], color=c, lw=1.5)
        a.set_title(ttl)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-8-ts-examples.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 1.1.1: 順序を入れ替えると何が失われるか
def fig_order_matters():
    d = macrodata.load_pandas().data
    u = d["unemp"].to_numpy()
    x = (d["year"] + (d["quarter"] - 1) / 4).to_numpy()
    v = np.random.default_rng(0).permutation(u)
    fig, ax = plt.subplots(2, 3, figsize=(12, 5.4), width_ratios=[2.2, 1, 1])
    for i, (y, c, name) in enumerate([(u, BLUE, "元の順序"), (v, RED, "順序をランダムに入れ替え")]):
        ax[i, 0].plot(x if i == 0 else np.arange(1, len(y) + 1), y, color=c, lw=1.2)
        ax[i, 0].set_title(f"{name}：失業率（%）")
        ax[i, 0].set_xlabel("年" if i == 0 else "入れ替え後の並び順")
        ax[i, 1].hist(y, bins=np.arange(3, 11.5, 0.5), color=c, alpha=0.7)
        ax[i, 1].set_title("ヒストグラム")
        ax[i, 2].scatter(y[:-1], y[1:], s=9, color=c, alpha=0.6)
        ax[i, 2].set_title("前期（横）と今期（縦）")
        print(f"{name}: mean={y.mean():.2f} sd={y.std():.2f} rho1={sample_acf(y, 1)[0]:.3f} "
              f"前期との差の二乗平均平方根={np.sqrt(np.mean(np.diff(y) ** 2)):.2f}")
    print("T =", len(u), " 直近値 =", u[-1])
    fig.tight_layout()
    fig.savefig(OUT / "ts1-9-order-matters.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図1: 水準と対数差分
def fig_level_vs_diff():
    rng = np.random.default_rng(1)
    T = 360  # 30年分の月次
    r = 0.005 + 0.05 * rng.standard_normal(T)  # 月次の対数収益率
    logp = np.log(100) + np.cumsum(r)
    p = np.exp(logp)
    dlog = 100 * np.diff(logp)
    x = np.arange(T)

    fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
    ax[0].plot(x, p, color=BLUE, lw=1.2)
    ax[0].set_title("原系列 $y_t$（水準）")
    ax[0].set_xlabel("時点 $t$（月）")
    ax[1].plot(x[1:], dlog, color=RED, lw=0.9)
    ax[1].axhline(0, color="k", lw=0.8)
    ax[1].set_title(r"対数差分系列 $100\,\Delta\log y_t$（変化率 %）")
    ax[1].set_xlabel("時点 $t$（月）")
    fig.suptitle("同じデータでも水準と変化率では見え方が全く異なる（シミュレーション）", y=1.02)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-1-level-vs-diff.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図2: 対数差分の近似精度
def fig_logdiff_approx():
    g = np.linspace(-0.5, 0.5, 400)  # 変化率 (y_t - y_{t-1}) / y_{t-1}
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(100 * g, 100 * g, color="k", lw=1, ls="--", label="変化率 $g$（45度線）")
    ax.plot(100 * g, 100 * np.log1p(g), color=BLUE, lw=2, label=r"対数差分 $\log(1+g)$")
    ax.set_xlabel("変化率 $g$ (%)")
    ax.set_ylabel("(%)")
    ax.set_title("$|g|$ が小さいほど $\\log(1+g)\\approx g$ の近似がよい")
    ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "ts1-2-logdiff-approx.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図3: ホワイトノイズ（図1.3 相当）
def fig_white_noise():
    rng = np.random.default_rng(3)
    T = 100
    cases = [(0, 1), (2, 1), (-2, 1), (0, 2), (0, 3), (2, 2)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.6), sharex=True)
    for ax, (mu, sig), lab in zip(axes.T.ravel(), cases, "abcdef"):
        y = mu + sig * rng.standard_normal(T)
        ax.plot(y, color=BLUE, lw=1)
        ax.axhline(mu, color=RED, lw=1.2, ls="--")
        ax.set_ylim(-10, 10)
        ax.set_title(f"({lab}) $\\mu={mu},\\ \\sigma={sig}$")
    fig.suptitle(r"$y_t=\mu+\varepsilon_t,\ \varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$ から発生させたデータ（赤破線は $\mu$）", y=1.01)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-3-white-noise.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図4: 定常・非定常の比較
def fig_stationary_or_not():
    rng = np.random.default_rng(7)
    T = 300
    e = rng.standard_normal(T)
    t = np.arange(T)
    wn = e
    trend = 0.03 * t + e
    rw = np.cumsum(e)
    vol = e * np.where(t < 150, 1.0, 3.0)

    fig, axes = plt.subplots(1, 4, figsize=(14, 3.3))
    for ax, y, ttl, col in zip(
        axes,
        [wn, trend, rw, vol],
        ["(a) ホワイトノイズ：定常", "(b) 確定トレンド：期待値が $t$ に依存", "(c) ランダムウォーク：分散が $t$ に依存", "(d) 途中で分散が変化：非定常"],
        [BLUE, RED, RED, RED],
    ):
        ax.plot(y, color=col, lw=0.9)
        ax.set_title(ttl, fontsize=11)
        ax.set_xlabel("$t$")
    fig.tight_layout()
    fig.savefig(OUT / "ts1-4-stationary-or-not.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図5: 弱定常だが強定常でない例
def fig_weak_not_strict():
    rng = np.random.default_rng(11)
    T = 200
    t = np.arange(1, T + 1)
    y = np.where(t % 2 == 1, rng.standard_normal(T), rng.choice([-1.0, 1.0], size=T))

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6), gridspec_kw={"width_ratios": [2.2, 1, 1]})
    ax[0].plot(t, y, color="0.6", lw=0.7, zorder=1)
    ax[0].scatter(t[t % 2 == 1], y[t % 2 == 1], s=10, color=BLUE, label="奇数時点：$N(0,1)$", zorder=2)
    ax[0].scatter(t[t % 2 == 0], y[t % 2 == 0], s=10, color=RED, label=r"偶数時点：$\pm1$ を確率 $1/2$", zorder=2)
    ax[0].legend(loc="upper right", fontsize=9)
    ax[0].set_title("期待値 0・分散 1・無相関 ⇒ 弱定常（ホワイトノイズ）")
    xs = np.linspace(-3.5, 3.5, 300)
    ax[1].plot(xs, stats.norm.pdf(xs), color=BLUE, lw=2)
    ax[1].set_title("$y_t$ の分布（$t$ 奇数）")
    ax[2].vlines([-1, 1], 0, 0.5, color=RED, lw=4)
    ax[2].set_xlim(-3.5, 3.5)
    ax[2].set_ylim(0, 0.6)
    ax[2].set_title("$y_t$ の分布（$t$ 偶数）")
    fig.suptitle("周辺分布が時点で異なる ⇒ 強定常ではない", y=1.03)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-5-weak-not-strict.svg", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 図6: コレログラムと検定
def correlogram(ax, y, nlags, title):
    T = len(y)
    r = sample_acf(y, nlags)
    k = np.arange(1, nlags + 1)
    band = 1.96 / np.sqrt(T)
    cols = [RED if abs(v) > band else BLUE for v in r]
    ax.bar(k, r, color=cols, width=0.6)
    ax.axhline(0, color="k", lw=0.8)
    ax.axhline(band, color="k", ls="--", lw=1)
    ax.axhline(-band, color="k", ls="--", lw=1)
    ax.set_ylim(-0.55, 0.55)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_xlabel("ラグ $k$")
    ax.set_ylabel(r"$\hat\rho_k$")
    ax.set_title(title)


def fig_correlogram():
    rng = np.random.default_rng(2024)
    T = 360
    e = rng.standard_normal(T + 1)
    wn = e[1:]
    ma = e[1:] - 0.5 * e[:-1]  # 1次の負の自己相関をもつ系列（第2章の MA(1)）
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 3.9))
    correlogram(ax[0], wn, 20, "(a) ホワイトノイズ")
    correlogram(ax[1], ma, 20, r"(b) $y_t=\varepsilon_t-0.5\varepsilon_{t-1}$（1次の負の自己相関）")
    fig.suptitle(rf"標本コレログラム（$T={T}$，破線は $\pm1.96/\sqrt{{T}}$，赤は有意）", y=1.02)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-6-correlogram.svg", bbox_inches="tight")
    plt.close(fig)
    return wn, ma


# ---------------------------------------------------------------- 図7: 帰無仮説下の rho_hat の分布
def fig_acf_null_dist():
    rng = np.random.default_rng(5)
    fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
    for a, T in zip(ax, [30, 300]):
        r1 = np.array([sample_acf(rng.standard_normal(T), 1)[0] for _ in range(20000)])
        a.hist(r1, bins=60, density=True, color=BLUE, alpha=0.55, label=r"$\hat\rho_1$ の分布（2万回）")
        xs = np.linspace(r1.min(), r1.max(), 300)
        a.plot(xs, stats.norm.pdf(xs, 0, 1 / np.sqrt(T)), color=RED, lw=2, label=r"$N(0,1/T)$")
        a.axvline(r1.mean(), color=GREEN, ls=":", lw=2, label=f"平均 {r1.mean():.3f}")
        a.set_title(f"$T={T}$")
        a.legend(fontsize=9)
    fig.suptitle(r"iid 系列における標本自己相関 $\hat\rho_1$ の分布（小標本では平均が $-1/T$ 程度に偏る）", y=1.02)
    fig.tight_layout()
    fig.savefig(OUT / "ts1-7-acf-null-dist.svg", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig_book_map()
    fig_ts_examples()
    fig_order_matters()
    fig_level_vs_diff()
    fig_logdiff_approx()
    fig_white_noise()
    fig_stationary_or_not()
    fig_weak_not_strict()
    wn, ma = fig_correlogram()
    fig_acf_null_dist()

    # スライドの表に載せる Ljung-Box 検定の結果
    for name, y in [("white noise", wn), ("MA(1)", ma)]:
        Q, p = ljung_box(y, 10)
        print(name)
        print("  Q :", " ".join(f"{v:7.2f}" for v in Q))
        print("  p :", " ".join(f"{v:7.3f}" for v in p))
    print("saved to", OUT)
