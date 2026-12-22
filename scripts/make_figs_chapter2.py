"""第2章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter2.py
出力: assets/ts2-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (economicdata.xls, arma.xls) は配布元が閉鎖されているため,
図と実験はすべてシミュレーションまたは理論値で作成している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import ArmaProcess
from statsmodels.tsa.stattools import acf, pacf

warnings.filterwarnings("ignore")

OUT = Path(__file__).resolve().parent.parent / "assets"
OUT.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "font.family": ["Hiragino Sans", "Hiragino Kaku Gothic ProN", "Noto Sans CJK JP", "sans-serif"],
        "font.size": 12,
        "mathtext.default": "regular",  # 図中の数式を立体（非イタリック）で描く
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
PURPLE = "#6a3d9a"


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight")
    plt.close(fig)


def theo_acf(ar=(), ma=(), nlags=20):
    """y_t = phi_1 y_{t-1} + ... + e_t + theta_1 e_{t-1} + ... の理論自己相関（ラグ1..nlags）."""
    proc = ArmaProcess(np.r_[1, -np.asarray(ar)], np.r_[1, np.asarray(ma)])
    return proc.acf(nlags + 1)[1:]


def theo_pacf(ar=(), ma=(), nlags=20):
    proc = ArmaProcess(np.r_[1, -np.asarray(ar)], np.r_[1, np.asarray(ma)])
    return proc.pacf(nlags + 1)[1:]


def bars(ax, vals, title, band=None, ylim=1.0):
    k = np.arange(1, len(vals) + 1)
    cols = [RED if (band is not None and abs(v) > band) else BLUE for v in vals]
    ax.bar(k, vals, color=cols, width=0.6)
    ax.axhline(0, color="k", lw=0.8)
    if band is not None:
        ax.axhline(band, color="k", ls="--", lw=1)
        ax.axhline(-band, color="k", ls="--", lw=1)
    ax.set_ylim(-ylim, ylim)
    ax.set_xticks([1, 5, 10, 15, 20] if len(vals) >= 15 else list(range(1, len(vals) + 1)))
    ax.set_title(title, fontsize=11)


# ---------------------------------------------------------------- 図1: MA(1) のシミュレーション（図2.1 相当）
def fig_ma1_sim():
    rng = np.random.default_rng(21)
    T = 100
    cases = [(0, 0.8, 1), (2, 0.5, 0.5), (-2, 0.3, 2), (0, -0.3, 1), (2, -0.5, 0.5), (-2, -0.8, 2)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.4), sharex=True)
    for ax, (mu, th, sig), lab in zip(axes.T.ravel(), cases, "abcdef"):
        e = sig * rng.standard_normal(T + 1)
        y = mu + e[1:] + th * e[:-1]
        ax.plot(y, color=BLUE, lw=1)
        ax.axhline(mu, color=RED, ls="--", lw=1.2)
        ax.set_title(f"({lab}) $\\mu={mu},\\ \\theta_1={th},\\ \\sigma={sig}$", fontsize=11)
    fig.suptitle(r"MA(1) 過程 $y_t=\mu+\varepsilon_t+\theta_1\varepsilon_{t-1}$ から発生させたデータ（赤破線は $\mu$）", y=1.01)
    fig.tight_layout()
    save(fig, "ts2-1-ma1-sim.svg")


# ---------------------------------------------------------------- 図2: MA(1)/MA(2) の理論コレログラム（図2.2 相当）
def fig_ma_acf():
    cases = [(0.8, 0), (-0.8, 0), (0.8, 0.3), (0.3, 0.8), (0.8, -0.3), (-0.8, -0.3)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.2), sharex=True)
    for ax, (t1, t2), lab in zip(axes.T.ravel(), cases, "abcdef"):
        bars(ax, theo_acf(ma=(t1, t2), nlags=10), f"({lab}) $\\theta_1={t1},\\ \\theta_2={t2}$", ylim=0.8)
    fig.suptitle("MA(1) 過程と MA(2) 過程の理論コレログラム（$q+1$ 次以降は 0）", y=1.01)
    fig.tight_layout()
    save(fig, "ts2-2-ma-acf.svg")


# ---------------------------------------------------------------- 図3: AR(1) のシミュレーション（図2.3 相当）
def fig_ar1_sim():
    rng = np.random.default_rng(23)
    T = 100
    cases = [(2, 0.8, 1), (-2, 0.3, 0.5), (0, -0.3, 2), (-2, -0.8, 1), (2, 1.0, 1), (2, 1.1, 1)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.4), sharex=True)
    for ax, (c, ph, sig), lab in zip(axes.T.ravel(), cases, "abcdef"):
        if abs(ph) < 1:  # 定常なら初期値を条件なし分布から発生
            y0 = c / (1 - ph) + sig / np.sqrt(1 - ph**2) * rng.standard_normal()
        else:
            y0 = 0.0
        y = np.empty(T)
        prev = y0
        for t in range(T):
            prev = c + ph * prev + sig * rng.standard_normal()
            y[t] = prev
        ax.plot(y, color=BLUE if abs(ph) < 1 else RED, lw=1)
        if abs(ph) < 1:
            ax.axhline(c / (1 - ph), color=RED, ls="--", lw=1.2)
        ax.set_title(f"({lab}) $c={c},\\ \\phi_1={ph},\\ \\sigma={sig}$", fontsize=11)
    fig.suptitle(r"AR(1) 過程 $y_t=c+\phi_1y_{t-1}+\varepsilon_t$ から発生させたデータ（赤破線は $\mu=c/(1-\phi_1)$）", y=1.01)
    fig.tight_layout()
    save(fig, "ts2-3-ar1-sim.svg")


# ---------------------------------------------------------------- 図4: AR(1)/AR(2) の理論コレログラム（図2.4 相当）
def fig_ar_acf():
    cases = [(0.8, 0), (-0.8, 0), (0.5, 0.35), (0.1, 0.5), (0.5, -0.8), (0.9, -0.8)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.2), sharex=True)
    for ax, (p1, p2), lab in zip(axes.T.ravel(), cases, "abcdef"):
        bars(ax, theo_acf(ar=(p1, p2), nlags=20), f"({lab}) $\\phi_1={p1},\\ \\phi_2={p2}$")
    fig.suptitle("AR(1) 過程と AR(2) 過程の理論コレログラム（指数的に減衰，(e)(f) は循環）", y=1.01)
    fig.tight_layout()
    save(fig, "ts2-4-ar-acf.svg")


# ---------------------------------------------------------------- 図5: AR(2) の定常領域（問題2.1）
def fig_ar2_region():
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    tri = np.array([[-2, -1], [2, -1], [0, 1], [-2, -1]])
    ax.fill(tri[:, 0], tri[:, 1], color=BLUE, alpha=0.12)
    ax.plot(tri[:, 0], tri[:, 1], color=BLUE, lw=2, label="定常領域の境界 (2.19)")
    p1 = np.linspace(-2, 2, 300)
    ax.plot(p1, -(p1**2) / 4, color=ORANGE, lw=2, ls="--", label=r"$\phi_1^2+4\phi_2=0$（下側は複素数解＝循環）")
    pts = {
        "図2.4(c)": (0.5, 0.35),
        "図2.4(e)": (0.5, -0.8),
        "例2.5": (0.5, 0.5),
        "問題2.2(e)": (1.3, -0.4),
    }
    for name, (x, y) in pts.items():
        ax.plot(x, y, "o", color=RED, ms=7)
        ax.annotate(name, (x, y), textcoords="offset points", xytext=(6, 6), fontsize=10)
    ax.set_xlim(-2.6, 2.6)
    ax.set_ylim(-1.4, 1.3)
    ax.set_xlabel(r"$\phi_1$")
    ax.set_ylabel(r"$\phi_2$")
    ax.legend(loc="lower left", fontsize=9)
    ax.set_title("AR(2) 過程の定常領域：$\\phi_2>-1,\\ \\phi_2<1+\\phi_1,\\ \\phi_2<1-\\phi_1$")
    fig.tight_layout()
    save(fig, "ts2-5-ar2-region.svg")


# ---------------------------------------------------------------- 図6: 自己相関と偏自己相関（表2.2 の図解）
def fig_acf_pacf():
    cases = [
        ("AR(2)：$\\phi_1=0.5,\\ \\phi_2=0.3$", dict(ar=(0.5, 0.3))),
        ("MA(1)：$\\theta_1=0.8$", dict(ma=(0.8,))),
        ("ARMA(1,1)：$\\phi_1=0.7,\\ \\theta_1=0.4$", dict(ar=(0.7,), ma=(0.4,))),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.2), sharex=True)
    for j, (name, kw) in enumerate(cases):
        bars(axes[0, j], theo_acf(nlags=10, **kw), "自己相関：" + name, ylim=1)
        bars(axes[1, j], theo_pacf(nlags=10, **kw), "偏自己相関：" + name, ylim=1)
    fig.suptitle("理論自己相関（上）と理論偏自己相関（下）：AR は偏自己相関が，MA は自己相関が切断される", y=1.01)
    fig.tight_layout()
    save(fig, "ts2-6-acf-pacf.svg")


# ---------------------------------------------------------------- 図7: コインの例の尤度関数（表2.1）
def fig_coin():
    p = np.linspace(0.001, 0.999, 400)
    L = stats.binom.pmf(8, 10, p)
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.plot(p, L, color=BLUE, lw=2)
    grid = np.arange(1, 10) / 10
    ax.plot(grid, stats.binom.pmf(8, 10, grid), "o", color=RED, label="表2.1 の値")
    ax.axvline(0.8, color=GREEN, ls=":", lw=2, label=r"$\hat p=0.8$")
    ax.set_xlabel("$p$")
    ax.set_ylabel(r"$P(X=8\mid p)$")
    ax.set_title("10回中8回表が出たときの尤度関数")
    ax.legend()
    fig.tight_layout()
    save(fig, "ts2-7-coin-likelihood.svg")


# ---------------------------------------------------------------- 実験1: AR(1) の OLS 推定量のバイアス
def ols_ar1(y):
    x, z = y[:-1], y[1:]
    ph = np.sum((z - z.mean()) * (x - x.mean())) / np.sum((x - x.mean()) ** 2)
    return ph


def exp_ols_bias():
    rng = np.random.default_rng(7)
    phi, R = 0.9, 5000
    res = {}
    for T in [25, 100, 400]:
        est = np.empty(R)
        for r in range(R):
            e = rng.standard_normal(T + 200)
            y = np.empty(T + 200)
            y[0] = e[0] / np.sqrt(1 - phi**2)
            for t in range(1, T + 200):
                y[t] = phi * y[t - 1] + e[t]
            est[r] = ols_ar1(y[200:])
        res[T] = est
    fig, ax = plt.subplots(figsize=(10, 3.8))
    for T, col in zip(res, [RED, ORANGE, BLUE]):
        ax.hist(res[T], bins=80, density=True, histtype="step", lw=2, color=col, label=f"$T={T}$：平均 {res[T].mean():.3f}")
    ax.axvline(phi, color="k", ls="--", lw=1.5, label=r"真の値 $\phi=0.9$")
    ax.set_xlim(0.3, 1.05)
    ax.set_xlabel(r"$\hat\phi$")
    ax.legend(loc="upper left")
    ax.set_title(r"AR(1)（$\phi=0.9$）の OLS 推定量の分布（5000回）：小標本では下方にバイアス")
    fig.tight_layout()
    save(fig, "ts2-8-ols-bias.svg")
    print("[実験1] OLS バイアス（phi=0.9）")
    for T in res:
        print(f"  T={T:4d}: mean={res[T].mean():.4f}, bias={res[T].mean() - phi:+.4f}, approx -(1+3phi)/T={-(1 + 3 * phi) / T:+.4f}")


# ---------------------------------------------------------------- 実験2: Box-Jenkins の手順をシミュレーションデータで
def exp_box_jenkins():
    rng = np.random.default_rng(2010)
    T = 300
    proc = ArmaProcess(np.r_[1, -0.6], np.r_[1, 0.5])  # ARMA(1,1): phi=0.6, theta=0.5
    y = 1.0 + proc.generate_sample(T, distrvs=rng.standard_normal, burnin=200)

    band = 1.96 / np.sqrt(T)
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 3.6))
    bars(ax[0], acf(y, nlags=20, fft=False)[1:], "(a) 標本自己相関", band=band, ylim=0.8)
    bars(ax[1], pacf(y, nlags=20, method="ols")[1:], "(b) 標本偏自己相関", band=band, ylim=0.8)
    fig.suptitle(rf"ある ARMA 過程から発生させたデータ（$T={T}$，破線は $\pm1.96/\sqrt{{T}}$）", y=1.03)
    fig.tight_layout()
    save(fig, "ts2-9-bj-acf-pacf.svg")

    cands = [(1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 1), (1, 2), (2, 2)]
    rows = []
    fits = {}
    for p, q in cands:
        m = ARIMA(y, order=(p, 0, q), trend="c").fit()
        k = p + q + 2  # 定数・係数・sigma^2
        aic = (-2 * m.llf + 2 * k) / T
        sic = (-2 * m.llf + np.log(T) * k) / T
        rows.append((p, q, aic, sic))
        fits[(p, q)] = m
    print("[実験2] 候補モデルの AIC / SIC（T で割った値）")
    for p, q, a, s in rows:
        print(f"  ARMA({p},{q}): AIC={a:.3f}  SIC={s:.3f}")
    best_aic = min(rows, key=lambda r: r[2])[:2]
    best_sic = min(rows, key=lambda r: r[3])[:2]
    print("  AIC 最小:", best_aic, " SIC 最小:", best_sic)

    fig, ax = plt.subplots(1, 2, figsize=(12.5, 3.6))
    for a, (p, q) in zip(ax, [(1, 0), (1, 1)]):
        resid = fits[(p, q)].resid
        bars(a, acf(resid, nlags=20, fft=False)[1:], f"ARMA({p},{q}) の残差の標本自己相関", band=band, ylim=0.5)
    fig.suptitle("モデルの診断：残差に自己相関が残っていないか", y=1.03)
    fig.tight_layout()
    save(fig, "ts2-10-bj-resid.svg")

    print("[実験2] 残差のかばん検定（m=10，自由度 m-p-q）")
    for p, q in [(1, 0), (1, 1), best_aic, best_sic]:
        resid = fits[(p, q)].resid
        r = acf(resid, nlags=10, fft=False)[1:]
        Q = T * (T + 2) * np.sum(r**2 / (T - np.arange(1, 11)))
        df = 10 - p - q
        print(f"  ARMA({p},{q}): Q(10)={Q:.2f}, df={df}, P={stats.chi2.sf(Q, df):.3f}")
    m = fits[(1, 1)]
    print("  ARMA(1,1) の推定値:", dict(zip(m.model.param_names, np.round(m.params, 3))))


if __name__ == "__main__":
    fig_ma1_sim()
    fig_ma_acf()
    fig_ar1_sim()
    fig_ar_acf()
    fig_ar2_region()
    fig_acf_pacf()
    fig_coin()
    exp_ols_bias()
    exp_box_jenkins()
    print("saved to", OUT)
