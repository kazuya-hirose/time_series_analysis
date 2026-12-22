"""第5章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter5.py
出力: assets/ts5-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (問題1.5) は配布元が閉鎖されているため,
単位根検定の実例はシミュレーションデータで代用している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from arch.unitroot import PhillipsPerron
from scipy import stats
from statsmodels.tsa.stattools import adfuller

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
GRAY = "#777777"


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight")
    plt.close(fig)


def ar1_path(phi, T, rng, c=0.0, sigma=1.0, y0=0.0):
    e = sigma * rng.standard_normal(T)
    y = np.empty(T)
    prev = y0
    for t in range(T):
        prev = c + phi * prev + e[t]
        y[t] = prev
    return y


# ---------------------------------------------------------------- 図1: ランダムウォークとトレンド定常過程
def fig_rw_vs_ts():
    rng = np.random.default_rng(5)
    T, delta, n = 200, 0.2, 30
    t = np.arange(1, T + 1)
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.9), sharey=True)
    for i in range(n):
        rw = np.cumsum(delta + rng.standard_normal(T))
        ts = delta * t + ar1_path(0.5, T, rng, sigma=np.sqrt(0.75))  # Var(x_t)=1
        lw, al = (1.6, 1.0) if i == 0 else (0.6, 0.35)
        axes[0].plot(t, rw, color=RED if i == 0 else GRAY, lw=lw, alpha=al)
        axes[1].plot(t, ts, color=BLUE if i == 0 else GRAY, lw=lw, alpha=al)
    for ax in axes:
        ax.plot(t, delta * t, color="k", lw=1.5, ls="--", label=r"$\delta t$")
        ax.set_xlabel("$t$")
    axes[0].fill_between(t, delta * t - 1.96 * np.sqrt(t), delta * t + 1.96 * np.sqrt(t), color=RED, alpha=0.1, label=r"$\delta t\pm1.96\sqrt{t}$")
    axes[1].fill_between(t, delta * t - 1.96, delta * t + 1.96, color=BLUE, alpha=0.1, label=r"$\delta t\pm1.96$")
    axes[0].set_title(r"ランダムウォーク $y_t=0.2+y_{t-1}+\varepsilon_t$")
    axes[1].set_title(r"トレンド定常過程 $y_t=0.2t+x_t$（$x_t$：AR(1), 分散1）")
    for ax in axes:
        ax.legend(loc="upper left", fontsize=9)
    fig.tight_layout()
    save(fig, "ts5-1-rw-vs-ts.svg")


# ---------------------------------------------------------------- 図2: 予測と区間予測（問題5.1 のデータも）
def fig_forecast():
    rng = np.random.default_rng(8)
    T, H = 60, 40
    y_rw = np.cumsum(rng.standard_normal(T))
    y_ar = ar1_path(0.8, T, rng, sigma=1.0)
    h = np.arange(1, H + 1)
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
    for ax, y, kind in [(axes[0], y_rw, "rw"), (axes[1], y_ar, "ar")]:
        ax.plot(np.arange(1, T + 1), y, color="k", lw=1.2)
        if kind == "rw":
            f = np.full(H, y[-1])
            se = np.sqrt(h)
            col, title = RED, "ランダムウォーク：予測 $=y_T$，MSE $=\\sigma^2h$"
        else:
            f = 0.8**h * y[-1]
            se = np.sqrt((1 - 0.8 ** (2 * h)) / (1 - 0.64))
            col, title = BLUE, "定常 AR(1) ($\\phi=0.8$)：予測 $\\to0$，MSE $\\to\\gamma_0$"
        ax.plot(T + h, f, color=col, lw=2)
        ax.fill_between(T + h, f - 1.96 * se, f + 1.96 * se, color=col, alpha=0.18, label="95%区間予測")
        ax.axvline(T, color=GRAY, lw=0.8, ls=":")
        ax.set_title(title)
        ax.set_xlabel("$t$")
        ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    save(fig, "ts5-2-forecast.svg")

    # 問題5.1
    y = np.array([107.5, 104.0, 104.5, 107.6, 106.7, 110.8, 110.5, 112.4, 113.0, 111.6])
    print("[問題5.1]")
    for hh in [1, 2, 100]:
        f = y[-1] + 0.5 * hh
        mse = 4 * hh
        print(f"  h={hh}: 予測 {f:.2f}, MSE {mse}, 95%区間 ({f - 1.96 * np.sqrt(mse):.2f}, {f + 1.96 * np.sqrt(mse):.2f})")


# ---------------------------------------------------------------- 図3: DF 分布（τ_t の分布）
def df_stats(T, R, case, rng, rho=1.0):
    """DF 回帰の τ_ρ=T(ρ̂-1) と τ_t を R 回計算する. case: 1(なし), 2(定数), 3(定数+トレンド)."""
    e = rng.standard_normal((R, T + 1))
    if rho == 1.0:
        y = np.cumsum(e, axis=1)
    else:
        y = np.empty_like(e)
        y[:, 0] = e[:, 0] / np.sqrt(1 - rho**2)
        for t in range(1, T + 1):
            y[:, t] = rho * y[:, t - 1] + e[:, t]
    ylag, ycur = y[:, :-1], y[:, 1:]
    tt = np.arange(1, T + 1, dtype=float)
    tau_r = np.empty(R)
    tau_t = np.empty(R)
    for r in range(R):
        cols = [ylag[r]]
        if case >= 2:
            cols.append(np.ones(T))
        if case == 3:
            cols.append(tt)
        X = np.column_stack(cols)
        b, *_ = np.linalg.lstsq(X, ycur[r], rcond=None)
        res = ycur[r] - X @ b
        s2 = res @ res / (T - X.shape[1])
        se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[0, 0])
        tau_r[r] = T * (b[0] - 1)
        tau_t[r] = (b[0] - 1) / se
    return tau_r, tau_t


def fig_df_dist():
    rng = np.random.default_rng(1)
    T, R = 250, 20000
    out = {}
    for case in (1, 2, 3):
        out[case] = df_stats(T, R, case, rng)
    x = np.linspace(-5, 3.5, 400)
    fig, ax = plt.subplots(figsize=(11, 3.9))
    ax.plot(x, stats.norm.pdf(x), color="k", lw=2, ls="--", label="$N(0,1)$")
    cols = {1: BLUE, 2: ORANGE, 3: RED}
    print("[図3] τ_t の分位点 (T=250, R=20000)")
    for case in (1, 2, 3):
        kde = stats.gaussian_kde(out[case][1])
        q = np.quantile(out[case][1], [0.01, 0.05, 0.10])
        ax.plot(x, kde(x), color=cols[case], lw=2, label=f"[場合{case}] 5%点 = {q[1]:.2f}")
        print(f"  場合{case}: 1%={q[0]:.2f}, 5%={q[1]:.2f}, 10%={q[2]:.2f}; N(0,1) の5%点 -1.645 での棄却率 = {np.mean(out[case][1] < -1.645):.3f}")
    ax.axvline(-1.645, color=GRAY, lw=1, ls=":")
    ax.text(-1.6, 0.42, "正規分布の5%点 −1.645", color=GRAY, fontsize=10)
    ax.set_xlabel(r"$\tau_t$")
    ax.set_title(r"$\rho=1$ のときの $t$ 統計量 $\tau_t$ の分布（DF 分布）：左にずれる")
    ax.legend(fontsize=10)
    fig.tight_layout()
    save(fig, "ts5-3-df-dist.svg")
    qr = np.quantile(out[1][0], [0.01, 0.05, 0.10])
    print(f"  τ_ρ [場合1] 1%={qr[0]:.2f}, 5%={qr[1]:.2f}, 10%={qr[2]:.2f}; P(ρ̂<1)={np.mean(out[1][0] < 0):.3f}")
    print(f"  [W(1)]^2-1<0 の確率 = P(χ²(1)<1) = {stats.chi2.cdf(1, 1):.3f}")


# ---------------------------------------------------------------- 図4: 超一致性
def fig_superconsistency():
    rng = np.random.default_rng(2)
    R = 4000
    Ts = [50, 100, 200, 400, 800]
    sd_unit, sd_stat = [], []
    for T in Ts:
        tr, _ = df_stats(T, R, 1, rng, rho=1.0)
        sd_unit.append(np.std(tr / T))
        tr2, _ = df_stats(T, R, 1, rng, rho=0.5)
        sd_stat.append(np.std(tr2 / T))  # ρ̂-0.5
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.loglog(Ts, sd_stat, "o-", color=BLUE, lw=2, label=r"$\rho=0.5$：$\mathrm{sd}(\hat\rho)$")
    ax.loglog(Ts, sd_unit, "s-", color=RED, lw=2, label=r"$\rho=1$：$\mathrm{sd}(\hat\rho)$")
    ax.loglog(Ts, sd_stat[0] * np.sqrt(Ts[0] / np.array(Ts)), color=BLUE, ls=":", lw=1, label=r"傾き $-1/2$（$\sqrt{T}$ 速度）")
    ax.loglog(Ts, sd_unit[0] * (Ts[0] / np.array(Ts)), color=RED, ls=":", lw=1, label=r"傾き $-1$（$T$ 速度）")
    ax.set_xlabel("標本数 $T$")
    ax.set_title(r"OLS 推定量 $\hat\rho$ の標準偏差（両対数）")
    ax.legend(fontsize=9)
    fig.tight_layout()
    save(fig, "ts5-4-superconsistency.svg")
    print("[図4] sd(ρ̂):", [f"T={T}: {a:.4f}/{b:.4f}" for T, a, b in zip(Ts, sd_stat, sd_unit)])


# ---------------------------------------------------------------- 実験: 検出力
def exp_power():
    rng = np.random.default_rng(3)
    R, T = 3000, 100
    crit = {1: -1.95, 2: -2.89, 3: -3.45}  # T=100 の 5% 点（Fuller の表）
    rhos = [1.0, 0.98, 0.95, 0.9, 0.85, 0.8]
    print(f"[実験 検出力] T={T}, 5%水準, 期待値0・トレンドなしの AR(1) で各場合の DF 検定")
    table = {}
    for case in (1, 2, 3):
        row = []
        for rho in rhos:
            _, tt = df_stats(T, R, case, rng, rho=rho)
            row.append(np.mean(tt < crit[case]))
        table[case] = row
        print(f"  場合{case}:", " ".join(f"{r:.3f}" for r in row))
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    for case, col in zip((1, 2, 3), (BLUE, ORANGE, RED)):
        ax.plot(rhos, table[case], "o-", color=col, lw=2, label=f"[場合{case}]")
    ax.axhline(0.05, color=GRAY, ls=":", lw=1)
    ax.invert_xaxis()
    ax.set_xlabel(r"真の $\rho$")
    ax.set_ylabel("棄却率")
    ax.set_title("DF 検定の検出力（$T=100$，真は期待値0・トレンドなし）")
    ax.legend(fontsize=10)
    fig.tight_layout()
    save(fig, "ts5-5-power.svg")


# ---------------------------------------------------------------- 実験: 問題5.5 の代用（シミュレーション系列への ADF/PP）
def exp_series():
    rng = np.random.default_rng(12)
    T = 300
    series = {
        "株価(対数)型：ドリフト付き RW": np.cumsum(0.005 + 0.04 * rng.standard_normal(T)) + 7,
        "物価(対数)型：ARIMA(1,1,0)+ドリフト": np.cumsum(0.002 + ar1_path(0.5, T, rng, sigma=0.003)) + 4.6,
        "金利型：定常 AR(1) φ=0.9, 平均2": 2 + ar1_path(0.9, T, rng, sigma=0.3, y0=0),
        "生産(対数)型：トレンド定常": 4 + 0.003 * np.arange(T) + ar1_path(0.7, T, rng, sigma=0.02),
    }
    print("[実験 ADF/PP] (原系列 → 差分系列)")
    rows = []
    for name, y in series.items():
        trend = "ct" if ("株価" in name or "物価" in name or "生産" in name) else "c"
        adf = adfuller(y, regression=trend, autolag="AIC")
        pp = PhillipsPerron(y, trend=trend)
        dy = np.diff(y)
        adf_d = adfuller(dy, regression="c", autolag="AIC")
        pp_d = PhillipsPerron(dy, trend="c")
        rows.append((name, trend, adf[1], pp.pvalue, adf_d[1], pp_d.pvalue))
        print(f"  {name} [{trend}]: ADF p={adf[1]:.3f} (lag {adf[2]}), PP p={pp.pvalue:.3f} | 差分 [c]: ADF p={adf_d[1]:.3f}, PP p={pp_d.pvalue:.3f}")


# ---------------------------------------------------------------- 実験: 5.3 節 — 単位根 AR(2) での t 検定
def exp_inference():
    rng = np.random.default_rng(21)
    R, T = 4000, 200
    phi1, phi2 = 1.5, -0.5  # φ1+φ2=1（単位根），Δy は AR(1) φ=0.5
    rej_phi1 = rej_sum = rej_zeta = 0
    for _ in range(R):
        dy = ar1_path(0.5, T + 2, rng)
        y = np.cumsum(dy)
        Y = y[2:]
        X = np.column_stack([y[1:-1], y[:-2]])
        b, *_ = np.linalg.lstsq(X, Y, rcond=None)
        res = Y - X @ b
        s2 = res @ res / (len(Y) - 2)
        V = s2 * np.linalg.inv(X.T @ X)
        t1 = (b[0] - phi1) / np.sqrt(V[0, 0])
        g = np.array([1.0, 1.0])
        tsum = (b.sum() - 1) / np.sqrt(g @ V @ g)
        # ADF 形：y_t = ρ y_{t-1} + ζ Δy_{t-1}，ζ = -φ2 = 0.5
        zeta = -b[1]
        tz = (zeta - 0.5) / np.sqrt(V[1, 1])
        rej_phi1 += abs(t1) > 1.96
        rej_zeta += abs(tz) > 1.96
        rej_sum += tsum < -1.645
    print(f"[実験 5.3節] 単位根 AR(2) (φ1=1.5, φ2=-0.5), T={T}, 名目5%")
    print(f"  H0: φ1=1.5 の両側 t 検定の棄却率 = {rej_phi1 / R:.3f}")
    print(f"  H0: ζ1=0.5 の両側 t 検定の棄却率 = {rej_zeta / R:.3f}")
    print(f"  H0: φ1+φ2=1 を正規の片側5%点 -1.645 で検定した棄却率 = {rej_sum / R:.3f}")

    # 独立な2つのランダムウォークでの VAR(1) グレンジャー因果性検定
    rej = 0
    rej_d = 0
    for _ in range(R):
        y1 = np.cumsum(rng.standard_normal(T + 1))
        y2 = np.cumsum(rng.standard_normal(T + 1))
        Y = y1[1:]
        X = np.column_stack([np.ones(T), y1[:-1], y2[:-1]])
        b, *_ = np.linalg.lstsq(X, Y, rcond=None)
        res = Y - X @ b
        s2 = res @ res / (T - 3)
        se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[2, 2])
        rej += abs(b[2] / se) > 1.96
        # 差分 VAR(1)
        d1, d2 = np.diff(y1), np.diff(y2)
        Yd = d1[1:]
        Xd = np.column_stack([np.ones(T - 1), d1[:-1], d2[:-1]])
        bd, *_ = np.linalg.lstsq(Xd, Yd, rcond=None)
        rd = Yd - Xd @ bd
        sd = np.sqrt(rd @ rd / (T - 4) * np.linalg.inv(Xd.T @ Xd)[2, 2])
        rej_d += abs(bd[2] / sd) > 1.96
    print(f"  独立な2つの RW：水準 VAR(1) での y2→y1 グレンジャー検定の棄却率 = {rej / R:.3f}，差分 VAR(1) では {rej_d / R:.3f}")


if __name__ == "__main__":
    fig_rw_vs_ts()
    fig_forecast()
    fig_df_dist()
    fig_superconsistency()
    exp_power()
    exp_series()
    exp_inference()
    print("saved to", OUT)
