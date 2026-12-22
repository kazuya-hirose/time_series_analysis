"""第7章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter7.py
出力: assets/ts7-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (MSCI) は配布元が閉鎖されているため,
シミュレーションデータで代用している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from arch import arch_model
from scipy import optimize, stats
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.stattools import acf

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


def std_t(rng, nu, size):
    """分散1に基準化した t 分布の乱数."""
    return rng.standard_t(nu, size) * np.sqrt((nu - 2) / nu)


def sim_arch1(alpha, T, rng, burn=500):
    """(7.5): h_t = 1 - alpha + alpha u_{t-1}^2."""
    v = rng.standard_normal(T + burn)
    u = np.zeros(T + burn)
    for t in range(1, T + burn):
        h = 1 - alpha + alpha * u[t - 1] ** 2
        u[t] = np.sqrt(h) * v[t]
    return u[burn:]


def sim_ar_gjr(T, rng, mu=0.04, phi=-0.05, omega=0.02, a=0.03, g=0.12, b=0.90, nu=7, burn=500):
    """AR(1)-GJR(1,1)-t: 日次株式収益率 (%) を模したデータ."""
    v = std_t(rng, nu, T + burn)
    y = np.zeros(T + burn)
    u = np.zeros(T + burn)
    h = np.full(T + burn, omega / (1 - a - g / 2 - b))
    for t in range(1, T + burn):
        h[t] = omega + b * h[t - 1] + a * u[t - 1] ** 2 + g * u[t - 1] ** 2 * (u[t - 1] < 0)
        u[t] = np.sqrt(h[t]) * v[t]
        y[t] = mu + phi * y[t - 1] + u[t]
    return y[burn:], h[burn:]


# ---------------------------------------------------------------- 図7.2 の再現
def fig_arch_sim():
    rng = np.random.default_rng(7)
    alphas = [0, 0.1, 0.3, 0.5, 0.7, 0.9]
    fig, axes = plt.subplots(3, 2, figsize=(11, 6.2), sharex=True, sharey=True)
    for ax, a in zip(axes.ravel(), alphas):
        u = sim_arch1(a, 500, rng)
        ax.plot(u, color=BLUE, lw=0.7)
        ax.set_title(f"$\\alpha_1={a}$", fontsize=12)
        ax.set_ylim(-7, 7)
    fig.suptitle("ARCH(1) モデル (7.5) から発生させたデータ（$T=500$）", fontsize=13)
    fig.tight_layout()
    save(fig, "ts7-1-arch-sim.svg")


# ---------------------------------------------------------------- ARCH(1) の尖度
def kurtosis_table():
    rng = np.random.default_rng(1)
    print("== ARCH(1) の尖度: 理論値 3(1-a^2)/(1-3a^2) vs シミュレーション (T=10^6)")
    for a in [0.1, 0.3, 0.5, 0.55, 0.7]:
        u = sim_arch1(a, 1_000_000, rng)
        k = np.mean(u**4) / np.mean(u**2) ** 2
        th = 3 * (1 - a * a) / (1 - 3 * a * a) if 3 * a * a < 1 else np.inf
        print(f"a={a}: theory={th:.2f}  sample={k:.2f}  E(u^2)={np.mean(u**2):.3f}")


# ---------------------------------------------------------------- 問題7.4 の代用
def sign_bias_test(z):
    """Engle-Ng の符号バイアス検定（同時 F 検定の p 値）."""
    z2 = z[1:] ** 2
    zl = z[:-1]
    s = (zl < 0).astype(float)
    X = np.column_stack([np.ones_like(z2), s, s * zl, (1 - s) * zl])
    b, *_ = np.linalg.lstsq(X, z2, rcond=None)
    e = z2 - X @ b
    e0 = z2 - z2.mean()
    T = len(z2)
    F = ((e0 @ e0 - e @ e) / 3) / (e @ e / (T - 4))
    return 1 - stats.f.cdf(F, 3, T - 4)


def problem74():
    rng = np.random.default_rng(2024)
    y, _ = sim_ar_gjr(3000, rng)

    # (1)(2) コレログラム
    r = y - y.mean()
    a1 = acf(r, nlags=20, fft=True)[1:]
    a2 = acf(r**2, nlags=20, fft=True)[1:]
    lb1 = acorr_ljungbox(r, lags=[10])["lb_pvalue"].iloc[0]
    lb2 = acorr_ljungbox(r**2, lags=[10])["lb_pvalue"].iloc[0]
    print("\n== 問題7.4 (シミュレーション, T=3000)")
    print(f"(1) rho(1..3) of y: {np.round(a1[:3], 3)}  Q(10) p={lb1:.3f}")
    print(f"(2) rho(1..3) of y^2: {np.round(a2[:3], 3)}  Q(10) p={lb2:.2e}")

    band = 1.96 / np.sqrt(len(y))
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
    axes[0].plot(y, color=BLUE, lw=0.5)
    axes[0].set_title("シミュレーションした日次収益率 (%)")
    for ax, a, ttl in [(axes[1], a1, "$y_t$ のコレログラム"), (axes[2], a2, "$y_t^2$ のコレログラム")]:
        ax.bar(range(1, 21), a, color=BLUE, width=0.6)
        ax.axhline(band, color=RED, ls="--", lw=1)
        ax.axhline(-band, color=RED, ls="--", lw=1)
        ax.set_ylim(-0.15, 0.4)
        ax.set_title(ttl)
        ax.set_xlabel("ラグ")
    fig.tight_layout()
    save(fig, "ts7-2-acf.svg")

    specs = {
        "GARCH": dict(vol="GARCH", p=1, o=0, q=1),
        "GJR": dict(vol="GARCH", p=1, o=1, q=1),
        "EGARCH": dict(vol="EGARCH", p=1, o=1, q=1),
    }
    print("(3)-(7) AR(1)-X(1,1)-t")
    fits = {}
    for name, sp in specs.items():
        res = arch_model(y, mean="AR", lags=1, dist="t", **sp).fit(disp="off")
        fits[name] = res
        z = res.std_resid[~np.isnan(res.std_resid)]
        p1 = acorr_ljungbox(z, lags=[10])["lb_pvalue"].iloc[0]
        p2 = acorr_ljungbox(z**2, lags=[10])["lb_pvalue"].iloc[0]
        sb = sign_bias_test(z)
        par = res.params
        tv = res.tvalues
        print(f"  {name}: llf={res.loglikelihood:.1f} AIC={res.aic:.1f} BIC={res.bic:.1f}"
              f"  Q(10) z p={p1:.3f}  z^2 p={p2:.3f}  signbias p={sb:.3f}")
        print("     " + "  ".join(f"{k}={par[k]:.3f}(t={tv[k]:.1f})" for k in par.index))
    return fits


# ---------------------------------------------------------------- ニュースインパクト曲線
def fig_news_impact():
    u = np.linspace(-4, 4, 401)
    h0 = 1.0
    garch = 0.1 + 0.6 * h0 + 0.3 * u**2
    gjr = 0.1 + 0.6 * h0 + 0.3 * u**2 + 0.1 * u**2 * (u < 0)
    # EGARCH: log h = w + b log h0 + g v + d(|v| - E|v|), 平均的な h が1付近になるよう設定
    b, g, d = 0.6, -0.1, 0.4
    w = 0.0
    eg = np.exp(w + b * np.log(h0) + g * u + d * (np.abs(u) - np.sqrt(2 / np.pi)))
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    ax.plot(u, garch, color=BLUE, lw=2, label="GARCH (7.9)")
    ax.plot(u, gjr, color=RED, lw=2, ls="--", label="GJR (7.11)")
    ax.plot(u, eg, color=GREEN, lw=2, ls="-.", label="EGARCH ($\\gamma=-0.1,\\ \\delta=0.4$)")
    ax.set_xlabel("$u_{t-1}$（$h_{t-1}=1$ とする）")
    ax.set_ylabel("$h_t$")
    ax.set_title("ニュースインパクト曲線：前期のショックと今期の条件付き分散")
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, "ts7-3-news-impact.svg")


# ---------------------------------------------------------------- VaR のバックテスト
def var_backtest():
    rng = np.random.default_rng(99)
    y, h = sim_ar_gjr(4000, rng, mu=0.0, phi=0.0)
    est, test = y[:2000], y[2000:]
    res = arch_model(est, mean="Zero", vol="GARCH", p=1, o=1, q=1, dist="t").fit(disp="off")
    om, al, ga, be, nu = res.params[["omega", "alpha[1]", "gamma[1]", "beta[1]", "nu"]]
    # 推定したパラメータを固定して全期間で h_t を逐次計算（h_t は t-1 までの情報で決まる）
    hh = np.zeros(len(y))
    hh[0] = est.var()
    for t in range(1, len(y)):
        hh[t] = om + be * hh[t - 1] + (al + ga * (y[t - 1] < 0)) * y[t - 1] ** 2
    sig = np.sqrt(hh[2000:])
    q_t = stats.t.ppf(0.01, nu) * np.sqrt((nu - 2) / nu)
    var_gjr = q_t * sig
    var_const = np.full(len(test), stats.norm.ppf(0.01) * est.std())
    var_hs = np.array([np.quantile(y[2000 + i - 250:2000 + i], 0.01) for i in range(len(test))])

    def kupiec(hit, p=0.01):
        n, x = len(hit), hit.sum()
        ph = x / n
        lr = -2 * (x * np.log(p) + (n - x) * np.log(1 - p)
                   - (x * np.log(ph) + (n - x) * np.log(1 - ph)))
        return 1 - stats.chi2.cdf(lr, 1)

    def cluster(hit):
        # 違反の翌日も違反である割合（独立なら約1%）
        idx = np.where(hit[:-1])[0]
        return hit[idx + 1].mean() if len(idx) else np.nan

    print("\n== 99% VaR のバックテスト（推定2000日，評価2000日）")
    out = {}
    for name, v in [("一定分散・正規", var_const), ("過去250日の歴史的分位点", var_hs), ("GJR-t", var_gjr)]:
        hit = test < v
        out[name] = (v, hit)
        print(f"  {name}: 違反率={hit.mean():.4f}  Kupiec p={kupiec(hit):.3f}  翌日も違反={cluster(hit):.3f}")

    fig, ax = plt.subplots(figsize=(11, 3.6))
    tt = np.arange(len(test))
    ax.plot(tt, test, color=GRAY, lw=0.5, label="収益率")
    ax.plot(tt, var_const, color=ORANGE, lw=1.5, label="一定分散・正規")
    ax.plot(tt, var_gjr, color=BLUE, lw=1.0, label="GJR-t")
    hit = out["一定分散・正規"][1]
    ax.scatter(tt[hit], test[hit], color=RED, s=12, zorder=3, label="一定分散の VaR 違反")
    ax.set_title("1% VaR：一定分散では違反が高ボラティリティ期に集中する")
    ax.legend(frameon=False, ncol=4, fontsize=10, loc="lower left")
    fig.tight_layout()
    save(fig, "ts7-4-var.svg")


# ---------------------------------------------------------------- DCC の推定（問題7.5 の代用）
def sim_dcc(T, rng, a=0.05, b=0.90):
    n = 3
    Qbar = np.array([[1, 0.5, 0.3], [0.5, 1, 0.4], [0.3, 0.4, 1]])
    om = np.array([0.05, 0.03, 0.02])
    al = np.array([0.08, 0.06, 0.05])
    be = np.array([0.90, 0.92, 0.93])
    Q = Qbar.copy()
    h = om / (1 - al - be)
    u_prev = np.zeros(n)
    eps_prev = np.zeros(n)
    U = np.zeros((T, n))
    R12 = np.zeros(T)
    for t in range(T):
        h = om + be * h + al * u_prev**2
        if t > 0:
            Q = (1 - a - b) * Qbar + b * Q + a * np.outer(eps_prev, eps_prev)
        d = 1 / np.sqrt(np.diag(Q))
        R = Q * np.outer(d, d)
        R12[t] = R[0, 1]
        eps = np.linalg.cholesky(R) @ rng.standard_normal(n)
        u = np.sqrt(h) * eps
        U[t] = u
        u_prev, eps_prev = u, eps
    return U, R12


def dcc_filter(E, a, b, Qbar):
    T, n = E.shape
    Q = Qbar.copy()
    Rs = np.zeros((T, n, n))
    for t in range(T):
        if t > 0:
            Q = (1 - a - b) * Qbar + b * Q + a * np.outer(E[t - 1], E[t - 1])
        d = 1 / np.sqrt(np.diag(Q))
        Rs[t] = Q * np.outer(d, d)
    return Rs


def dcc_negll(par, E, Qbar):
    a, b = par
    if a < 0 or b < 0 or a + b >= 0.999:
        return 1e10
    Rs = dcc_filter(E, a, b, Qbar)
    ll = 0.0
    for t in range(len(E)):
        R = Rs[t]
        sign, logdet = np.linalg.slogdet(R)
        ll += logdet + E[t] @ np.linalg.solve(R, E[t])
    return 0.5 * ll


def problem75():
    rng = np.random.default_rng(5)
    U, R12 = sim_dcc(2000, rng)
    E = np.zeros_like(U)
    print("\n== 問題7.5 の代用：3変量（真のモデルは DCC, a=0.05, b=0.90），T=2000")
    for i in range(3):
        res = arch_model(U[:, i], mean="Zero", vol="GARCH", p=1, q=1).fit(disp="off")
        E[:, i] = res.std_resid
        print(f"  第1段階 GARCH({i+1}): " + " ".join(f"{k}={v:.3f}" for k, v in res.params.items()))
    Rc = np.corrcoef(E.T)
    print(f"  CCC の相関行列: r12={Rc[0,1]:.3f} r13={Rc[0,2]:.3f} r23={Rc[1,2]:.3f}")
    Qbar = np.corrcoef(E.T)
    opt = optimize.minimize(dcc_negll, x0=[0.03, 0.9], args=(E, Qbar), method="Nelder-Mead")
    a_hat, b_hat = opt.x
    ll_dcc = -opt.fun
    ll_ccc = -dcc_negll([0.0, 0.0], E, Qbar)
    lr = 2 * (ll_dcc - ll_ccc)
    print(f"  DCC: a={a_hat:.3f} b={b_hat:.3f}  LR(CCC vs DCC)={lr:.1f}")
    Rs = dcc_filter(E, a_hat, b_hat, Qbar)

    fig, ax = plt.subplots(figsize=(11, 3.4))
    ax.plot(R12, color=GRAY, lw=1.2, label="真の条件付き相関 $\\rho_{12,t}$")
    ax.plot(Rs[:, 0, 1], color=BLUE, lw=1.0, label="DCC による推定")
    ax.axhline(Rc[0, 1], color=RED, ls="--", lw=1.5, label="CCC による推定（一定）")
    ax.set_title("条件付き相関の推定：DCC は相関の変動を追える")
    ax.legend(frameon=False, ncol=3, loc="lower left", fontsize=10)
    ax.set_ylim(-0.1, 1.0)
    fig.tight_layout()
    save(fig, "ts7-5-dcc.svg")


# ---------------------------------------------------------------- コピュラとテイル依存
def fig_copula():
    rng = np.random.default_rng(11)
    N = 3000
    rho = 0.5
    # 正規コピュラ
    z = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], N)
    Ug = stats.norm.cdf(z)
    # t コピュラ (nu=3)
    nu = 3
    w = np.sqrt(nu / rng.chisquare(nu, N))[:, None]
    Ut = stats.t.cdf(z * w, nu)
    # Clayton コピュラ (Kendall tau=1/3 にそろえる -> theta=1)
    th = 1.0
    v1 = rng.uniform(size=N)
    vv = rng.uniform(size=N)
    v2 = (v1 ** (-th) * (vv ** (-th / (1 + th)) - 1) + 1) ** (-1 / th)
    Uc = np.column_stack([v1, v2])

    def emp_tail(U, q=0.02):
        lo = np.mean((U[:, 1] < q) & (U[:, 0] < q)) / q
        hi = np.mean((U[:, 1] > 1 - q) & (U[:, 0] > 1 - q)) / q
        return lo, hi

    th_t = 2 * stats.t.cdf(-np.sqrt((nu + 1) * (1 - rho) / (1 + rho)), nu + 1)
    print("\n== コピュラ（Kendall の tau=1/3 にそろえる）")
    names = ["正規コピュラ ($\\rho=0.5$)", "$t$ コピュラ ($\\rho=0.5,\\nu=3$)", "Clayton コピュラ ($\\theta=1$)"]
    theo = [(0, 0), (th_t, th_t), (2 ** (-1 / th), 0)]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.0))
    for ax, U, nm, (tl, tu) in zip(axes, [Ug, Ut, Uc], names, theo):
        lo, hi = emp_tail(U)
        tau = stats.kendalltau(U[:, 0], U[:, 1])[0]
        print(f"  {nm}: tau={tau:.3f}  下側={lo:.3f}(理論{tl:.3f})  上側={hi:.3f}(理論{tu:.3f})")
        ax.scatter(U[:, 0], U[:, 1], s=2, color=BLUE, alpha=0.5)
        ax.set_title(nm, fontsize=11)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.text(0.03, 0.93, f"$\\tau^L={tl:.2f},\\ \\tau^U={tu:.2f}$", transform=ax.transAxes,
                fontsize=10, bbox=dict(fc="white", ec="none", alpha=0.85))
    fig.tight_layout()
    save(fig, "ts7-6-copula.svg")


if __name__ == "__main__":
    fig_arch_sim()
    kurtosis_table()
    problem74()
    fig_news_impact()
    var_backtest()
    problem75()
    fig_copula()
