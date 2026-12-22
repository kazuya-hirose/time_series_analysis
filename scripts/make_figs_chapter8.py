"""第8章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter8.py
出力: assets/ts8-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (ppp.xls, MSCI) は配布元が閉鎖されているため,
シミュレーションデータで代用している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import optimize, stats
from statsmodels.tsa.regime_switching.markov_regression import MarkovRegression
from statsmodels.tsa.stattools import adfuller

warnings.filterwarnings("ignore")

OUT = Path(__file__).resolve().parent.parent / "assets"
OUT.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "font.family": ["Hiragino Sans", "sans-serif"],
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


def logistic(s, g, c):
    return 1 / (1 + np.exp(-g * (s - c)))


# ---------------------------------------------------------------- 図8.1 と指数型
def fig_transition():
    s = np.linspace(0, 1, 401)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.6))
    cols = [BLUE, RED, GREEN, ORANGE, GRAY]
    for (g, c), col in zip([(100, 0.2), (5, 0.3), (10, 0.5), (1, 0.7), (10, 0.8)], cols):
        axes[0].plot(s, logistic(s, g, c), color=col, lw=2, label=f"$\\gamma={g},\\ c={c}$")
    axes[0].set_title("ロジスティック型 (8.5)")
    axes[0].legend(frameon=False, fontsize=9, loc="lower right")
    for g, col in zip([5, 20, 100], [BLUE, RED, GREEN]):
        axes[1].plot(s, 1 - np.exp(-g * (s - 0.5) ** 2), color=col, lw=2, label=f"$\\gamma={g},\\ c=0.5$")
    axes[1].set_title("指数型 $1-\\exp(-\\gamma(s_t-c)^2)$")
    axes[1].legend(frameon=False, fontsize=9, loc="lower right")
    for ax in axes:
        ax.set_xlabel("$s_t$")
        ax.set_ylabel("$G$")
        ax.set_ylim(-0.03, 1.03)
    fig.tight_layout()
    save(fig, "ts8-1-transition.svg")


# ---------------------------------------------------------------- 問題8.1
def problem81():
    print("== 問題8.1: y_{t-1}, G, 条件付き期待値, 条件付き標準偏差")
    for y in range(-5, 6):
        G = logistic(y, 1, 1)
        m = (-1 + 0.5 * y) * (1 - G) + 2 * G
        sd = 3 * (1 - G) + G
        print(f"y={y:+d}: G={G:.3f}  mean={m:+.3f}  sigma={sd:.3f}"
              f"  [phi0={-1*(1-G)+2*G:+.3f}, phi1={0.5*(1-G):.3f}]")
    y = np.linspace(-6, 6, 401)
    G = logistic(y, 1, 1)
    m = (-1 + 0.5 * y) * (1 - G) + 2 * G
    sd = 3 * (1 - G) + G
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
    axes[0].plot(y, m, color=BLUE, lw=2, label="STAR")
    axes[0].plot(y, -1 + 0.5 * y, color=RED, ls="--", lw=1.2, label="状態1 ($G=0$)")
    axes[0].plot(y, np.full_like(y, 2.0), color=GREEN, ls="--", lw=1.2, label="状態2 ($G=1$)")
    axes[0].set_title("条件付き期待値 $E[y_t\\mid y_{t-1}]$")
    axes[0].legend(frameon=False, fontsize=10)
    axes[1].plot(y, sd, color=BLUE, lw=2)
    axes[1].set_title("条件付き標準偏差 $\\sigma_t$")
    for ax in axes:
        ax.set_xlabel("$y_{t-1}$")
    fig.tight_layout()
    save(fig, "ts8-2-star-example.svg")


# ---------------------------------------------------------------- 問題8.4：SETAR / ESTAR
def sim_band(T, rng, c=0.2, phi=0.8, sigma=0.03, burn=200):
    q = np.zeros(T + burn)
    for t in range(1, T + burn):
        if abs(q[t - 1]) < c:
            q[t] = q[t - 1] + sigma * rng.standard_normal()
        else:
            q[t] = phi * q[t - 1] + sigma * rng.standard_normal()
    return q[burn:]


def fit_band_setar(q, trim=0.10):
    """(8.3) を条件付き最小二乗（正規分布なら最尤）で推定。c はグリッドサーチ."""
    x, y = q[:-1], q[1:]
    ax = np.abs(x)
    grid = np.unique(np.sort(ax)[int(trim * len(ax)):int((1 - trim) * len(ax))])
    best = None
    prof = []
    for c in grid:
        inn = ax < c
        out = ~inn
        ssr_in = np.sum((y[inn] - x[inn]) ** 2)
        phi = (x[out] @ y[out]) / (x[out] @ x[out])
        ssr_out = np.sum((y[out] - phi * x[out]) ** 2)
        ssr = ssr_in + ssr_out
        prof.append(ssr)
        if best is None or ssr < best[0]:
            best = (ssr, c, phi, out.sum())
    ssr, c, phi, nout = best
    sigma = np.sqrt(ssr / len(y))
    x_out = x[np.abs(x) >= c]
    se_phi = sigma / np.sqrt(x_out @ x_out)
    T = len(y)
    llf = -0.5 * T * (np.log(2 * np.pi * sigma**2) + 1)
    return dict(c=c, phi=phi, se_phi=se_phi, sigma=sigma, nout=nout, llf=llf, grid=grid,
                prof=np.array(prof))


def fit_estar(q, restrict_phi=True):
    """ESTAR: q_t = q_{t-1}(1-G) + phi q_{t-1} G + sigma e_t,  G = 1-exp(-gamma q_{t-1}^2).

    restrict_phi=True では外側の状態を phi=0（完全な平均回帰）に制約し，
    q_t = q_{t-1} exp(-gamma q_{t-1}^2) + sigma e_t とする（Taylor et al., 2001 型）.
    """
    x, y = q[:-1], q[1:]

    def ssr(p):
        lg = p[0]
        phi = 0.0 if restrict_phi else p[1]
        G = 1 - np.exp(-np.exp(lg) * x**2)
        e = y - x * (1 - G) - phi * x * G
        return e @ e

    best = None
    for lg0 in np.linspace(-2, 8, 21):
        x0 = [lg0] if restrict_phi else [lg0, 0.5]
        r = optimize.minimize(ssr, x0, method="Nelder-Mead",
                              options=dict(xatol=1e-10, fatol=1e-14, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    lg = best.x[0]
    phi = 0.0 if restrict_phi else best.x[1]
    sigma = np.sqrt(best.fun / len(y))
    T = len(y)
    llf = -0.5 * T * (np.log(2 * np.pi * sigma**2) + 1)
    # gamma の標準誤差（デルタ法：数値ヘッセ行列）
    h = 1e-4
    if restrict_phi:
        f0, fp, fm = ssr([lg]), ssr([lg + h]), ssr([lg - h])
        d2 = (fp - 2 * f0 + fm) / h**2
        se_lg = np.sqrt(2 * sigma**2 / d2) if d2 > 0 else np.nan
    else:
        se_lg = np.nan
    return dict(gamma=np.exp(lg), se_gamma=np.exp(lg) * se_lg, phi=phi, sigma=sigma, llf=llf)


def fit_ar1(q):
    x, y = q[:-1], q[1:]
    phi = (x @ y) / (x @ x)
    e = y - phi * x
    sigma = np.sqrt(e @ e / len(y))
    llf = -0.5 * len(y) * (np.log(2 * np.pi * sigma**2) + 1)
    return phi, sigma, llf


def problem84():
    # ADF が棄却できない標本の例を示す（ADF の検出力は下の power で別途報告）
    seed = 84
    while True:
        q = sim_band(396, np.random.default_rng(seed))
        adf = adfuller(q, regression="c", autolag="AIC")
        if adf[1] > 0.10:
            break
        seed += 1
    print(f"(seed={seed})")
    res = fit_band_setar(q)
    es = fit_estar(q)
    es_u = fit_estar(q, restrict_phi=False)
    phi_lin, sig_lin, llf_lin = fit_ar1(q)
    print("\n== 問題8.4 の代用: 真のモデル (8.3), c=0.20, phi=0.80, sigma=0.03, T=396")
    print(f"ADF (定数あり): stat={adf[0]:.3f} p={adf[1]:.3f}  lags={adf[2]}")
    print(f"線形 AR(1): phi={phi_lin:.4f} sigma={sig_lin:.4f} llf={llf_lin:.1f}")
    print(f"SETAR: c={res['c']:.4f} phi={res['phi']:.4f} (se {res['se_phi']:.4f}) "
          f"sigma={res['sigma']:.4f} 外側の観測数={res['nout']} llf={res['llf']:.1f}")
    print(f"  t(phi=1)={(res['phi']-1)/res['se_phi']:.2f}")
    print(f"ESTAR(phi=0): gamma={es['gamma']:.3f} (se {es['se_gamma']:.3f}) sigma={es['sigma']:.4f} llf={es['llf']:.1f}")
    print(f"ESTAR(phi 自由): gamma={es_u['gamma']:.4g} phi={es_u['phi']:.4g} llf={es_u['llf']:.1f}")
    for qq in [0.1, 0.2, 0.3]:
        print(f"   ESTAR(phi=0) の |q|={qq} での局所 AR 係数 exp(-gamma q^2)={np.exp(-es['gamma']*qq**2):.3f}")
    rng = np.random.default_rng(0)
    print("ADF の検出力（5%，定数あり，200回）:")
    for c, phi in [(0.1, 0.8), (0.2, 0.8), (0.3, 0.8)]:
        rej = np.mean([adfuller(sim_band(396, rng, c=c, phi=phi), regression="c", autolag="AIC")[1] < 0.05
                       for _ in range(200)])
        print(f"   c={c}, phi={phi}: {rej:.3f}")
    print(f"範囲 |q|: max={np.abs(q).max():.3f}, 外側の割合={np.mean(np.abs(q) >= res['c']):.3f}")

    fig, axes = plt.subplots(1, 2, figsize=(12, 3.5), gridspec_kw=dict(width_ratios=[1.6, 1]))
    axes[0].plot(q, color=BLUE, lw=1)
    for sgn in [1, -1]:
        axes[0].axhline(sgn * res["c"], color=RED, ls="--", lw=1.2)
        axes[0].axhline(sgn * 0.2, color=GRAY, ls=":", lw=1.2)
    axes[0].set_title("シミュレーションした対数実質為替レート（赤：推定した $\\pm\\hat c$）")
    axes[1].plot(res["grid"], res["prof"], color=BLUE, lw=1.5)
    axes[1].axvline(res["c"], color=RED, ls="--", lw=1.2)
    axes[1].axvline(0.2, color=GRAY, ls=":", lw=1.2)
    axes[1].set_title("閾値 $c$ ごとの残差平方和")
    axes[1].set_xlabel("$c$")
    fig.tight_layout()
    save(fig, "ts8-3-setar.svg")


# ---------------------------------------------------------------- MS モデル（EM アルゴリズム）
def ms_em(Y, n_iter=500, tol=1e-8, init=None):
    """2状態 MS モデル y_t = mu(s_t) + Sigma(s_t)^{1/2} e_t を EM で推定（Hamilton フィルター + Kim スムーザー）."""
    T, n = Y.shape
    if init is None:
        order = np.argsort(Y.mean(1))
        lo, hi = order[: T // 3], order[T // 3:]
        mu = np.array([Y[hi].mean(0), Y[lo].mean(0)])
        Sig = np.array([np.cov(Y[hi].T), np.cov(Y[lo].T)])
        P = np.array([[0.9, 0.1], [0.2, 0.8]])
    else:
        mu, Sig, P = init
    ll_old = -np.inf
    for it in range(n_iter):
        # E-step: フィルター
        eta = np.column_stack([stats.multivariate_normal(mu[k], Sig[k]).pdf(Y) for k in range(2)])
        p1 = (1 - P[1, 1]) / (2 - P[0, 0] - P[1, 1])
        xi_pred = np.zeros((T, 2))
        xi_filt = np.zeros((T, 2))
        pred = np.array([p1, 1 - p1])
        ll = 0.0
        for t in range(T):
            xi_pred[t] = pred
            num = pred * eta[t]
            f = num.sum()
            ll += np.log(f)
            xi_filt[t] = num / f
            pred = P.T @ xi_filt[t]
        # スムーザー (8.13)
        xi_sm = np.zeros((T, 2))
        xi_sm[-1] = xi_filt[-1]
        joint = np.zeros((T - 1, 2, 2))
        for t in range(T - 2, -1, -1):
            ratio = xi_sm[t + 1] / xi_pred[t + 1]
            xi_sm[t] = xi_filt[t] * (P @ ratio)
            joint[t] = xi_filt[t][:, None] * P * ratio[None, :]
        # M-step
        P = joint.sum(0) / xi_sm[:-1].sum(0)[:, None]
        for k in range(2):
            w = xi_sm[:, k]
            mu[k] = w @ Y / w.sum()
            d = Y - mu[k]
            Sig[k] = (w[:, None] * d).T @ d / w.sum()
        if ll - ll_old < tol:
            break
        ll_old = ll
    return dict(mu=mu, Sig=Sig, P=P, ll=ll, xi_sm=xi_sm, xi_filt=xi_filt, iters=it + 1)


def problem85():
    # 注: seed=85 の標本では MLE が「短い暴落状態」（p22=0.54）になる。推定結果は標本に大きく依存する
    rng = np.random.default_rng(2)
    T = 480
    P = np.array([[0.95, 0.05], [0.15, 0.85]])  # 状態1=ブル, 状態2=ベア
    mu = np.array([[1.2, 1.0], [-1.5, -1.2]])
    sd = np.array([[3.5, 3.8], [6.0, 6.5]])
    rho = np.array([0.45, 0.75])
    s = np.zeros(T, dtype=int)
    p1 = (1 - P[1, 1]) / (2 - P[0, 0] - P[1, 1])
    s[0] = 0 if rng.uniform() < p1 else 1
    for t in range(1, T):
        s[t] = 0 if rng.uniform() < P[s[t - 1], 0] else 1
    Y = np.zeros((T, 2))
    for t in range(T):
        k = s[t]
        C = np.array([[sd[k, 0] ** 2, rho[k] * sd[k, 0] * sd[k, 1]],
                      [rho[k] * sd[k, 0] * sd[k, 1], sd[k, 1] ** 2]])
        Y[t] = rng.multivariate_normal(mu[k], C)
    # 複数の初期値から EM を回し，対数尤度が最大のものを採用（局所解の回避）
    cands = [ms_em(Y)]
    rs = np.random.default_rng(1)
    for _ in range(20):
        mu0 = Y[rs.choice(T, 2, replace=False)]
        S0 = np.array([np.cov(Y.T) * f for f in rs.uniform(0.3, 2.0, 2)])
        a, b = rs.uniform(0.6, 0.98, 2)
        P0 = np.array([[a, 1 - a], [1 - b, b]])
        cands.append(ms_em(Y, init=(mu0.astype(float), S0, P0)))
    lls = np.array([c["ll"] for c in cands])
    r = cands[int(np.argmax(lls))]
    # 状態1 をブル（平均が高いほう）にそろえる
    if r["mu"][0].mean() < r["mu"][1].mean():
        r["mu"], r["Sig"] = r["mu"][::-1].copy(), r["Sig"][::-1].copy()
        r["P"] = r["P"][::-1, ::-1].copy()
        r["xi_sm"], r["xi_filt"] = r["xi_sm"][:, ::-1], r["xi_filt"][:, ::-1]
    print("\n== 問題8.5 の代用: 2状態 MS (8.14), 月次 T=480")
    print(f"  初期値21通りの llf: 最大={lls.max():.1f}, 最初の初期値={lls[0]:.1f}, 異なる局所解の数={len(np.unique(np.round(lls,1)))}")
    print(f"  iters={r['iters']}  llf={r['ll']:.1f}")
    for k in range(2):
        Sk = r["Sig"][k]
        sdk = np.sqrt(np.diag(Sk))
        print(f"  状態{k+1}: mu={np.round(r['mu'][k], 2)}  sd={np.round(sdk, 2)}"
              f"  rho={Sk[0,1]/sdk[0]/sdk[1]:.3f}")
    print(f"  P: p11={r['P'][0,0]:.3f} p22={r['P'][1,1]:.3f}")
    p1h = (1 - r["P"][1, 1]) / (2 - r["P"][0, 0] - r["P"][1, 1])
    print(f"  定常確率 p1*={p1h:.3f} (真値 {p1:.3f}), 期待持続期間: {1/(1-r['P'][0,0]):.1f}, {1/(1-r['P'][1,1]):.1f}")
    print(f"  真の状態の割合（ベア）={np.mean(s == 1):.3f}")
    acc = np.mean((r["xi_sm"][:, 1] > 0.5) == (s == 1))
    print(f"  平滑化確率で分類した正解率={acc:.3f}")
    # 1状態モデルとの比較
    m0 = Y.mean(0)
    S0 = np.cov(Y.T, bias=True)
    ll0 = stats.multivariate_normal(m0, S0).logpdf(Y).sum()
    print(f"  1状態の llf={ll0:.1f}  LR={2*(r['ll']-ll0):.1f}")
    # 状態ごとの相関が等しいかの粗い比較：パラメトリック・ブートストラップで rho の標準誤差
    rhos = []
    for b in range(100):
        rb = np.random.default_rng(1000 + b)
        sb = np.zeros(T, dtype=int)
        sb[0] = 0
        for t in range(1, T):
            sb[t] = 0 if rb.uniform() < r["P"][sb[t - 1], 0] else 1
        Yb = np.array([rb.multivariate_normal(r["mu"][k], r["Sig"][k]) for k in sb])
        rr = ms_em(Yb, n_iter=300, init=(r["mu"].copy(), r["Sig"].copy(), r["P"].copy()))
        rh = [rr["Sig"][k][0, 1] / np.sqrt(rr["Sig"][k][0, 0] * rr["Sig"][k][1, 1]) for k in range(2)]
        mm = [rr["mu"][k].mean() for k in range(2)]
        if mm[0] < mm[1]:
            rh = rh[::-1]
        rhos.append(rh)
    rhos = np.array(rhos)
    print(f"  ブートストラップ標準誤差: rho1={rhos[:,0].std():.3f} rho2={rhos[:,1].std():.3f}"
          f"  rho2-rho1 の標準誤差={np.std(rhos[:,1]-rhos[:,0]):.3f}")

    fig, axes = plt.subplots(2, 1, figsize=(11, 4.4), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.2, 1]))
    axes[0].plot(Y[:, 0], color=BLUE, lw=0.8, label="国A")
    axes[0].plot(Y[:, 1], color=ORANGE, lw=0.8, alpha=0.8, label="国B")
    axes[0].set_title("シミュレーションした月次株式収益率 (%)")
    axes[0].legend(frameon=False, ncol=2, fontsize=10, loc="upper right", bbox_to_anchor=(1.0, 1.18))
    axes[1].fill_between(np.arange(T), 0, (s == 1).astype(float), color=GRAY, alpha=0.3,
                         step="mid", label="真のベア市場")
    axes[1].plot(r["xi_sm"][:, 1], color=RED, lw=1.2, label="平滑化確率 $P(s_t=2\\mid\\Omega_T)$")
    axes[1].plot(r["xi_filt"][:, 1], color=BLUE, lw=0.7, alpha=0.7, label="フィルター化確率")
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].legend(frameon=False, ncol=3, fontsize=10, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout()
    save(fig, "ts8-4-ms.svg")


# ---------------------------------------------------------------- 実験：フィルターの検算
def check_vs_statsmodels():
    rng = np.random.default_rng(3)
    T = 600
    s = np.zeros(T, dtype=int)
    for t in range(1, T):
        s[t] = s[t - 1] if rng.uniform() < (0.97 if s[t - 1] == 0 else 0.9) else 1 - s[t - 1]
    y = np.where(s == 0, 0.8 + 1.0 * rng.standard_normal(T), -1.0 + 2.5 * rng.standard_normal(T))
    mine = ms_em(y[:, None])
    sm = MarkovRegression(y, k_regimes=2, switching_variance=True).fit(disp=False)
    print("\n== 自作 EM と statsmodels MarkovRegression の比較（1変量）")
    print(f"  自作: llf={mine['ll']:.3f}  mu={np.round(mine['mu'].ravel(),3)}"
          f"  sd={np.round(np.sqrt(mine['Sig'].ravel()),3)}  p11={mine['P'][0,0]:.3f} p22={mine['P'][1,1]:.3f}")
    print(f"  statsmodels: llf={sm.llf:.3f}  params={np.round(sm.params, 3)}")


# ---------------------------------------------------------------- 実験：閾値の線形性検定（Davies の問題）
def supF_experiment(R=1000, T=200):
    rng = np.random.default_rng(10)
    sups = np.zeros(R)
    for r in range(R):
        e = rng.standard_normal(T + 50)
        y = np.zeros(T + 50)
        for t in range(1, T + 50):
            y[t] = 0.5 * y[t - 1] + e[t]
        y = y[50:]
        x, z = y[:-1], y[1:]
        X0 = np.column_stack([np.ones_like(x), x])
        b0, *_ = np.linalg.lstsq(X0, z, rcond=None)
        ssr0 = np.sum((z - X0 @ b0) ** 2)
        grid = np.quantile(x, np.linspace(0.15, 0.85, 71))
        best = np.inf
        for c in grid:
            d = (x < c).astype(float)
            X1 = np.column_stack([d, d * x, 1 - d, (1 - d) * x])
            b1, *_ = np.linalg.lstsq(X1, z, rcond=None)
            best = min(best, np.sum((z - X1 @ b1) ** 2))
        sups[r] = (len(z) - 4) * (ssr0 - best) / best
    q95 = np.quantile(sups, 0.95)
    rej = np.mean(sups > stats.chi2.ppf(0.95, 2))
    print("\n== 閾値の線形性検定 sup-F（H0: 線形 AR(1), T=200, 1000回）")
    print(f"  sup-F の95%点={q95:.2f}  vs chi2(2) の95%点=5.99  chi2 を使った棄却率={rej:.3f}")
    fig, ax = plt.subplots(figsize=(8.5, 3.4))
    ax.hist(sups, bins=50, density=True, color=BLUE, alpha=0.6, label="sup-F の分布（シミュレーション）")
    xx = np.linspace(0, 25, 300)
    ax.plot(xx, stats.chi2.pdf(xx, 2), color=RED, lw=2, label="$\\chi^2(2)$（$c$ が既知の場合）")
    ax.axvline(q95, color=BLUE, ls="--", lw=1.2)
    ax.axvline(5.99, color=RED, ls="--", lw=1.2)
    ax.set_xlim(0, 25)
    ax.legend(frameon=False)
    ax.set_title("$c$ が未知だと検定統計量は大きくなる（Davies の問題）")
    fig.tight_layout()
    save(fig, "ts8-5-supF.svg")


if __name__ == "__main__":
    fig_transition()
    problem81()
    problem84()
    problem85()
    check_vs_statsmodels()
    supF_experiment()
