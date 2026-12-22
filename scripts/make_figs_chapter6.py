"""第6章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter6.py
出力: assets/ts6-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (MSCI, ppp.xls) は配布元が閉鎖されているため,
シミュレーションデータで代用している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from statsmodels.tsa.stattools import adfuller, coint
from statsmodels.tsa.vector_ar.vecm import VECM, coint_johansen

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


def ols(y, X):
    """OLS: 係数，標準誤差，R^2 を返す."""
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ b
    T, k = X.shape
    s2 = e @ e / (T - k)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    r2 = 1 - (e @ e) / np.sum((y - y.mean()) ** 2)
    return b, se, r2, e


def ar1(phi, T, rng, sigma=1.0):
    e = sigma * rng.standard_normal(T)
    x = np.empty(T)
    prev = 0.0
    for t in range(T):
        prev = phi * prev + e[t]
        x[t] = prev
    return x


# ---------------------------------------------------------------- 図1: 見せかけの回帰
def fig_spurious():
    rng = np.random.default_rng(6)
    R = 2000
    Ts = [25, 50, 100, 200, 400, 800]
    rej_lvl, rej_lag, rej_diff, r2_400 = [], [], [], []
    for T in Ts:
        c1 = c2 = c3 = 0
        for _ in range(R):
            x = np.cumsum(rng.standard_normal(T + 1))
            y = np.cumsum(rng.standard_normal(T + 1))
            # 水準
            b, se, r2, _ = ols(y[1:], np.column_stack([np.ones(T), x[1:]]))
            c1 += abs(b[1] / se[1]) > 1.96
            if T == 400:
                r2_400.append(r2)
            # ラグを含める y_t = a + b1 x_t + b2 x_{t-1} + b3 y_{t-1}
            b, se, _, _ = ols(y[1:], np.column_stack([np.ones(T), x[1:], x[:-1], y[:-1]]))
            c2 += abs(b[1] / se[1]) > 1.96
            # 差分
            dx, dy = np.diff(x), np.diff(y)
            b, se, _, _ = ols(dy, np.column_stack([np.ones(T), dx]))
            c3 += abs(b[1] / se[1]) > 1.96
        rej_lvl.append(c1 / R)
        rej_lag.append(c2 / R)
        rej_diff.append(c3 / R)
    print("[図1] 独立な RW の回帰：|t|>1.96 の割合")
    for T, a, b, c in zip(Ts, rej_lvl, rej_lag, rej_diff):
        print(f"  T={T}: 水準 {a:.3f}, ラグ付き {b:.3f}, 差分 {c:.3f}")
    r2_400 = np.array(r2_400)
    print(f"  T=400 の R^2：中央値 {np.median(r2_400):.3f}, R^2>0.3 の割合 {np.mean(r2_400 > 0.3):.3f}")

    # 1本のパス
    T = 400
    x = np.cumsum(rng.standard_normal(T))
    y = np.cumsum(rng.standard_normal(T))
    b, se, r2, _ = ols(y, np.column_stack([np.ones(T), x]))
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), gridspec_kw={"width_ratios": [1.25, 1]})
    axes[0].plot(x, color=BLUE, lw=1.3, label="$x_t$")
    axes[0].plot(y, color=RED, lw=1.3, label="$y_t$")
    axes[0].set_title(f"独立な2つのランダムウォーク：$\\hat\\beta$={b[1]:.2f}, $t$={b[1] / se[1]:.1f}, $R^2$={r2:.2f}")
    axes[0].set_xlabel("$t$")
    axes[0].legend(fontsize=10)
    axes[1].semilogx(Ts, rej_lvl, "o-", color=RED, lw=2, label="水準の回帰 (6.3)")
    axes[1].semilogx(Ts, rej_lag, "s-", color=ORANGE, lw=2, label="ラグを含めた回帰")
    axes[1].semilogx(Ts, rej_diff, "^-", color=BLUE, lw=2, label="差分の回帰")
    axes[1].axhline(0.05, color=GRAY, ls=":", lw=1)
    axes[1].set_ylim(0, 1)
    axes[1].set_xlabel("標本数 $T$")
    axes[1].set_title("$H_0:\\beta=0$ を名目5%で棄却する割合")
    axes[1].legend(fontsize=9)
    fig.tight_layout()
    save(fig, "ts6-1-spurious.svg")


# ---------------------------------------------------------------- 問題6.4 の代用
def exp_problem64():
    rng = np.random.default_rng(64)
    T = 1390  # 2003/1〜2008/4 の日次程度
    names = ["CA", "FR", "GE", "IT", "JP", "UK", "US"]
    # 共通ファクターをもつ対数株価（ドリフト付き RW）
    f = np.cumsum(0.0004 + 0.008 * rng.standard_normal(T))
    P = {n: 5 + f + np.cumsum(0.0002 + 0.008 * rng.standard_normal(T)) for n in names}
    wn = rng.standard_normal(T)
    rw = np.cumsum(rng.standard_normal(T))
    print("[実験 問題6.4] 国, (2) wn: β, P, R2 | (4) rw: β, P, R2 | (5) β1, P")
    rows = []
    for n in names:
        p = P[n]
        b, se, r2, _ = ols(p, np.column_stack([np.ones(T), wn]))
        p2 = 2 * stats.norm.sf(abs(b[1] / se[1]))
        b4, se4, r24, _ = ols(p, np.column_stack([np.ones(T), rw]))
        p4 = 2 * stats.norm.sf(abs(b4[1] / se4[1]))
        b5, se5, _, _ = ols(p[1:], np.column_stack([np.ones(T - 1), rw[1:], rw[:-1], p[:-1]]))
        p5 = 2 * stats.norm.sf(abs(b5[1] / se5[1]))
        rows.append((n, b[1], p2, r2, b4[1], p4, r24, b5[1], p5))
        print(f"  {n}: {b[1]:+.4f} {p2:.3f} {r2:.3f} | {b4[1]:+.4f} {p4:.3f} {r24:.3f} | {b5[1]:+.5f} {p5:.3f}")


# ---------------------------------------------------------------- 図2: 共和分システム (6.9) と VECM
def fig_cointegrated():
    rng = np.random.default_rng(9)
    T, gamma = 300, 0.8
    y2 = np.cumsum(rng.standard_normal(T))
    u1 = ar1(0.6, T, rng, sigma=0.8)
    y1 = gamma * y2 + u1
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.7))
    axes[0].plot(y1, color=RED, lw=1.3, label="$y_{1t}=0.8y_{2t}+u_{1t}$")
    axes[0].plot(y2, color=BLUE, lw=1.3, label="$y_{2t}$（ランダムウォーク）")
    axes[0].set_title("共和分している2つの I(1) 過程")
    axes[0].legend(fontsize=9)
    axes[1].plot(y1 - gamma * y2, color=GREEN, lw=1.2)
    axes[1].axhline(0, color="k", lw=0.8)
    axes[1].set_title("$y_{1t}-0.8y_{2t}=u_{1t}$：均衡からの乖離は定常")
    for ax in axes:
        ax.set_xlabel("$t$")
    fig.tight_layout()
    save(fig, "ts6-2-cointegrated.svg")


# ---------------------------------------------------------------- 図3: Engle–Granger 検定統計量の分布
def adf_t_noconst(e):
    """残差に対する DF 回帰 Δe_t = ρ e_{t-1} + u_t（定数なし）の t 値."""
    de, el = np.diff(e), e[:-1]
    b = (el @ de) / (el @ el)
    r = de - b * el
    s2 = r @ r / (len(de) - 1)
    return b / np.sqrt(s2 / (el @ el))


def fig_eg_dist():
    rng = np.random.default_rng(10)
    T, R = 250, 20000
    eg = np.empty(R)
    df2 = np.empty(R)
    for r in range(R):
        x = np.cumsum(rng.standard_normal(T))
        y = np.cumsum(rng.standard_normal(T))
        _, _, _, e = ols(y, np.column_stack([np.ones(T), x]))
        eg[r] = adf_t_noconst(e)
        # 参考：既知の共和分ベクトル(1,-1) で作った系列 z=y-x に [場合2] の DF
        z = y - x
        dz, zl = np.diff(z), z[:-1]
        X = np.column_stack([zl, np.ones(T - 1)])
        b, se, _, _ = ols(dz, X)
        df2[r] = b[0] / se[0]
    q_eg = np.quantile(eg, [0.01, 0.05, 0.10])
    q_df = np.quantile(df2, [0.01, 0.05, 0.10])
    print(f"[図3] EG 統計量 (n=2, 定数あり) 分位点 1/5/10%: {np.round(q_eg, 2)}；既知ベクトル DF[場合2]: {np.round(q_df, 2)}")
    print(f"  DF の5%点 {q_df[1]:.2f} を EG に使ったときの棄却率 = {np.mean(eg < q_df[1]):.3f}")
    x = np.linspace(-5.5, 2, 400)
    fig, ax = plt.subplots(figsize=(10.5, 3.7))
    ax.plot(x, stats.gaussian_kde(df2)(x), color=ORANGE, lw=2, label=f"既知の共和分ベクトル（DF [場合2]）5%点 {q_df[1]:.2f}")
    ax.plot(x, stats.gaussian_kde(eg)(x), color=RED, lw=2, label=f"OLS 残差（Engle–Granger）5%点 {q_eg[1]:.2f}")
    ax.plot(x, stats.norm.pdf(x), color="k", ls="--", lw=1.5, label="$N(0,1)$")
    ax.set_xlabel("単位根検定の $t$ 統計量")
    ax.set_title("共和分なし（独立な RW）のときの残差の単位根検定統計量の分布")
    ax.legend(fontsize=9)
    fig.tight_layout()
    save(fig, "ts6-3-eg-dist.svg")
    return q_eg, q_df


# ---------------------------------------------------------------- 実験: 共和分ベクトルの超一致性
def exp_superconsistency():
    rng = np.random.default_rng(13)
    R = 3000
    print("[実験 超一致性] γ=0.8 の推定量の標準偏差（共和分 vs 定常回帰）")
    for T in [50, 100, 200, 400, 800]:
        g_co, g_st = [], []
        for _ in range(R):
            y2 = np.cumsum(rng.standard_normal(T))
            u1 = ar1(0.6, T, rng, sigma=0.8)
            b, *_ = ols(0.8 * y2 + u1, np.column_stack([np.ones(T), y2]))
            g_co.append(b[1])
            x = ar1(0.6, T, rng)
            b, *_ = ols(0.8 * x + u1, np.column_stack([np.ones(T), x]))
            g_st.append(b[1])
        print(f"  T={T}: 共和分 sd={np.std(g_co):.4f} (平均 {np.mean(g_co):.4f}), 定常 sd={np.std(g_st):.4f}")


# ---------------------------------------------------------------- 実験: Johansen（例6.7 型の3変量システム）
def johansen_trace(Y, k, restricted_const=False):
    """Johansen のトレース統計量（自作）.

    restricted_const=False: VECM に定数項（データに線形トレンド）
    restricted_const=True : 定数項は共和分関係の中だけ（データにトレンドなし）
    """
    dY = np.diff(Y, axis=0)
    T = dY.shape[0] - k
    n = Y.shape[1]
    lags = [dY[k - j - 1 : -j - 1] for j in range(k)]
    if restricted_const:
        Z = np.column_stack(lags)
        Yl = np.column_stack([Y[k:-1], np.ones(T)])
    else:
        Z = np.column_stack([np.ones(T)] + lags)
        Yl = Y[k:-1]
    U = dY[k:] - Z @ np.linalg.lstsq(Z, dY[k:], rcond=None)[0]
    V = Yl - Z @ np.linalg.lstsq(Z, Yl, rcond=None)[0]
    Svv, Suu, Suv = V.T @ V / T, U.T @ U / T, U.T @ V / T
    M = np.linalg.solve(Svv, Suv.T @ np.linalg.solve(Suu, Suv))
    lam = np.sort(np.real(np.linalg.eigvals(M)))[::-1][:n]
    return np.array([-T * np.log(1 - lam[h:]).sum() for h in range(n)]), lam


# 5%棄却点（MacKinnon–Haug–Michelis 1999）: n-h = 3, 2, 1
CV_CONST = np.array([29.80, 15.49, 3.84])  # VECM に定数項
CV_RCONST = np.array([35.19, 20.26, 9.16])  # 定数項は共和分関係の中だけ


def simulate_rates(T, rng):
    pi = np.cumsum(0.25 * rng.standard_normal(T)) + 2  # インフレ率 (I(1)，ドリフトなし)
    i = 1.5 + pi + ar1(0.8, T, rng, sigma=0.25)  # フィッシャー効果
    r = 1.0 + i + ar1(0.7, T, rng, sigma=0.15)  # リスクプレミアム
    return np.column_stack([r, i, pi])


def exp_johansen():
    rng = np.random.default_rng(67)
    Y = simulate_rates(400, rng)
    t1, lam1 = johansen_trace(Y, 2, restricted_const=False)
    t2, lam2 = johansen_trace(Y, 2, restricted_const=True)
    res = coint_johansen(Y, det_order=0, k_ar_diff=2)
    print("[実験 Johansen] r, i, π（真の共和分ランク 2，トレンドなし），T=400, k_ar_diff=2")
    print("  statsmodels trace (det_order=0):", np.round(res.lr1, 2), " 自作:", np.round(t1, 2))
    print("  定数項制約付き trace:", np.round(t2, 2), " 5%点:", CV_RCONST)
    m = VECM(Y, k_ar_diff=2, coint_rank=2, deterministic="ci").fit()
    print("  VECM(ci) β:\n", np.round(m.beta, 3), "\n  α:\n", np.round(m.alpha, 3))
    print("  定数（共和分関係内）:", np.round(m.const_coint.ravel(), 3))
    R = 500
    c1 = np.zeros(3)
    c2 = np.zeros(3)
    for _ in range(R):
        Y = simulate_rates(400, rng)
        c1 += johansen_trace(Y, 2, False)[0] > CV_CONST
        c2 += johansen_trace(Y, 2, True)[0] > CV_RCONST
    print(f"  棄却率 (R={R}) H0: rank<=0,1,2 — VECM に定数: {np.round(c1 / R, 3)}, 定数を共和分関係内に制約: {np.round(c2 / R, 3)}")


# ---------------------------------------------------------------- 実験: PPP（問題6.5 の代用）
def johansen_restricted_lr(Y, beta0, k):
    """定数項付き VECM(k) でランク1・β=beta0 の制約の LR 検定（自由度 n-1）."""
    dY = np.diff(Y, axis=0)
    T = dY.shape[0] - k
    Z = np.column_stack([np.ones(T)] + [dY[k - j - 1 : -j - 1] for j in range(k)])
    U = dY[k:] - Z @ np.linalg.lstsq(Z, dY[k:], rcond=None)[0]
    V = Y[k:-1] - Z @ np.linalg.lstsq(Z, Y[k:-1], rcond=None)[0]
    Svv, Suu, Suv = V.T @ V / T, U.T @ U / T, U.T @ V / T
    M = np.linalg.solve(Svv, Suv.T @ np.linalg.solve(Suu, Suv))
    lam = np.sort(np.real(np.linalg.eigvals(M)))[::-1]
    b = np.asarray(beta0, float)
    lam_r = (b @ Suv.T @ np.linalg.solve(Suu, Suv @ b)) / (b @ Svv @ b)
    lr = T * (np.log(1 - lam_r) - np.log(1 - lam[0]))
    return lam, lam_r, lr, stats.chi2.sf(lr, Y.shape[1] - 1)


def simulate_ppp(T, phi, rng):
    lcpius = np.cumsum(0.003 + 0.003 * rng.standard_normal(T)) + 4.0
    lcpijp = np.cumsum(0.002 + 0.004 * rng.standard_normal(T)) + 4.2
    q = np.empty(T)
    prev = 0.0
    for t in range(T):
        prev = phi * prev + 0.03 * rng.standard_normal()
        q[t] = prev
    q += -4.8
    lexjp = lcpijp - lcpius - q
    return lcpijp, lcpius, lexjp


def exp_ppp():
    rng = np.random.default_rng(65)
    T, k, R = 396, 6, 400  # 1974/1〜2006/12 の月次，VECM のラグ 6
    print(f"[実験 PPP] T={T}, k={k}, R={R}（棄却率，名目5%）")
    for label, phi in [("（参考）q~AR(1) φ=0.5", 0.5), ("PPP 成立 q~AR(1) φ=0.95", 0.95), ("PPP 成立 q~AR(1) φ=0.98", 0.98), ("PPP 不成立 q~RW", 1.0)]:
        r_adf = r_tr = r_lr = 0
        for _ in range(R):
            lj, lu, le = simulate_ppp(T, phi, rng)
            q = lj - lu - le
            r_adf += adfuller(q, regression="c", autolag="AIC")[1] < 0.05
            Y = np.column_stack([lj, lu, le])
            tr, _ = johansen_trace(Y, k, restricted_const=False)
            r_tr += tr[0] > CV_CONST[0]
            r_lr += johansen_restricted_lr(Y, [1, -1, -1], k)[3] < 0.05
        print(f"  {label}: ADF(lrexjp)棄却 {r_adf / R:.3f}, Johansen r=0 棄却 {r_tr / R:.3f}, β=(1,-1,-1) の LR 棄却 {r_lr / R:.3f}")


if __name__ == "__main__":
    fig_spurious()
    exp_problem64()
    fig_cointegrated()
    fig_eg_dist()
    exp_superconsistency()
    exp_johansen()
    exp_ppp()
    print("saved to", OUT)
