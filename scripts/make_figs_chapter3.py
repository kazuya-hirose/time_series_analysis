"""第3章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter3.py
出力: assets/ts3-*.svg と，スライドの表に載せる数値（標準出力）
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import ArmaProcess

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


def psi_weights(ar=(), ma=(), n=50):
    """MA(∞) 表現 y_t = mu + sum psi_j e_{t-j} の係数 psi_0, ..., psi_{n-1}."""
    return ArmaProcess(np.r_[1, -np.asarray(ar)], np.r_[1, np.asarray(ma)]).arma2ma(n)


def ar_forecast(c, phi, hist, H):
    """AR(p) の逐次予測. hist は古い順の観測値（直近 p 個以上）."""
    p = len(phi)
    path = list(hist)
    for _ in range(H):
        path.append(c + sum(phi[i] * path[-1 - i] for i in range(p)))
    return np.array(path[len(hist):])


# ---------------------------------------------------------------- 図1: AR(1) の予測と平均回帰
def fig_ar1_forecast():
    rng = np.random.default_rng(31)
    mu, sig, H, T0 = 100.0, 3.0, 25, 40
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
    for ax, phi in zip(axes, [0.9, 0.5]):
        c = mu * (1 - phi)
        y = np.empty(T0)
        y[0] = mu
        for t in range(1, T0):
            y[t] = c + phi * y[t - 1] + sig * rng.standard_normal()
        y[-1] = 110.0  # 現時点の観測値を 110 にそろえる
        h = np.arange(1, H + 1)
        f = mu + phi**h * (y[-1] - mu)
        mse = sig**2 * (1 - phi ** (2 * h)) / (1 - phi**2)
        tt = np.arange(T0)
        ax.plot(tt, y, color=BLUE, lw=1.2, label="観測値")
        ax.plot(T0 - 1 + h, f, color=RED, lw=2, marker="o", ms=3, label="最適予測 (3.7)")
        ax.fill_between(T0 - 1 + h, f - 1.96 * np.sqrt(mse), f + 1.96 * np.sqrt(mse), color=RED, alpha=0.15, label="95%区間予測")
        ax.axhline(mu, color=GRAY, ls="--", lw=1, label=r"期待値 $\mu=100$")
        g0 = sig / np.sqrt(1 - phi**2)
        ax.axhline(mu + 1.96 * g0, color=GRAY, ls=":", lw=1)
        ax.axhline(mu - 1.96 * g0, color=GRAY, ls=":", lw=1)
        ax.axvline(T0 - 1, color="k", lw=0.8)
        ax.set_title(rf"$\phi_1={phi}$（$\sigma=3$，$y_t=110$）")
        ax.set_xlabel("時点（縦線が現時点 $t$）")
    axes[0].legend(loc="lower left", fontsize=9)
    fig.suptitle("AR(1) 過程の予測：予測は期待値へ戻り（平均回帰），区間は過程の分散 $\\pm1.96\\sqrt{\\gamma_0}$（点線）へ広がる", y=1.02)
    fig.tight_layout()
    save(fig, "ts3-1-ar1-forecast.svg")


# ---------------------------------------------------------------- 図2: AR と MA の予測 MSE の比較
def fig_mse_compare():
    H = 10
    h = np.arange(1, H + 1)
    cases = [
        ("AR(1)：$\\phi_1=0.9$", dict(ar=(0.9,)), BLUE, "o"),
        ("AR(1)：$\\phi_1=0.5$", dict(ar=(0.5,)), GREEN, "s"),
        ("MA(2)：$\\theta=(0.3,0.4)$", dict(ma=(0.3, 0.4)), RED, "^"),
        ("MA(2)：$\\theta=(0.8,0.6)$", dict(ma=(0.8, 0.6)), ORANGE, "D"),
    ]
    fig, ax = plt.subplots(figsize=(10, 4.0))
    for name, kw, col, mk in cases:
        psi = psi_weights(n=400, **kw)
        mse = np.cumsum(psi**2)[:H]
        g0 = np.sum(psi**2)
        ax.plot(h, mse / g0, color=col, marker=mk, lw=2, label=name)
    ax.axhline(1, color=GRAY, ls="--", lw=1)
    ax.set_xticks(h)
    ax.set_xlabel("予測期間 $h$")
    ax.set_ylabel(r"$\mathrm{MSE}(\hat y_{t+h|t})/\gamma_0$")
    ax.set_ylim(0, 1.08)
    ax.legend(loc="lower right")
    ax.set_title("予測 MSE（過程の分散 $\\gamma_0$ で基準化）：AR は徐々に，MA($q$) は $q+1$ 期先でちょうど $\\gamma_0$ に到達")
    fig.tight_layout()
    save(fig, "ts3-2-mse-compare.svg")


# ---------------------------------------------------------------- 実験1: 例3.1 の区間予測（厳密 vs シミュレーション）
def exp_interval_sim():
    c, phi, sig = 2.0, (1.1, -0.3), 3.0
    hist = [11.6, 9.5, 16.5, 19.0]
    H, N = 10, 10000
    rng = np.random.default_rng(1)
    f = ar_forecast(c, phi, hist, H)
    psi = psi_weights(ar=phi, n=H)
    mse_exact = sig**2 * np.cumsum(psi**2)
    sims = np.empty((N, H))
    for k in range(N):
        path = list(hist)
        e = sig * rng.standard_normal(H)
        for j in range(H):
            path.append(c + phi[0] * path[-1] + phi[1] * path[-2] + e[j])
        sims[k] = path[len(hist):]
    mse_sim = np.mean((sims - f) ** 2, axis=0)

    print("[実験1] 例3.1 の h 期先予測と MSE")
    for j in [0, 1, 2, 4, 9]:
        print(f"  h={j + 1:2d}: f={f[j]:6.2f}  MSE(exact)={mse_exact[j]:6.2f}  MSE(sim)={mse_sim[j]:6.2f}  "
              f"95%: ({f[j] - 1.96 * np.sqrt(mse_exact[j]):.2f}, {f[j] + 1.96 * np.sqrt(mse_exact[j]):.2f})")
    mu = c / (1 - sum(phi))
    print(f"  mu={mu:.2f}, gamma0 = {sig**2 * np.sum(psi_weights(ar=phi, n=500) ** 2):.2f}")

    fig, ax = plt.subplots(figsize=(11, 4.0))
    h = np.arange(1, H + 1)
    ax.plot(np.arange(-3, 1), hist, color=BLUE, marker="o", lw=2, label="観測値 $y_{t-3},\\dots,y_t$")
    ax.plot(h, f, color=RED, marker="o", lw=2, label="点予測（逐次予測）")
    ax.fill_between(h, f - 1.96 * np.sqrt(mse_exact), f + 1.96 * np.sqrt(mse_exact), color=RED, alpha=0.15, label="95%区間（厳密な MSE）")
    lo, hi = np.percentile(sims, [2.5, 97.5], axis=0)
    ax.plot(h, f - 1.96 * np.sqrt(mse_sim), color=GREEN, ls="--", lw=1.5, label="95%区間（シミュレーション MSE）")
    ax.plot(h, f + 1.96 * np.sqrt(mse_sim), color=GREEN, ls="--", lw=1.5)
    for k in range(30):
        ax.plot(np.r_[0, h], np.r_[hist[-1], sims[k]], color=GRAY, lw=0.5, alpha=0.4)
    ax.axhline(mu, color=GRAY, ls=":", lw=1)
    ax.text(H + 0.1, mu, r"$\mu=10$", va="center", fontsize=10)
    ax.set_xticks(np.arange(-3, H + 1))
    ax.set_xlabel("$h$（0 が現時点 $t$）")
    ax.legend(loc="upper right", fontsize=9, ncol=2)
    ax.set_title("例3.1 の AR(2) 過程：10期先までの予測（灰色は疑似標本 30 本）")
    fig.tight_layout()
    save(fig, "ts3-3-ex31-fan.svg")


# ---------------------------------------------------------------- 実験2: MA 過程で撹乱項の初期値を 0 とする影響
def exp_init_eps():
    rng = np.random.default_rng(5)
    T = 40
    fig, ax = plt.subplots(figsize=(10, 3.8))
    print("[実験2] epsilon の初期値を 0 とした近似誤差 |eps_hat_t - eps_t|")
    for th, col in [(0.5, BLUE), (0.9, ORANGE)]:
        e = rng.standard_normal(T + 1)
        y = e[1:] + th * e[:-1]  # MA(1), mu=0, e_0 は実際には 0 でない
        eh = np.empty(T)
        prev = 0.0
        for t in range(T):
            eh[t] = y[t] - th * prev
            prev = eh[t]
        err = np.abs(eh - e[1:])
        ax.semilogy(np.arange(1, T + 1), err, color=col, marker="o", ms=3, lw=1.5, label=rf"$\theta_1={th}$：$|\hat\varepsilon_t-\varepsilon_t|=|\theta_1|^t|\varepsilon_0|$")
        print(f"  theta={th}: t=1 {err[0]:.3f}, t=10 {err[9]:.2e}, t=40 {err[-1]:.2e}")
    ax.set_xlabel("$t$")
    ax.set_ylabel("近似誤差（対数目盛）")
    ax.legend()
    ax.set_title("MA(1) 過程で $\\varepsilon_0=0$ とおいて逐次計算した $\\hat\\varepsilon_t$ の誤差は指数的に消える")
    fig.tight_layout()
    save(fig, "ts3-4-init-eps.svg")


# ---------------------------------------------------------------- 実験3: パラメータを推定したときの区間予測の被覆率
def exp_coverage():
    rng = np.random.default_rng(2024)
    R, phi, sig = 1000, 0.8, 1.0
    print("[実験3] AR(1)（phi=0.8）を推定して作った 95% 区間予測の被覆率（1000回）")
    rows = []
    for T in [30, 100, 400]:
        hit = {1: 0, 5: 0}
        hit_true = {1: 0, 5: 0}
        for _ in range(R):
            n = T + 5 + 100
            e = sig * rng.standard_normal(n)
            y = np.empty(n)
            y[0] = e[0] / np.sqrt(1 - phi**2)
            for t in range(1, n):
                y[t] = phi * y[t - 1] + e[t]
            y = y[100:]
            ys, fut = y[:T], y[T:]
            # 条件付き最尤法 = OLS
            X = np.c_[np.ones(T - 1), ys[:-1]]
            b, *_ = np.linalg.lstsq(X, ys[1:], rcond=None)
            res = ys[1:] - X @ b
            s2 = res @ res / (T - 1)
            for h in hit:
                f = b[0] * np.sum(b[1] ** np.arange(h)) + b[1] ** h * ys[-1]
                m = s2 * (1 - b[1] ** (2 * h)) / (1 - b[1] ** 2)
                hit[h] += abs(fut[h - 1] - f) <= 1.96 * np.sqrt(m)
                ft = phi**h * ys[-1]
                mt = sig**2 * (1 - phi ** (2 * h)) / (1 - phi**2)
                hit_true[h] += abs(fut[h - 1] - ft) <= 1.96 * np.sqrt(mt)
        rows.append((T, hit[1] / R, hit[5] / R, hit_true[1] / R, hit_true[5] / R))
        print(f"  T={T:3d}: 推定 h=1 {hit[1] / R:.3f}, h=5 {hit[5] / R:.3f} | 真値 h=1 {hit_true[1] / R:.3f}, h=5 {hit_true[5] / R:.3f}")
    return rows


# ---------------------------------------------------------------- 実験4: statsmodels での確認（問題3.3〜3.5）
def exp_check_problems():
    print("[実験4] 問題の数値の確認")
    y = np.array([-1.5, -2.2, -2.6, -1.5, 2.9, 2.5, -0.6, -0.6, 1.5, 4.0])
    f = ar_forecast(0.0, (0.5,), y, 2)
    print("  問題3.3:", np.round(f, 3), "MSE:", 4, 4 * 1.25)
    y = np.array([-0.1, 1.8, -1.5, 0.5, 1.6, 2.0, 0.1, -2.2, 0.8, 2.1])
    print("  問題3.4:", np.round(ar_forecast(1.1, (0.3, -0.4), y, 2), 3))
    # MA(2): statsmodels の ARIMA に固定パラメータを与えると，状態空間（カルマンフィルター）で厳密な予測を計算できる
    y = np.array([0.5, 1.1, 1.9, 0.7, 1.6, -0.3, 0.1, -0.4, 0.8, -0.1])
    m = ARIMA(y, order=(0, 0, 2), trend="c")
    r = m.filter([0.1, 0.3, 0.4, 1.0])
    print("  問題3.5（カルマンフィルターによる厳密な予測）:", np.round(r.forecast(3), 4))


if __name__ == "__main__":
    fig_ar1_forecast()
    fig_mse_compare()
    exp_interval_sim()
    exp_init_eps()
    exp_coverage()
    exp_check_problems()
    print("saved to", OUT)
