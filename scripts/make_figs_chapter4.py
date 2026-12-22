"""第4章スライド用の図と付録の実験結果を生成するスクリプト.

使い方:
    python3 scripts/make_figs_chapter4.py
出力: assets/ts4-*.svg と，スライドの表に載せる数値（標準出力）

教科書のデータ (msci_day.xls) は配布元が閉鎖されているため,
国際株式市場の分析はシミュレーションデータで代用している.
"""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.api import VAR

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


def irf_var1(Phi, B, K):
    """VAR(1) のインパルス応答 Psi_k B (k=0..K). B の第 j 列が j 番目のショックの同時点の効果."""
    out = [B]
    for _ in range(K):
        out.append(Phi @ out[-1])
    return np.array(out)  # (K+1, n, n)


def fevd_var1(Phi, P, H):
    """VAR(1)，コレスキー因子 P の下での分散分解 (h=1..H). 戻り値 (H, n, n): [h, i, j] = RVC_ij(h)."""
    th = irf_var1(Phi, P, H - 1) ** 2
    cum = np.cumsum(th, axis=0)
    return cum / cum.sum(axis=2, keepdims=True)


# 本文の例 (4.6)(4.7)
PHI = np.array([[0.6, 0.3], [0.1, 0.8]])
SIG = np.array([[4.0, 1.2], [1.2, 1.0]])


# ---------------------------------------------------------------- 図1: 非直交化 vs 直交化インパルス応答
def fig_irf_example():
    K = 12
    P = np.linalg.cholesky(SIG)
    A = P / np.diag(P)
    non = irf_var1(PHI, np.eye(2), K)
    orth = irf_var1(PHI, A, K)
    k = np.arange(K + 1)
    fig, axes = plt.subplots(2, 2, figsize=(12, 5.2), sharex=True)
    names = ["$y_1$", "$y_2$"]
    for i in range(2):
        for j in range(2):
            ax = axes[i, j]
            ax.plot(k, non[:, i, j], color=GRAY, marker="o", ms=3, lw=1.5, ls="--", label=r"非直交化（$\varepsilon_j$ に1単位）")
            ax.plot(k, orth[:, i, j], color=RED, marker="o", ms=3, lw=2, label=r"直交化（$u_j$ に1単位）")
            ax.axhline(0, color="k", lw=0.8)
            ax.set_title(f"{names[j]} のショックに対する {names[i]} の反応")
    axes[0, 0].legend(fontsize=9)
    for ax in axes[1]:
        ax.set_xlabel("$k$（期後）")
    fig.suptitle("2変量 VAR(1) (4.6)(4.7) のインパルス応答：$y_2$ のショック（右列）では両者が一致", y=1.01)
    fig.tight_layout()
    save(fig, "ts4-1-irf-example.svg")
    print("[図1] (4.6)(4.7) の IRF")
    for kk in range(3):
        print(f"  k={kk}: 非直交 (11,21)=({non[kk, 0, 0]:.3f},{non[kk, 1, 0]:.3f})  直交 (11,21)=({orth[kk, 0, 0]:.3f},{orth[kk, 1, 0]:.3f})")


# ---------------------------------------------------------------- 図2: 分散分解
def fig_fevd_example():
    H = 20
    P = np.linalg.cholesky(SIG)
    fe = fevd_var1(PHI, P, H)
    h = np.arange(1, H + 1)
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
    for i, ax in enumerate(axes):
        ax.stackplot(h, fe[:, i, 0], fe[:, i, 1], colors=[BLUE, ORANGE], alpha=0.75, labels=["$y_1$ の直交化撹乱項", "$y_2$ の直交化撹乱項"])
        ax.set_title(f"$y_{i + 1}$ の予測 MSE の分散分解")
        ax.set_xlabel("予測期間 $k$")
        ax.set_ylim(0, 1)
        ax.set_xlim(1, H)
    axes[0].set_ylabel("相対的分散寄与率")
    axes[1].legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    save(fig, "ts4-2-fevd-example.svg")
    print("[図2] 分散分解 RVC_21(k):", np.round(fe[[0, 1, 4, 19], 1, 0], 3))


# ---------------------------------------------------------------- 図3: 変数の順序とインパルス応答（問題4.4）
def fig_ordering():
    Phi = np.array([[0.5, 0.4], [0.6, 0.3]])
    S = np.array([[4.0, 1.2], [1.2, 1.0]])
    K = 8
    k = np.arange(K + 1)
    P1 = np.linalg.cholesky(S)
    r1 = irf_var1(Phi, P1, K)  # 順序 (y1, y2)
    Pm = np.array([[0, 1], [1, 0]])
    P2 = np.linalg.cholesky(Pm @ S @ Pm)
    r2 = irf_var1(Pm @ Phi @ Pm, P2, K)  # 順序 (y2, y1)
    r2 = np.einsum("ab,kbc,cd->kad", Pm, r2, Pm)  # (y1, y2) の並びに戻す
    fig, axes = plt.subplots(2, 2, figsize=(12, 5.0), sharex=True)
    names = ["$y_1$", "$y_2$"]
    for i in range(2):
        for j in range(2):
            ax = axes[i, j]
            ax.plot(k, r1[:, i, j], color=BLUE, marker="o", ms=3, lw=2, label="順序 $(y_1, y_2)$")
            ax.plot(k, r2[:, i, j], color=ORANGE, marker="s", ms=3, lw=2, ls="--", label="順序 $(y_2, y_1)$")
            ax.axhline(0, color="k", lw=0.8)
            ax.set_title(f"{names[j]} の1標準偏差ショック → {names[i]}")
    axes[0, 0].legend(fontsize=9)
    for ax in axes[1]:
        ax.set_xlabel("$k$")
    fig.suptitle("問題4.4 のモデル：変数の順序を入れ替えるとインパルス応答が大きく変わる", y=1.01)
    fig.tight_layout()
    save(fig, "ts4-3-ordering.svg")


# ---------------------------------------------------------------- 実験1: 国際株式市場を模したシミュレーション
def simulate_markets(T=1400, seed=4):
    """順序 (JP, UK, US)．アメリカが最も外生的で，日本は前日の英米の影響を受ける構造."""
    rng = np.random.default_rng(seed)
    Phi = np.array([[-0.05, 0.40, 0.45], [0.00, -0.08, 0.40], [0.00, 0.00, -0.05]])
    A = np.array([[1.0, 0.0, 0.0], [0.14, 1.0, 0.0], [0.07, 0.42, 1.0]])
    sd = np.array([1.1, 0.95, 0.75])
    n = 3
    y = np.zeros((T + 200, n))
    for t in range(1, T + 200):
        u = sd * rng.standard_normal(n)
        y[t] = Phi @ y[t - 1] + A @ u
    return y[200:], Phi, A, sd


def exp_markets():
    y, Phi, A, sd = simulate_markets()
    names = ["JP", "UK", "US"]
    model = VAR(y)
    sel = model.select_order(10)
    p = sel.aic
    res = model.fit(maxlags=10, ic="aic")
    print(f"[実験1] T={len(y)}，AIC が選んだ次数 p={p}（res.k_ar={res.k_ar}）")
    print("  グレンジャー因果性検定（Wald, 統計量 = rF, 自由度 r = p）")
    rows = []
    for caused, causing in [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]:
        t = res.test_causality(caused, [causing], kind="wald")
        rows.append((names[causing], names[caused], t.test_statistic, t.pvalue))
        print(f"    {names[causing]} -> {names[caused]}: stat={t.test_statistic:7.2f}, P={t.pvalue:.3f}")
    irf = res.irf(10).orth_irfs  # (11, n, n): [k, response, shock]
    fe = res.fevd(10).decomp  # (n, 10, n): [variable, h, shock]
    print("  直交化 IRF（1標準偏差）k=0,1:")
    for kk in range(2):
        print("   k=", kk, np.round(irf[kk], 3).tolist())
    print("  分散分解 h=10 (%):")
    for i in range(3):
        print("   ", names[i], np.round(100 * fe[i, 9], 1))

    fig, axes = plt.subplots(3, 3, figsize=(12.5, 6.6), sharex=True, sharey=True)
    kk = np.arange(11)
    for i in range(3):
        for j in range(3):
            ax = axes[i, j]
            ax.plot(kk, irf[:, i, j], color=BLUE, marker="o", ms=3, lw=1.8)
            ax.axhline(0, color="k", lw=0.8)
            ax.set_title(f"{names[j]} のショック → {names[i]}", fontsize=10)
    for ax in axes[2]:
        ax.set_xlabel("ラグ（日）")
    fig.suptitle("シミュレーションした3市場の日次収益率に VAR を当てはめた直交化インパルス応答（順序 JP, UK, US）", y=1.0)
    fig.tight_layout()
    save(fig, "ts4-4-markets-irf.svg")
    return rows


# ---------------------------------------------------------------- 実験2: グレンジャー因果性と通常の因果性の向き
def exp_granger_vs_causal():
    rng = np.random.default_rng(11)
    T = 500
    a = rng.standard_normal(T + 1)  # a[s]: 時点 s-1 に市場が知る，時点 s の配当に関するニュース
    d = a[1:] + 0.5 * rng.standard_normal(T)  # 配当：d_t = a_t + noise
    pr = np.r_[a[1:][1:], 0.0] + 0.3 * rng.standard_normal(T)  # 株価：p_t = a_{t+1} + noise（翌期の配当を先取り）
    d, pr = d[:-1], pr[:-1]  # 最後の1期（a が存在しない）を除く
    y = np.c_[d, pr]
    res = VAR(y).fit(2)
    t1 = res.test_causality(0, [1], kind="wald")
    t2 = res.test_causality(1, [0], kind="wald")
    print("[実験2] 配当 d と株価 p（真の因果は ニュース→配当，株価はそれを先取り）")
    print(f"  p -> d: stat={t1.test_statistic:.1f}, P={t1.pvalue:.3f}")
    print(f"  d -> p: stat={t2.test_statistic:.2f}, P={t2.pvalue:.3f}")


if __name__ == "__main__":
    fig_irf_example()
    fig_fevd_example()
    fig_ordering()
    exp_markets()
    exp_granger_vs_causal()
    print("saved to", OUT)
