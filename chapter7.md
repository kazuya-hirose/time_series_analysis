---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第7章　GARCHモデル'
style: |
  .katex-display { display: block; text-align: center; }
  .katex-display > .katex { display: block; text-align: center; }
  .katex-display > .katex > .katex-html { display: block; text-align: center; position: relative; }
  /* 数式番号 \tag{} つきの式：番号を独立した列に置き，式本体と重ならないようにする */
  .katex-display > .katex > .katex-html:has(> .tag) { display: flex; align-items: baseline; }
  .katex-display > .katex > .katex-html:has(> .tag)::before { content: ""; flex: 1 1 0; min-width: 0; }
  .katex-display > .katex > .katex-html:has(> .tag) > .base { flex: 0 0 auto; }
  .katex-display > .katex > .katex-html:has(> .tag) > .tag { position: static !important; flex: 1 1 0; min-width: max-content; padding-left: 1em; text-align: right; }
  table { margin-left: auto; margin-right: auto; }
  img { display: block; margin: 0.3em auto; }
  .def, .thm, .prop {
    border: 1px solid #2f5597;
    border-left: 8px solid #2f5597;
    background: #eef2fb;
    border-radius: 6px;
    padding: 0.35em 0.8em;
    margin: 0.4em 0;
  }
  .prob { border: 1px solid #6a3d9a; border-left: 8px solid #6a3d9a; background: #f4eefa; border-radius: 6px; padding: 0.35em 0.8em; margin: 0.4em 0; }
  .thm { border-color: #8a2b2b; border-left-color: #8a2b2b; background: #fbeeee; }
  .prop { border-color: #2e7d32; border-left-color: #2e7d32; background: #eef8ef; }
  blockquote {
    border-left: 6px solid #e67e22;
    background: #fdf3e7;
    padding: 0.3em 0.8em;
    margin: 0.4em 0;
    border-radius: 4px;
  }
  pre { font-size: 20px; line-height: 1.35; }
  section { font-size: 27px; padding-top: 92px; padding-bottom: 46px; background-size: 150% 29px; }
---

## 計量時系列分析 勉強会

### 第7章　GARCHモデル

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第7章：本章のねらいと全体像

- ファイナンスでは標準偏差を**ボラティリティ**と呼ぶ
- 収益率が大きく変動する時期が集中して現れる：**ボラティリティクラスタリング**
- ⇒ 変動の大きさは過去のデータから予測できる。これをモデル化する代表が **GARCH モデル**

構成：
- **7.1** ボラティリティのモデル化の重要性
- **7.2** ARCH・GARCH モデルと拡張（GJR, EGARCH, GARCH-M）
- **7.3** 推定（最尤法と誤差分布）・モデルの選択と診断
- **7.4** 多変量 GARCH（VEC, DVEC, BEKK, CCC）
- **7.5** 相関変動モデル（DCC, コピュラ, DCD）

> これまでと同様に，**章末問題は本文中の関連する箇所で解答**し，追加の実験は**最後の付録**にまとめる。

---

# 7.1 ボラティリティクラスタリング

効率的市場仮説が正しければ，株式収益率は予測できず
$$
y_t=\mu+u_t,\qquad u_t\sim\mathrm{W.N.}(\sigma^2)
\tag{7.1}
$$
とモデル化できる。日英米の MSCI 日次収益率では：

- $u_t$ のコレログラム：英米で1次の弱い負の自己相関がある以外，目立った自己相関なし ⇒ 過去の収益率から次の収益率の**期待値**は予測できず，(7.1) はその点では適切
- $u_t^2=(y_t-\mu)^2$ のコレログラム：どの国でも**比較的高い自己相関が長期にわたって**観察される

効率的市場仮説がいうのは，収益率の値が予測できないことであり，変動の大きさ $u_t^2$ が予測できることとは矛盾しない。(7.1) は分散を一定としているので，この**条件付き分散の変動**を捉えられない。そこで，
$$
h_t:=E[u_t^2\mid u_{t-1},u_{t-2},\dots]
$$
をモデル化する必要がある（同じ現象のシミュレーションは問題7.4 の解答を参照）。

---

# 条件付きボラティリティのモデル化の重要性

ボラティリティが変わっても収益率の期待値は変わらない。しかし，期待値からどれだけ外れうるかが変わるので，次のような場面で重要になる：

1. **区間予測**：ボラティリティは予測の不確実性。変動をモデル化すると，より正確な区間予測が得られる
2. **リスクの指標**：ボラティリティの変動のモデル化は，リスクの変動のモデル化そのもの
3. **ポートフォリオ選択**：同じ期待収益率ならリスクの小さい組み合わせを選ぶので，各資産のボラティリティの予測が必要
4. **バリューアットリスク (VaR)**：保有資産が確率1%で起こしうる最大損失額が 99% VaR。条件付き期待値が同じでも，ボラティリティが大きいほど VaR は大きい
5. **オプション価格**：コールオプション（買う権利）は，値下がりしたら行使しなければよく，値上がりしたときだけ利益になる ⇒ ボラティリティが大きいほど期待収益が高く，価格も高い

---

# ボラティリティ変動モデルの一般形

$$
y_t=\mu_t+u_t=\mu_t+\sqrt{h_t}\,v_t,\qquad v_t\sim\mathrm{iid}\,N(0,1)
\tag{7.2}
$$
$\mu_t$：条件付き期待値のモデル（AR, ARMA など）。$h_t$ と $v_t$ が（条件付き）独立なら
$$
\begin{aligned}
E[(y_t-\mu_t)^2\mid y_{t-1},\dots]&=E[h_t\mid y_{t-1},\dots]\times E[v_t^2\mid y_{t-1},\dots]\\
&=E[h_t\mid y_{t-1},\dots]
\end{aligned}
\tag{7.3}
$$
$h_t$ のモデルは2つのタイプに大別される：

- **GARCH 型**：$h_t$ は情報集合 $\Omega_{t-1}:=\{y_{t-1},y_{t-2},\dots\}$ の**確定的な関数**。このとき $E[(y_t-\mu_t)^2\mid\Omega_{t-1}]=h_t$ で，$h_t$ は条件付き分散そのもの
- **確率的ボラティリティ (SV) モデル**：$h_t$ が $\Omega_{t-1}$ に含まれない確率変数（独自のショック）を含む。$h_t$ を過去のデータから計算できず，推定が難しい

---

# 7.2.1 ARCH モデル

**ARCH($m$) モデル**（Engle, 1982）：(7.2) の $h_t$ を
$$
h_t=\omega+\alpha_1u_{t-1}^2+\alpha_2u_{t-2}^2+\cdots+\alpha_mu_{t-m}^2
\tag{7.4}
$$
とモデル化。$w_t:=u_t^2-h_t=u_t^2-E[u_t^2\mid u_{t-1},\dots]$ とすると
$$
u_t^2=\omega+\alpha_1u_{t-1}^2+\cdots+\alpha_mu_{t-m}^2+w_t
$$
$w_t$ は過去から予測できない誤差なので，ARCH($m$) は **$u_t^2$ を AR($m$) でモデル化**したものと見なせる。

- $h_t$ は $h_1$ から逐次計算。$u^2$ の初期値には $y_t-\mu_t$ の標本分散を使うことが多い
- $h_t$ は分散なので正でなければならない。そのため，制約 $\omega>0,\ \alpha_j\ge0$ を課すのが普通

**【補足】** $w_t$ は $E[w_t\mid\Omega_{t-1}]=0$ を満たすマルチンゲール差分だが，分散 $E[w_t^2]=2E[h_t^2]$ は $u_t$ の4次モーメントに依存する（iid ではない）。AR として扱うには4次モーメントの存在が必要。

---

# ARCH モデルの性質

**定常条件**：$u_t^2$ の AR 特性方程式 $1-\alpha_1z-\cdots-\alpha_mz^m=0$ の解の絶対値がすべて1より大きい。$\alpha_j\ge0$ の下では
$$
\alpha_1+\alpha_2+\cdots+\alpha_m<1
$$
と同値。このとき AR 過程の期待値の公式 (2.10) より
$$
E[u_t^2]=\frac{\omega}{1-\alpha_1-\cdots-\alpha_m}
$$

**4次モーメント**：存在にはさらに条件が必要。ARCH(1) では $\alpha_1^2<1/3$（次スライドで導出）。

> **【補足】$\alpha_j\ge0$ の下での同値性**：$\phi(z)=1-\sum\alpha_jz^j$ は $z\ge0$ で単調減少。$\sum\alpha_j<1$ なら $\lvert z\rvert\le1$ で $\lvert\sum\alpha_jz^j\rvert\le\sum\alpha_j<1$ より根なし。逆に $\sum\alpha_j\ge1$ なら $\phi(1)\le0<\phi(0)$ より $(0,1]$ に実根あり。

---

# 【補足】ARCH(1) の4次モーメントと尖度

$u_t=\sqrt{h_t}v_t$，$h_t=\omega+\alpha u_{t-1}^2$，$\mu_2:=E[u_t^2]=\omega/(1-\alpha)$ とする。$E[v_t^4]=3$ より
$$
E[u_t^4]=3E[h_t^2]=3\left(\omega^2+2\omega\alpha\mu_2+\alpha^2E[u_{t-1}^4]\right)
$$
定常性 $E[u_t^4]=E[u_{t-1}^4]$ を使って解くと
$$
E[u_t^4]=\frac{3\omega^2(1+\alpha)}{(1-\alpha)(1-3\alpha^2)}\quad(3\alpha^2<1),\qquad
\kappa:=\frac{E[u_t^4]}{\mu_2^2}=3\,\frac{1-\alpha^2}{1-3\alpha^2}>3
$$
- $v_t$ が正規分布でも，$u_t$ の**条件なし分布はファットテイル**（尖度 $>3$）
- $3\alpha^2\ge1$（$\alpha\ge0.577$）では4次モーメントが存在しない
- 例：$\alpha=0.3$ で $\kappa=3.74$，$\alpha=0.5$ で $\kappa=9$（シミュレーションは付録の実験1）

---

# ARCH(1) の例：区間予測と1%分位点

$y_t=u_t=\sqrt{h_t}v_t$，$h_t=0.5+0.5u_{t-1}^2$ とすると $E[y_t]=0$，$E[y_t^2]=0.5/(1-0.5)=1$。$y_{t+1}\mid\Omega_t\sim N(0,\ 0.5+0.5y_t^2)$ で，条件付き分散は1期先予測の MSE なので，95%区間予測は $\pm1.96\sqrt{0.5+0.5y_t^2}$，1%分位点は $-2.33\sqrt{0.5+0.5y_t^2}$：

| $y_t$ | $\mathrm{Var}[y_{t+1}\mid\Omega_t]$ | 95%区間予測 | 1%分位点 |
|:-:|:-:|:-:|:-:|
| 情報なし | 1 | $(-1.96,\ 1.96)$ | $-2.33$ |
| $0$ | 0.5 | $(-1.39,\ 1.39)$ | $-1.65$ |
| $\pm1$ | 1 | $(-1.96,\ 1.96)$ | $-2.33$ |
| $\pm2$ | 2.5 | $(-3.10,\ 3.10)$ | $-3.68$ |

今期のショックの規模が次期の平均的な規模に影響 ⇒ $u_t^2$ に正の自己相関。$y_t=\pm1$ は「平均的なショック」。

---

# ARCH(1)：$\alpha_1$ とボラティリティクラスタリング

$h_t=1-\alpha_1+\alpha_1u_{t-1}^2$（$E[u_t^2]=1$ にそろえた (7.5)）から発生させたデータ：

<img src="assets/ts7-1-arch-sim.svg" width="740" />

$\alpha_1$ が大きいほど持続性が強く，クラスタリングが顕著。正負のショックの影響は**対称**。

---

# 7.2.2 GARCH モデル

ボラティリティは長期にわたって正の自己相関をもつ。これを ARCH で表すには多くの過去の $u^2$ が必要になり，パラメータが増えて推定精度が下がる。そこで，過去の情報をまとめてもつ $h_{t-1}$ を式に加える。

**GARCH($r,m$) モデル**（Bollerslev, 1986）：
$$
h_t=\omega+\beta_1h_{t-1}+\cdots+\beta_rh_{t-r}+\alpha_1u_{t-1}^2+\cdots+\alpha_mu_{t-m}^2
\tag{7.6}
$$
- $h_{t-1}$ はそれ以前のすべてのショックの影響を含むので，**前期の条件付き分散**を加えるだけで，少ないパラメータで長期の自己相関を記述できる
- $h$ と $u^2$ の両方の初期値が必要（$y_t-\mu_t$ の標本分散を使うことが多い）
- $h_t>0$ のため $\omega>0,\ \alpha_j\ge0,\ \beta_j\ge0$ を仮定することが多い

---

# GARCH と ARMA の関係

ARCH が $u_t^2$ の AR だったように，GARCH も $u_t^2$ の式に直すと性質が分かりやすい。$w_t=u_t^2-h_t$ を使い，(7.6) に $h_{t-j}=u_{t-j}^2-w_{t-j}$ を代入すると，$p:=\max\{r,m\}$ として
$$
\begin{aligned}
u_t^2=\omega&+(\alpha_1+\beta_1)u_{t-1}^2+\cdots+(\alpha_p+\beta_p)u_{t-p}^2\\
&+w_t-\beta_1w_{t-1}-\cdots-\beta_rw_{t-r}
\end{aligned}
\tag{7.7}
$$
（$j>m$ では $\alpha_j=0$，$j>r$ では $\beta_j=0$ とおく）

- 正しい関係は $u_t^2\sim$ **ARMA($p,r$)**。ARMA($m,r$) では**ない**ことに注意
- AR 係数は $\alpha_j+\beta_j$，MA 係数は $-\beta_j$

実証研究ではほとんどの場合 **GARCH(1,1)**：
$$
h_t=\omega+\beta h_{t-1}+\alpha u_{t-1}^2
\tag{7.8}
$$
パラメータが少なくてもクラスタリングをよく捉え，$u_t^2$ の予測精度の比較でも最良になることが多い（Hansen and Lunde, 2005）。

---

# GARCH(1,1) の性質

(7.7) より AR 係数は $\alpha+\beta$ ⇒ **定常条件 $\alpha+\beta<1$**。$\alpha+\beta$ が1に近いほど，一度高くなった分散が元に戻るまでに時間がかかる（持続性が大きい）。
$$
E[u_t^2]=\sigma^2=\frac{\omega}{1-\alpha-\beta}
$$
- $\alpha+\beta=1$：条件付き分散が恒久的な持続性をもつ **IGARCH モデル**（Engle and Bollerslev, 1986）

---

# 【補足】GARCH(1,1) の ARCH($\infty$) 表現と多期先予測

(7.8) の $h_{t-1}$ に1期前の式を代入し，これを繰り返すと
$$
h_t=\frac{\omega}{1-\beta}+\alpha\sum_{j=1}^\infty\beta^{j-1}u_{t-j}^2
$$
で，過去のショックの影響が幾何的に減衰する。また $E[u_{t+k}^2\mid\Omega_t]=\omega+(\alpha+\beta)E[u_{t+k-1}^2\mid\Omega_t]$ より
$$
E[h_{t+k}\mid\Omega_t]=\sigma^2+(\alpha+\beta)^{k-1}(h_{t+1}-\sigma^2)
$$
⇒ 予測は速度 $\alpha+\beta$ で条件なし分散 $\sigma^2$ に戻る（IGARCH では戻らない）。

---

# 【補足】GARCH(1,1) の4次モーメント

ARCH(1) と同様に $E[u_t^4]=3E[h_t^2]$ を使う。$h_t=\omega+(\beta+\alpha v_{t-1}^2)h_{t-1}$ と書けるので
$$
E[h_t^2]=\omega^2+2\omega(\alpha+\beta)\sigma^2+\left(\beta^2+2\alpha\beta+3\alpha^2\right)E[h_{t-1}^2]
$$
よって4次モーメントが存在する条件と尖度は
$$
(\alpha+\beta)^2+2\alpha^2<1,\qquad
\kappa=3\,\frac{1-(\alpha+\beta)^2}{1-(\alpha+\beta)^2-2\alpha^2}
$$
- $\beta=0$ とすれば ARCH(1) の結果に一致
- 次スライドの (7.9)（$\alpha=0.3,\beta=0.6$）では $(\alpha+\beta)^2+2\alpha^2=0.99$ で $\kappa=3\times0.19/0.01=57$：正規誤差でも非常に厚い裾
- 実データの推定値（$\alpha\approx0.05\text{–}0.1$，$\alpha+\beta\approx0.98\text{–}0.99$）でも尖度は大きい

---

# GARCH 効果の確認

$$
h_t=0.1+0.6h_{t-1}+0.3u_{t-1}^2,\qquad E[u_t^2]=\frac{0.1}{1-0.3-0.6}=1
\tag{7.9}
$$
平均的な $h_t$ は1。様々な $h_{t-1},u_{t-1}$ に対する $h_t$（表7.1）：

| $h_{t-1}\backslash u_{t-1}$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
|:-:|:-:|:-:|:-:|:-:|:-:|
| 0.5 | 1.6 | 0.7 | 0.4 | 0.7 | 1.6 |
| 1 | 1.9 | 1.0 | 0.7 | 1.0 | 1.9 |
| 2 | 2.5 | 1.6 | 1.3 | 1.6 | 2.5 |

- ARCH と同様，$u_{t-1}^2$ が大きいほど $h_t$ は大きい
- $h_t$ は $h_{t-1}$ にも依存：前期のショックが小さくても，前期の条件付き分散が大きければ今期のボラティリティはそこまで小さくならない
- 正のショックと負のショックは分散に**同一の影響**

---

# レバレッジ効果と GJR モデル

多くの株式市場では**負のショックのほうが大きな影響**をもつ：**レバレッジ効果**

- 株価が下がると，企業の自己資本に対する負債の比率（レバレッジ）が上がり，株式がより危険な資産になるため。投資家が損失に敏感に反応するという心理的な要因も考えられる

**GJR モデル**（Glosten, Jagannathan and Runkle, 1993）：
$$
h_t=\omega+\beta h_{t-1}+\alpha u_{t-1}^2+\gamma u_{t-1}^2\cdot I_{t-1}
\tag{7.10}
$$
$I_{t-1}$：$u_{t-1}<0$ なら1，$u_{t-1}\ge0$ なら0。

- 正のショックの影響は $\alpha$，負のショックの影響は $\alpha+\gamma$ ⇒ $\gamma>0$ で負のショックの影響が大きい
- $h_t>0$ の十分条件：$\omega>0,\ \alpha\ge0,\ \beta\ge0,\ \alpha+\gamma\ge0$

**【補足】** $v_t$ が対称分布なら $E[I_{t-1}u_{t-1}^2\mid\Omega_{t-2}]=h_{t-1}/2$ なので，定常条件は $\alpha+\beta+\gamma/2<1$，$E[u_t^2]=\omega/(1-\alpha-\beta-\gamma/2)$。

---

# GJR の例と問題7.1

$$
h_t=0.1+0.6h_{t-1}+0.3u_{t-1}^2+0.1u_{t-1}^2\cdot I_{t-1}
\tag{7.11}
$$

<div class="prob">

**問題7.1**：表7.1 と表7.2 の結果を確認せよ。

</div>

**解答**：(7.9) では $h_t=0.1+0.6h_{t-1}+0.3u_{t-1}^2$。$u_{t-1}=\pm1$ なら $+0.3$，$\pm2$ なら $+1.2$。$0.1+0.6h_{t-1}$ は $h_{t-1}=0.5,1,2$ で $0.4,0.7,1.3$ なので表7.1 を得る。(7.11) では $u_{t-1}<0$ のときだけさらに $0.1u_{t-1}^2$（$-1$：$+0.1$，$-2$：$+0.4$）を加える：

| $h_{t-1}\backslash u_{t-1}$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
|:-:|:-:|:-:|:-:|:-:|:-:|
| 0.5 | $1.6+0.4=2.0$ | $0.7+0.1=0.8$ | 0.4 | 0.7 | 1.6 |
| 1 | $1.9+0.4=2.3$ | $1.0+0.1=1.1$ | 0.7 | 1.0 | 1.9 |
| 2 | $2.5+0.4=2.9$ | $1.6+0.1=1.7$ | 1.3 | 1.6 | 2.5 |

正負どちらのショックも分散を増大させるが，負のショックの影響が大きい（表7.2）。$\blacksquare$

---

# 問題7.2：AR(1)-GJR(1,1) の区間予測

<div class="prob">

**問題7.2**：$y_t=0.4+0.5y_{t-1}+\sqrt{h_t}v_t$，$v_t\sim\mathrm{iid}\,N(0,1)$，$h_t=0.6+0.4h_{t-1}+0.3u_{t-1}^2+0.2u_{t-1}^2\cdot I_{t-1}$ とする。$y_{t-1}=1.2,\ h_t=1$ のとき，$y_t=0,\pm1,\pm2,\pm3$ に対する $y_{t+1}$ の 95%区間予測を求めよ。

</div>

**解答**：ショックは $y_t$ ではなく $u_t=y_t-E[y_t\mid\Omega_{t-1}]=y_t-(0.4+0.5\times1.2)=y_t-1$。
$$
\hat y_{t+1\mid t}=0.4+0.5y_t,\qquad h_{t+1}=1.0+0.3u_t^2+0.2u_t^2I(u_t<0)
$$

---

# 問題7.2 の解答（続き）

95%区間予測は $\hat y_{t+1\mid t}\pm1.96\sqrt{h_{t+1}}$：

| $y_t$ | $-3$ | $-2$ | $-1$ | $0$ | $1$ | $2$ | $3$ |
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| $u_t$ | $-4$ | $-3$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
| $h_{t+1}$ | 9.0 | 5.5 | 3.0 | 1.5 | 1.0 | 1.3 | 2.2 |
| 下限 | $-6.98$ | $-5.20$ | $-3.49$ | $-2.00$ | $-1.06$ | $-0.83$ | $-1.01$ |
| 上限 | $4.78$ | $4.00$ | $3.29$ | $2.80$ | $2.86$ | $3.63$ | $4.81$ |

区間の幅は $y_t=1$（$u_t=0$）で最小。$y_t=0$ と $y_t=2$ の非対称はレバレッジ効果による。$\blacksquare$

---

# EGARCH モデル

**EGARCH(1,1) モデル**（Nelson, 1991）：
$$
\log h_t=\omega+\beta\log h_{t-1}+\gamma v_{t-1}+\delta\left(\lvert v_{t-1}\rvert-E[\lvert v_{t-1}\rvert]\right)
\tag{7.12}
$$
- $h_t$ の**対数**をモデル化する。右辺が負になっても $h_t=\exp(\cdot)$ は必ず正なので，パラメータに符号の制約が不要
- ショックとして $u_{t-1}$ ではなく，標準偏差で割って大きさをそろえた $v_{t-1}$ を使い，2乗ではなく**絶対値**の形で入れる
- $\delta>0$：大きなショックが分散を増大させる（GARCH と同じ）
- $\gamma$ がレバレッジ効果のパラメータ。$\gamma<0$ なら負のショックの影響が大きい

**【補足】** $v_{t-1}\sim N(0,1)$ なら $E[\lvert v_{t-1}\rvert]=\sqrt{2/\pi}\approx0.798$。$\log h_t$ に対する $v_{t-1}$ の傾きは
$$
v_{t-1}>0:\ \gamma+\delta,\qquad v_{t-1}<0:\ \gamma-\delta\ \ (\text{影響の大きさは }\delta-\gamma)
$$
定常条件は $\lvert\beta\rvert<1$（$\log h_t$ の AR(1)）。

---

# 【補足】ニュースインパクト曲線

$h_{t-1}$ を固定して $u_{t-1}$ と $h_t$ の関係を描いたもの（Engle and Ng, 1993）：

<img src="assets/ts7-3-news-impact.svg" width="780" />

GARCH は $u_{t-1}=0$ について対称な放物線，GJR は負の側の傾きが急な非対称な放物線，EGARCH は指数関数的で非対称。

---

# GARCH-M モデル

**GARCH-M モデル**（Engle, Lilien and Robins, 1987）：条件付き分散が**条件付き期待値に影響**する。GARCH(1,1)-M は
$$
\begin{cases}
y_t=\mathbf x_t'\boldsymbol\beta+\delta h_t+u_t\\
u_t=\sqrt{h_t}\,v_t\\
h_t=\omega+\beta h_{t-1}+\alpha u_{t-1}^2
\end{cases}
$$
- $\mathbf x_t$：条件付き期待値を説明する変数のベクトル
- 条件付き期待値の $h_t$ は $\sqrt{h_t}$ や $\log h_t$ で置き換えることもある
- $h_t$ に EGARCH を使えば EGARCH-M モデル
- $\delta>0$ なら条件付き分散が高いとき条件付き期待値も高い ⇒ **ハイリスク・ハイリターン**と整合的

---

# 7.3.1 GARCH モデルの推定

$h_t$ は観測できず，OLS をそのまま使えないので，ほとんどの場合（条件付き）最尤法を用いる。尤度は (2.34) のように条件付き密度の積なので，$f_{Y_t\mid\Omega_{t-1}}(y_t\mid\Omega_{t-1};\boldsymbol\theta)$ が分かれば計算できる。

**正規分布**：$v_t\sim\mathrm{iid}\,N(0,1)$ なら $y_t\mid\Omega_{t-1}\sim N(\mu_t,h_t)$ で
$$
f_{Y_t\mid\Omega_{t-1}}(y_t\mid\Omega_{t-1};\boldsymbol\theta)=\frac{1}{\sqrt{2\pi h_t}}\exp\left[\frac{-(y_t-\mu_t)^2}{2h_t}\right]
$$
$h_t$ は $\boldsymbol\theta$ と過去のデータから逐次的に計算できるので，対数尤度 $\sum_t\log f$ を数値的に最大化する。

**【補足】擬似最尤法 (QML)**：$v_t$ が正規でなくても，$\mu_t,h_t$ のモデルが正しければ正規尤度による推定量は一致性と漸近正規性をもつ（Bollerslev and Wooldridge, 1992）。ただし標準誤差は**サンドイッチ型の頑健な標準誤差**を使う必要がある。

---

# ファットテイルな誤差分布

正規誤差でも，分散が変動するので条件なし分布の裾は厚くなる（**ファットテイル**）。しかし実際の収益率の裾はさらに厚いことが多いので，$v_t$ 自体にも裾の厚い $t$ 分布や GED（一般化誤差分布）を使う。

**$t$ 分布**：$t(\nu)$ の分散は $\nu/(\nu-2)$ なので，$\sqrt\nu\,v_t/\sqrt{\nu-2}\sim\mathrm{iid}\,t(\nu)$ と基準化（$y_t$ の条件付き分散が $h_t$ に等しくなる）：
$$
f=\frac{\Gamma[(\nu+1)/2]}{\pi^{1/2}\Gamma(\nu/2)}(\nu-2)^{-1/2}h_t^{-1/2}\left[1+\frac{(y_t-\mu_t)^2}{h_t(\nu-2)}\right]^{-(\nu+1)/2}
$$

**GED**：$v_t\sim\mathrm{GED}(\nu)$ のときの**対数密度**は
$$
\log f=\log\frac{\nu}{\lambda}-(1+\nu^{-1})\log2-\log\Gamma(1/\nu)-\frac12\left\lvert\frac{y_t-\mu_t}{\lambda\sqrt{h_t}}\right\rvert^\nu-\frac12\log h_t
$$
$\lambda:=\{2^{-2/\nu}\Gamma(1/\nu)/\Gamma(3/\nu)\}^{1/2}$。$t(\infty)$ と GED(2) が標準正規分布に一致（GED は $\nu<2$ でファットテイル）。

---

# 7.3.2 GARCH モデルの選択と診断

**選択**：AIC や SIC がよく使われる。

- 情報量規準が正当化されるのは，真のモデルを含むパラメトリックモデルの間（パラメータの追加・削減で表現できる場合）だけ
- GARCH (7.8) に対して ARCH (7.4) や GJR (7.10) の比較は正当化される。EGARCH (7.12) は GARCH にパラメータを加えた形で書けないので，比較が正当化されるかは定かでない
- 慣例として使われることも多いが，予測精度の比較や診断で補足するのがよい

**診断**：真の GARCH モデルでは $v_t$ は iid ⇒ $v_t$ と $v_t^2$ は自己相関をもたない。
標準化残差 $\hat v_t:=\hat u_t/\sqrt{\hat h_t}$ と $\hat v_t^2$ の自己相関を 1.3 節の方法（Ljung–Box 検定）で検定する。

- 推定したモデルの残差は真の $v_t$ より自己相関が小さめに出るので，ARMA の診断と同様に検定の自由度を調整する
- $\hat v_t^2$ に自己相関が残れば，分散の変動を捉えきれていないので，次数を増やすなどして $h_t$ のモデルを修正する

---

# 【補足】そのほかの診断：ARCH-LM 検定と符号バイアス検定

**ARCH-LM 検定**（Engle, 1982）：GARCH を当てはめる前の ARCH 効果の検定。
$$
\hat u_t^2=c_0+c_1\hat u_{t-1}^2+\cdots+c_q\hat u_{t-q}^2+e_t
$$
を回帰し，$TR^2\xrightarrow{L}\chi^2(q)$ で $H_0:c_1=\cdots=c_q=0$ を検定。

**符号バイアス検定**（Engle and Ng, 1993）：非対称性を取り込めているかの検定。$S_{t-1}:=I(\hat v_{t-1}<0)$ として
$$
\hat v_t^2=b_0+b_1S_{t-1}+b_2S_{t-1}\hat v_{t-1}+b_3(1-S_{t-1})\hat v_{t-1}+e_t
$$
の $H_0:b_1=b_2=b_3=0$ を F 検定。

- 対称な GARCH を当てはめた標準化残差でこれが棄却されれば，GJR や EGARCH を検討する
- Ljung–Box 検定は2乗の自己相関しか見ないので，非対称性を見逃しやすい

---

# 問題7.4：単変量 GARCH の実証分析

<div class="prob">

**問題7.4**：問題4.5 のデータで，(1) アメリカの株式収益率 (%) のコレログラムを描き，大きな自己相関があるか答えよ。(2) 2乗系列のコレログラムを描け。(3) $t$ 分布で AR(1)-GARCH(1,1) を推定せよ。(4) $t$ 分布で AR(1)-GJR(1,1) を推定し，レバレッジ効果は有効か答えよ。(5) 残差の診断を行え。(6) $t$ 分布で AR(1)-EGARCH(1,1) を推定し，レバレッジ効果は有効か答えよ。(7) 残差の診断を行え。(8) その他の G7 国で同様の解析を行え。

</div>

**方針**：データは配布元の閉鎖により入手できないため，日次収益率を模した AR(1)-GJR(1,1)-$t$ モデル
$$
y_t=0.04-0.05y_{t-1}+u_t,\quad h_t=0.02+0.90h_{t-1}+0.03u_{t-1}^2+0.12u_{t-1}^2I_{t-1},\quad \nu=7
$$
から $T=3000$ のデータを発生させて，同じ手順を実行する（Python の `arch` パッケージ）。

---

# 問題7.4 (1)(2) の解答

<img src="assets/ts7-2-acf.svg" width="900" />

- (1) $y_t$ の自己相関は小さい（$\hat\rho_1=-0.107$ のみ目立つ）。Ljung–Box の $Q(10)$ は棄却されるが，ほぼ1次の負の自己相関による
- (2) $y_t^2$ には $0.13$〜$0.16$ 程度の正の自己相関が長く続き，$Q(10)$ の P 値は $10^{-130}$ ⇒ **強い ARCH 効果**。日英米の MSCI 日次収益率と同じパターン

---

# 問題7.4 (3)〜(7) の解答

| | GARCH | GJR | EGARCH |
|:--|:-:|:-:|:-:|
| $\alpha$（EGARCH は $\delta$） | 0.096 | 0.033 | 0.166 |
| $\gamma$（$t$ 値） | — | 0.111 (6.0) | $-0.071$ ($-5.9$) |
| $\beta$ | 0.891 | 0.902 | 0.985 |
| $\nu$ | 7.08 | 7.71 | 7.75 |
| 対数尤度 | $-3978.1$ | $-3958.2$ | $-3960.8$ |
| AIC | 7968.1 | **7930.4** | 7935.7 |
| $Q(10)$ の P 値：$\hat v_t$ / $\hat v_t^2$ | 0.060 / 0.681 | 0.065 / 0.818 | 0.075 / 0.918 |
| 符号バイアス検定の P 値 | 0.076 | 0.891 | 0.935 |

（真値：$\alpha=0.03,\gamma=0.12,\beta=0.90,\nu=7$。AR(1) 係数の推定値は $-0.083$〜$-0.089$）

---

# 問題7.4：解釈

- (4) GJR の $\gamma=0.111$ は $t=6.0$ で有意 ⇒ **レバレッジ効果は有効**。推定値は真値に近い
- (6) EGARCH の $\gamma=-0.071$ も $t=-5.9$ で有意に負 ⇒ レバレッジ効果あり
- (5)(7) 3つのモデルとも $\hat v_t$，$\hat v_t^2$ の Ljung–Box 検定は5%で棄却されない
  - 対称な GARCH でも $\hat v_t^2$ の診断は通ってしまう。非対称性は**符号バイアス検定**（P 値 0.076）や GJR の $\gamma$ の $t$ 検定・AIC で判断する
- $t$ 分布の自由度 $\nu\approx7$〜8 ⇒ 正規分布より明らかにファットテイル
- (8) 実データでは，多くの国で $\alpha+\beta\approx0.98$〜$0.99$ の高い持続性と，有意なレバレッジ効果が見られるのが典型的

**実際の手順**：`arch_model(y, mean="AR", lags=1, vol="GARCH", p=1, o=1, q=1, dist="t")`（`o=1` が GJR 項。EGARCH は `vol="EGARCH"`）。コードは付録の実験5。

---

# 7.4 多変量 GARCH モデル

複数の資産を同時に扱うには，各資産の分散だけでなく，資産間の共分散の変動もモデル化する必要がある。$n$ 変量 GARCH モデルは一般に
$$
\mathbf y_t=\boldsymbol\mu_t+\mathbf u_t=\boldsymbol\mu_t+\mathbf H_t^{1/2}\mathbf v_t,\qquad \mathbf v_t\sim\mathrm{iid}\,N(\mathbf 0,\mathbf I_n)
\tag{7.13}
$$
- $\boldsymbol\mu_t$：条件付き期待値のモデル（典型例は VAR）
- $\mathbf H_t$：$n\times n$ 対称行列。$\mathbf v_t$ に分散共分散行列が $\mathbf I_n$ となるよう基準化した多変量 $t$ 分布を使うこともある

$\mathbf H_t$ を $\Omega_{t-1}$ に含まれる変数でモデル化すると
$$
E[(\mathbf y_t-\boldsymbol\mu_t)(\mathbf y_t-\boldsymbol\mu_t)'\mid\Omega_{t-1}]=E[\mathbf u_t\mathbf u_t'\mid\Omega_{t-1}]=\mathbf H_t
$$
⇒ $\mathbf H_t$ は条件付き分散共分散行列。独立な成分は $n(n+1)/2$ 個。

推定や診断は1変量とほぼ同様（Tsay, 2005；Bauwens et al., 2006；Lütkepohl, 2006）。

---

# VEC モデルと DVEC モデル

**VEC(1,1) モデル**（Bollerslev, Engle and Wooldridge, 1988）：
$$
\mathrm{vech}(\mathbf H_t)=\mathbf c+\mathbf B\,\mathrm{vech}(\mathbf H_{t-1})+\mathbf A\,\mathrm{vech}(\mathbf u_{t-1}\mathbf u_{t-1}')
\tag{7.14}
$$
vech は下三角部分を列ごとに並べる作用素：$3\times3$ なら $\mathrm{vech}(\mathbf H):=(h_{11},h_{21},h_{31},h_{22},h_{32},h_{33})'$。
$\mathbf c$ は $n(n+1)/2\times1$，$\mathbf A,\mathbf B$ は $n(n+1)/2\times n(n+1)/2$ ⇒ $n=3$ でも78個。

**DVEC モデル**：$\mathbf A,\mathbf B$ を対角行列に限定し，各成分に1変量 GARCH を当てはめる：
$$
h_{ij,t}=c_{ij}+b_{ij}h_{ij,t-1}+a_{ij}u_{i,t-1}u_{j,t-1},\qquad
\mathbf H_t=\mathbf C+\mathbf B\odot\mathbf H_{t-1}+\mathbf A\odot(\mathbf u_{t-1}\mathbf u_{t-1}')
\tag{7.15}
$$
$\odot$：アダマール積。$\mathbf C$ が正定値，$\mathbf A,\mathbf B$ が半正定値なら $\mathbf H_t$ は正定値。$n=3$ で18個に減るが，ある資産のショックが**他の資産の分散に与える影響は表せなくなる**。

---

# BEKK モデルと CCC モデル

**BEKK(1,1) モデル**（Baba, Engle, Kraft and Kroner, 1990；Engle and Kroner, 1995）：
$$
\mathbf H_t=\mathbf C+\mathbf B\mathbf H_{t-1}\mathbf B'+\mathbf A\mathbf u_{t-1}\mathbf u_{t-1}'\mathbf A'
\tag{7.16}
$$
$\mathbf A,\mathbf B$：$n\times n$，$\mathbf C$：対称。$\mathbf C$ が正定値なら $\mathbf H_t$ も必ず正定値。$\mathbf A,\mathbf B$ を対角にしたものが **DBEKK**（DVEC の特別な場合）。$n=3$ で24個。

**CCC モデル**（Bollerslev, 1990）：**条件付き相関が一定**と仮定。対角成分を1変量 GARCH でモデル化し
$$
\mathbf D_t:=\mathrm{diag}(h_{11,t},\dots,h_{nn,t})^{1/2}
\tag{7.17}
$$
$$
h_{ij,t}=\rho_{ij}\sqrt{h_{ii,t}h_{jj,t}},\qquad \mathbf H_t=\mathbf D_t\mathbf R\mathbf D_t
\tag{7.18}
$$
$n=3$ で12個と少ないパラメータで済む。$\mathbf R$ が正定値なら $\mathbf H_t$ も正定値。

---

# 問題7.3：パラメータの数

<div class="prob">

**問題7.3**：$n$ 変量 VEC (7.14)，DVEC (7.15)，BEKK (7.16)，CCC (7.17)(7.18)，DCC (7.19)〜(7.21) のパラメータの数を $n$ の式で表せ。

</div>

**解答**：$N:=n(n+1)/2$ とおく（すべて (1,1) 次，CCC・DCC の各成分は GARCH(1,1)）。

| モデル | 内訳 | パラメータ数 | $n=3$ | $n=10$ |
|:--|:--|:--|:-:|:-:|
| VEC | $\mathbf c$：$N$，$\mathbf A,\mathbf B$：$N^2$ ずつ | $N+2N^2$ | 78 | 6105 |
| DVEC | 対称な $\mathbf A,\mathbf B,\mathbf C$：$N$ ずつ | $3N=\frac{3n(n+1)}2$ | 18 | 165 |
| BEKK | $\mathbf C$：$N$，$\mathbf A,\mathbf B$：$n^2$ ずつ | $N+2n^2=\frac{5n^2+n}2$ | 24 | 255 |
| CCC | GARCH：$3n$，$\mathbf R$：$\frac{n(n-1)}2$ | $\frac{n^2+5n}2$ | 12 | 65 |
| DCC | CCC の $\mathbf R$ を $\bar{\mathbf Q}$ に，$+a,b$ | $\frac{n^2+5n}2+2$ | 14 | 67 |

DCC の $\bar{\mathbf Q}$ を標本相関行列で置き換える（相関ターゲティング）と，最尤推定は $3n+2$ 個。$\blacksquare$

---

# 問題7.5：多変量 GARCH の推定

<div class="prob">

**問題7.5**：日本，イギリス，アメリカの株式収益率で，条件付き期待値を定数として (1) DVEC，(2) DBEKK，(3) CCC モデルを推定せよ。

</div>

**解答**（データは入手できないため推定の方法を示す）：対数尤度は
$$
\log L=-\frac12\sum_{t=1}^T\left[n\log2\pi+\log\lvert\mathbf H_t\rvert+\mathbf u_t'\mathbf H_t^{-1}\mathbf u_t\right],\qquad \mathbf u_t=\mathbf y_t-\boldsymbol\mu
$$
- (1) DVEC：(7.15) で $\mathbf H_t$ を逐次計算し，$\boldsymbol\mu$ と $\mathbf A,\mathbf B,\mathbf C$ の 21 個を同時に最大化
- (2) DBEKK：(7.16) で $\mathbf A=\mathrm{diag}(a_i),\mathbf B=\mathrm{diag}(b_i)$ とすると $h_{ij,t}=c_{ij}+b_ib_jh_{ij,t-1}+a_ia_ju_{i,t-1}u_{j,t-1}$。$3+6+3+3=15$ 個
- (3) CCC：$\log\lvert\mathbf H_t\rvert=2\log\lvert\mathbf D_t\rvert+\log\lvert\mathbf R\rvert$ より尤度が分解できるので，**2段階推定**が可能
  1. 各国に1変量 GARCH(1,1) を推定し，標準化残差 $\boldsymbol\varepsilon_t:=\mathbf D_t^{-1}\mathbf u_t$ を作る
  2. $\hat{\mathbf R}$ = $\boldsymbol\varepsilon_t$ の標本相関行列

---

# 問題7.5 (3) の数値例

**シミュレーションによる代用**：真の相関行列が $(\rho_{12},\rho_{13},\rho_{23})=(0.5,0.3,0.4)$ を中心に変動する（DCC で $a=0.05,b=0.90$）3変量データ（$T=2000$）に CCC を当てはめると：

- 第1段階 GARCH(1,1)：$(\hat\alpha,\hat\beta)=(0.086,0.892),\ (0.070,0.919),\ (0.057,0.927)$（真値 $(0.08,0.90),(0.06,0.92),(0.05,0.93)$）
- 第2段階：$\hat\rho_{12}=0.486,\ \hat\rho_{13}=0.219,\ \hat\rho_{23}=0.405$

**解釈の注意**：
- CCC の $\hat\rho$ は**時間を通じた平均的な相関**を推定している
- 相関が実際に変動しているかは，DCC を推定して $a=0$ を検定するとよい（付録の実験3：LR 統計量は 178 で CCC を強く棄却）
- DVEC・DBEKK は Python の標準パッケージにはないため，上の尤度を直接実装するか，R の `rmgarch` などを使う

---

# 7.5 相関変動モデル

多変量モデルの主な目的は，変数間の関係が時間とともにどう変わるかを調べることである。関係の強さは**相関係数**で測ることが多い。

- CCC 以外の多変量 GARCH では，分散と共分散を別々にモデル化し，相関はその比として**間接的に**決まる
- そのため，「ショックで相関がどれだけ上がるか」「相関は一定か」といった問いに対応するパラメータがなく，分析や検定が難しい
- 条件付き相関を**直接**モデル化すれば，相関の変動を決めるパラメータを推定し，検定できる

本節では，相関係数や，より一般に**コピュラのパラメータ**の変動を直接モデル化したモデルを紹介する。

---

# 7.5.1 DCC モデル

CCC では相関行列 $\mathbf R$ が一定だった。これを時点ごとに変わる $\mathbf R_t$ に置き換える：
$$
\mathbf H_t=\mathbf D_t\mathbf R_t\mathbf D_t
\tag{7.19}
$$
**Engle (2002) の DCC モデル**：
$$
\mathbf R_t=\mathrm{diag}(q_{11,t},\dots,q_{nn,t})^{-1/2}\,\mathbf Q_t\,\mathrm{diag}(q_{11,t},\dots,q_{nn,t})^{-1/2}
\tag{7.20}
$$
$$
\mathbf Q_t=(1-a-b)\bar{\mathbf Q}+b\mathbf Q_{t-1}+a\boldsymbol\varepsilon_{t-1}\boldsymbol\varepsilon_{t-1}'
\tag{7.21}
$$
- $\boldsymbol\varepsilon_t:=\mathbf D_t^{-1}\mathbf u_t$：標準化残差，$\bar{\mathbf Q}$：$\boldsymbol\varepsilon_t$ の条件なし相関行列
- $a\ge0,\ b\ge0,\ a+b<1$ なら $\mathbf Q_t$ は正定値 ⇒ $\mathbf R_t$ は相関行列
- (7.20) は $\mathbf Q_t$ の対角成分を1にそろえる基準化（$q_{ij,t}/\sqrt{q_{ii,t}q_{jj,t}}$）

**【補足】2段階推定**：CCC と同様に尤度が「分散部分」と「相関部分 $-\frac12\sum[\log\lvert\mathbf R_t\rvert+\boldsymbol\varepsilon_t'\mathbf R_t^{-1}\boldsymbol\varepsilon_t]$」に分解できる ⇒ 1変量 GARCH の後，$\bar{\mathbf Q}$ を標本相関で置き換えて $a,b$ の2個だけを最大化すればよい。

---

# Tse and Tsui (2002) のモデル

$$
\mathbf R_t=(1-a-b)\bar{\mathbf R}+b\mathbf R_{t-1}+a\boldsymbol\Psi_{t-1}
\tag{7.22}
$$
$\boldsymbol\Psi_{t-1}$ の $(i,j)$ 成分は，過去 $M$ 個の標準化残差の標本相関：
$$
\psi_{ij,t-1}:=\frac{\sum_{m=1}^M\varepsilon_{i,t-m}\varepsilon_{j,t-m}}{\sqrt{\left(\sum_{m=1}^M\varepsilon_{i,t-m}^2\right)\left(\sum_{m=1}^M\varepsilon_{j,t-m}^2\right)}}
$$
- $\boldsymbol\Psi_{t-1}$ が相関行列になるには $M\ge n$ が必要（Tse and Tsui は $M=n$）
- $\mathbf R_t$ が相関行列になるよう $a\ge0,\ b\ge0,\ a+b<1$ を仮定することが多い
- Engle の DCC との違い：$\mathbf R_t$ が**相関行列の凸結合**なので，(7.20) のような基準化が不要

---

# 7.5.2 コピュラ：相関の限界

DCC では依存構造がすべて**相関**を通じて変化する。しかし相関は依存関係の指標として完全ではない（Embrechts et al., 2002）：

1. 相関は**線形**依存の程度を測る指標で，非線形な依存関係を捉えられない（クロスモーメント $E[XY]$ による依存しか見ていない）
2. 相関は**対称**な依存関係しか記述できない：両市場で株価が下がるときと上がるときの依存関係が同一と仮定してしまう
   - 金融市場では，レバレッジ効果や心理的影響から**負のショックの依存関係のほうが強い**ことも十分考えられる

そこで，相関だけでは表せない依存関係も扱うために，**コピュラ**（Joe, 1997；Nelsen, 2006）を用いる。

---

# コピュラと Sklar の定理

<div class="def">

**定義7.1（コピュラ）**：すべての周辺分布が $[0,1]$ 上の一様分布 $U(0,1)$ に等しい $n$ 変量同時確率分布関数を $n$ 変量**コピュラ**という。

</div>

**Sklar (1959)**：$n$ 変量連続同時分布関数 $F$ は，コピュラ $C$ を用いて
$$
F(x_1,\dots,x_n)=C(F_1(x_1),\dots,F_n(x_n))
\tag{7.23}
$$
と**一意に**書ける（$F_i$：$X_i$ の周辺分布）。逆に，任意の連続周辺分布と任意のコピュラから (7.23) で作った $F$ は必ず同時分布関数になる。

- 同時分布 = 周辺分布（各変数の動き）+ コピュラ（**依存構造**）に分割できる
- **【補足】** $U_i:=F_i(X_i)\sim U(0,1)$（確率積分変換）なので，$C$ は $(U_1,\dots,U_n)$ の同時分布。$X_i$ を単調増加変換しても $C$ は変わらない ⇒ コピュラは周辺分布に依存しない依存構造の指標

---

# 楕円分布と DCD モデル

- 多変量正規分布・多変量 $t$ 分布は**楕円分布**に属し，依存構造は相関行列で完全に決まる ⇒ 楕円分布を使う限り DCC は自然なモデル
- コピュラによって多様な依存構造の多変量分布が使えるようになり，より一般的な **DCD モデル**（dynamic conditional dependence model）が開発された

**7.5.3 DCD モデル**：コピュラのパラメータを変動させる。2変量では (7.13) が
$$
\mathbf y_t=\boldsymbol\mu_t+\mathbf u_t=\boldsymbol\mu_t+\mathbf D_t\boldsymbol\varepsilon_t,\qquad \boldsymbol\varepsilon_t\sim\mathrm{iid}\,C(F_1,F_2)
\tag{7.24}
$$
- 標準化残差 $\boldsymbol\varepsilon_t:=\mathbf D_t^{-1}\mathbf u_t$ の同時分布をコピュラでモデル化し，コピュラのパラメータを GARCH と同様にモデル化
- 課題：3変量以上に柔軟に拡張できるコピュラが少ない。**アルキメデス型コピュラ**は $n$ 変量でもパラメータ数が一定（強い制約）。例外は**楕円コピュラ**（パラメータが相関行列）⇒ 一般的なコピュラの分析はほとんどが2変量（Patton, 2009）

---

# テイル依存係数

**上側テイル依存係数**：正の極値間の依存関係
$$
\tau^U:=\lim_{u\uparrow1}P[X>F_X^{-1}(u)\mid Y>F_Y^{-1}(u)]=\lim_{u\uparrow1}\frac{1-2u+C(u,u)}{1-u}
$$
**下側テイル依存係数**：負の極値間の依存関係
$$
\tau^L:=\lim_{u\downarrow0}P[X<F_X^{-1}(u)\mid Y<F_Y^{-1}(u)]=\lim_{u\downarrow0}\frac{C(u,u)}{u}
$$
**【補足】** $P(U>u,V>u)=1-2u+C(u,u)$（包除原理）を $P(V>u)=1-u$ で割ったもの。

---

# 代表的なコピュラのテイル依存係数


| コピュラ | $\tau^L$ | $\tau^U$ |
|:--|:-:|:-:|
| 正規（$\rho<1$） | 0 | 0 |
| $t$（$\rho,\nu$） | $2t_{\nu+1}\!\left(-\sqrt{(\nu+1)(1-\rho)/(1+\rho)}\right)$ | 同左 |
| Clayton（$\theta>0$） | $2^{-1/\theta}$ | 0 |

正規コピュラでは相関が高くても $\tau^L=0$，つまり一方が極端に下落しても，もう一方が極端に下落する確率は0に近づく。市場が**同時に暴落する**ことのある金融データには合わないことが多い（付録の実験4）。

---

# Patton (2006) の Joe–Clayton コピュラ

為替レート変化率の依存構造の非対称性を調べるため，**Joe–Clayton (JC) コピュラ**を用いる：
$$
C_{JC}(u,v;\tau^U,\tau^L)=1-\left(1-\left\{\left[1-(1-u)^\kappa\right]^{-\gamma}+\left[1-(1-v)^\kappa\right]^{-\gamma}-1\right\}^{-1/\gamma}\right)^{1/\kappa}
$$
$\kappa:=1/\log_2(2-\tau^U)$，$\gamma:=-1/\log_2(\tau^L)$，$\tau^U,\tau^L\in(0,1)$。パラメータがそのまま上側・下側テイル依存係数。

> **$\gamma$ の符号**：Clayton 部分の下側テイル依存は $2^{-1/\gamma}$ なので，$2^{-1/\gamma}=\tau^L$ を解くと $\gamma=-1/\log_2\tau^L>0$。同様に上側は $2-2^{1/\kappa}=\tau^U$。

- 問題点：$\tau^U=\tau^L$ でも依存構造が非対称になる ⇒ 実データの非対称性かモデルの構造によるものか区別しにくい

---

# 対称化 JC コピュラ

**対称化 JC (SJC) コピュラ**（Patton, 2006）：
$$
C_{SJC}(u,v;\tau^U,\tau^L)=0.5\left\{C_{JC}(u,v;\tau^U,\tau^L)+C_{JC}(1-u,1-v;\tau^L,\tau^U)+u+v-1\right\}
$$
（$C_{JC}(1-u,1-v;\cdot)+u+v-1$ は JC を180°回転させた**生存コピュラ**で，上下のテイルが入れ替わる。平均をとると $\tau^U=\tau^L$ のとき対称）

---

# DCD の変動式

GARCH では $u_{t-1}^2$ が前期の分散の手がかりになったが，テイル依存係数にはそのような手がかりがない。Patton は，2変数の確率積分変換の値がどれだけ近いかを使う式
$$
\tau_t^k=\Lambda\left(\omega_k+\beta_k\tau_{t-1}^k+\alpha_k\frac1M\sum_{m=1}^M\left\lvert F_1(\varepsilon_{1,t-m})-F_2(\varepsilon_{2,t-m})\right\rvert\right),\quad k=U,L
$$
を提案（$\Lambda(x)=(1+e^{-x})^{-1}$：$\tau_t^k\in(0,1)$ にするロジスティック関数，$M=10$）。

- $\lvert F_1-F_2\rvert$ は確率積分変換した値の距離で，**依存が強いほど小さい**（$\alpha_k<0$ が自然）
- 上側と下側で異なる強さや動学を許容でき，市場の非対称構造の分析に便利。次章の平滑推移・マルコフ転換モデルとも組み合わせられる

---

# 第7章のまとめ

- 金融データの $u_t$ は自己相関が小さいが，$u_t^2$ は長期にわたる正の自己相関（**ボラティリティクラスタリング**）
- **ARCH**：$u_t^2$ の AR。**GARCH**：$u_t^2$ の ARMA($\max\{r,m\},r$)。実証では GARCH(1,1)，定常条件 $\alpha+\beta<1$
- 正規誤差でも条件なし分布はファットテイル（ARCH(1) の尖度 $3(1-\alpha^2)/(1-3\alpha^2)$）
- **レバレッジ効果**：GJR（$\gamma>0$），EGARCH（$\gamma<0$）。予測では $y_t$ ではなく $u_t$ がショック（問題7.2）
- 推定は（擬似）最尤法。$t$ 分布・GED で裾を厚く。診断は $\hat v_t,\hat v_t^2$ の Ljung–Box と符号バイアス検定
- 多変量：VEC（$N+2N^2$）→ DVEC・BEKK → CCC（$(n^2+5n)/2$）。DCC は相関を直接モデル化し2段階推定
- **コピュラ**：依存構造を周辺分布から分離。テイル依存係数で同時暴落の依存を測る

---

# 付録：追加の実験

本文中で省略した内容をシミュレーションで確認する（コード：`scripts/make_figs_chapter7.py`）。

1. ARCH(1) の尖度：理論値と標本値
2. 99% VaR のバックテスト：一定分散 vs GARCH
3. DCC の推定：相関の変動を追えるか
4. コピュラとテイル依存
5. `arch` パッケージによる推定コード

---

# 実験1：ARCH(1) の尖度

$h_t=1-\alpha+\alpha u_{t-1}^2$，$v_t\sim N(0,1)$ から $T=10^6$ を発生させ，標本尖度 $\hat\kappa=\overline{u^4}/(\overline{u^2})^2$ を理論値 $3(1-\alpha^2)/(1-3\alpha^2)$ と比較：

| $\alpha$ | 0.1 | 0.3 | 0.5 | 0.55 | 0.7 |
|:--|:-:|:-:|:-:|:-:|:-:|
| 理論値 | 3.06 | 3.74 | 9.00 | 22.6 | $\infty$ |
| 標本値 | 3.08 | 3.75 | 7.21 | 8.90 | 58.0 |
| $\overline{u^2}$ | 0.997 | 0.999 | 0.998 | 1.000 | 0.995 |

- $\alpha$ が小さいと理論値によく一致
- $\alpha=0.5$ では4次モーメントは存在するが，$\hat\kappa$ の分散に必要な**8次モーメント**が存在しない（条件 $105\alpha^4<1$）⇒ $T=10^6$ でも標本尖度は大きく過小
- $\alpha\ge0.577$ では理論上の尖度は無限大で，標本尖度はサンプルごとに大きくばらつく
- 実データの「尖度」を報告するときは，その推定量が安定かどうかにも注意

---

# 実験2：99% VaR のバックテスト

GJR-$t$ 型の収益率（4000日）を発生。前半2000日でパラメータを推定し，後半2000日で1期先 1% VaR を計算して**違反率**（実現値が VaR を下回る割合，理想は 1%）を比較：

<img src="assets/ts7-4-var.svg" width="800" />

| 方法 | 違反率 | Kupiec 検定の P 値 | 違反の翌日も違反 |
|:--|:-:|:-:|:-:|
| 一定分散・正規 | 7.35% | 0.000 | 26.5% |
| 過去250日の歴史的分位点 | 1.80% | 0.001 | 5.6% |
| GJR-$t$ | 1.55% | 0.022 | 3.2% |

---

# 実験2：解釈

- **一定分散**：推定期間より評価期間のボラティリティが高く，違反が多い。しかも違反が**高ボラティリティ期に集中**（翌日も違反が 26.5%）⇒ 危機時にリスクを過小評価
- **歴史的分位点**：ボラティリティの変化への追随が遅い
- **GJR-$t$**：条件付き分散で VaR が日々変動し，違反率が最も 1% に近く，違反の集中も小さい
  - それでも 1.55% とやや多いのは，持続性 $\alpha+\gamma/2+\beta=0.99$ が高く，2000日でもパラメータの推定誤差が大きいため
- **Kupiec 検定**：違反数が二項分布 $B(n,0.01)$ に従うかの尤度比検定
  - $\mathrm{LR}=-2\left[x\log p+(n-x)\log(1-p)-x\log\hat p-(n-x)\log(1-\hat p)\right]\sim\chi^2(1)$

---

# 実験3：DCC の推定

真のモデル：3変量 GARCH(1,1) + DCC（$a=0.05,b=0.90$，$\bar{\mathbf Q}$ の非対角 $0.5,0.3,0.4$），$T=2000$。2段階推定（第1段階は `arch`，第2段階は $a,b$ を Nelder–Mead で最大化）：

<img src="assets/ts7-5-dcc.svg" width="860" />

- 推定値 $\hat a=0.056,\ \hat b=0.894$（真値 0.05, 0.90）。DCC は相関の変動をよく追える
- CCC（$a=b=0$）との LR 統計量は 178.3 ⇒ 相関一定は強く棄却
- **注意**：$a=0$ の下では $b$ が識別されないので，LR 統計量は標準的な $\chi^2(2)$ に従わない（ここまで大きければ結論は変わらない）

---

# 実験4：コピュラとテイル依存

Kendall の $\tau$ を $1/3$ にそろえた（正規・$t$ は $\rho=0.5$，Clayton は $\theta=1$）3つのコピュラから3000組を発生：

<img src="assets/ts7-6-copula.svg" width="1020" />

同じ順位相関でも，左下（同時暴落）や右上への点の集中の仕方が大きく異なる。

---

# 実験4：経験的なテイル依存

$q=0.02$ として $P(U<q,V<q)/q$（下側）と $P(U>1-q,V>1-q)/q$（上側）を計算：

| | 正規 | $t$（$\nu=3$） | Clayton |
|:--|:-:|:-:|:-:|
| 下側の経験値（$q=0.02$）/ 理論値 | 0.27 / 0 | 0.40 / 0.31 | 0.50 / 0.50 |
| 上側の経験値（$q=0.02$）/ 理論値 | 0.22 / 0 | 0.45 / 0.31 | 0.05 / 0 |

- Clayton は下側だけ，$t$ は上下対称にテイル依存をもつ
- 正規コピュラの理論値0は**極限**での値。有限の $q$ では正の値になり，収束は遅い ⇒ テイル依存の推定には十分なデータが必要

---

# 実験5：`arch` パッケージによる推定

```python
from arch import arch_model
from statsmodels.stats.diagnostic import acorr_ljungbox

# AR(1)-GJR(1,1)-t（o=1 が GJR の非対称項, EGARCH は vol="EGARCH"）
res = arch_model(y, mean="AR", lags=1, vol="GARCH",
                 p=1, o=1, q=1, dist="t").fit(disp="off")
print(res.summary())          # gamma[1] がレバレッジ効果, nu が自由度
z = res.std_resid.dropna()    # 標準化残差 v_t
print(acorr_ljungbox(z, lags=[10]), acorr_ljungbox(z**2, lags=[10]))

# 多期先の分散予測（GARCH(1,1) なら sigma^2 に (alpha+beta)^k で戻る）
fc = res.forecast(horizon=10)
print(fc.variance.iloc[-1])

# 擬似最尤法の頑健な標準誤差（デフォルト）: cov_type="robust"
```
- `arch` の EGARCH は $\log\sigma_t^2=\omega+\alpha(\lvert e_{t-1}\rvert-\sqrt{2/\pi})+\gamma e_{t-1}+\beta\log\sigma_{t-1}^2$ ⇒ (7.12) の $\delta$ が `alpha`
