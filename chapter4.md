---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第4章　VAR モデル'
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

### 第4章　VAR モデル

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第4章：本章のねらいと全体像

**ベクトル自己回帰 (VAR) モデル**は AR モデルを多変量に拡張したもの。主な目的は2つ：

1. 複数の変数を使って**予測精度を上げる**
2. **変数間の動学的関係**を分析する：グレンジャー因果性・インパルス応答関数・分散分解

最小2乗法で推定できる手軽さもあり，マクロ経済学・ファイナンスで頻繁に使われている。

- **4.1 弱定常ベクトル過程**：期待値・自己共分散行列・ベクトルホワイトノイズ
- **4.2 VAR モデル**：定常条件，推定，次数選択
- **4.3 グレンジャー因果性**：予測に役立つかの検定
- **4.4 インパルス応答関数**：非直交化と直交化，変数の順序
- **4.5 分散分解** / **4.6 構造 VAR モデル**：識別の問題

> これまでと同様に，**章末問題は本文中の関連する箇所で解答**し，シミュレーションなどの実験も関連する箇所で示す。

---

# 4.1 弱定常ベクトル過程：変数の選択

VAR 解析は，動学的関係に興味のある変数からなる $n\times1$ ベクトル $\mathbf y_t:=(y_{1t},\dots,y_{nt})^\top$ を決めることから始まる。

- 国際株式市場の関係：日本・アメリカ・イギリスの株式収益率など
- 金融政策の効果：鉱工業生産指数・コールレート・マネタリーベース・物価など

**注意点**
- 興味のある変数はすべて含めるべきだが，**変数を増やすと推定するパラメータが急激に増え，1つ1つの推定精度が落ちる**。
- GDP のように四半期でしか得られないデータは，20年分でも標本数が80しかない。このような場合は，変数を絞ることが特に重要になる。
- VAR 解析では，**変数を並べる順序**によって一部の分析結果が変わるので，順序の決め方も重要になる（4.4 節）。

---

# 期待値・自己共分散行列・自己相関行列

**期待値ベクトル**：$E[\mathbf y_t]:=[E[y_{1t}],\dots,E[y_{nt}]]^\top$

**$k$ 次自己共分散行列**：$(i,j)$ 成分が $\mathrm{Cov}[y_{it},y_{j,t-k}]$ の $n\times n$ 行列
$$
\mathrm{Cov}[\mathbf y_t,\mathbf y_{t-k}]:=\big[\mathrm{Cov}[y_{it},y_{j,t-k}]\big]_{ij}
$$
- 対角成分は各変数の $k$ 次自己共分散。$k=0$ なら通常の分散共分散行列（対称）。
- $k\neq0$ では**対称行列にならない**（$y_1$ が $y_2$ を先導するなら，$\mathrm{Cov}[y_{1t},y_{2,t-k}]\neq\mathrm{Cov}[y_{2t},y_{1,t-k}]$）。

期待値と自己共分散行列が $t$ に依存しないとき**弱定常**（共分散定常）。期待値を $\boldsymbol\mu$，$k$ 次自己共分散行列を $\boldsymbol\Gamma_k$ と書く。1変量では $\gamma_k=\gamma_{-k}$ だったが，多変量では $\boldsymbol\Gamma_k=\boldsymbol\Gamma_{-k}$ **ではなく** $\boldsymbol\Gamma_k=\boldsymbol\Gamma^\top_{-k}$ が成り立つ（→ 問題4.1）。

**$k$ 次自己相関行列**：$\boldsymbol\rho_k:=[\mathrm{Corr}[y_{it},y_{j,t-k}]]_{ij}=\mathbf D^{-1/2}\boldsymbol\Gamma_k\mathbf D^{-1/2}$，$\mathbf D:=\mathrm{diag}(\mathrm{Var}[y_1],\dots,\mathrm{Var}[y_n])$

---

# 問題4.1：$\boldsymbol\Gamma_k=\boldsymbol\Gamma^\top_{-k}$

<div class="prob">

**問題4.1**：ベクトル定常過程の自己共分散行列に関して，$\boldsymbol\Gamma_k=\boldsymbol\Gamma^\top_{-k}$ が成り立つことを確認せよ。

</div>

**解答**：定義から $\boldsymbol\Gamma_k=E[(\mathbf y_t-\boldsymbol\mu)(\mathbf y_{t-k}-\boldsymbol\mu)^\top]$。$k$ を $-k$ に置き換えると
$$
\boldsymbol\Gamma_{-k}=E[(\mathbf y_t-\boldsymbol\mu)(\mathbf y_{t+k}-\boldsymbol\mu)^\top]
$$
定常性より，時点を $k$ だけずらしても値は変わらないので（$t$ を $t-k$ に置き換える）
$$
\boldsymbol\Gamma_{-k}=E[(\mathbf y_{t-k}-\boldsymbol\mu)(\mathbf y_t-\boldsymbol\mu)^\top]
=\Big(E[(\mathbf y_t-\boldsymbol\mu)(\mathbf y_{t-k}-\boldsymbol\mu)^\top]\Big)^\top=\boldsymbol\Gamma_k^\top
$$
（$(\mathbf a\mathbf b^\top)^\top=\mathbf b\mathbf a^\top$ を使った）。転置をとれば $\boldsymbol\Gamma_k=\boldsymbol\Gamma^\top_{-k}$。$\blacksquare$

- 成分で書くと $\mathrm{Cov}[y_{it},y_{j,t-k}]=\mathrm{Cov}[y_{jt},y_{i,t+k}]$：「$y_i$ と $k$ 期前の $y_j$」は「$y_j$ と $k$ 期後の $y_i$」と同じ。
- 同様に $\boldsymbol\rho_k=\boldsymbol\rho^\top_{-k}$。$n=1$ なら転置は意味がなく $\gamma_k=\gamma_{-k}$ に戻る。

---

# ベクトルホワイトノイズ

<div class="def">

**定義（ベクトルホワイトノイズ）**：すべての時点 $t$ で
$$
E[\boldsymbol\varepsilon_t]=\mathbf 0,\qquad
E[\boldsymbol\varepsilon_t\boldsymbol\varepsilon_{t-k}^\top]=\begin{cases}\boldsymbol\Sigma,&k=0\\ \mathbf 0,&k\neq0\end{cases}
$$
を満たすとき，$\boldsymbol\varepsilon_t$ を**ベクトルホワイトノイズ**といい，$\boldsymbol\varepsilon_t\sim\mathrm{W.N.}(\boldsymbol\Sigma)$ と書く。

</div>

- $\boldsymbol\Sigma$ は $n\times n$ の正定値行列で，**対角行列である必要はない**。
- つまり，**異時点ではどの成分も無相関**だが，**同時点では成分同士が相関してよい**。
- 同時点で相関していると，ある変数だけが動いたときの影響を取り出しにくい。この相関をどう扱うかが，インパルス応答関数（4.4 節）の議論の中心になる。

---

# 4.2 VAR モデル

<div class="def">

**定義（VAR($p$) モデル）**：$\mathbf y_t$ を定数と自身の $p$ 期の過去の値に回帰したモデル
$$
\mathbf y_t=\mathbf c+\boldsymbol\Phi_1\mathbf y_{t-1}+\cdots+\boldsymbol\Phi_p\mathbf y_{t-p}+\boldsymbol\varepsilon_t,\qquad \boldsymbol\varepsilon_t\sim\mathrm{W.N.}(\boldsymbol\Sigma)
$$
$\mathbf c$ は $n\times1$ 定数ベクトル，$\boldsymbol\Phi_i$ は $n\times n$ 係数行列。

</div>

**例4.1（2変量 VAR(1)）**：
$$
\begin{cases}
y_{1t}=c_1+\phi_{11}y_{1,t-1}+\phi_{12}y_{2,t-1}+\varepsilon_{1t}\\
y_{2t}=c_2+\phi_{21}y_{1,t-1}+\phi_{22}y_{2,t-1}+\varepsilon_{2t}
\end{cases},\quad
\boldsymbol\Sigma=\begin{pmatrix}\sigma_1^2&\rho\sigma_1\sigma_2\\ \rho\sigma_1\sigma_2&\sigma_2^2\end{pmatrix}
\tag{4.1}
$$
（(4.2) が $\boldsymbol\Sigma$，$\rho=\mathrm{Corr}[\varepsilon_{1t},\varepsilon_{2t}]$）。$n$ 本の回帰式からなり，各式は自分の変数を**定数と全変数の $p$ 期の過去**に回帰した形。

---

# VAR モデルのパラメータ数

- 1本の回帰式：定数を含めて $np+1$ 個の係数 ⇒ 係数全体で $n(np+1)$ 個
- 分散共分散行列 $\boldsymbol\Sigma$（対称）：$n(n+1)/2$ 個

$$
\text{合計}\quad n(np+1)+\frac{n(n+1)}{2}
$$

| $n$ ＼ $p$ | 1 | 2 | 4 | 12 |
|:--|--:|--:|--:|--:|
| 2 | 9 | 13 | 21 | 53 |
| 3 | 18 | 27 | 45 | 117 |
| 5 | 45 | 70 | 120 | 320 |

最も簡単な2変量 VAR(1) でも $2(2+1)+3=9$ 個。月次データで12期のラグをとると，3変量でも117個になる 。このように **VAR はパラメータの多いモデル**なので，標本数に対して $n$ や $p$ を大きくしすぎないように注意する。

---

# 問題4.3 (1)(2)：3変量 VAR(2) モデル

<div class="prob">

**問題4.3**：(1) 2変量 VAR(2) モデル (4.4) を参考に，3変量 VAR(2) モデルの3本の方程式を具体的に表現せよ。(2) 分散共分散行列も含めたパラメータの数を答えよ。

</div>

**解答**：(1) $\phi^{(l)}_{ij}$ を $\boldsymbol\Phi_l$ の $(i,j)$ 成分（$y_i$ の式の $y_{j,t-l}$ の係数）として，$i=1,2,3$ について
$$
y_{it}=c_i+\phi^{(1)}_{i1}y_{1,t-1}+\phi^{(1)}_{i2}y_{2,t-1}+\phi^{(1)}_{i3}y_{3,t-1}+\phi^{(2)}_{i1}y_{1,t-2}+\phi^{(2)}_{i2}y_{2,t-2}+\phi^{(2)}_{i3}y_{3,t-2}+\varepsilon_{it}
$$
$(\varepsilon_{1t},\varepsilon_{2t},\varepsilon_{3t})^\top\sim\mathrm{W.N.}(\boldsymbol\Sigma)$。

(2) 各式の係数は $np+1=3\cdot2+1=7$ 個で3本 ⇒ 21個。$\boldsymbol\Sigma$ は $3\cdot4/2=6$ 個。合計 **27個**。$\blacksquare$

（(3)(4) はグレンジャー因果性の節で解答する。）

---

# VAR モデルの定常性

1変量 AR と同様に，VAR モデルは必ずしも定常ではない。定常条件は AR 特性方程式を行列に拡張したもの：
$$
\left|\mathbf I_n-\boldsymbol\Phi_1z-\cdots-\boldsymbol\Phi_pz^p\right|=0
\tag{4.3}
$$
の**すべての解の絶対値が1より大きい**こと（$|\cdot|$ は行列式）。定常 VAR は **VMA($\infty$) 過程**に書き直せる。

**例4.2（VAR(1) の定常条件）**：$|\mathbf I_n-\boldsymbol\Phi_1z|=0$ は（$z\neq0$ で割ると）$|z^{-1}\mathbf I_n-\boldsymbol\Phi_1|=0$，つまり $\lambda=z^{-1}$ が $\boldsymbol\Phi_1$ の**固有値**。よって
$|z|>1\iff|\lambda|<1$ なので，**VAR(1) が定常 $\iff$ $\boldsymbol\Phi_1$ のすべての固有値の絶対値が1より小さい**。

**【補足】数値例**：本章で使う $\boldsymbol\Phi=\begin{pmatrix}0.6&0.3\\0.1&0.8\end{pmatrix}$ は $\mathrm{tr}=1.4$，$\det=0.45$ より固有値は $\lambda^2-1.4\lambda+0.45=0$ の解 $0.9,\ 0.5$ ⇒ 定常。

---

# 問題4.2：VAR(1) 過程の定常性

<div class="prob">

**問題4.2**：VAR(1) 過程
$$
\begin{pmatrix}y_{1t}\\y_{2t}\end{pmatrix}=\begin{pmatrix}0&\gamma\\0&1\end{pmatrix}\begin{pmatrix}y_{1,t-1}\\y_{2,t-1}\end{pmatrix}+\begin{pmatrix}\varepsilon_{1t}\\\varepsilon_{2t}\end{pmatrix}
$$
が定常過程かどうかを確認せよ。

</div>

---

# 問題4.2 の解答

**解答**：係数行列は上三角行列なので，固有値は対角成分の **0 と 1**。固有値の絶対値が1のものがあるので，$\gamma$ の値にかかわらず**定常ではない**。

AR 特性方程式でも確認できる：
$$
\left|\mathbf I_2-\boldsymbol\Phi_1z\right|=\begin{vmatrix}1&-\gamma z\\0&1-z\end{vmatrix}=1-z=0\quad\Longrightarrow\quad z=1
$$
実際，第2式は $y_{2t}=y_{2,t-1}+\varepsilon_{2t}$ という**ランダムウォーク**（単位根過程，第5章）で，$y_{1t}=\gamma y_{2,t-1}+\varepsilon_{1t}$ も $\gamma\neq0$ ならその影響を受けて非定常になる。$\blacksquare$

> $\gamma=0$ なら $y_{1t}=\varepsilon_{1t}$ 自体は定常だが，**ベクトル過程**としては $y_{2t}$ が非定常なので定常ではない。

---

# VAR モデルの期待値と自己共分散行列

定常 VAR の期待値は，両辺の期待値をとって $\boldsymbol\mu=\mathbf c+(\boldsymbol\Phi_1+\cdots+\boldsymbol\Phi_p)\boldsymbol\mu$ より
$$
\boldsymbol\mu=E[\mathbf y_t]=(\mathbf I_n-\boldsymbol\Phi_1-\cdots-\boldsymbol\Phi_p)^{-1}\mathbf c
$$
（1変量の (2.10) の一般化）。自己共分散行列は**行列版ユール・ウォーカー方程式**
$$
\boldsymbol\Gamma_k=\boldsymbol\Phi_1\boldsymbol\Gamma_{k-1}+\cdots+\boldsymbol\Phi_p\boldsymbol\Gamma_{k-p},\qquad k\geqq1
$$
で求められる（偏差の形の式に右から $(\mathbf y_{t-k}-\boldsymbol\mu)^\top$ を掛けて期待値をとる。導出は定理2.2と同じ）。

**【補足】数値例**：$\mathbf c=(-1,1)^\top$，$\boldsymbol\Phi=\begin{pmatrix}0.6&0.3\\0.1&0.8\end{pmatrix}$ なら $\mathbf I-\boldsymbol\Phi=\begin{pmatrix}0.4&-0.3\\-0.1&0.2\end{pmatrix}$，行列式 $0.05$ より
$$
\boldsymbol\mu=\frac{1}{0.05}\begin{pmatrix}0.2&0.3\\0.1&0.4\end{pmatrix}\begin{pmatrix}-1\\1\end{pmatrix}=\begin{pmatrix}2\\6\end{pmatrix}
$$

---

# VAR モデルの推定

- 各方程式は同時点の他の変数を説明変数に含まないので，**同時方程式モデルではない**（説明変数と誤差項が同時点で相関する問題は起きない）。
- ただし誤差項の相関を通じて方程式同士が関係しており，**見かけ上無関係な回帰 (SUR) モデル**と呼ばれる。SUR は一般に誤差の相関を考慮して全方程式を同時に推定（GLS）する必要がある。
- ところが VAR は**すべての回帰式が同一の説明変数**（定数と全変数の $p$ 期の過去）をもつ。この場合（Zellner, 1962），
  - 各方程式を**個別に OLS** で推定した係数推定量は漸近有効性をもつ
  - $\boldsymbol\varepsilon_t$ が多変量正規分布なら，**最尤推定量とも一致**する

⇒ VAR の推定は**各方程式を OLS で推定するだけ**でよい。この手軽さが，VAR 解析が広まった理由の1つである。

---

# 【補足】なぜ方程式ごとの OLS でよいのか

すべての式の説明変数を共通の $T\times(np+1)$ 行列 $\mathbf X$ とし，$i$ 番目の式を $\mathbf y_i=\mathbf X\boldsymbol\beta_i+\boldsymbol\varepsilon_i$ と書く。縦に積むと
$$
\mathbf Y=(\mathbf I_n\otimes\mathbf X)\boldsymbol\beta+\boldsymbol\varepsilon,\qquad \mathrm{Var}[\boldsymbol\varepsilon]=\boldsymbol\Sigma\otimes\mathbf I_T
$$
GLS 推定量はクロネッカー積の性質 $(\mathbf A\otimes\mathbf B)(\mathbf C\otimes\mathbf D)=\mathbf{AC}\otimes\mathbf{BD}$ を使うと
$$
\begin{aligned}
\hat{\boldsymbol\beta}_{\mathrm{GLS}}
&=\big[(\mathbf I\otimes\mathbf X)^\top(\boldsymbol\Sigma^{-1}\otimes\mathbf I)(\mathbf I\otimes\mathbf X)\big]^{-1}(\mathbf I\otimes\mathbf X)^\top(\boldsymbol\Sigma^{-1}\otimes\mathbf I)\mathbf Y\\
&=\big[\boldsymbol\Sigma^{-1}\otimes\mathbf X^\top\mathbf X\big]^{-1}\big[\boldsymbol\Sigma^{-1}\otimes\mathbf X^\top\big]\mathbf Y
=\big[\mathbf I_n\otimes(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\big]\mathbf Y
\end{aligned}
$$
となり，$\boldsymbol\Sigma$ が消えて**各式の OLS 推定量 $(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y_i$ を並べたもの**に一致する。$\blacksquare$

> 説明変数が式ごとに異なる場合（係数制約を課した VAR など）は一致しないので，SUR として同時推定するほうが効率的。

---

# 次数の選択と VMA・VARMA モデル

**次数選択**：1変量と同様に情報量規準を使う。VAR は次数が1つだけなので，最大次数 $p_{\max}$ を決めて $p\leqq p_{\max}$ をすべて推定し，AIC や SIC で選ぶことが多い。

- VAR では次数を1つ増やすとパラメータが $n^2$ 個増え，情報量規準のペナルティーが一気に大きくなる。そのため，AIC・SIC が**必要以上に小さいモデル**を選ぶこともある。
- マクロ経済変数の間では影響がゆっくり伝わることが多い。そこで，月次データなら1年分の12期とするなど，**経験的に次数を決める**こともある。
- 標本数が少ない場合は，推定精度を確保できる範囲でできるだけ大きな次数を選び，動学的関係の見落としを避けることもある。

---

# VMA・VARMA モデルと VAR 解析の3つのツール

**VMA・VARMA モデル**も同様に定義できるが，応用ではほとんど使われない：推定が難しいうえ，VAR だけで十分複雑な動学を記述できるから。

**VAR 解析の3つのツール**：
- **グレンジャー因果性**：ある変数が他の変数の**予測に役立つか**
- **インパルス応答関数**：ある変数へのショックが各変数に与える**影響の大きさと時間的推移**
- **分散分解**：予測できない変動に各変数がどれだけ**寄与するか**

---

# 4.3 グレンジャー因果性

2つの変数が連動していても，どちらが原因かはデータだけでは決められないので，通常は経済理論に基づいて判断する。これに対して Granger (1969) は，理論がなくてもデータから判断できる，**予測を基準とする因果性**を提案した。

<div class="def">

**定義4.1（グレンジャー因果性）**：現在と過去の $x$ だけに基づく将来の $x$ の予測と，現在と過去の $x$ と $y$ に基づく予測を比べて，後者の MSE のほうが小さくなる場合，**$y_t$ から $x_t$ へのグレンジャー因果性**が存在するという。

</div>

---

# 一般的なグレンジャー因果性

3変数以上の場合や，複数の変数をまとめて扱う場合には，次のように定義する。

<div class="def">

**定義4.2（一般的なグレンジャー因果性）**：$\mathbf x_t,\mathbf y_t$ をベクトル過程，$\Omega_t$ を時点 $t$ の情報集合，$\tilde\Omega_t$ を $\Omega_t$ から現在と過去の $\mathbf y$ を除いたものとする。$\Omega_t$ に基づく将来の $\mathbf x$ の予測の MSE が $\tilde\Omega_t$ に基づく予測の MSE より小さい（後者から前者を引いた行列が0でない半正定値行列になる）とき，$\mathbf y_t$ から $\mathbf x_t$ へのグレンジャー因果性が存在するという。

</div>

つまり「**$y$ の過去が，$x$ 自身の過去以上の情報を将来の $x$ についてもっているか**」を基準にする。

---

# VAR におけるグレンジャー因果性

2変量 VAR(2) モデル：
$$
\begin{cases}
y_{1t}=c_1+\phi^{(1)}_{11}y_{1,t-1}+\phi^{(1)}_{12}y_{2,t-1}+\phi^{(2)}_{11}y_{1,t-2}+\phi^{(2)}_{12}y_{2,t-2}+\varepsilon_{1t}\\
y_{2t}=c_2+\phi^{(1)}_{21}y_{1,t-1}+\phi^{(1)}_{22}y_{2,t-1}+\phi^{(2)}_{21}y_{1,t-2}+\phi^{(2)}_{22}y_{2,t-2}+\varepsilon_{2t}
\end{cases}
\tag{4.4}
$$
$y_{2t}$ から $y_{1t}$ へのグレンジャー因果性が存在しない $\iff$ $\phi^{(1)}_{12}=\phi^{(2)}_{12}=0$。

一般に，**$y_2$ から $y_1$ へのグレンジャー因果性がない $\iff$ VAR の $y_1$ の式で $y_2$ に関する係数がすべて0**。

**【補足】なぜ同値か**：$\phi^{(l)}_{12}=0$ なら $y_1$ の式は $y_1$ の過去だけで閉じているので，$y_2$ の過去を加えても1期先予測 $E[y_{1,t+1}\mid\Omega_t]$ は変わらない。逐次予測で考えると $h$ 期先でも $y_1$ の予測に $y_2$ は入らない。逆に係数のどれかが0でなければ，1期先予測で $y_2$ の過去が効いて MSE が下がる。

⇒ グレンジャー因果性の有無は，「これらの係数がすべて0」という帰無仮説の **$F$ 検定**で調べられる。

---

# グレンジャー因果性検定の手順

$H_0:\phi^{(1)}_{12}=\phi^{(2)}_{12}=0$ を検定する。

1. 制約のない $y_1$ の式を OLS で推定し，残差平方和を $\mathrm{SSR}_1$ とする
2. 制約を課した式 $y_{1t}=c_1+\phi^{(1)}_{11}y_{1,t-1}+\phi^{(2)}_{11}y_{1,t-2}+\varepsilon_{1t}$ を OLS で推定し，残差平方和を $\mathrm{SSR}_0$ とする
3. $F$ 統計量を計算する：
$$
F:=\frac{(\mathrm{SSR}_0-\mathrm{SSR}_1)/2}{\mathrm{SSR}_1/(T-5)}
\tag{4.5}
$$
4. $2F$ は漸近的に $\chi^2(2)$ に従うので，$\chi^2(2)$ の95%点（5.99）より大きければ $H_0$ を棄却し，**$y_2$ は $y_1$ の予測に有用**と結論する

---

# グレンジャー因果性検定の一般形

**$n$ 変量 VAR($p$) の一般形**：制約の数を $r$ として
$$
F:=\frac{(\mathrm{SSR}_0-\mathrm{SSR}_1)/r}{\mathrm{SSR}_1/(T-np-1)},\qquad rF\ \xrightarrow{d}\ \chi^2(r)
$$

> 通常の回帰では $F$ は正確に $F(r,T-np-1)$ 分布に従うが，VAR では説明変数に過去の被説明変数が含まれるので，**漸近的にのみ**正当化される。

---

# 【補足】$F$ 統計量の意味と自由度

- $\mathrm{SSR}_0\geqq\mathrm{SSR}_1$（制約を課すと当てはまりは悪くなる）。**$y_2$ の過去を除いたときの当てはまりの悪化**を，誤差分散の推定値 $\mathrm{SSR}_1/(T-np-1)$ で割り，データの単位や誤差の大きさによらない値にして測っている。
- 分母の $T-np-1$：$y_1$ の式の係数は定数を含めて $np+1$ 個（2変量 VAR(2) なら $2\cdot2+1=5$ で，(4.5) の $T-5$ に一致）。
- 分子の $r$：$y_2$ から $y_1$ への因果性なら，$y_2$ のラグ $p$ 個の係数が0という $r=p$ 個の制約。
- $rF$ はワルド統計量に（漸近的に）一致し，$\chi^2(r)$ に従う。

| 検定 | 制約 | $r$ |
|:--|:--|--:|
| 2変量 VAR(2)：$y_2\to y_1$ | $\phi^{(1)}_{12}=\phi^{(2)}_{12}=0$ | 2 |
| 3変量 VAR(3)：$y_3\to y_1$ | $\phi^{(l)}_{13}=0\ (l=1,2,3)$ | 3 |
| 3変量 VAR(2)：$(y_1,y_2)\to y_3$ | $\phi^{(l)}_{31}=\phi^{(l)}_{32}=0\ (l=1,2)$ | 4 |

---

# 問題4.3 (3)(4)：3変量 VAR(2) のグレンジャー因果性

<div class="prob">

**問題4.3**：3変量 VAR(2) モデルにおいて，(3) $y_{3t}$ から $y_{1t}$ へのグレンジャー因果性が存在しないとき，(4) $y_{1t}$ と $y_{2t}$ の両変数から $y_{3t}$ へのグレンジャー因果性が存在しないとき，(1) の表現でどのような条件が成り立つか答えよ。

</div>

**解答**：被説明変数の式で「原因側の変数」の係数がすべて0になればよい。**(3)** $y_1$ の式の $y_3$ の係数：
$$
\phi^{(1)}_{13}=\phi^{(2)}_{13}=0\qquad(r=2)
$$
**(4)** $y_3$ の式の $y_1,y_2$ の係数：
$$
\phi^{(1)}_{31}=\phi^{(2)}_{31}=\phi^{(1)}_{32}=\phi^{(2)}_{32}=0\qquad(r=4)
$$
このとき $y_3$ は自分の過去だけで予測できる。$\blacksquare$

> (4) は2つの変数の係数を同時に0とする**結合検定**（個別の検定とは異なる）。

---

# 分布ラグモデルによる解釈 (Sims, 1972)

時系列 $y_t$ が別の時系列 $x_t$ と期待値0の誤差 $\varepsilon_t$ を使って
$$
y_t=c+\sum_{k=0}^{\infty}b_kx_{t-k}+\varepsilon_t,\qquad \mathrm{Cov}[x_t,\varepsilon_s]=0\quad\forall t,s
$$
と書けるとき，$y_t$ は $x_t$ の**分布ラグモデル**に従うという。

- 特徴は，説明変数 $x_t$ が**どの時点の誤差項とも無相関**であること。
- $y_t$ のうち $x$ に関する情報を含む部分は，完全に現在と過去の $x$ で記述される ⇒ $y_t$ は将来の $x$ について，現在と過去の $x$ がもつ以上の情報をもたない。

$$
y_t\text{ から }x_t\text{ へのグレンジャー因果性がない}\iff y_t\text{ が }x_t\text{ の分布ラグモデルで表現できる}
$$

（右から左は上の議論から，左から右も示せる。）このとき $x$ の動きは $y$ の影響を受けずに決まるので，「$x$ は $y$ に対して外生的」という概念と結びつく。

---

# 例4.3：国際株式市場のグレンジャー因果性

日本 (JP)・イギリス (UK)・アメリカ (US) の日次 MSCI 株価指数（2003年1月〜2008年4月）の対数差分収益率 (%) で，AIC により VAR(3) を選択。検定統計量 $3F$ と P 値：

| 帰無仮説 | UK→JP | US→JP | JP→UK | US→UK | JP→US | UK→US |
|:--|--:|--:|--:|--:|--:|--:|
| 検定統計量 | 36.0 | 160.1 | 2.27 | 215.7 | 0.66 | 1.79 |
| P 値 | 0.000 | 0.000 | 0.519 | 0.000 | 0.882 | 0.617 |

- 日本へ：イギリス・アメリカから**因果性あり** ⇒ 両市場は日本市場の予測に有用
- イギリスへ：アメリカからはあり，日本からはなし
- アメリカへ：どちらからも**なし** ⇒ アメリカ市場の独立性が高い（規模や取引量から自然な結果）

（データは入手できないので，4.5 節の[シミュレーション](#47)で再現する。）

---

# グレンジャー因果性の長所と短所

**長所**：定義が非常に明確で，データを使って容易に検定できる。

**短所**
- **通常の因果性とは異なる**。グレンジャー因果性は通常の因果性が存在するための必要条件ではあるが，十分条件ではない。
- **向きが逆になることもある**：通常の因果性は $x\to y$ なのに，グレンジャー因果性は $y\to x$ の向きにだけ存在することもありうる（次のスライド：株価が将来の配当を先取りする例）。
- 因果性が**あるかないか**だけを表す概念であり，影響がどのくらい大きいかは測れない。

⇒ 経済理論などで因果の向きがはっきりしている場合を除き，**「予測に有用かどうか」という定義どおりの意味で解釈する**のがよい。強さを測るには次のインパルス応答関数・分散分解を使う。

---

# グレンジャー因果性の向きが逆になる例

配当 $d_t$ と株価 $p_t$ を次のように発生させた（$a_t\sim\mathrm{iid}\,N(0,1)$ は配当に関するニュース）：
$$
d_t=a_t+0.5e_{1t},\qquad p_t=a_{t+1}+0.3e_{2t}
$$
市場は時点 $t$ に翌期の配当のニュース $a_{t+1}$ を知り株価に織り込む。経済的には「**配当が株価を決める**」構造。

VAR(2) によるグレンジャー因果性検定（$T=500$）：

| 帰無仮説 | 検定統計量 | P 値 |
|:--|--:|--:|
| 株価 → 配当 の因果性なし | 1189.5 | 0.000 |
| 配当 → 株価 の因果性なし | 1.39 | 0.498 |

グレンジャー因果性は**株価 → 配当**の向きにだけ存在する。予想に基づいて行動する主体がいると，グレンジャー因果性と通常の因果性の向きは**逆になりうる**。

---

# 4.4 インパルス応答関数

**インパルス応答関数** (IRF; impulse response function)：ある変数へのショックが，その変数や他の変数の値に与える影響を**定量的に**分析する。

注意：撹乱項は同時点で相関しうるので，「ある変数だけのショック」の定め方は1つではない。**ショックをどう定めるか（識別）によって，複数の IRF が存在する**。

- 4.4.1 **非直交化** IRF：撹乱項 $\varepsilon_{jt}$ そのものにショックを与える（問題点あり）
- 4.4.2 **直交化** IRF：撹乱項を互いに無相関な成分に分解してからショックを与える

<div class="def">

**定義4.3（非直交化インパルス応答関数）**：$y_{jt}$ の撹乱項 $\varepsilon_{jt}$ だけに1単位（または1標準偏差）のショックを与えたときの $y_{i,t+k}$ の変化を，$y_j$ のショックに対する $y_i$ の **$k$ 期後の非直交化インパルス応答**という。$k$ の関数とみたものを**非直交化インパルス応答関数**という。

</div>

$$
\mathrm{IRF}_{ij}(k):=\frac{\partial y_{i,t+k}}{\partial\varepsilon_{jt}},\qquad k=0,1,2,\dots
$$

---

# 非直交化 IRF の計算例

ある時点の $\varepsilon$ だけを1動かしたときの $y$ の変化を計算する。
$$
\begin{cases}
y_{1t}=-1+0.6y_{1,t-1}+0.3y_{2,t-1}+\varepsilon_{1t}\\
y_{2t}=1+0.1y_{1,t-1}+0.8y_{2,t-1}+\varepsilon_{2t}
\end{cases},\qquad
\boldsymbol\Sigma=\begin{pmatrix}4&1.2\\1.2&1\end{pmatrix}
\tag{4.6}
$$
（(4.7) が $\boldsymbol\Sigma$）。$y_1$ に1単位のショック：

$k=0$：$\mathrm{IRF}_{11}(0)=1,\ \mathrm{IRF}_{21}(0)=0$。$k=1$：$\mathrm{IRF}_{11}(1)=0.6\cdot1+0.3\cdot0=0.6$，$\mathrm{IRF}_{21}(1)=0.1\cdot1+0.8\cdot0=0.1$。$k=2$：$\mathrm{IRF}_{11}(2)=0.6\cdot0.6+0.3\cdot0.1=0.39$，$\mathrm{IRF}_{21}(2)=0.1\cdot0.6+0.8\cdot0.1=0.14$。

一般に $k\geqq1$ で
$$
\begin{aligned}
\mathrm{IRF}_{11}(k)&=0.6\,\mathrm{IRF}_{11}(k-1)+0.3\,\mathrm{IRF}_{21}(k-1)\\
\mathrm{IRF}_{21}(k)&=0.1\,\mathrm{IRF}_{11}(k-1)+0.8\,\mathrm{IRF}_{21}(k-1)
\end{aligned}
\tag{4.8}
$$
**定数項は IRF にまったく影響しない**（ショックによる変化だけを測るため）。

---

# 【補足】VMA 表現と IRF の一般形

定常 VAR($p$) の VMA($\infty$) 表現を
$$
\mathbf y_t=\boldsymbol\mu+\boldsymbol\varepsilon_t+\boldsymbol\Psi_1\boldsymbol\varepsilon_{t-1}+\boldsymbol\Psi_2\boldsymbol\varepsilon_{t-2}+\cdots,\qquad \boldsymbol\Psi_0=\mathbf I_n
$$
とすると，非直交化 IRF は $\boldsymbol\Psi_k$ の $(i,j)$ 成分そのもの：
$$
\mathrm{IRF}_{ij}(k)=\frac{\partial y_{i,t+k}}{\partial\varepsilon_{jt}}=[\boldsymbol\Psi_k]_{ij}
$$
$\boldsymbol\Psi_k$ は (4.8) と同じ形の漸化式
$$
\boldsymbol\Psi_k=\boldsymbol\Phi_1\boldsymbol\Psi_{k-1}+\boldsymbol\Phi_2\boldsymbol\Psi_{k-2}+\cdots+\boldsymbol\Phi_p\boldsymbol\Psi_{k-p}\qquad(\boldsymbol\Psi_0=\mathbf I_n,\ \boldsymbol\Psi_{k}=\mathbf 0\ (k<0))
$$
で求まる（第3章の $\psi_j$ の行列版）。VAR(1) なら $\boldsymbol\Psi_k=\boldsymbol\Phi_1^k$。

**確認**：$\boldsymbol\Phi^2=\begin{pmatrix}0.6&0.3\\0.1&0.8\end{pmatrix}^2=\begin{pmatrix}0.39&0.42\\0.14&0.67\end{pmatrix}$ の第1列が $(0.39,0.14)^\top$ で，前スライドの $k=2$ と一致。

---

# 非直交化 IRF の問題点

非直交化 IRF は，$\varepsilon_{jt}$ **だけ**にショックを与えたときの反応を調べる。しかし撹乱項は同時点で互いに相関している。(4.7) より
$$
\mathrm{Corr}[\varepsilon_{1t},\varepsilon_{2t}]=\frac{1.2}{\sqrt{4\times1}}=0.6
$$
と比較的強い正の相関があり，$\varepsilon_{1t}$ が上昇すれば $\varepsilon_{2t}$ も上昇する可能性が高い。

⇒ 「$\varepsilon_{1t}$ だけが変化し $\varepsilon_{2t}$ は変化しない」という**現実には起こりにくい状況**を調べていることになる。

**解決策**：撹乱項を**互いに無相関な撹乱項に分解**し，その無相関な撹乱項にショックを与える ⇒ 直交化インパルス応答関数。

ただし，撹乱項を互いに無相関な成分に分解する方法は一意ではなく，**何らかの仮定が必要**になる。直交化 IRF では $\boldsymbol\Sigma$ の**三角分解**を用いる。

---

# 4.4.2 直交化インパルス応答関数

<div class="def">

**定義4.4（直交化インパルス応答関数）**：撹乱項の分散共分散行列の三角分解を用いて，撹乱項を互いに無相関な撹乱項（**直交化撹乱項**）に分解する。$y_j$ の直交化撹乱項に1単位または1標準偏差のショックを与えたときの $y_i$ の反応を時間の関数とみたものを，$y_j$ に対する $y_i$ の**直交化インパルス応答関数**という。

</div>

以下，IRF は直交化 IRF を指す。$\boldsymbol\Sigma$ は正定値なので
$$
\boldsymbol\Sigma=\mathbf{ADA}^\top
\tag{4.9}
$$
（$\mathbf A$：対角成分が1の下三角行列，$\mathbf D$：対角行列）と三角分解できる。直交化撹乱項を
$$
\mathbf u_t:=\mathbf A^{-1}\boldsymbol\varepsilon_t
\tag{4.10}
$$
とすると $\mathrm{Var}[\mathbf u_t]=\mathbf A^{-1}\boldsymbol\Sigma(\mathbf A^\top)^{-1}=\mathbf D$ で無相関。$u_{jt}$ は**各変数固有の変動**とみなされ，
$$
\mathrm{IRF}_{ij}(k):=\frac{\partial y_{i,t+k}}{\partial u_{jt}},\qquad k=0,1,2,\dots
\tag{4.11}
$$

---

# コレスキー分解と1標準偏差のショック

1標準偏差のショックを与えたいときは (4.11) に $\sqrt{\mathrm{Var}[u_{jt}]}$ を掛ければよいが，**コレスキー分解**を使って直接計算することもできる。$\mathbf D^{1/2}$ を $u_{jt}$ の標準偏差を並べた対角行列とすると，$\mathbf P:=\mathbf{AD}^{1/2}$ として
$$
\boldsymbol\Sigma=\mathbf{AD}^{1/2}\mathbf D^{1/2}\mathbf A^\top=\mathbf{PP}^\top
\tag{4.12}
$$
これは $\boldsymbol\Sigma$ のコレスキー分解で，$\mathbf P$ を**コレスキー因子**という。
$$
\mathbf v_t:=\mathbf P^{-1}\boldsymbol\varepsilon_t=\mathbf D^{-1/2}\mathbf A^{-1}\boldsymbol\varepsilon_t=\mathbf D^{-1/2}\mathbf u_t
$$
$v_{jt}$ は $u_{jt}$ をその標準偏差で割ったもの（分散1）なので，**$v_{jt}$ に1単位のショック＝$u_{jt}$ に1標準偏差のショック**。

計量分析ソフトは標準で1標準偏差のショックの IRF を出力することが多く，それを直接計算できるコレスキー分解が使われている。VMA 表現を使うと，1標準偏差の直交化 IRF は $\boldsymbol\Psi_k\mathbf P$ の $(i,j)$ 成分。

---

# 直交化 IRF の計算例

(4.6)(4.7) で $\mathbf A=\begin{pmatrix}1&0\\a_{21}&1\end{pmatrix}$，$\mathbf D=\mathrm{diag}(\sigma_1^2,\sigma_2^2)$ とすると，$\mathbf{ADA}^\top=\begin{pmatrix}\sigma_1^2&a_{21}\sigma_1^2\\a_{21}\sigma_1^2&a_{21}^2\sigma_1^2+\sigma_2^2\end{pmatrix}=\boldsymbol\Sigma$ より
$$
4=\sigma_1^2,\quad 1.2=\sigma_1^2a_{21},\quad 1=a_{21}^2\sigma_1^2+\sigma_2^2
\ \Longrightarrow\ \sigma_1=2,\ a_{21}=0.3,\ \sigma_2^2=0.64\ (\sigma_2=0.8)
$$
よって $\varepsilon_{1t}=u_{1t}$，$\varepsilon_{2t}=0.3u_{1t}+u_{2t}$ と分解でき，モデルは
$$
\begin{cases}
y_{1t}=-1+0.6y_{1,t-1}+0.3y_{2,t-1}+u_{1t}\\
y_{2t}=1+0.1y_{1,t-1}+0.8y_{2,t-1}+0.3u_{1t}+u_{2t}
\end{cases},\qquad \mathbf D=\mathrm{Var}[\mathbf u_t]=\begin{pmatrix}4&0\\0&0.64\end{pmatrix}
$$
$u_1$ に1単位のショック：$\mathrm{IRF}_{11}(0)=1$，$\mathrm{IRF}_{21}(0)=0.3$（**非直交化との大きな違い**）。以降は (4.8) と同じ漸化式で
$$
\mathrm{IRF}_{11}(1)=0.6+0.3\times0.3=0.69,\qquad \mathrm{IRF}_{21}(1)=0.1+0.8\times0.3=0.34
$$

---

# 非直交化と直交化の比較（図解）

<img src="assets/ts4-1-irf-example.svg" width="900" />

- 漸化式は同じだが**初期値（$k=0$）が異なる**ので，一般に両者は一致しない
- $y_2$ のショック（右列）では，三角分解の仮定から $u_2$ は同時点の $y_1$ に影響しないので，**両者は一致する**

---

# 再帰的構造

(4.10) を逆に書くと $\boldsymbol\varepsilon_t=\mathbf A\mathbf u_t$。$\mathbf A$ は対角成分1の下三角行列なので
$$
\varepsilon_{1t}=u_{1t},\quad \varepsilon_{2t}=a_{21}u_{1t}+u_{2t},\quad\dots,\quad \varepsilon_{kt}=a_{k1}u_{1t}+\cdots+a_{k,k-1}u_{k-1,t}+u_{kt}
$$
このような構造を**再帰的構造** (recursive structure) という。

- $k<m$ なら，$u_{kt}$ は $\varepsilon_{mt}$ に影響するが，$\varepsilon_{kt}$ は $u_{mt}$ の影響を受けない。
- つまり **$y_k$ 固有のショックは同時点の $y_m$ に影響するが，$y_m$ 固有のショックは同時点の $y_k$ に影響しない**。
- これは，他の変数から同時点の影響を受けにくい変数ほど前にある，つまり**変数が外生性の高い順に並んでいる**ことを意味する。

⇒ 直交化 IRF は再帰的構造を仮定して計算される。そのため，**「前の変数は後の変数のショックに同時点では反応しない」といえる順に変数を並べる**必要がある。

---

# 例4.4：国際株式市場における変数の並べ方

**日次データの場合**：時差があるので自然な順序が見つかる。1日の流れは

日本市場が開いて閉じる → ロンドン市場が開く → ロンドンの終了数時間前にニューヨーク市場が開く

日本市場は他の2市場が開く前に閉まるので，同日の他市場の影響を受けない（外生性が最も高い）。同様にイギリス市場のほとんどの取引はアメリカ市場が開く前 ⇒ **日本，イギリス，アメリカ**の順が最も自然。

**週次・月次データの場合**：時差の役割は小さく，市場の影響力を考える必要がある。
- アメリカの外生性が一番高いことは異論がないだろう
- イギリスと日本の比較は難しい：時価総額を重視すれば日本が上（**アメリカ，日本，イギリス**），国際的な影響力を重視すればイギリスが上（**アメリカ，イギリス，日本**）

---

# 変数の順序に関する注意

- 外生性の高い順序が見つかっても，**再帰的構造はさらに強い仮定**である。週次データで「アメリカが最も外生的」と仮定すると，日本やイギリスのショックが**1週間アメリカ市場にまったく影響しない**ことまで仮定してしまう。
- それでも，直交化 IRF を計算するにはこの仮定が必要である。結果は仮定に左右されることを意識し，できるだけ妥当な順序を探す。
- 複数の順序が考えられる場合は，**複数の順序で試して主要な結果が変わらないことを確認**することが重要。

**順序が影響するもの・しないもの**
- 変数の順序は**係数や $\boldsymbol\Sigma$ の推定には影響しない** （方程式を並べ替えるだけなので）⇒ 情報量規準やグレンジャー因果性検定の結果は変わらない
- 変わるのは直交化撹乱項の計算を使う **IRF と分散分解だけ**

---

# 例4.5：国際株式市場の IRF 分析

例4.3 のデータで，日本・イギリス・アメリカの順（外生性の高い順）の VAR(3) から1標準偏差の IRF を計算。

- 株式市場のショックの影響は**3日後にはほぼ消滅**する（金融市場の情報伝達の速さから自然）
- 再帰的構造より，同日には日本は英米のショックに，イギリスはアメリカのショックに反応しない
- **日本のショック**（約1.1%）：同日のイギリスに0.16%，アメリカに0.08%程度と影響は限定的
- **イギリスのショック**（約0.95%）：翌日の日本を0.41%，同日のアメリカを0.40%程度押し上げる
- **アメリカのショック**（約0.75%の下落）：翌日の日本を0.39%，2日後にさらに0.11%，翌日のイギリスを0.38%程度押し下げる

⇒ イギリスとアメリカの市場が他国に比較的大きな影響力をもつ。

（同様の分析を，4.5 節の[シミュレーション](#48)で行う。）

---

# 4.5 分散分解

**分散分解**も変数間の動学的関係を定量的に分析する：**予測の MSE を各変数固有の撹乱項の寄与に分解**し，ある変数の予測できない変動を説明するのにどの変数が重要かを明らかにする。撹乱項が互いに無相関でないと MSE を各変数の分に分けられないので，直交化撹乱項を使う。したがって，ここでも**再帰的構造の仮定**が必要になる。

<div class="def">

**定義4.5（分散分解）**：$y_i$ の $k$ 期先予測の MSE に対して，$y_j$ の直交化撹乱項 $u_{j,t+1},\dots,u_{j,t+k}$ が寄与する割合を **相対的分散寄与率** (RVC) といい $\mathrm{RVC}_{ij}(k)$ と書く。これを各変数について計算したものを**分散分解**（予測誤差分散分解）という。

</div>

$$
\mathrm{RVC}_{ij}(k):=\frac{\mathrm{MSE}(\hat y_{i,t+k|t})\text{ のうち }y_j\text{ が寄与する部分}}{\mathrm{MSE}(\hat y_{i,t+k|t})}
$$

- 複数の $k$ で求めれば，短期的に重要な変動要因と長期的に重要な変動要因を比べられる
- $k\to\infty$ では MSE は過程の分散に収束するので，**平均的に過程の重要な変動要因**がわかる

---

# 分散分解の計算例：1期先

(4.6)(4.7) を $\mathbf c=(-1,1)^\top$，$\boldsymbol\Phi=\begin{pmatrix}0.6&0.3\\0.1&0.8\end{pmatrix}$，$\mathbf A=\begin{pmatrix}1&0\\0.3&1\end{pmatrix}$ として
$$
\mathbf y_t=\mathbf c+\boldsymbol\Phi\mathbf y_{t-1}+\mathbf A\mathbf u_t
\tag{4.13}
$$
と書く。$\mathbf y_{t+1}=\mathbf c+\boldsymbol\Phi\mathbf y_t+\mathbf A\mathbf u_{t+1}$ (4.14) より，1期先予測は $\hat{\mathbf y}_{t+1|t}=\mathbf c+\boldsymbol\Phi\mathbf y_t$，予測誤差は
$$
\hat{\mathbf e}_{t+1|t}=\mathbf A\mathbf u_{t+1}:\qquad \hat e_{1,t+1|t}=u_{1,t+1},\qquad \hat e_{2,t+1|t}=0.3u_{1,t+1}+u_{2,t+1}
\tag{4.15}
$$
MSE は $\mathrm{MSE}(\hat y_{1,t+1|t})=4$，$\mathrm{MSE}(\hat y_{2,t+1|t})=0.09\times4+0.64=1$。

- $y_1$：予測誤差は $u_1$ だけ ⇒ $\mathrm{RVC}_{11}(1)=1$，$\mathrm{RVC}_{12}(1)=0$（**再帰的構造により常に成立**）
- $y_2$：$\mathrm{RVC}_{21}(1)=\dfrac{0.09\times4}{1}=0.36$，$\mathrm{RVC}_{22}(1)=\dfrac{0.64}{1}=0.64$

---

# 分散分解の計算例：2期先

$\mathbf y_{t+2}=\mathbf c+\boldsymbol\Phi\mathbf c+\boldsymbol\Phi^2\mathbf y_t+\mathbf A\mathbf u_{t+2}+\boldsymbol\Phi\mathbf A\mathbf u_{t+1}$ なので，予測誤差は
$$
\begin{align*}
\hat{\mathbf e}_{t+2|t}&=\mathbf A\mathbf u_{t+2}+\boldsymbol\Phi\mathbf A\mathbf u_{t+1},\qquad \boldsymbol\Phi\mathbf A=\begin{pmatrix}0.69&0.3\\0.34&0.8\end{pmatrix}\\
\hat e_{1,t+2|t}&=u_{1,t+2}+0.69u_{1,t+1}+0.3u_{2,t+1}\\
\hat e_{2,t+2|t}&=0.3u_{1,t+2}+0.34u_{1,t+1}+u_{2,t+2}+0.8u_{2,t+1}
\end{align*}
$$
直交化撹乱項は互いに無相関なので，MSE は各項の分散の和になり
$$
\begin{align*}
\mathrm{RVC}_{11}(2)&=\frac{(1+0.69^2)\times4}{(1+0.69^2)\times4+0.3^2\times0.64}=0.99,\qquad \mathrm{RVC}_{12}(2)=0.01\\
\mathrm{RVC}_{21}(2)&=\frac{(0.3^2+0.34^2)\times4}{(0.3^2+0.34^2)\times4+(1+0.8^2)\times0.64}=0.44,\qquad \mathrm{RVC}_{22}(2)=0.56
\end{align*}
$$

---

# 分散分解の一般形

$n$ 変量 VAR で，$y_i$ の $k$ 期先予測誤差は $\mathbf u_{t+k},\dots,\mathbf u_{t+1}$ の線形和
$$
\hat e_{i,t+k|t}=\sum_{h=1}^{k}\omega^i_{1,t+h}u_{1,t+h}+\cdots+\sum_{h=1}^{k}\omega^i_{n,t+h}u_{n,t+h}
\tag{4.16}
$$
で書ける。$\sigma_l^2:=E[u_{lt}^2]$ とすると，無相関性より
$$
\mathrm{MSE}(\hat y_{i,t+k|t})=\sum_{l=1}^{n}\sigma_l^2\sum_{h=1}^{k}\big(\omega^i_{l,t+h}\big)^2,\qquad
\mathrm{RVC}_{ij}(k)=\frac{\sigma_j^2\sum_{h=1}^{k}(\omega^i_{j,t+h})^2}{\sum_{l=1}^{n}\sigma_l^2\sum_{h=1}^{k}(\omega^i_{l,t+h})^2}
$$

**【補足】VMA 表現による $\omega$**：$\hat{\mathbf e}_{t+k|t}=\sum_{h=0}^{k-1}\boldsymbol\Psi_h\mathbf A\mathbf u_{t+k-h}$ なので，係数 $\omega$ は $\boldsymbol\Psi_h\mathbf A$（＝1単位の直交化 IRF）の成分。1標準偏差の IRF $\boldsymbol\Theta_h:=\boldsymbol\Psi_h\mathbf P$ を使えば
$$
\mathrm{RVC}_{ij}(k)=\frac{\sum_{h=0}^{k-1}[\boldsymbol\Theta_h]_{ij}^2}{\sum_{l=1}^{n}\sum_{h=0}^{k-1}[\boldsymbol\Theta_h]_{il}^2}
$$
と，**IRF の2乗和の比**として計算できる（statsmodels の `fevd` もこの式）。

---

# 分散分解（図解）

<img src="assets/ts4-2-fevd-example.svg" width="1000" />

- $y_1$ の変動はほぼ $y_1$ 自身で説明される（$y_1$ が外生性の高い変数として先に並んでいる）
- $y_2$ の変動に占める $y_1$ の割合は $k=1$ で 36%，$k=2$ で 44%，長期では約61%まで上がる

---

# 例4.6：国際株式市場の分散分解

日本・イギリス・アメリカの順に並べた VAR(3) に基づく分散分解：

- 結果は，再帰的構造による部分を除いて**ほぼ水平**で，予測期間にほとんど依存しない。株式市場は予測が難しく，2期先以降の予測は条件なし期待値とほぼ同じになるため
- **日本**の予期できない変動：イギリスが10.2%，アメリカが9.9%，約80%は日本独自の要因
- **イギリス**：アメリカが13.4%，日本は2.6%のみ
- **アメリカ**：イギリスが22.2%，日本はほとんど説明力なし

⇒ 各国の予期できない変動は，自国独自の要因が80%程度を説明し，残りはイギリスとアメリカの要因が説明する。**日本の株式市場はほとんど説明力をもたない**。

---

# シミュレーションによる再現：グレンジャー因果性

例4.3〜例4.6 を模して，順序 (JP, UK, US) の VAR(1) から日次収益率 $T=1400$ 個を発生：
$$
\boldsymbol\Phi=\begin{pmatrix}-0.05&0.40&0.45\\0&-0.08&0.40\\0&0&-0.05\end{pmatrix},\quad
\mathbf A=\begin{pmatrix}1&0&0\\0.14&1&0\\0.07&0.42&1\end{pmatrix},\quad
\sqrt{\mathbf D}=\mathrm{diag}(1.1,\ 0.95,\ 0.75)
$$
**真の構造**：英米→翌日の日本，米→翌日の英，米には誰も影響しない。

AIC は **VAR(2)** を選択（真は VAR(1)）。グレンジャー因果性検定（$rF$，$r=2$）：

| 帰無仮説 | UK→JP | US→JP | JP→UK | US→UK | JP→US | UK→US |
|:--|--:|--:|--:|--:|--:|--:|
| 検定統計量 | 138.1 | 135.4 | 6.02 | 208.7 | 4.00 | 1.06 |
| P 値 | 0.000 | 0.000 | 0.049 | 0.000 | 0.135 | 0.588 |

真の係数が0の JP→UK が5%水準でぎりぎり棄却された：**5%検定は真の帰無仮説も5%の確率で棄却する**（多重検定にも注意）。

---

# シミュレーションによる再現：インパルス応答関数

<img src="assets/ts4-4-markets-irf.svg" width="880" />

例4.5 と同様に，ショックは1〜2日でほぼ消え，英米のショックが翌日の日本に大きく波及する。

---

# シミュレーションによる再現：分散分解

予測期間10日の分散分解 (%)：

| 変数 ＼ ショック | JP | UK | US |
|:--|--:|--:|--:|
| JP | 72.9 | 19.9 | 7.2 |
| UK | 1.7 | 86.6 | 11.7 |
| US | 0.7 | 23.0 | 76.3 |

- 各国の変動の 7〜9 割は自国固有の要因で，日本は他国をほとんど説明しない（例4.6と同様）。
- **アメリカの変動の23%をイギリスが説明している**が，真のモデルではイギリスからアメリカへの動学的な影響はない。これは同時点の相関（$a_{32}=0.42$）が，**順序で先に並んだイギリスのショックに帰属された**ためである。
- 分散分解の「寄与」は因果的な影響ではなく，**順序の仮定を含んだ数字**である。

---

# statsmodels による VAR 分析

```python
import numpy as np
from statsmodels.tsa.api import VAR
# y: T×3 の配列（列の順序 = 再帰的構造の順序：JP, UK, US）
model = VAR(y)
print(model.select_order(10).summary())      # 次数選択（AIC, BIC, ...）
res = model.fit(maxlags=10, ic="aic")         # AIC 最小の次数で OLS 推定
print(np.abs(res.roots).min() > 1)           # 定常性：(4.3) の解の絶対値 > 1

t = res.test_causality(0, [1], kind="wald")  # UK(1) -> JP(0) のグレンジャー因果性
print(t.test_statistic, t.pvalue)            # rF と P 値
irf = res.irf(10)                            # インパルス応答
print(irf.orth_irfs[1])                      # 直交化 IRF（1標準偏差），k=1
print(irf.irfs[1])                           # 非直交化 IRF（1単位），k=1
fe = res.fevd(10)                            # 分散分解
print(fe.decomp[:, 9, :])                    # [変数, 予測期間, ショック]
```

順序を変えるには列を並べ替えて推定し直す（IRF と分散分解だけが変わる）。`kind="f"` で $F$ 検定になる。

---

# 問題4.4：2変量 VAR(1) の IRF と分散分解

<div class="prob">

**問題4.4**：$y_{1t}=2+0.5y_{1,t-1}+0.4y_{2,t-1}+\varepsilon_{1t}$，$y_{2t}=-3+0.6y_{1,t-1}+0.3y_{2,t-1}+\varepsilon_{2t}$，$\boldsymbol\Sigma=\begin{pmatrix}4&1.2\\1.2&1\end{pmatrix}$ について，(1) $y_2$ の1単位ショックに対する $y_1$ の2期後の非直交化 IRF，(2) $y_1$ の1単位ショックに対する $y_2$ の2期後の非直交化 IRF，(3) $\boldsymbol\Sigma$ の三角分解，(4) $y_1$ の1標準偏差ショックに対する $y_2$ の2期後の IRF，(5) $y_2$ の1標準偏差ショックに対する $y_1$ の2期後の IRF，(6) $y_1$ の1期先予測における $y_2$ の RVC，(7) $y_1$ の2期先予測における $y_2$ の RVC，(8) $y_2$ の2期先予測における $y_1$ の RVC を求めよ。(9) $y_1$ と $y_2$ の順序を入れ替えて (3)〜(8) に答えよ。

</div>

**準備**：$\boldsymbol\Phi=\begin{pmatrix}0.5&0.4\\0.6&0.3\end{pmatrix}$ の固有値は $0.9,\ -0.1$ で定常。
$$
\boldsymbol\Phi^2=\begin{pmatrix}0.49&0.32\\0.48&0.33\end{pmatrix}
$$

---

# 問題4.4 (1)〜(5) の解答

**(1)(2)** 非直交化 IRF は $\boldsymbol\Psi_2=\boldsymbol\Phi^2$ の成分：$\mathrm{IRF}_{12}(2)=0.32$，$\mathrm{IRF}_{21}(2)=0.48$

**(3)** $\boldsymbol\Sigma$ は本文の例と同じなので $\mathbf A=\begin{pmatrix}1&0\\0.3&1\end{pmatrix}$，$\mathbf D=\begin{pmatrix}4&0\\0&0.64\end{pmatrix}$（$\varepsilon_{2t}=0.3u_{1t}+u_{2t}$）

**(4)(5)** 1標準偏差の IRF は $\boldsymbol\Phi^2\mathbf P$，$\mathbf P=\mathbf{AD}^{1/2}=\begin{pmatrix}2&0\\0.6&0.8\end{pmatrix}$：
$$
\boldsymbol\Phi^2\mathbf P=\begin{pmatrix}0.49&0.32\\0.48&0.33\end{pmatrix}\begin{pmatrix}2&0\\0.6&0.8\end{pmatrix}=\begin{pmatrix}1.172&0.256\\1.158&0.264\end{pmatrix}
$$
(4) $y_1$ のショック → $y_2$：**1.158**　(5) $y_2$ のショック → $y_1$：**0.256**

> (4) は「$u_1$ に1標準偏差 (=2)」で，$y_1$ と同時に $y_2$ も $0.6$ 動くことを含む。非直交化 (2) の $0.48\times2=0.96$ より大きい。

---

# 問題4.4 (6)〜(8) の解答

$\boldsymbol\Phi\mathbf A=\begin{pmatrix}0.62&0.4\\0.69&0.3\end{pmatrix}$ より，予測誤差は
$$
\hat e_{1,t+2|t}=u_{1,t+2}+0.62u_{1,t+1}+0.4u_{2,t+1},\qquad
\hat e_{2,t+2|t}=0.3u_{1,t+2}+u_{2,t+2}+0.69u_{1,t+1}+0.3u_{2,t+1}
$$

**(6)** 1期先の $y_1$ の予測誤差は $u_{1,t+1}$ だけ ⇒ $\mathrm{RVC}_{12}(1)=0$（再帰的構造）

**(7)** $\mathrm{MSE}=(1+0.62^2)\times4+0.4^2\times0.64=5.5376+0.1024=5.64$
$$
\mathrm{RVC}_{12}(2)=\frac{0.1024}{5.64}=0.018
$$
**(8)** $\mathrm{MSE}=(0.3^2+0.69^2)\times4+(1+0.3^2)\times0.64=2.2644+0.6976=2.962$
$$
\mathrm{RVC}_{21}(2)=\frac{2.2644}{2.962}=0.764
$$
$\blacksquare$

---

# 問題4.4 (9)：順序を入れ替えた場合

$(y_2,y_1)$ の順では $\boldsymbol\Sigma=\begin{pmatrix}1&1.2\\1.2&4\end{pmatrix}$ となり，**(3)** $\mathbf A=\begin{pmatrix}1&0\\1.2&1\end{pmatrix}$，$\mathbf D=\mathrm{diag}(1,\ 2.56)$（$\mathrm{Var}[u_1]=4-1.2^2=2.56$）

| 問 | 元の順序 $(y_1,y_2)$ | 入れ替え $(y_2,y_1)$ |
|:--|--:|--:|
| (4) $y_1$ の1標準偏差ショック → $y_2$（2期後） | 1.158 | 0.768 |
| (5) $y_2$ の1標準偏差ショック → $y_1$（2期後） | 0.256 | 0.908 |
| (6) $\mathrm{RVC}_{12}(1)$ | 0 | 0.36 |
| (7) $\mathrm{RVC}_{12}(2)$ | 0.018 | 0.433 |
| (8) $\mathrm{RVC}_{21}(2)$ | 0.764 | 0.311 |

誤差の相関が強い（$\mathrm{Corr}=0.6$）ので，**同時点の相関をどちらに帰属させるか**で結果が大きく変わる。先に並べた変数が同時点の相関をすべて「自分のショック」として取り込む。

---

# 変数の順序と IRF（図解：問題4.4）

<img src="assets/ts4-3-ordering.svg" width="1000" />

- 非直交化 IRF（(1)(2)）は順序に依存しないが，直交化 IRF は順序で大きく変わる
- 同時点（$k=0$）では，後に並んだ変数のショックは先に並んだ変数に影響しない（0から始まる）

---

# 4.6 構造 VAR モデル

VAR の各方程式は全変数の**過去**だけを含み，同時点の変数同士の影響は撹乱項の相関に隠れて見えない。**構造 VAR モデル**は同時点の関係も式に含める：
$$
\mathbf B_0\mathbf y_t=\mathbf c+\mathbf B_1\mathbf y_{t-1}+\cdots+\mathbf B_p\mathbf y_{t-p}+\mathbf u_t,\qquad \mathbf u_t\sim\mathrm{W.N.}(\mathbf D)
\tag{4.17}
$$
- $\mathbf B_0$：対角成分が1の $n\times n$ 行列（同時点の関係を捉える），$\mathbf D$：対角行列
- $\mathbf u_t$：**構造撹乱項**（互いに無相関）。(4.17) を**構造形**という

**問題**：構造形は同時方程式モデルなので，説明変数と誤差項が相関し，OLS では**同時方程式バイアス**が生じる。そこで，(4.17) の両辺に $\mathbf B_0^{-1}$ を掛け，右辺が過去の値だけになるようにした**誘導形**を推定する：
$$
\mathbf y_t=\mathbf B_0^{-1}\mathbf c+\mathbf B_0^{-1}\mathbf B_1\mathbf y_{t-1}+\cdots+\mathbf B_0^{-1}\mathbf u_t
=\boldsymbol\phi_0+\boldsymbol\Phi_1\mathbf y_{t-1}+\cdots+\boldsymbol\Phi_p\mathbf y_{t-p}+\boldsymbol\varepsilon_t
\tag{4.18}
$$
$\mathrm{Var}[\boldsymbol\varepsilon_t]=\mathbf B_0^{-1}\mathbf D(\mathbf B_0^{-1})^\top$ なので，$\boldsymbol\varepsilon_t$ の成分は一般に相関する。誘導形は通常の VAR そのもので，OLS で推定できる。

---

# 識別の問題

知りたいのは構造形 (4.17) だが，推定できるのは誘導形であり，**誘導形から構造形が1つに決まるとは限らない**（**識別性**の問題）。パラメータの数を比べると

| | パラメータ | 個数 |
|:--|:--|:--|
| 構造形 | $\mathbf B_0$ の非対角成分，$\mathbf c,\mathbf B_1,\dots,\mathbf B_p$，$\mathbf D$ | $n(n-1)+n(np+1)+n$ |
| 誘導形 | $\boldsymbol\phi_0,\boldsymbol\Phi_1,\dots,\boldsymbol\Phi_p$，$\boldsymbol\Sigma$（対称） | $n(np+1)+n(n+1)/2$ |

**【補足】差の計算**：$n(n-1)+n-\dfrac{n(n+1)}{2}=n^2-\dfrac{n^2+n}{2}=\dfrac{n(n-1)}{2}$

構造形のほうが $n(n-1)/2$ 個多く，誘導形だけでは値が決まらない。1つに決めるには，少なくとも **$n(n-1)/2$ 個の制約**が必要になる。

---

# 識別の問題：何が決まらないのか

- 係数 $\mathbf B_l$ は $\boldsymbol\Phi_l$ と $\mathbf B_0$ から $\mathbf B_l=\mathbf B_0\boldsymbol\Phi_l$ で決まるので，本質的な問題は **$\boldsymbol\Sigma=\mathbf B_0^{-1}\mathbf D(\mathbf B_0^{-1})^\top$ から $\mathbf B_0$ と $\mathbf D$ を決めること**
- $\boldsymbol\Sigma$ の独立な成分は $n(n+1)/2$ 個，$\mathbf B_0$（非対角）と $\mathbf D$ は $n(n-1)+n$ 個 ⇒ 差は同じく $n(n-1)/2$

---

# 再帰的構造 VAR と非再帰的な識別

**再帰的構造 VAR**：最もよく使われる識別方法は，$\mathbf B_0$ を**対角成分1の下三角行列**とすること（上三角部分の $n(n-1)/2$ 個を0とする制約）。

- このとき $\mathbf B_0^{-1}=\mathbf A$（対角成分1の下三角）となり，$\boldsymbol\Sigma=\mathbf{ADA}^\top$ は三角分解 (4.9) そのもの ⇒ **構造撹乱項＝直交化撹乱項**
- つまり，直交化撹乱項で IRF や分散分解を計算することは，**再帰的構造 VAR を使って分析していることと本質的に同じ**

**非再帰的な構造**：下三角以外の制約も使える。経済・ファイナンス理論が示す**短期的・長期的な関係**から，「このショックはこの変数に影響しない」といった制約を導くことが多い。
- 例：Sims (1986)，Blanchard and Quah (1989)（「需要ショックは産出量に長期的な影響を与えない」という長期制約），Gali (1992)，Leeper, et al. (1996)

---

# 問題4.5・問題4.6：実データによる分析

<div class="prob">

**問題4.5**：G7 の日次 MSCI データ（2003年1月〜2008年4月）を用いて，表4.1，図4.1，図4.2 の結果を確認せよ。

**問題4.6**：カナダ・フランス・日本のデータで，(1) 対数差分で株式収益率 (%) を作り，(2) 日本・フランス・カナダの順に並べたときに何が仮定されるか，その妥当性，(3) 週次・月次データならどの順に並べるか，(4) VAR(0)〜VAR(10) から AIC で選択し，(5) フランスに対する日本とカナダのグレンジャー因果性，(6) フランスのショックの日本への影響，(7) カナダの分散分解の意味をまとめよ。

</div>

---

# 問題4.6 (2)(3) の解答

**解答（データに依存しない部分）**：
- **(2)** 再帰的構造：日本固有のショックは同日のフランス・カナダに影響しうるが，逆はない。フランスのショックは同日のカナダに影響しうるが，逆はない。日次では，東京の取引終了後にパリが開き，パリの取引時間の後半にトロントが開くので，時差の観点から**ほぼ妥当**（パリとトロントの取引時間が2時間ほど重なる点は注意）。
- **(3)** 時差の役割は小さく，市場の影響力（規模，国際的な影響力）で決める。時価総額なら日本が最大。ただしカナダはアメリカとの結びつきが強いなど判断は難しいので，**複数の順序で結果が頑健か確かめる**。

（(1)(4)〜(7) は，4.5 節の[シミュレーション](#47)と同じ手順で行えばよい。）

---

# 第4章のまとめ

- **弱定常ベクトル過程**：$\boldsymbol\Gamma_k=\boldsymbol\Gamma^\top_{-k}$。ベクトルホワイトノイズは同時点では相関してよい。
- **VAR($p$)**：$|\mathbf I-\boldsymbol\Phi_1z-\cdots-\boldsymbol\Phi_pz^p|=0$ の解がすべて単位円の外なら定常（VAR(1) なら $\boldsymbol\Phi_1$ の固有値が単位円の内側）。説明変数が共通なので**各式の OLS で推定**できる。パラメータは $n(np+1)+n(n+1)/2$ 個。
- **グレンジャー因果性**：予測に役立つか。VAR では係数がすべて0かの $F$（$rF\sim\chi^2(r)$）検定。通常の因果性とは異なる。
- **インパルス応答関数**：非直交化は撹乱項の相関を無視。直交化は $\boldsymbol\Sigma=\mathbf{ADA}^\top$（コレスキー分解）で**再帰的構造**を仮定し，**変数の順序**に依存する。
- **分散分解**：予測 MSE に占める各直交化撹乱項の割合（IRF の2乗和の比）。
- **構造 VAR**：誘導形から構造形を復元するには $n(n-1)/2$ 個の制約が必要。再帰的構造 VAR ＝直交化 IRF。

> **次回（第5章 単位根過程）**：非定常な過程の性質と単位根検定。
