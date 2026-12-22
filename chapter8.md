---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第8章　状態変化を伴うモデル'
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

### 第8章　状態変化を伴うモデル

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第8章：本章のねらいと全体像

- バブル崩壊，景気循環，税制・金融政策の変化，国際協力や IT の進展 ⇒ 経済・金融データの挙動は**状態**によって大きく変わる
- ARMA や GARCH は，どの時期も同じパラメータに従うと仮定する。本章のモデルは，**状態によってパラメータ自体が変わる**ことを認める

状態の扱い方で2つに大別：
1. **観測可能な変数**で状態が決まる：**閾値モデル**（8.1），**平滑推移モデル**（8.2）
2. **観測不可能な変数**で状態が決まる：**マルコフ転換モデル**（8.3）

AR(1) を例に説明するが，概念的にはこれまでのすべてのモデル（VAR, GARCH など）に適用できる。

> これまでと同様に，**章末問題は本文中の関連する箇所で解答**し，追加の実験は**最後の付録**にまとめる。

---

# 8.1 閾値モデル

**閾値モデル**では，状態変数 $s_t$ がある値（閾値 $c$）を越えているかどうかで，$y_t$ の従うモデルが**切り替わる**。**2状態 TAR(1) モデル**は
$$
\begin{cases}
y_t=\phi_{01}+\phi_{11}y_{t-1}+\sigma_1\varepsilon_t, & s_t<c\\
y_t=\phi_{02}+\phi_{12}y_{t-1}+\sigma_2\varepsilon_t, & s_t\ge c
\end{cases}
\tag{8.1}
$$
$\varepsilon_t\sim\mathrm{iid}(0,1)$（分布を状態に依存させてもよい）。

- $\phi_0$ が変化 → 期待値が変動，$\sigma$ が変化 → 分散が変動，$\phi_1$ が変化 → 自己相関構造が変化（一部だけ変化させてもよい）

**$M$ 状態 TAR(1)**：$-\infty=c_0<c_1<\cdots<c_M=\infty$ として
$$
y_t=\phi_{0k}+\phi_{1k}y_{t-1}+\sigma_k\varepsilon_t,\qquad c_{k-1}\le s_t<c_k,\quad k=1,\dots,M
\tag{8.2}
$$

---

# 状態変数の選択

$s_t$ は，時点 $t-1$ までに値が分かる（$\Omega_{t-1}$ に含まれる）変数なら何でもよい。何が状態を切り替えると考えるかに応じて，経済理論や分析の目的から決める。

- $s_t=y_{t-d}$ や $s_t=\lvert y_{t-d}\rvert$：状態の推移が過去の $y$ 自身で決まる ⇒ **自己励起型閾値 (SETAR) モデル**（Tong, 1990）。$d=1$ が多いが，$d$ を推定してもよい
- **線形トレンド** $s_t=t/T$ や $s_t=t$：標本期間のある時点を過ぎるとモデルが変化 ⇒ **構造変化**を含むモデル（Perron, 2006）

**【補足】SETAR の定常性**：各状態の AR が定常である必要はない。例えば内側の状態が単位根でも，外側の状態が平均回帰的（$\lvert\phi\rvert<1$）なら，$y_t$ は外側に出るたびに引き戻されるので**全体としては定常**になりうる。逆に，各状態が定常でも全体が非定常になる例もある ⇒ 定常性は状態ごとの条件だけでは決まらない。

---

# 閾値モデルの推定

（条件付き）最尤法を用い，(2.34) に基づいて尤度を計算する。$s_t$ は $\Omega_{t-1}$ に含まれるので，$\Omega_{t-1}$ を所与とすると **$t$ 期の状態が確定する**ので $f_{Y_t\mid\Omega_{t-1}}$ は1つに決まる。例：(8.1) で $\varepsilon_t\sim\mathrm{iid}\,N(0,1)$ なら

- $s_t<c$：$N(\phi_{01}+\phi_{11}y_{t-1},\ \sigma_1^2)$ の密度，$s_t\ge c$：$N(\phi_{02}+\phi_{12}y_{t-1},\ \sigma_2^2)$ の密度

**閾値 $c$ の識別**：$s_t=y_{t-1}$ で $y_0,\dots,y_{T-1}$ が 0〜1 の値をとらないなら，$c$ を 0〜1 のどの値にしても対数尤度は同じ。

- 対数尤度が変化するのは $c=y_j$（$j=0,\dots,T-1$）となる値だけ ⇒ $c$ を $y_0$〜$y_{T-1}$ の値で**離散的に動かして**最大化（グリッドサーチ）
- $c$ が両端に近いと，一方の状態の観測値が少なすぎて係数を推定できない。そのため，$c$ の候補から両端の 10〜15% を除く（**トリミング**）

---

# 【補足】閾値の推定の実際

$c$ を固定すれば各状態の係数は OLS で求まる ⇒ 実際は「$c$ ごとに OLS → 残差平方和が最小の $c$」を選ぶ（正規分布なら最尤法と同値）。対数尤度は $c$ について階段状で微分できないので，勾配法は使えない。

---

# 応用例：取引コストと PPP

PPP は対数実質為替レート $q_t$ の単位根検定で検証できる（6.5 節）が，単位根が棄却されず，支持されないことが多い（問題6.5）。

原因の1つは**取引コスト**である。安い国で買い高い国で売る取引（裁定）は，価格差が輸送費などを上回るときにだけ行われる。価格差が小さければ，為替レートは調整されない。

$$
\begin{cases}
q_t=q_{t-1}+\sigma\varepsilon_t, & \lvert q_{t-1}\rvert<c\\
q_t=\phi q_{t-1}+\sigma\varepsilon_t, & \lvert q_{t-1}\rvert\ge c
\end{cases}
\tag{8.3}
$$
- 一定の範囲内では単位根過程（調整なし），範囲を出ると係数 $\phi$ の AR(1) ⇒ $\lvert\phi\rvert<1$ かを調べれば，取引コストを考慮した形で PPP を検証できる
- $c$ の値にも注意：$c$ が大きければ PPP が成立しない範囲が広く，$\lvert\phi\rvert<1$ でも PPP を強く支持するとはいえない
- 調整の非対称性（円高・円安で閾値や速度が違う）を許すなら3状態：$q_{t-1}<c_1$ で $\phi_1$，$c_1\le q_{t-1}<c_2$ で単位根，$q_{t-1}\ge c_2$ で $\phi_2$

---

# 問題8.4 (1)：SETAR による PPP の検証

<div class="prob">

**問題8.4**：問題6.5 のデータで，(1) 円ドルの対数実質為替レート $lrexjp$ で (8.3) の SETAR(1) を推定し，PPP 仮説を支持するか答えよ。(2) ESTAR(1) を推定し，PPP 仮説を支持するか答えよ。(3) カナダとアメリカ，イギリスとアメリカで同様の解析を行え。

</div>

**方針**：データは入手できないため，(8.3) に $c=0.20,\ \phi=0.80,\ \sigma=0.03$ を与えて月次 $T=396$ を発生させる。この設定での ADF 検定の検出力は約 47% しかない（付録の実験3）ので，**ADF が棄却できなかった標本**で手順を示す。

<img src="assets/ts8-3-setar.svg" width="900" />

---

# 問題8.4 (1) の解答

| | ADF（定数あり） | 線形 AR(1) | SETAR (8.3) |
|:--|:-:|:-:|:-:|
| 結果 | 統計量 $-1.89$，P 値 0.336 | $\hat\phi=0.971$ | $\hat c=0.186,\ \hat\phi=0.857\ (0.024)$ |
| 対数尤度 | — | 802.7 | 817.4 |

- ADF では単位根を棄却できず，線形モデルでは PPP は支持されない
- SETAR：$\lvert q_{t-1}\rvert\ge0.186$ で $\hat\phi=0.857$（半減期 $\log0.5/\log0.857\approx4.5$ か月）⇒ **範囲の外では平均回帰** ⇒ 取引コストを考慮した形で PPP を支持
- ただし $\hat c=0.186$ は「均衡から約 19% 以内では調整が起きない」ことを意味し，外側の観測は 41 個（10%）だけ ⇒ PPP の支持は限定的
- **注意**：$H_0:\phi=1$ の $t$ 統計量（$-6.0$）は，$H_0$ の下で $q_t$ が単位根で，かつ $c$ が識別されないため，標準的な分布に従わない ⇒ 棄却点はブートストラップで求める（付録の実験2）
- (3) 他の国でも同じ手順。$\hat c$ の大きさ（取引コストの大きさ）を国間で比較するとよい

---

# 8.2 平滑推移モデル

閾値モデルでは，状態が**一瞬で切り替わる**。しかし，人々の行動や制度の変化が徐々に広がる場合は，状態も徐々に変わると考えるほうが自然である。これを表すのが**平滑推移 (ST) モデル**である（Teräsvirta, 1994）。

**2状態 STAR(1) モデル**：
$$
y_t=(\phi_{01}+\phi_{11}y_{t-1})(1-G(s_t))+(\phi_{02}+\phi_{12}y_{t-1})G(s_t)+\sigma\varepsilon_t,\quad \varepsilon_t\sim\mathrm{iid}(0,1)
\tag{8.4}
$$
- $G(\cdot)$：**推移関数**（$0\le G\le1$），$s_t$：**推移変数**（$t$ 期に既知なら何でもよいが，$y_{t-d}$ や $t/T$ が多い）
- 両極に2つの状態をもち，その間を推移変数と推移関数に応じて**滑らかに**推移
- ロジスティック型 → **LSTAR**，指数型 → **ESTAR**

**ロジスティック型**：$\gamma$ が推移の速度，$c$ が推移の中心
$$
G(s_t;\gamma,c):=\frac{1}{1+\exp(-\gamma(s_t-c))},\qquad\gamma>0
\tag{8.5}
$$

---

# 推移関数の形

<img src="assets/ts8-1-transition.svg" width="980" />

- ロジスティック型（左）：$\gamma=0$ で $G=1/2$（線形モデル），$\gamma=\infty$ で $c$ において 0 から 1 に跳ぶ ⇒ **LSTAR は TAR を特別な場合として含む**。$\gamma,c$ をデータから推定でき，推移の形状をデータから選べる
- 指数型（右）：$G(s_t;\gamma,c):=1-\exp(-\gamma(s_t-c)^2)$。$s_t=c$ で最小値0，$c$ から離れると1に近づく（**$c$ について対称**）⇒ ESTAR は TAR を特別な場合として含まない

---

# 推移関数の選び方と拡張

- $s_t$ に対して**単調な変化**が期待される場合 → ロジスティック型
- ある値からの**乖離幅**で推移が決まる場合 → 指数型（例：PPP では均衡水準からの乖離幅が問題 ⇒ ESTAR が適切）
- 調整の非対称性も考慮したい場合 → **2次ロジスティック関数**
$$
G(s_t;\gamma,c_1,c_2)=\frac{1}{1+\exp(-\gamma(s_t-c_1)(s_t-c_2))},\qquad c_1<c_2,\ \gamma>0
$$

**分散の推移**：$\sigma$ を次のようにすれば，ボラティリティも推移する（推移関数・推移変数は (8.4) と別でもよく，GARCH を使うこともできる）
$$
\sigma_t=\sigma_1(1-G(s_t;\gamma,c))+\sigma_2G(s_t;\gamma,c)
\tag{8.6}
$$

---

# 3状態 STAR と推定

**3状態**：状態1を基準にし，$s_t$ が $c_1$ を越えると状態2との差，$c_2$ を越えると状態3との差が，推移関数を通じて徐々に加わる（$c_1<c_2$）
$$
\begin{aligned}
y_t=\phi_{01}+\phi_{11}y_{t-1}&+[(\phi_{02}-\phi_{01})+(\phi_{12}-\phi_{11})y_{t-1}]\,G_1(s_t;\gamma_1,c_1)\\
&+[(\phi_{03}-\phi_{02})+(\phi_{13}-\phi_{12})y_{t-1}]\,G_2(s_t;\gamma_2,c_2)+\sigma\varepsilon_t
\end{aligned}
$$

**推定**：最尤法。$\Omega_{t-1}$ を所与とすると $s_t$ が確定し，推移関数の値も決まる。(8.4) で正規分布なら
$$
f_{Y_t\mid\Omega_{t-1}}:\ N\!\left((\phi_{01}+\phi_{11}y_{t-1})(1-G(s_t))+(\phi_{02}+\phi_{12}y_{t-1})G(s_t),\ \sigma^2\right)
$$

**【補足】線形性の検定**（Luukkonen, Saikkonen and Teräsvirta, 1988）：$H_0:\gamma=0$ の下では $c$ や $\phi_{\cdot2}$ が識別されない。$G$ を $\gamma=0$ のまわりでテイラー展開すると
$$
y_t=\boldsymbol\beta_0'\mathbf x_t+\boldsymbol\beta_1'\mathbf x_ts_t+\boldsymbol\beta_2'\mathbf x_ts_t^2+\boldsymbol\beta_3'\mathbf x_ts_t^3+e_t,\qquad \mathbf x_t=(1,y_{t-1})'
$$
となり，$\boldsymbol\beta_1=\boldsymbol\beta_2=\boldsymbol\beta_3=\mathbf 0$ の F 検定（LM 検定）で線形性を検定できる。

---

# 問題8.1：2状態 STAR(1) モデル

<div class="prob">

**問題8.1**：株式収益率を次の2状態 STAR(1) でモデル化したとする。
$$
\begin{aligned}
&y_t=(-1+0.5y_{t-1})(1-G(y_{t-1};\gamma,c))+2G(y_{t-1};\gamma,c)+\sigma_t\varepsilon_t,\quad \varepsilon_t\sim\mathrm{iid}(0,1)\\
&\sigma_t=3(1-G(y_{t-1};\gamma,c))+G(y_{t-1};\gamma,c),\qquad G(y_{t-1};\gamma,c)=\frac{1}{1+\exp(-(y_{t-1}-1))}
\end{aligned}
$$
(1) $G=0$ の状態（状態1）のモデルを書け。(2) $G=1$ の状態（状態2）のモデルを書け。(3) $y_{t-1}=0,\pm1,\dots,\pm5$ のとき $y_t$ が従うモデルを書け。(4) 状態1と状態2は株式市場のどのような状態か。

</div>

**解答**：$\gamma=1,\ c=1$ のロジスティック型（推移変数 $y_{t-1}$）。

- (1) 状態1：$y_t=-1+0.5y_{t-1}+3\varepsilon_t$（期待値 $-1/(1-0.5)=-2$，標準偏差3）
- (2) 状態2：$y_t=2+\varepsilon_t$（期待値2，標準偏差1，自己相関なし）

---

# 問題8.1 (3)：各 $y_{t-1}$ でのモデル

$G$ を計算して $y_t=\phi_0+\phi_1y_{t-1}+\sigma_t\varepsilon_t$ の形に整理（$\phi_0=-1+3G$，$\phi_1=0.5(1-G)$，$\sigma_t=3-2G$）：

| $y_{t-1}$ | $-5$ | $-4$ | $-3$ | $-2$ | $-1$ | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ |
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| $G$ | .002 | .007 | .018 | .047 | .119 | .269 | .500 | .731 | .881 | .953 | .982 |
| $\phi_0$ | $-.99$ | $-.98$ | $-.95$ | $-.86$ | $-.64$ | $-.19$ | $.50$ | $1.19$ | $1.64$ | $1.86$ | $1.95$ |
| $\phi_1$ | .499 | .497 | .491 | .476 | .440 | .366 | .250 | .134 | .060 | .024 | .009 |
| 期待値 | $-3.49$ | $-2.97$ | $-2.42$ | $-1.81$ | $-1.08$ | $-0.19$ | $0.75$ | $1.46$ | $1.82$ | $1.95$ | $1.99$ |
| $\sigma_t$ | 2.99 | 2.99 | 2.96 | 2.90 | 2.76 | 2.46 | 2.00 | 1.54 | 1.24 | 1.10 | 1.04 |

例：$y_{t-1}=0$ なら $y_t=-0.19+2.46\varepsilon_t$，$y_{t-1}=1$ なら $y_t=0.50+0.25\times1+2.00\varepsilon_t$

---

# 問題8.1 (4)：状態の解釈

<img src="assets/ts8-2-star-example.svg" width="880" />

- 状態1：期待収益率が負（$-2$），ボラティリティが高い（3），正の自己相関（下落が続く）⇒ **ベア市場**（不安定な下落局面）
- 状態2：期待収益率が高く（2），ボラティリティが低い（1）⇒ **ブル市場**（安定的な上昇局面）
- 前期の収益率が高い（$y_{t-1}>1$）ほどブル市場に近づき，前期が大きく下落するとベア市場に近づく $\blacksquare$

---

# 問題8.4 (2)：ESTAR による PPP の検証

(8.3) の閾値を指数型推移関数に置き換えた ESTAR(1)（推移変数 $q_{t-1}$，$c=0$）：
$$
q_t=q_{t-1}(1-G(q_{t-1}))+\phi q_{t-1}G(q_{t-1})+\sigma\varepsilon_t,\qquad G(q_{t-1})=1-\exp(-\gamma q_{t-1}^2)
$$
**解答**（前の SETAR と同じシミュレーションデータ）：

- **$\phi$ を自由にすると推定が発散**：$\hat\gamma\to0$，$\hat\phi\to-\infty$（$\hat\gamma=10^{-5},\ \hat\phi=-1.8\times10^5$）
  - $\gamma$ が小さいと $G\approx\gamma q_{t-1}^2$ で，非線形項は $(\phi-1)\gamma q_{t-1}^3$ 。式に現れるのは積 $(\phi-1)\gamma$ だけなので，**$\gamma$ と $\phi$ を別々に決められない**

---

# 問題8.4 (2) の解答（続き）

- 実証研究では $\phi=0$（外側で完全に平均回帰）と制約するのが普通（Taylor, Peel and Sarno, 2001）：
$$
q_t=q_{t-1}\exp(-\gamma q_{t-1}^2)+\sigma\varepsilon_t\quad\Rightarrow\quad\hat\gamma=1.82\ (0.45),\ \ \text{対数尤度 }808.6
$$
- 局所的な AR 係数 $\exp(-\hat\gamma q^2)$：$\lvert q\rvert=0.1$ で 0.982，$0.2$ で 0.930，$0.3$ で 0.849 ⇒ **乖離が大きいほど速く平均回帰** ⇒ PPP を（非線形な形で）支持
- 対数尤度は SETAR（817.4）より低い：真のモデルが閾値型なので当然。実データではどちらが適切かを情報量規準などで比較する

---

# STAR モデルの応用例

**Great Moderation**：アメリカでは 1980年代半ばから成長率・インフレ・失業率などの標準偏差が低下（Bernanke, 2004）。**STVAR モデル**：
$$
\begin{aligned}
\mathbf y_t&=(\boldsymbol\phi_{01}+\boldsymbol\Phi_{11}\mathbf y_{t-1}+\cdots+\boldsymbol\Phi_{p1}\mathbf y_{t-p})(1-G(s_t;\gamma,c))\\
&\quad+(\boldsymbol\phi_{02}+\boldsymbol\Phi_{12}\mathbf y_{t-1}+\cdots+\boldsymbol\Phi_{p2}\mathbf y_{t-p})G(s_t;\gamma,c)+\boldsymbol\Sigma_t^{1/2}\boldsymbol\varepsilon_t\\
\boldsymbol\Sigma_t&=\boldsymbol\Sigma_1(1-G(s_t;\gamma,c))+\boldsymbol\Sigma_2G(s_t;\gamma,c)
\end{aligned}
$$
- いつ変化したかを調べたいので推移変数は $s_t=t/T$，分散は一方向に減少したと考えられるので推移関数はロジスティック型を使う
- $\boldsymbol\Sigma_1$（期間の最初頃）と $\boldsymbol\Sigma_2$（最後頃）の比較，各状態のインパルス応答・分散分解の比較，推定した推移関数から変化の時期と形がわかる

**国際金融市場の依存構造の進展**：DCC の代わりに $\mathbf R_t=\mathbf R_1(1-G(s_t))+\mathbf R_2G(s_t)$（Berben and Jansen, 2005；Kumar and Okimoto, 2009）。Okimoto (2009) は DCD の枠組みで，テイル依存に関するコピュラパラメータを最大4状態の ST でモデル化。

---

# 8.3 マルコフ転換モデル

**マルコフ転換 (MS) モデル**：状態が離散的に変化するが，状態を**観測できない変数**としてモデル化（レジーム転換モデルとも）。景気や投資家心理など，観測できない変数に影響されるデータの分析に便利（Hamilton, 1989；Kim and Nelson, 1999）。

$s_t\in\{1,\dots,M\}$。**2状態 MSAR(1) モデル**：
$$
\begin{cases}
y_t=\phi_{01}+\phi_{11}y_{t-1}+\sigma_1\varepsilon_t, & s_t=1\\
y_t=\phi_{02}+\phi_{12}y_{t-1}+\sigma_2\varepsilon_t, & s_t=2
\end{cases}
\tag{8.7}
$$
あるいは $y_t=\phi_0(s_t)+\phi_1(s_t)y_{t-1}+\sigma(s_t)\varepsilon_t$。

状態を観測できないので，その動き方を仮定する。よく使われるのは**マルコフ連鎖**（Hamilton, 1989）で，今期の状態の確率は前期の状態 $s_{t-1}$ だけで決まるとする
$$
P(s_t=j\mid s_{t-1}=i,s_{t-2}=k,\dots)=P(s_t=j\mid s_{t-1}=i)=:p_{ij}\quad(\text{推移確率})
$$

---

# 推移確率行列

$$
\mathbf P:=\begin{pmatrix}p_{11}&p_{21}&\cdots&p_{M1}\\ p_{12}&p_{22}&\cdots&p_{M2}\\ \vdots&\vdots&\ddots&\vdots\\ p_{1M}&p_{2M}&\cdots&p_{MM}\end{pmatrix},\qquad
\mathbf P=\begin{pmatrix}p_{11}&1-p_{22}\\ 1-p_{11}&p_{22}\end{pmatrix}\ (M=2)
\tag{8.8}
$$
- $\mathbf P$ の $(j,i)$ 成分が $p_{ij}$（例：$(2,1)$ 成分は状態1から状態2への確率）。$p_{i1}+\cdots+p_{iM}=1$ ⇒ **各列の和が1**
- $\boldsymbol\xi_t:=(P(s_t=1),\dots,P(s_t=M))'$ とすると $\boldsymbol\xi_{t+1}=\mathbf P\boldsymbol\xi_t$

**マルコフ性はそれほど強い制約ではない**：$s_t$ が $s_{t-1},s_{t-2}$ に依存する2状態モデルも，$s_t^*:=(s_t,s_{t-1})$ の4通りを状態とすれば4状態マルコフ連鎖になる（状態1→状態3 のような移動は起きないので，推移確率行列に制約が必要）。有限次の依存なら必ず書き直せる。

**【補足】期待持続期間**：状態 $i$ に入ってからとどまる期間は幾何分布で，期待値は $1/(1-p_{ii})$（$p_{ii}=0.95$ なら20期）。

---

# 推移確率への制約と拡張

- **吸収状態**：(8.8) で $p_{22}=1$ とすると，一度状態2に移ると二度と状態1に戻らない ⇒ 元に戻らない**恒久的な構造変化**を表せる
  - 制約のない MS モデルと比較して，推移的な変化と恒久的な変化のどちらが適当かを検証できる
  - 複数状態に拡張すれば，複数の構造変化をもつデータの分析に使える（Pesaran et al., 2006；Inoue and Okimoto, 2008）
- **時変推移確率**：推移確率を経済変数のロジスティック関数でモデル化（Diebold et al., 1994；Filardo, 1994）
- **持続期間依存**：$t$ 期の推移確率が各状態の $t$ 期までの持続期間に依存（Durland and McCurdy, 1994）

---

# 8.3.2 MS モデルの推定：混合分布

閾値モデルと違い，**状態が観測できない**ので，$y_t$ がどちらの状態の分布から生じたかが分からない。そこで，各状態の密度を，その状態である確率で加重平均する（**混合分布**）：
$$
\begin{aligned}
f_{Y_t\mid\Omega_{t-1}}(y_t\mid\Omega_{t-1})=\ &P(s_t=1\mid\Omega_{t-1})f(y_t\mid\Omega_{t-1},s_t=1)\\
+\ &P(s_t=2\mid\Omega_{t-1})f(y_t\mid\Omega_{t-1},s_t=2)
\end{aligned}
\tag{8.9}
$$
状態が分かっていれば，$f(y_t\mid\Omega_{t-1},s_t=i)$ は (8.7) からすぐに計算できる。よって，残る問題は確率 $P(s_t=1\mid\Omega_{t-1})$ を求めることである（状態2の確率は1から引けばよい）。

$t=1$ では過去の観測値がないので，長期的に状態1にいる割合を表す**定常確率（エルゴード確率）** を使う：
$$
p_1^*:=P(s_t=1)=\frac{1-p_{22}}{2-p_{11}-p_{22}}
\tag{8.10}
$$

---

# 問題8.2：定常確率

<div class="prob">

**問題8.2**：2状態マルコフ連鎖の定常確率が (8.10) で与えられることを確認せよ。すなわち $p_1^*=p_1^*\times p_{11}+(1-p_1^*)\times(1-p_{22})$ が成立することを確認せよ。

</div>

**解答**：定常確率は $\boldsymbol\xi=\mathbf P\boldsymbol\xi$ を満たす分布。第1成分は
$$
p_1^*=p_1^*p_{11}+(1-p_1^*)(1-p_{22})
$$
（今期状態1 ＝ 前期状態1にとどまる＋前期状態2から移る）。整理すると
$$
p_1^*(1-p_{11})=(1-p_1^*)(1-p_{22})\iff p_1^*(2-p_{11}-p_{22})=1-p_{22}\iff p_1^*=\frac{1-p_{22}}{2-p_{11}-p_{22}}
$$
逆に (8.10) を右辺に代入すると $\{(1-p_{22})p_{11}+(1-p_{11})(1-p_{22})\}/(2-p_{11}-p_{22})=p_1^*$ で成立。$\blacksquare$

---

# 【補足】$M$ 状態マルコフ連鎖の定常確率

定常確率は次のように求められる。$(\mathbf I_M-\mathbf P)\boldsymbol\xi=\mathbf 0$ と $\mathbf 1'\boldsymbol\xi=1$ をまとめて $\mathbf A\boldsymbol\xi=\mathbf e_{M+1}$，$\mathbf A:=\begin{pmatrix}\mathbf I_M-\mathbf P\\ \mathbf 1'\end{pmatrix}$。$\mathbf A$ は $(M+1)\times M$ で列フルランク（エルゴード的な連鎖なら）なので，最小二乗の公式と同じ形で
$$
\boldsymbol\xi=(\mathbf A'\mathbf A)^{-1}\mathbf A'\mathbf e_{M+1}
$$
つまり $(\mathbf A'\mathbf A)^{-1}\mathbf A'$ の第 $M+1$ 列。$\mathbf A\boldsymbol\xi=\mathbf e_{M+1}$ は解をもつので，残差0で厳密に解ける。

- $M=2$ では $(\mathbf I_2-\mathbf P)\boldsymbol\xi=\mathbf 0$ の第1式が $p_1^*(1-p_{11})-(1-p_1^*)(1-p_{22})=0$（問題8.2 の式），第2式はその $-1$ 倍
- $\mathbf I_M-\mathbf P$ は各列の和が0なのでランク $M-1$ 以下 ⇒ 正規化条件 $\mathbf 1'\boldsymbol\xi=1$ を加えて初めて一意に決まる
- 数値計算では $\mathbf P$ の固有値1に対応する固有ベクトルを和が1になるよう基準化してもよい

---

# フィルター化確率と尤度の逐次計算

$y_t$ が観測されると，その値がどちらの状態で出やすいかによって，状態の確率を見直せる。**ベイズの定理**より
$$
P(s_t=1\mid\Omega_t)=\frac{P(s_t=1\mid\Omega_{t-1})f(y_t\mid\Omega_{t-1},s_t=1)}{f_{Y_t\mid\Omega_{t-1}}(y_t\mid\Omega_{t-1})}
\tag{8.11}
$$
$P(s_t=i\mid\Omega_t)$：**フィルター化確率**（$t$ までの情報に基づく $t$ 期の状態確率）。(8.9)(8.11) より，$y_t$ の条件付き密度のうち状態1が寄与する割合と解釈できる。推移確率を掛けて1期先へ：
$$
P(s_{t+1}=1\mid\Omega_t)=P(s_t=1\mid\Omega_t)\times p_{11}+P(s_t=2\mid\Omega_t)\times(1-p_{22})
\tag{8.12}
$$
(8.11)(8.12) を $t=1,\dots,T-1$ と繰り返せば，全時点の $P(s_t=1\mid\Omega_{t-1})$ と対数尤度が求まる（**Hamilton フィルター**）。

**【補足】** (8.11) は $P(s_t=1,y_t\mid\Omega_{t-1})=P(s_t=1\mid\Omega_{t-1})f(y_t\mid\Omega_{t-1},s_t=1)$ を $y_t$ の周辺密度 (8.9) で割ったもの。(8.12) は，$s_{t+1}$ が $\Omega_t$ を所与として $s_t$ だけに依存する（マルコフ性）ことから全確率の公式で得られる。

---

# EM アルゴリズムと平滑化確率

MS モデルはパラメータが多く，対数尤度を直接最大化するのが難しいことがある。そこで，状態を欠測データとみなし，次の2つのステップを繰り返す **EM アルゴリズム**（Dempster et al., 1977；Hamilton, 1990）を使う。

- **E ステップ**：現在のパラメータで各時点の状態確率 $P(s_t=i\mid\Omega_T)$ と $P(s_t=i,s_{t+1}=j\mid\Omega_T)$ を計算
- **M ステップ**：状態確率を重みとした加重平均で更新（正規分布なら閉じた形）
$$
\hat p_{ij}=\frac{\sum_tP(s_t=i,s_{t+1}=j\mid\Omega_T)}{\sum_tP(s_t=i\mid\Omega_T)},\qquad
\hat{\boldsymbol\mu}_i=\frac{\sum_tP(s_t=i\mid\Omega_T)\mathbf y_t}{\sum_tP(s_t=i\mid\Omega_T)}
$$
- 尤度は単調に増加するが**局所解**に収束しうる ⇒ 複数の初期値から回す

**平滑化確率** $P(s_t=i\mid\Omega_T)$：$t$ 期より後も含む全観測値を使って求めた，$t$ 期の状態の確率。いつ不況だったかなどを後から確率で評価でき，状態が変わった時期から原因の見当もつけられる。

---

# 平滑化確率の計算と問題8.3

最後の時点の $P(s_T=1\mid\Omega_T)$ は，フィルター化確率そのものである。そこから時点を1つずつさかのぼり，$t+1$ 期の平滑化確率から $t$ 期の平滑化確率を求める：
$$
\begin{aligned}
P(s_t=1\mid\Omega_T)&=P(s_t=1,s_{t+1}=1\mid\Omega_T)+P(s_t=1,s_{t+1}=2\mid\Omega_T)\\
&=\frac{P(s_{t+1}=1\mid\Omega_T)\,P(s_t=1\mid\Omega_t)\,p_{11}}{P(s_{t+1}=1\mid\Omega_t)}\\
&\quad+\frac{P(s_{t+1}=2\mid\Omega_T)\,P(s_t=1\mid\Omega_t)(1-p_{11})}{P(s_{t+1}=2\mid\Omega_t)}
\end{aligned}
\tag{8.13}
$$
を $t=T-1,\dots,1$ と用いる（**Kim のスムーザー**）。

<div class="prob">

**問題8.3**：(8.13) を確認せよ。

</div>

**解答**（次スライド）

---

# 問題8.3 の解答

$P(s_t=1,s_{t+1}=j\mid\Omega_T)=P(s_{t+1}=j\mid\Omega_T)\,P(s_t=1\mid s_{t+1}=j,\Omega_T)$ と分解する。

**鍵**：$s_{t+1}$ を知っていれば，将来の観測 $y_{t+1},\dots,y_T$ は $s_t$ について追加の情報をもたない（(8.7) のように $y_\tau$ の分布が当期の状態 $s_\tau$ と過去の $y$ だけで決まり，$s_\tau$ がマルコフ連鎖であるため）：
$$
P(s_t=1\mid s_{t+1}=j,\Omega_T)=P(s_t=1\mid s_{t+1}=j,\Omega_t)
$$
右辺をベイズの定理で書き直すと
$$
P(s_t=1\mid s_{t+1}=j,\Omega_t)=\frac{P(s_t=1\mid\Omega_t)\,P(s_{t+1}=j\mid s_t=1)}{P(s_{t+1}=j\mid\Omega_t)}
$$
$P(s_{t+1}=1\mid s_t=1)=p_{11}$，$P(s_{t+1}=2\mid s_t=1)=1-p_{11}$ を代入し，$j=1,2$ を足せば (8.13)。$\blacksquare$

- 分母は (8.12) の1期先予測確率。フィルターの計算時に保存しておく
- 過去の状態にも依存するモデル（Hamilton (1989) の原型）では，$(s_t,s_{t-1})$ の拡大マルコフ連鎖で同じ計算をする

---

# 8.3.3 応用例：国際株式市場のベア市場とブル市場

国際株式市場の依存構造の2つの非対称性（Okimoto, 2008）：
1. 市場が**不安定な時期**（高ボラティリティ）に市場間の相関が高い
2. 株価が**下がるとき**のほうが依存関係が強い

⇒ **ベア市場**（期待収益率が低く不安定，依存が強い）と**ブル市場**（期待収益率が高く安定，依存が比較的弱い）の存在を示唆。**Ang and Bekaert (2002)**：
$$
\mathbf y_t=\boldsymbol\mu(s_t)+\boldsymbol\Sigma^{1/2}(s_t)\boldsymbol\varepsilon_t,\qquad\boldsymbol\varepsilon_t\sim\mathrm{iid}\,N(\mathbf 0,\mathbf I_n)
\tag{8.14}
$$
- ベア・ブル市場の存在は推定値から確認できるが，期待値や相関が2つの状態で等しいという帰無仮説はほとんど棄却できない
- **Okimoto (2008)**：(8.14) をコピュラで拡張し，状態ごとに異なるコピュラを許すと，統計的に支持されたベア・ブル市場が存在し，ベア市場では下側テイルの依存が強い非対称なコピュラの説明力が高い（正規コピュラは棄却）

---

# 問題8.5：2状態 MS モデルの推定

<div class="prob">

**問題8.5**：問題4.5 のデータで，(1) アメリカとイギリスの株式収益率で (8.14) の2状態 MS モデルを推定し，ベア市場とブル市場の存在が確認できるか答えよ。(2) アメリカとイギリス以外の1か国で同様の解析を行え。

</div>

---

# 問題8.5：シミュレーションによる代用

**方針**：データの代わりに，ブル（$\boldsymbol\mu=(1.2,1.0)$，標準偏差 $(3.5,3.8)$，$\rho=0.45$）とベア（$\boldsymbol\mu=(-1.5,-1.2)$，$(6.0,6.5)$，$\rho=0.75$），$p_{11}=0.95,\ p_{22}=0.85$ から月次 $T=480$ を発生させ，自作の EM アルゴリズム（Hamilton フィルター＋Kim スムーザー，21通りの初期値）で推定。

<img src="assets/ts8-4-ms.svg" width="860" />

---

# 問題8.5 の解答

| | $\mu_A$ | $\mu_B$ | $\sigma_A$ | $\sigma_B$ | $\rho$ | $p_{ii}$ | 期待持続期間 |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| 状態1（ブル） | 1.63 | 1.13 | 3.44 | 3.81 | 0.36 (0.08) | 0.942 | 17.2 か月 |
| 状態2（ベア） | $-1.45$ | $-1.09$ | 5.33 | 6.08 | 0.71 (0.08) | 0.805 | 5.1 か月 |

（括弧内はパラメトリック・ブートストラップ100回による標準誤差）

- 期待収益率が高く安定で相関が弱い状態と，期待収益率が負で不安定で相関が強い状態が推定され，**ベア・ブル市場の存在が確認できる**
- 平滑化確率 0.5 で分類すると真の状態と 90.6% 一致。定常確率 $\hat p_1^*=0.771$（真値 0.75）

---

# 問題8.5：検定と解釈上の注意

- 相関の差 $0.35$ の標準誤差は 0.118 ⇒ この標本では有意。ただし実データ（Ang and Bekaert）では**棄却できないことが多い**：ベア市場の観測が少なく，標準誤差が大きいため
- 1状態モデルとの LR 統計量は 42.5。ただし $H_0$ の下で推移確率が識別されないので $\chi^2$ 分布に従わない（Hansen, 1992；Garcia, 1998）
- **局所解と標本依存性**：別の標本（seed 85）では MLE が「短い暴落状態」（$\hat p_{22}=0.54$，ベアの平均 $-6.4$）になった ⇒ 推定値の解釈は慎重に

---

# 第8章のまとめ

- **閾値 (TAR) モデル**：観測可能な $s_t$ が閾値を越えるかで離散的に変化。$c$ はグリッドサーチ＋トリミング。$s_t=y_{t-d}$ で SETAR，$s_t=t/T$ で構造変化
- 取引コストのある PPP：バンド内は単位根，バンド外で平均回帰 (8.3) ⇒ ADF の検出力は低い
- **平滑推移 (STAR) モデル**：ロジスティック型（LSTAR は TAR を含む）と指数型（ESTAR，対称）。$\gamma=0$ で線形 ⇒ テイラー展開による線形性検定
- **マルコフ転換 (MS) モデル**：状態は観測できないマルコフ連鎖。定常確率 $(1-p_{22})/(2-p_{11}-p_{22})$，期待持続期間 $1/(1-p_{ii})$
- 推定：**Hamilton フィルター**（(8.11)(8.12)）で尤度，**Kim スムーザー** (8.13) で平滑化確率，EM アルゴリズム（局所解に注意）
- 状態変化モデルの検定は，$H_0$ の下で識別されないパラメータがあるため**非標準的**（Davies の問題）⇒ ブートストラップ

---

# 付録：追加の実験

本文中で省略した内容をシミュレーションで確認する（コード：`scripts/make_figs_chapter8.py`）。

1. 自作の EM アルゴリズムと statsmodels の比較
2. 閾値の線形性検定：Davies の問題
3. 取引コストのある PPP での ADF 検定の検出力
4. statsmodels によるマルコフ転換モデルの推定コード

---

# 実験1：自作 EM と statsmodels の比較

1変量の2状態 MS モデル（$\mu=(0.8,-1.0)$，$\sigma=(1.0,2.5)$，$p_{11}=0.97,\ p_{22}=0.90$，$T=600$）を，問題8.5 で使った自作の EM と statsmodels の `MarkovRegression`（準ニュートン法による直接最大化）で推定：

| | 対数尤度 | $\mu_1$ | $\mu_2$ | $\sigma_1$ | $\sigma_2$ | $p_{11}$ | $p_{22}$ |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| 自作 EM | $-1012.626$ | 0.794 | $-1.136$ | 1.029 | 2.409 | 0.978 | 0.910 |
| statsmodels | $-1012.622$ | 0.794 | $-1.140$ | 1.029 | 2.409 | 0.979 | 0.909 |

- 両者はほぼ一致 ⇒ Hamilton フィルター (8.11)(8.12) と Kim スムーザー (8.13) の実装を確認
- EM は対数尤度の増加が小さくなると止めるので，最後の桁がわずかに異なる
- statsmodels の推移確率 `p[1->0]` は $P(s_t=0\mid s_{t-1}=1)=1-p_{22}$ と表示される点に注意（状態番号は0始まり）

---

# 実験2：閾値の線形性検定（Davies の問題）

$H_0$：線形 AR(1)（$y_t=0.5y_{t-1}+\varepsilon_t$，$T=200$）vs $H_1$：2状態 SETAR（定数と係数が変化，$s_t=y_{t-1}$）。$c$ を 15〜85% 分位点で動かした F 統計量の最大値（sup-F）の分布を1000回のシミュレーションで求める：

<img src="assets/ts8-5-supF.svg" width="650" />

- $c$ が既知なら F 統計量（×自由度）は $\chi^2(2)$（95%点 5.99）。sup-F の95%点は **10.72**
- $\chi^2(2)$ の棄却点を使うと，$H_0$ が正しくても **36.6%** で棄却 ⇒ 見せかけの非線形性
- $H_0$ の下で $c$ が識別されないため（Davies, 1987）。Hansen (1996) のブートストラップで P 値を求める

---

# 実験3：取引コストがある場合の ADF 検定の検出力

(8.3) で $\phi=0.8,\ \sigma=0.03$，$T=396$（月次33年）とし，バンド幅 $c$ を変えて ADF 検定（定数あり，ラグは AIC）の5%棄却率を200回のシミュレーションで計算：

| バンド幅 $c$ | 0.1 | 0.2 | 0.3 |
|:--|:-:|:-:|:-:|
| ADF の棄却率 | 0.990 | 0.465 | 0.195 |

- PPP が（バンドの外で）成立していても，取引コストが大きいと ADF 検定はほとんど PPP を支持しない
- バンド内では単位根なので，標本のほとんどがバンド内にあると線形モデルでは単位根に見える
- 本文の問題8.4 は $c=0.2$ で ADF が棄却できなかった標本の例。SETAR を推定すると，外側の観測が 10% しかなくても平均回帰が検出できた
- 第6章の実験5（PPP 型システムの検出力）とあわせて，「PPP は棄却されやすい」という実証結果の解釈には注意が必要

---

# 実験4：statsmodels による MS モデルの推定

```python
import numpy as np
from statsmodels.tsa.regime_switching.markov_regression import MarkovRegression
from statsmodels.tsa.regime_switching.markov_autoregression import MarkovAutoregression

# 2状態, 平均と分散が切り替わるモデル（1変量）
res = MarkovRegression(y, k_regimes=2, switching_variance=True).fit()
print(res.summary())
print(res.expected_durations)                   # 1/(1-p_ii)
smoothed = res.smoothed_marginal_probabilities  # P(s_t=i | Omega_T)
filtered = res.filtered_marginal_probabilities  # P(s_t=i | Omega_t)

# MSAR(1)：(8.7) の形（AR 係数・分散も切り替える）
res_ar = MarkovAutoregression(y, k_regimes=2, order=1,
                              switching_ar=True, switching_variance=True).fit()
```
- statsmodels の MS は1変量のみ。多変量の (8.14) は，問題8.5 のように EM を自作する（`ms_em` 関数，約50行）
- 局所解を避けるため `fit(search_reps=20)` で複数の初期値を試すとよい
