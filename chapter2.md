---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第2章　ARMA 過程'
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

### 第2章　ARMA 過程

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第2章：本章のねらいと全体像

1変量の時系列データを分析するための最も基本的なモデルである**自己回帰移動平均 (ARMA) 過程**を学ぶ。後の章のモデルの多くは ARMA モデルを基に作られている（VAR は AR の多変量版，ARMA の係数を時変にすると平滑推移・マルコフ転換モデル）。

- **2.1 ARMA 過程の性質**：MA・AR・ARMA 過程の期待値・自己共分散・自己相関
- **2.2 定常性と反転可能性**：AR 過程が定常になる条件，MA 過程を1つに選ぶ基準
- **2.3 推定**：最小2乗法 (OLS) と最尤法
- **2.4 モデルの選択**：偏自己相関，情報量規準 (AIC, SIC)，モデルの診断

> これまでと同様に，**章末問題は本文中の関連する箇所で解答**し，シミュレーションなどの実験も関連する箇所で示す。詳細な議論は Hamilton (1994) を参照。

---

# 2.1 自己相関をモデル化する2つの方法

第1章で見たように，経済・ファイナンスデータには自己相関をもつものが多い。1次の自己相関（$y_t$ と $y_{t-1}$ の相関）を例に，モデル化の方法を2つ考える。

**方法1：共通の成分を含める**（$a,b,c$ は互いに無相関な確率変数）
$$
\begin{cases} y_t=a+b\\ y_{t-1}=b+c\end{cases}
\qquad\Rightarrow\quad \text{共通の成分 } b \text{ を通じて相関が生じる}
$$

**方法2：$y_t$ のモデルに $y_{t-1}$ を含める**（$a$ は係数，$b$ は確率変数）
$$
y_t=ay_{t-1}+b
\qquad\Rightarrow\quad y_t \text{ と } y_{t-1} \text{ が相関をもつのは明らか}
$$

前者が**移動平均 (MA) 過程**，後者が**自己回帰 (AR) 過程**の考え方である。両者を組み合わせたものが **ARMA 過程**。

---

# 2.1.1 MA 過程：MA(1) 過程の定義

**移動平均 (MA) 過程** (moving average process) は，ホワイトノイズを拡張したものであり，**ホワイトノイズの線形和**で表される。

<div class="def">

**定義（MA(1) 過程）**：
$$
y_t=\mu+\varepsilon_t+\theta_1\varepsilon_{t-1},\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.1}
$$
を **1次 MA 過程**（MA(1) 過程）といい，$y_t\sim\mathrm{MA}(1)$ と書く。

</div>

- (1.8) のモデル $y_t=\mu+\varepsilon_t$ に $\theta_1\varepsilon_{t-1}$ を加えた形。$y_{t-1}=\mu+\varepsilon_{t-1}+\theta_1\varepsilon_{t-2}$ と**共通項 $\varepsilon_{t-1}$** をもつので，1次の自己相関が生じる。
- 追加されたパラメータ $\theta_1$ が1次自己相関の強さを決める。
- MA 過程の確率的変動はすべて $\varepsilon_t$ で決まる（まず $\varepsilon$ が決まり，続いて $y$ が順次決まる）。このため $\varepsilon$ を**撹乱項**という。

---

# 例2.1：MA(1) 過程の値の計算

$$
y_t=1+\varepsilon_t+0.5\varepsilon_{t-1},\qquad \varepsilon_t\sim\mathrm{W.N.}(1)
$$
において，撹乱項の実現値が次のように得られたとする。

| $t$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| $\varepsilon_t$ | 0.5 | −2.1 | 0.9 | −0.2 | −0.5 | 0.3 | −0.4 | 0.8 | 2.2 | −0.6 | 0.8 |
| $y_t$ | — | −0.85 | 0.85 | 1.25 | 0.4 | 1.05 | 0.75 | 1.6 | 3.6 | 1.5 | 1.5 |

例えば
$$
y_1=1+\varepsilon_1+0.5\varepsilon_0=1-2.1+0.25=-0.85,\qquad
y_8=1+2.2+0.5\cdot0.8=3.6
$$

> $y_1$ の計算には1期前の撹乱項 $\varepsilon_0$ が必要になる。一方，$y_t$ の式に $y_{t-1}$ は含まれないので，次項の AR 過程で必要になる $y_0$ は，MA 過程では不要である。

---

# MA(1) 過程から発生させたデータ（図解）

<img src="assets/ts2-1-ma1-sim.svg" width="1080" />

- すべての場合で，系列は $\mu$ の周りを変動している
- $\theta_1$ が大きいほど（(f)→(a) の順に）隣り合う値が近くなりやすく，グラフが**滑らか**になる

---

# MA(1) 過程の期待値と分散

**期待値**：ホワイトノイズの性質 (1.6) より
$$
E[y_t]=E[\mu]+E[\varepsilon_t]+\theta_1E[\varepsilon_{t-1}]=\mu
$$

**分散**：ホワイトノイズの性質 (1.7)（$\mathrm{Cov}[\varepsilon_t,\varepsilon_{t-1}]=0$）より
$$
\begin{aligned}
\gamma_0=\mathrm{Var}[y_t]&=\mathrm{Var}[\varepsilon_t]+\theta_1^2\mathrm{Var}[\varepsilon_{t-1}]+2\theta_1\mathrm{Cov}[\varepsilon_t,\varepsilon_{t-1}]\\
&=(1+\theta_1^2)\sigma^2
\end{aligned}
$$

MA(1) 過程の分散は，撹乱項の分散より $\theta_1^2\sigma^2$ だけ**大きくなる**（図1.3(a) より図2.1(a) の変動幅が大きいことと整合）。

---

# MA(1) 過程の自己共分散と自己相関

**1次自己共分散**：$\varepsilon$ の自己共分散が0であることを使うと
$$
\begin{aligned}
\gamma_1&=\mathrm{Cov}[\mu+\varepsilon_t+\theta_1\varepsilon_{t-1},\ \mu+\varepsilon_{t-1}+\theta_1\varepsilon_{t-2}]\\
&=\underbrace{\mathrm{Cov}[\varepsilon_t,\varepsilon_{t-1}]}_{0}+\underbrace{\mathrm{Cov}[\varepsilon_t,\theta_1\varepsilon_{t-2}]}_{0}+\theta_1\underbrace{\mathrm{Cov}[\varepsilon_{t-1},\varepsilon_{t-1}]}_{\sigma^2}+\underbrace{\mathrm{Cov}[\theta_1\varepsilon_{t-1},\theta_1\varepsilon_{t-2}]}_{0}=\theta_1\sigma^2
\end{aligned}
$$
よって MA(1) 過程の1次自己相関は
$$
\rho_1=\frac{\gamma_1}{\gamma_0}=\frac{\theta_1}{1+\theta_1^2}
\tag{2.2}
$$

**2次以降**：$k\geqq2$ では $y_t$ と $y_{t-k}$ に共通の $\varepsilon$ がないので $\gamma_k=0$，$\rho_k=0$。

⇒ 期待値・自己共分散が $t$ に依存しないので，**MA(1) 過程はパラメータの値にかかわらず常に定常**。

---

# 【補足】MA(1) 過程の1次自己相関は $1/2$ を超えない

<div class="prop">

**命題**：任意の $\theta_1$ に対して $|\rho_1|=\dfrac{|\theta_1|}{1+\theta_1^2}\leqq\dfrac12$。等号は $\theta_1=\pm1$ のとき。

</div>

**証明**：$(1-|\theta_1|)^2\geqq0$ を展開すると $1+\theta_1^2\geqq2|\theta_1|$。両辺を $2(1+\theta_1^2)>0$ で割ればよい。$\blacksquare$

- したがって，**1次自己相関の絶対値が $1/2$ より大きい過程は MA(1) ではモデル化できない**。
- $\theta_1$ が大きいほどグラフが滑らかになるのは $|\theta_1|\leqq1$ の範囲のみ。$\theta_1$ と $1/\theta_1$ は同じ $\rho_1$ を与える：
$$
\frac{1/\theta_1}{1+1/\theta_1^2}=\frac{\theta_1}{\theta_1^2+1}
$$
この「同じ自己相関をもつ MA 過程が複数ある」問題は 2.2.2 項（反転可能性）で扱う。

---

# MA($q$) 過程

$q$ 期前までのホワイトノイズを含めれば，$q$ 次までの自己相関を表せる。

<div class="def">

**定義（MA($q$) 過程）**：
$$
y_t=\mu+\varepsilon_t+\theta_1\varepsilon_{t-1}+\theta_2\varepsilon_{t-2}+\cdots+\theta_q\varepsilon_{t-q},\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.3}
$$

</div>

<div class="thm">

**定理2.1（MA($q$) 過程の性質）**：$\theta_0:=1$ とおくと，MA($q$) 過程 (2.3) は

1. $E[y_t]=\mu$
2. $\gamma_0=\mathrm{Var}[y_t]=(1+\theta_1^2+\theta_2^2+\cdots+\theta_q^2)\sigma^2$
3. $\gamma_k=(\theta_k+\theta_1\theta_{k+1}+\cdots+\theta_{q-k}\theta_q)\sigma^2\ (1\leqq k\leqq q)$，$\ \gamma_k=0\ (k\geqq q+1)$
4. MA 過程は**常に定常**である
5. $\rho_k=\dfrac{\theta_k+\theta_1\theta_{k+1}+\cdots+\theta_{q-k}\theta_q}{1+\theta_1^2+\cdots+\theta_q^2}\ (1\leqq k\leqq q)$，$\ \rho_k=0\ (k\geqq q+1)$

</div>

---

# 【補足】定理2.1の証明

$\theta_0:=1$ とおくと $y_t-\mu=\sum_{i=0}^{q}\theta_i\varepsilon_{t-i}$。期待値は $E[\varepsilon_{t-i}]=0$ より $\mu$。

$k\geqq0$ について，共分散の双線形性とホワイトノイズの性質 (1.7) より
$$
\gamma_k=\sum_{i=0}^{q}\sum_{j=0}^{q}\theta_i\theta_j\,E[\varepsilon_{t-i}\varepsilon_{t-k-j}]
$$
期待値が $0$ でないのは $t-i=t-k-j$，すなわち $i=j+k$ のときだけで，その値は $\sigma^2$。$i=j+k\leqq q$ より $j=0,\dots,q-k$ なので
$$
\gamma_k=\sigma^2\sum_{j=0}^{q-k}\theta_j\theta_{j+k}=(\theta_k+\theta_1\theta_{k+1}+\cdots+\theta_{q-k}\theta_q)\sigma^2
$$
- $k=0$ とすれば (2)，$k\geqq q+1$ では和が空になり $\gamma_k=0$。
- (1)〜(3) はいずれも $t$ に依存しないので (4)，(3) を (2) で割れば (5)。$\blacksquare$

---

# 問題2.3：MA(2) 過程の自己共分散

<div class="prob">

**問題2.3**：MA(2) 過程 $y_t=\mu+\varepsilon_t+\theta_1\varepsilon_{t-1}+\theta_2\varepsilon_{t-2}$，$\varepsilon_t\sim\mathrm{W.N.}(\sigma^2)$ について，(1) $E[y_t]$，(2) $\gamma_0$，(3) $\gamma_1$，(4) $\gamma_2$ を求め，(5) $k\geqq3$ で $\gamma_k=0$ を確認せよ。

</div>

**解答**：定理2.1で $q=2$ とした場合。$\varepsilon$ の異時点の共分散が0であることだけを使う。

1. $E[y_t]=\mu$
2. $\gamma_0=(1+\theta_1^2+\theta_2^2)\sigma^2$
3. $\gamma_1=\mathrm{Cov}[\theta_1\varepsilon_{t-1}+\theta_2\varepsilon_{t-2},\ \varepsilon_{t-1}+\theta_1\varepsilon_{t-2}]=(\theta_1+\theta_1\theta_2)\sigma^2$
4. $\gamma_2=\mathrm{Cov}[\theta_2\varepsilon_{t-2},\ \varepsilon_{t-2}]=\theta_2\sigma^2$
5. $k\geqq3$ では $y_t$ は $\varepsilon_t,\varepsilon_{t-1},\varepsilon_{t-2}$，$y_{t-k}$ は $\varepsilon_{t-k},\dots,\varepsilon_{t-k-2}$ からなり，共通の項がないので $\gamma_k=0$ $\blacksquare$

---

# MA 過程のコレログラム（図解）

<img src="assets/ts2-2-ma-acf.svg" width="1080" />

- MA(1)（(a)(b)）は1次のみ，MA(2)（(c)〜(f)）は2次までの自己相関をもち，その後は0
- (c)：$\rho_1=\dfrac{0.8+0.8\cdot0.3}{1+0.64+0.09}\approx0.60$，$\rho_2=\dfrac{0.3}{1.73}\approx0.17$（定理2.1(5) と一致）

---

# MA($q$) 過程の問題点

**重要な性質**：MA 過程は**常に定常**であり，MA($q$) 過程の **$q+1$ 次以降の自己相関は0**（定理2.1 (4)(5)）。

一方で，次のような問題もある。

- $q$ 次までの自己相関を表すには $q$ 個のパラメータが必要である。**長期間にわたる自己相関**を表そうとするとパラメータが多くなり，限られたデータでは1つ1つの推定精度が下がる。
- 現在の値が，観測できないホワイトノイズの線形和で表される。そのため，何が $y_t$ を動かしているのかを，観測できるデータと結びつけて**解釈するのが難しい**。
- 推定や予測の際に，観測できない $\varepsilon_t$ の値をデータから計算し直す必要があり，**手順が複雑**になる。

これらが大きな問題となる場合には，観測できる過去の値そのもので現在の値を説明する，次の**自己回帰過程**を用いればよいことがある。

---

# 2.1.2 AR 過程：AR(1) 過程の定義

**自己回帰 (AR) 過程** (autoregressive process) は，現在の値を**自分自身の過去の値**で説明する（過去の値に回帰する）形の過程である。

<div class="def">

**定義（AR(1) 過程）**：
$$
y_t=c+\phi_1y_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.4}
$$
を **1次 AR 過程**（AR(1) 過程）といい，$y_t\sim\mathrm{AR}(1)$ と書く。

</div>

- (1.8) のモデルに $\phi_1y_{t-1}$ を加えた形。$\phi_1$ が**定常性**や**自己相関の強さ**を決める。
- 確率的変動は撹乱項 $\varepsilon_t$ で決まる点は MA 過程と同じ。
- ただし，$y_1$ の計算に $y_0$ が必要なので，**初期値 $y_0$ をどう決めるか**が問題になる。$y$ の条件なし分布が定まっていればその分布に従う確率変数，定まっていなければ定数とすることが多い。過程が定常なら初期値の影響は時間とともに消えるので，大きな問題にはならない。

---

# 例2.2：AR(1) 過程の値の計算

$$
y_t=1+0.5y_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(1),\qquad y_0=0
$$
において，例2.1と同じ $\varepsilon_1,\dots,\varepsilon_{10}$ が得られたとする。

| $t$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| $\varepsilon_t$ | −2.1 | 0.9 | −0.2 | −0.5 | 0.3 | −0.4 | 0.8 | 2.2 | −0.6 | 0.8 |
| $y_t$ | −1.1 | 1.35 | 1.48 | 1.24 | 1.92 | 1.56 | 2.58 | 4.49 | 2.64 | 3.12 |

$$
y_1=1+0.5\cdot0-2.1=-1.1,\qquad y_2=1+0.5\cdot(-1.1)+0.9=1.35
$$

> 例2.1（MA）と比べて，$\varepsilon_8=2.2$ の影響が $y_9,y_{10}$ にも残っている（MA(1) では $y_9$ までしか影響しない）。

---

# AR(1) 過程から発生させたデータ（図解）

<img src="assets/ts2-3-ar1-sim.svg" width="1080" />

(a) $\phi_1=0.8$，(e) $\phi_1=1$，(f) $\phi_1=1.1$ は $\phi_1$ だけが違う。しかし，(a) は一定の水準の周りを変動するのに対し，(e)(f) は水準が上昇し続ける。

---

# AR(1) 過程の定常性

前ページの (a) と (e)(f) の違いは，過程が**定常**かどうかである。モデルは順に

$$
\begin{align}
y_t&=2+0.8y_{t-1}+\varepsilon_t \tag{2.5}\\
y_t&=2+y_{t-1}+\varepsilon_t \tag{2.6}\\
y_t&=2+1.1y_{t-1}+\varepsilon_t \tag{2.7}
\end{align}
$$
（いずれも $\varepsilon_t\sim\mathrm{iid}\,N(0,1)$）であり，(2.5) は定常だが (2.6)(2.7) は定常ではない。

- MA 過程と異なり，**AR 過程が定常かどうかはパラメータの値に依存する**。AR(1) 過程は $|\phi_1|<1$ のとき定常（一般の条件は 2.2.1 項）。
- (2.6) は**単位根過程**（第5章），(2.7) のように指数的に上昇する過程は**爆発的** (explosive) といい，バブルのモデルに使われることがある。

定常でないと期待値や分散が時点によって変わってしまうので，以下では $|\phi_1|<1$ を仮定する。

---

# AR(1) 過程の期待値と分散

**期待値**：(2.4) の両辺の期待値をとると $E[y_t]=c+\phi_1E[y_{t-1}]$。定常なら $\mu=E[y_t]=E[y_{t-1}]$ なので
$$
\mu=c+\phi_1\mu\quad\Longrightarrow\quad \mu=\frac{c}{1-\phi_1}
$$
図2.3(a) は定数項が2でも $\mu=2/(1-0.8)=10$ の周りを変動する。**期待値は定数項 $c$ と一致しない**。

**分散**：撹乱項 $\varepsilon_t$ は過去の $y$ と無相関なので $\mathrm{Cov}[y_{t-1},\varepsilon_t]=0$。よって
$$
\mathrm{Var}[y_t]=\phi_1^2\mathrm{Var}[y_{t-1}]+\sigma^2
$$
定常なら $\gamma_0=\mathrm{Var}[y_t]=\mathrm{Var}[y_{t-1}]$ なので
$$
\gamma_0=\frac{\sigma^2}{1-\phi_1^2}
$$

---

# AR(1) 過程の自己相関：ユール・ウォーカー方程式

$k\geqq1$ のとき，$\varepsilon_t$ は $y_{t-k}$ と無相関なので
$$
\gamma_k=\mathrm{Cov}[\phi_1y_{t-1}+\varepsilon_t,\ y_{t-k}]=\phi_1\mathrm{Cov}[y_{t-1},y_{t-k}]+\mathrm{Cov}[\varepsilon_t,y_{t-k}]=\phi_1\gamma_{k-1}
$$
両辺を $\gamma_0$ で割ると**ユール・ウォーカー方程式** (Yule-Walker equation)
$$
\rho_k=\phi_1\rho_{k-1}
\tag{2.8}
$$
を得る。$\rho_0=1$ から逐次的に
$$
\rho_k=\phi_1\rho_{k-1}=\phi_1^2\rho_{k-2}=\cdots=\phi_1^k\rho_0=\phi_1^k
$$

- **自己相関は，AR 過程と同じ係数 $\phi_1$ の差分方程式**（現在の値を過去の値で表す式）**に従う**。
- $|\phi_1|<1$ なので自己相関の絶対値は**指数的に減衰**。$\phi_1>0$ なら単調に，$\phi_1<0$ なら符号を変えながら（振動しながら）減衰する。
- $\theta_1=\phi_1=0.8$ のとき，$\rho_1$ は AR(1) が $0.8$，MA(1) が $0.49$。AR(1) は2次以降の自己相関も正で，離れた時点の値も近くなりやすいので，グラフがより滑らかになる。

---

# AR($p$) 過程

<div class="def">

**定義（AR($p$) 過程）**：AR(1) の自己相関は $\rho_k=\phi_1^k$ という形に限られる。より多様な形を表せるように，$p$ 期前までの値を含めたものを **AR($p$) 過程**という。
$$
y_t=c+\phi_1y_{t-1}+\phi_2y_{t-2}+\cdots+\phi_py_{t-p}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.9}
$$

</div>

<div class="thm">

**定理2.2（定常 AR($p$) 過程の性質）**：

1. $\mu=E[y_t]=\dfrac{c}{1-\phi_1-\phi_2-\cdots-\phi_p}$ $\qquad(2.10)$
2. $\gamma_0=\mathrm{Var}[y_t]=\dfrac{\sigma^2}{1-\phi_1\rho_1-\phi_2\rho_2-\cdots-\phi_p\rho_p}$
3. $\gamma_k,\rho_k$ は AR と同じ係数の $p$ 次差分方程式（**ユール・ウォーカー方程式**）に従う：$\gamma_k=\phi_1\gamma_{k-1}+\cdots+\phi_p\gamma_{k-p}$ (2.11)，$\rho_k=\phi_1\rho_{k-1}+\cdots+\phi_p\rho_{k-p}$ (2.12)，$k\geqq1$
4. AR 過程の自己相関は指数的に減衰する

</div>

---

# 【補足】定理2.2 (1)〜(3) の証明

**(1)**：(2.9) の期待値をとり $E[y_{t-i}]=\mu$ を使うと $\mu=c+(\phi_1+\cdots+\phi_p)\mu$。**(3)**：(1) より $c=\mu(1-\sum\phi_i)$ なので，(2.9) は偏差の形で
$$
y_t-\mu=\phi_1(y_{t-1}-\mu)+\cdots+\phi_p(y_{t-p}-\mu)+\varepsilon_t
$$
と書ける。両辺に $(y_{t-k}-\mu)$ を掛けて期待値をとる。$k\geqq1$ なら $E[\varepsilon_t(y_{t-k}-\mu)]=0$ なので
$\gamma_k=\phi_1\gamma_{k-1}+\cdots+\phi_p\gamma_{k-p}\ (k\geqq1)$。$\gamma_0$ で割れば (2.12)。

**(2)**：$k=0$ では $E[\varepsilon_t(y_t-\mu)]=E[\varepsilon_t^2]=\sigma^2$ が残るので，$\gamma_{-i}=\gamma_i$ を使って
$$
\gamma_0=\phi_1\gamma_1+\cdots+\phi_p\gamma_p+\sigma^2=\gamma_0(\phi_1\rho_1+\cdots+\phi_p\rho_p)+\sigma^2
$$
これを $\gamma_0$ について解けばよい。$\blacksquare$

> 自己共分散と自己相関は同じ差分方程式に従うが，初期値が異なるので一般に同じ値にはならない。

---

# 例2.3：AR(2) 過程のユール・ウォーカー方程式

AR(2) 過程では (2.12) より
$$
\rho_k=\phi_1\rho_{k-1}+\phi_2\rho_{k-2}
\tag{2.13}
$$
- $k=1$：$\rho_0=1$，$\rho_{-1}=\rho_1$ より $\rho_1=\phi_1+\phi_2\rho_1$，したがって $\rho_1=\dfrac{\phi_1}{1-\phi_2}$
- $k=2$：$\rho_2=\phi_1\rho_1+\phi_2=\dfrac{\phi_1^2}{1-\phi_2}+\phi_2=\dfrac{\phi_1^2+\phi_2-\phi_2^2}{1-\phi_2}$
- $\rho_3$ 以降も (2.13) から逐次的に求まる

一般の AR($p$) では，$\rho_1,\dots,\rho_{p-1}$ をユール・ウォーカー方程式と $\rho_0=1$，$\rho_k=\rho_{-k}$ から得られる $p-1$ 元連立方程式で求め，$\rho_p$ 以降は逐次的に求める。

---

# 【補足】AR(2) 過程の自己相関の一般形

方程式
$$
1-\phi_1z-\phi_2z^2=0
\tag{2.14}
$$
が異なる2つの解をもつとき，その逆数を $\lambda_1,\lambda_2$ とすると $\lambda^2-\phi_1\lambda-\phi_2=0$ の解であり，$\phi_1=\lambda_1+\lambda_2$，$\phi_2=-\lambda_1\lambda_2$。

差分方程式 (2.13) の一般解は $\rho_k=A\lambda_1^k+B\lambda_2^k$。初期条件 $\rho_0=1$，$\rho_1=\dfrac{\phi_1}{1-\phi_2}=\dfrac{\lambda_1+\lambda_2}{1+\lambda_1\lambda_2}$ から
$$
A=\frac{\lambda_1(1-\lambda_2^2)}{(\lambda_1-\lambda_2)(1+\lambda_1\lambda_2)},\qquad
B=-\frac{\lambda_2(1-\lambda_1^2)}{(\lambda_1-\lambda_2)(1+\lambda_1\lambda_2)}
$$
したがって
$$
\rho_k=\frac{(1-\lambda_2^2)\lambda_1^{k+1}-(1-\lambda_1^2)\lambda_2^{k+1}}{(\lambda_1-\lambda_2)(1+\lambda_1\lambda_2)}
$$
$|\lambda_1|,|\lambda_2|<1$（定常）なら $\rho_k$ は指数的に減衰する。

---

# AR 過程のコレログラム（図解）

<img src="assets/ts2-4-ar-acf.svg" width="1080" />

- AR(1)（(a)(b)）は $\phi_1$ の符号に応じて単調または振動しながら減衰
- AR(2) は多様な形を表現でき，(e)(f) のように**循環する**自己相関も記述できる

---

# AR 過程と循環

方程式 (2.14) が共役な複素数 $a\pm bi$ を解にもつとき，AR(2) 過程の自己相関は一定の周期で増減を繰り返し（**循環**し），その周期は
$$
\frac{2\pi}{\cos^{-1}\!\left[a/\sqrt{a^2+b^2}\right]}
$$
となる。一般の AR($p$) でも，**AR 特性方程式**
$$
1-\phi_1z-\cdots-\phi_pz^p=0
\tag{2.15}
$$
が共役な複素数解 $a\pm bi$ をもつとき，自己相関は同じ周期の循環成分をもつ。共役な解は2つで1組なので，AR($p$) 過程の自己相関は最大 $p/2$ 個の循環成分をもてる。

> 景気循環のように経済データは循環的な変動を示すことが多いので，AR 過程が循環を記述できることは非常に魅力的である。

---

# 【補足】循環の周期の導出

解 $z=a\pm bi$ を極形式で $z=\dfrac1r e^{\mp i\omega}$（$\cos\omega=a/\sqrt{a^2+b^2}$）と書くと，その逆数は $\lambda=re^{\pm i\omega}$。

前スライドの一般形 $\rho_k=A\lambda_1^k+B\lambda_2^k$ で $\lambda_1,\lambda_2$ が共役なら $A,B$ も共役になり，$A=:\frac{C}{2}e^{i\delta}$ とおくと
$$
\rho_k=2\,\mathrm{Re}\!\left(A\lambda_1^k\right)=C\,r^k\cos(\omega k+\delta)
$$
- $r^k$（$r<1$）で**指数的に減衰**しながら，角振動数 $\omega$ で**振動**する
- 周期は $2\pi/\omega=2\pi/\cos^{-1}\!\left[a/\sqrt{a^2+b^2}\right]$

**例**：図2.4(e) $\phi_1=0.5,\ \phi_2=-0.8$ では $0.8z^2-0.5z+1=0$ より $z=0.3125\pm1.073i$。$\cos\omega=0.3125/1.118\approx0.280$，$\omega\approx1.29$ なので周期は約 $4.9$ 期（図でラグ5, 10 付近に山がある）。

---

# 2.1.3 ARMA 過程

**自己回帰移動平均 (ARMA) 過程**は AR 項と MA 項を両方含む過程である。

<div class="def">

**定義（ARMA($p,q$) 過程）**：
$$
y_t=c+\phi_1y_{t-1}+\cdots+\phi_py_{t-p}+\varepsilon_t+\theta_1\varepsilon_{t-1}+\cdots+\theta_q\varepsilon_{t-q},\quad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.16}
$$

</div>

ARMA 過程では，AR 部分と MA 部分のうち**影響が強いほうの性質が過程全体に現れる**。例えば，MA 部分は常に定常だが，AR 部分が定常でなければ過程全体も定常にならない（条件は 2.2.3 項）。

自己相関についても同じことがいえる。MA 部分だけなら自己相関は $q$ 次で途切れるが，AR 部分があると減衰しながら続くので，ARMA 過程の自己相関も減衰しながら続く。

---

# 定常 ARMA 過程の性質

<div class="thm">

**定理2.3（定常 ARMA($p,q$) 過程の性質）**：

1. $\mu=E[y_t]=\dfrac{c}{1-\phi_1-\cdots-\phi_p}$
2. **$q+1$ 次以降**の自己共分散と自己相関は，AR 部分と同一の係数をもつ $p$ 次差分方程式（ユール・ウォーカー方程式）に従う
3. ARMA 過程の自己相関は指数的に減衰する

</div>

---

# 【補足】定理2.3 (2) の証明と意味

偏差の形で書くと
$$
y_t-\mu=\sum_{i=1}^{p}\phi_i(y_{t-i}-\mu)+\varepsilon_t+\theta_1\varepsilon_{t-1}+\cdots+\theta_q\varepsilon_{t-q}
$$
両辺に $(y_{t-k}-\mu)$ を掛けて期待値をとる。$y_{t-k}$ は $\varepsilon_{t-k}$ 以前の撹乱項だけで決まるので，**$k\geqq q+1$ なら** $\varepsilon_t,\dots,\varepsilon_{t-q}$ はすべて $y_{t-k}$ と無相関。よって
$$
\gamma_k=\phi_1\gamma_{k-1}+\cdots+\phi_p\gamma_{k-p},\qquad k\geqq q+1. \qquad\blacksquare
$$

- $k\leqq q$ では MA 項との共分散 $E[\varepsilon_{t-j}(y_{t-k}-\mu)]\neq0$ が残るため，$q$ 次までの自己相関を一般的に表すのは難しい。
- $q$ 次まではMA部分が自由に形を作り，**$q+1$ 次以降は AR 部分によって指数的に減衰**する。

---

# 問題2.4 (3)〜(7)：ARMA(1,1) 過程の自己相関

<div class="prob">

**問題2.4**：ARMA(1,1) 過程 $y_t=c+\phi_1y_{t-1}+\varepsilon_t+\theta_1\varepsilon_{t-1}$，$\varepsilon_t\sim\mathrm{W.N.}(\sigma^2)$ について，(3) $\mu$，(4) $\gamma_0$，(5) $\gamma_1$，(6) $\rho_1$，(7) $k\geqq2$ の $\rho_k$ を求めよ（(1)(2) は 2.2.3 項で扱う）。ヒント：$\mathrm{Cov}[y_{t-1},\varepsilon_t]=0$，$\mathrm{Cov}[y_{t-1},\varepsilon_{t-1}]=\sigma^2$。

</div>

**解答**：定常（$|\phi_1|<1$）とする。

**(3)** 定理2.3(1) より $\mu=c/(1-\phi_1)$。

**ヒントの確認**：$\mathrm{Cov}[y_{t-1},\varepsilon_{t-1}]=\mathrm{Cov}[\phi_1y_{t-2}+\varepsilon_{t-1}+\theta_1\varepsilon_{t-2},\ \varepsilon_{t-1}]=\sigma^2$（$y_{t-2}$ と $\varepsilon_{t-2}$ は $\varepsilon_{t-1}$ と無相関）。

---

# 問題2.4 (4)〜(7) の解答

**(4)** $\mathrm{Var}$ をとり，ヒントを使うと
$$
\gamma_0=\phi_1^2\gamma_0+\sigma^2+\theta_1^2\sigma^2+2\phi_1\theta_1\underbrace{\mathrm{Cov}[y_{t-1},\varepsilon_{t-1}]}_{\sigma^2}
\quad\Longrightarrow\quad
\gamma_0=\frac{1+2\phi_1\theta_1+\theta_1^2}{1-\phi_1^2}\sigma^2
$$
**(5)** $\gamma_1=\mathrm{Cov}[\phi_1y_{t-1}+\varepsilon_t+\theta_1\varepsilon_{t-1},\ y_{t-1}]=\phi_1\gamma_0+\theta_1\sigma^2=\dfrac{(\phi_1+\theta_1)(1+\phi_1\theta_1)}{1-\phi_1^2}\sigma^2$

**(6)** $\rho_1=\dfrac{\gamma_1}{\gamma_0}=\dfrac{(\phi_1+\theta_1)(1+\phi_1\theta_1)}{1+2\phi_1\theta_1+\theta_1^2}$

**(7)** $q=1$ なので $k\geqq2$ でユール・ウォーカー方程式 $\rho_k=\phi_1\rho_{k-1}$ が成り立ち（定理2.3(2)），
$$
\rho_k=\phi_1^{k-1}\rho_1\qquad(k\geqq2)
$$
（$\theta_1=0$ なら AR(1) の $\rho_k=\phi_1^k$，$\phi_1=0$ なら MA(1) の (2.2) に一致）$\blacksquare$

---

# 2.2 ARMA 過程の定常性と反転可能性

- **AR 過程**は定常であるとは限らない ⇒ どのような条件で定常になるか（2.2.1 項）
- **MA 過程**は常に定常だが，**同一の期待値と自己相関構造をもつ異なる MA 過程が複数存在する** ⇒ データの期待値と自己相関をいくら調べても，そのうちのどれを使えばよいかは決まらない（2.2.2 項）

そこで，同じ自己相関をもつ複数の MA 過程から1つを選ぶ基準として，**反転可能性**という概念を用いる。

本節では ARMA 過程の**定常条件**と**反転可能条件**を簡単に述べる。

---

# 2.2.1 AR 過程の定常性

AR 過程の定常性は**差分方程式の理論**と密接に関連しており，AR 過程と同一の係数をもつ差分方程式が安定的である（撹乱項がなければ，どこから始めても一定の値に収束する）場合に，AR 過程は定常となる。

<div class="thm">

**AR 過程の定常条件**：AR($p$) 過程 (2.9) は，**AR 特性方程式** (AR characteristic equation)
$$
1-\phi_1z-\phi_2z^2-\cdots-\phi_pz^p=0
$$
の**すべての解の絶対値が1より大きい**とき定常となる。左辺の多項式を **AR 多項式**という。

</div>

**例2.4（AR(1) 過程の定常条件）**：
$$
y_t=c+\phi_1y_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.17}
$$
AR 特性方程式 $1-\phi_1z=0$ の解は $z=\phi_1^{-1}$。よって $|z|>1\iff|\phi_1|<1$。

---

# 【補足】なぜ「解の絶対値が1より大きい」なのか

**ラグオペレータ** $L$（$Ly_t:=y_{t-1}$）を使うと，AR($p$) 過程は
$$
\Phi(L)y_t=c+\varepsilon_t,\qquad \Phi(z):=1-\phi_1z-\cdots-\phi_pz^p
$$
と書ける。AR 特性方程式の解を $z_1,\dots,z_p$，$\lambda_i:=1/z_i$ とすると，因数分解
$$
\Phi(z)=(1-\lambda_1z)(1-\lambda_2z)\cdots(1-\lambda_pz)
$$
ができる。$|\lambda_i|<1$（$\iff|z_i|>1$）なら，等比級数のように
$$
(1-\lambda_iL)^{-1}=1+\lambda_iL+\lambda_i^2L^2+\cdots
$$
が意味をもち，係数が指数的に減衰する。これを順に掛けると $y_t=\mu+\sum_{j\geqq0}\psi_j\varepsilon_{t-j}$（**MA($\infty$) 表現**）が得られ，これは定常である。

> 1つでも $|\lambda_i|\geqq1$ だと，展開の係数 $\lambda_i^j$ が減衰せず無限和が収束しないので，MA 表現ができない。

---

# 例2.5：AR(2) 過程の定常条件

$$
y_t=0.5y_{t-1}+0.5y_{t-2}+\varepsilon_t
$$
の AR 特性方程式は
$$
0=1-0.5z-0.5z^2=(1-z)(1+0.5z)
$$
で，解は $z=1,-2$。$|z|=1$ の解があるので**非定常**である（単位根をもつ）。

一般に
$$
y_t=c+\phi_1y_{t-1}+\phi_2y_{t-2}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.18}
$$
という AR(2) 過程の定常条件は
$$
\phi_2>-1,\qquad \phi_2<1+\phi_1,\qquad \phi_2<1-\phi_1
\tag{2.19}
$$
で与えられることが知られている（→ 問題2.1）。

---

# 問題2.1：AR(2) 過程の定常条件

<div class="prob">

**問題2.1**：AR(2) 過程 (2.18) の定常条件が (2.19) で与えられることを確認せよ。

</div>

**解答**：$\lambda:=1/z$ とすると，「(2.14) の解の絶対値がすべて1より大きい」$\iff$「$f(\lambda)=\lambda^2-\phi_1\lambda-\phi_2=0$ の解 $\lambda_1,\lambda_2$ がすべて単位円の内側」。解と係数の関係は $\lambda_1+\lambda_2=\phi_1$，$\lambda_1\lambda_2=-\phi_2$。

**(i) 複素数解（$\phi_1^2+4\phi_2<0$）**：$|\lambda_1|^2=\lambda_1\bar\lambda_1=-\phi_2$ なので，定常 $\iff\phi_2>-1$。このとき $|\phi_1|<2\sqrt{-\phi_2}\leqq1-\phi_2$（相加相乗平均）より，$\phi_2<1\pm\phi_1$ は自動的に成り立つ。よって (2.19) と同値。

---

# 問題2.1 の解答（続き）

**(ii) 実数解（$\phi_1^2+4\phi_2\geqq0$）**：$f$ は下に凸なので，2解が $(-1,1)$ にある $\iff$ $f(1)>0$，$f(-1)>0$，軸 $|\phi_1/2|<1$。
- $f(1)=1-\phi_1-\phi_2>0\iff\phi_2<1-\phi_1$，$\ f(-1)=1+\phi_1-\phi_2>0\iff\phi_2<1+\phi_1$
- 2解が $(-1,1)$ にあれば $|\phi_2|=|\lambda_1\lambda_2|<1$ なので $\phi_2>-1$ も成り立つ。
- 逆に (2.19) のもとでは $-1<\phi_2<1-|\phi_1|$ より $|\phi_1|<2$（軸の条件）が従う。

よって実数解の場合も，定常 $\iff$ (2.19)。(i)(ii) を合わせて，AR(2) の定常条件は (2.19)。$\blacksquare$

> (2.19) の3つの不等式は「$f(1)>0$，$f(-1)>0$，$\lambda_1\lambda_2>-1$」と読むと覚えやすい。$f(1)=1-\phi_1-\phi_2$ は AR 多項式の $z=1$ での値であり，これが0になる境界が**単位根**（第5章）。

---

# 問題2.1 の図解：AR(2) 過程の定常領域

<img src="assets/ts2-5-ar2-region.svg" width="680" />

- 3つの不等式 (2.19) は $(\phi_1,\phi_2)$ 平面上の**三角形**を表す
- 放物線 $\phi_1^2+4\phi_2=0$ より下では解が複素数になり，自己相関が**循環**する
- 例2.5 $(0.5,0.5)$ は境界 $\phi_2=1-\phi_1$ 上にあり，非定常

---

# 定常 AR 過程の MA($\infty$) 表現

定常 AR 過程は **MA($\infty$) 過程で書き直すことができ**，AR 過程が定常であることと MA 表現できることは同値である。$c=0$ の AR(1) 過程
$$
y_t=\phi_1y_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.20}
$$
の $y_{t-1}$ に1期前の式を代入し，これを繰り返すと
$$
y_t=\phi_1(\phi_1y_{t-2}+\varepsilon_{t-1})+\varepsilon_t=\cdots=\phi_1^my_{t-m}+\sum_{k=0}^{m-1}\phi_1^k\varepsilon_{t-k}
$$
$|\phi_1|<1$ なら $m\to\infty$ で $\phi_1^my_{t-m}\to0$（平均2乗収束）なので
$$
y_t=\sum_{k=0}^{\infty}\phi_1^k\varepsilon_{t-k}
$$
- $|\phi_1|\geqq1$ なら $\phi_1^my_{t-m}$ が0に近づかない ⇒ **定常条件と MA 表現できる条件は同じ**
- MA 係数 $\phi_1^k$ は**指数的に減衰**する（定常 AR 過程の MA($\infty$) 表現の重要な性質）

---

# 【補足】平均2乗収束の意味

「$\phi_1^my_{t-m}\to0$」は，確率変数列の収束として**平均2乗収束**の意味で成り立つ：
$$
E\!\left[\left(y_t-\sum_{k=0}^{m-1}\phi_1^k\varepsilon_{t-k}\right)^2\right]=E\!\left[(\phi_1^my_{t-m})^2\right]=\phi_1^{2m}E[y_{t-m}^2]\ \xrightarrow{m\to\infty}\ 0
$$
（定常なら $E[y_{t-m}^2]=\gamma_0$ は $m$ によらず一定）。

MA($\infty$) 表現から，第1章の結果を確かめ直すこともできる：
$$
\gamma_0=\sigma^2\sum_{k=0}^{\infty}\phi_1^{2k}=\frac{\sigma^2}{1-\phi_1^2},\qquad
\gamma_j=\sigma^2\sum_{k=0}^{\infty}\phi_1^{k+j}\phi_1^{k}=\phi_1^j\gamma_0
$$
（定理2.1 (3) を $q=\infty$ に形式的に適用したもの）。

---

# 2.2.2 MA 過程の反転可能性

**同一の期待値と自己相関構造をもつ MA 過程は複数存在する**。
$$
y_t=\varepsilon_t+\theta\varepsilon_{t-1},\qquad \varepsilon_t\sim\mathrm{W.N.}(\sigma^2)
\tag{2.21}
$$
の期待値と自己共分散は
$$
E[y_t]=0,\quad \gamma_0=(1+\theta^2)\sigma^2,\quad \gamma_1=\theta\sigma^2,\quad \gamma_k=0\ (k\geqq2)
\tag{2.22}
$$
一方，別の MA(1) 過程
$$
y_t=\tilde\varepsilon_t+\frac1\theta\tilde\varepsilon_{t-1},\qquad \tilde\varepsilon_t\sim\mathrm{W.N.}(\theta^2\sigma^2)
\tag{2.23}
$$
では $\gamma_0=\left(1+\frac1{\theta^2}\right)\theta^2\sigma^2=(1+\theta^2)\sigma^2$，$\gamma_1=\frac1\theta\cdot\theta^2\sigma^2=\theta\sigma^2$，$\gamma_k=0\ (k\geqq2)$。

⇒ (2.21) と (2.23) は**同一の期待値と自己相関関数**をもつので，データの自己相関からは区別できない。どちらを使うべきか？

---

# 反転可能性

<div class="def">

**定義2.1（MA 過程の反転可能性）**：MA 過程が AR($\infty$) 過程に書き直せるとき，MA 過程は**反転可能** (invertible) であるという。

</div>

- 反転可能なとき，撹乱項 $\varepsilon_t$ は**過去の $y_t$ の関数**として表現でき，過去の $y$ を用いて $y_t$ を予測したときの**予測誤差**と解釈できる。
- このため反転可能表現に伴う $\varepsilon_t$ を $y_t$ の**本源的な撹乱項** (fundamental innovation) と呼ぶ。本源的な撹乱項は観測できる過去の $y$ から計算できるので，推定や予測に使いやすい。
- 同一の期待値と自己相関構造をもつ MA($q$) 過程は一般に $2^q$ 個存在するが，**反転可能なものは1つしかない** ⇒ 反転可能な過程を選ぶ。

---

# MA 過程の反転可能条件

<div class="thm">

**MA 過程の反転可能条件**：MA($q$) 過程 (2.3) は，**MA 特性方程式**
$$
1+\theta_1z+\theta_2z^2+\cdots+\theta_qz^q=0
\tag{2.24}
$$
のすべての解の絶対値が1より大きいとき反転可能となる。

</div>

**例2.6（MA(1) 過程の反転可能条件）**：(2.21) の MA 特性方程式は $1+\theta z=0$。反転可能条件は $|z|=|\theta^{-1}|>1$，つまり **$|\theta|<1$**。

⇒ (2.21) と (2.23) は，$|\theta|<1$ なら (2.21) が，$|\theta|>1$ なら (2.23) が反転可能。$|\theta|=1$ ではどちらも反転可能でない。

---

# MA(1) 過程の AR($\infty$) 表現

(2.21) を $\varepsilon_t=-\theta\varepsilon_{t-1}+y_t$ と書き，右辺の $\varepsilon_{t-1}$ に1期前の式を代入することを繰り返すと
$$
\varepsilon_t=-\theta\varepsilon_{t-1}+y_t=(-\theta)^m\varepsilon_{t-m}+\sum_{k=0}^{m-1}(-\theta)^ky_{t-k}
\ \longrightarrow\ \sum_{k=0}^{\infty}(-\theta)^ky_{t-k}
$$
反転可能条件 $|\theta|<1$ より $m\to\infty$ で $(-\theta)^m\varepsilon_{t-m}\to0$。したがって (2.21) は
$$
y_t=-\sum_{k=1}^{\infty}(-\theta)^ky_{t-k}+\varepsilon_t
$$
という **AR($\infty$) 過程**で書き直せる。

- 反転可能な MA 過程を AR($\infty$) で書き直したときの **AR 係数は指数的に減衰**する。古い $y$ ほど影響が小さいので，過去の $y$ から MA 過程を予測するときに重要になる（第3章）
- AR と MA が「双対」の関係にあることに注意：**AR の定常性 ⇔ MA($\infty$) 表現**，**MA の反転可能性 ⇔ AR($\infty$) 表現**

---

# 2.2.3 ARMA 過程の定常・反転可能性

**定常性**：MA 部分は常に定常で，**定常過程に定常過程を加えても定常**である。よって AR 部分が定常なら ARMA 過程は定常。つまり，AR 部分を MA 表現できればよい。

<div class="thm">

ARMA 過程が**定常** $\iff$ AR 部分の AR 特性方程式 (2.15) のすべての解の絶対値が1より大きい

</div>

**反転可能性**：AR 部分は過去の $y$ で表されているので，MA 部分が反転可能ならよい。

<div class="thm">

ARMA 過程が**反転可能** $\iff$ MA 部分の MA 特性方程式 (2.24) のすべての解の絶対値が1より大きい

</div>

> まとめると，**定常性は AR 部分だけ，反転可能性は MA 部分だけで決まる**。純粋な MA 過程は常に定常，純粋な AR 過程は常に反転可能。

---

# 問題2.4 (1)(2)：ARMA(1,1) 過程の定常・反転可能条件

<div class="prob">

**問題2.4**：ARMA(1,1) 過程 $y_t=c+\phi_1y_{t-1}+\varepsilon_t+\theta_1\varepsilon_{t-1}$ について，(1) 定常条件，(2) 反転可能条件を求めよ。

</div>

**解答**：

**(1)** 定常性は AR 部分だけで決まる。AR 特性方程式 $1-\phi_1z=0$ の解 $z=1/\phi_1$ の絶対値が1より大きい条件は
$$
|\phi_1|<1
$$
**(2)** 反転可能性は MA 部分だけで決まる。MA 特性方程式 $1+\theta_1z=0$ の解 $z=-1/\theta_1$ の絶対値が1より大きい条件は
$$
|\theta_1|<1
$$
（(3)〜(7) は 2.1.3 項で解答済み。(4) の $\gamma_0$ の分母 $1-\phi_1^2$ が正になるのは (1) のおかげである）$\blacksquare$

---

# 問題2.2：定常なモデルと反転可能なモデル

<div class="prob">

**問題2.2**：次のモデルの中から，定常なモデルと反転可能なモデルをすべて選択せよ（$\varepsilon_t\sim\mathrm{W.N.}(\sigma^2)$）。
(a) $y_t=2+\varepsilon_t$　(b) $y_t=\varepsilon_t+\varepsilon_{t-1}$　(c) $y_t=\varepsilon_t-0.3\varepsilon_{t-1}+0.7\varepsilon_{t-2}$
(d) $y_t=0.5y_{t-1}+\varepsilon_t$　(e) $y_t=1.3y_{t-1}-0.4y_{t-2}+\varepsilon_t$　(f) $y_t=y_{t-1}+\varepsilon_t+0.5\varepsilon_{t-1}$

</div>

**解答の方針**：2.2.3 項より，**定常性は AR 部分の AR 特性方程式**，**反転可能性は MA 部分の MA 特性方程式**だけを調べればよい。

- AR 部分がないモデル（(a)(b)(c)：MA 過程）は常に定常
- MA 部分がないモデル（(a)(d)(e)：AR 過程）は常に反転可能
- (a) はホワイトノイズに定数を加えたもので，定常かつ反転可能

---

# 問題2.2 の解答

| | AR 部分の特性方程式の解 | MA 部分の特性方程式の解 | 定常 | 反転<br>可能 |
|:--|:--|:--|:--:|:--:|
| (a) | なし | なし | ○ | ○ |
| (b) | なし | $1+z=0\Rightarrow z=-1$ | ○ | × |
| (c) | なし | $1-0.3z+0.7z^2=0\Rightarrow\lvert z\rvert\approx1.20$ | ○ | ○ |
| (d) | $1-0.5z=0\Rightarrow z=2$ | なし | ○ | ○ |
| (e) | $(1-0.5z)(1-0.8z)=0\Rightarrow z=2,\ 1.25$ | なし | ○ | ○ |
| (f) | $1-z=0\Rightarrow z=1$ | $1+0.5z=0\Rightarrow z=-2$ | × | ○ |

**答**：定常なのは (a)(b)(c)(d)(e)，反転可能なのは (a)(c)(d)(e)(f)。

---

# 問題2.2 の解答の補足

- **(c)**：判別式 $0.09-2.8<0$ より2解は共役な複素数で，$|z|^2=z\bar z=$（解の積）$=1/0.7$。よって $|z|\approx1.195>1$。
- **(e)**：$1-1.3z+0.4z^2=(1-0.5z)(1-0.8z)$。(2.19) でも確認できる：$\phi_2=-0.4>-1$，$\phi_2<1+\phi_1=2.3$，$\phi_2<1-\phi_1=-0.3$ ⇒ 定常（定常領域の図にも示した）。
- **(b)**：MA(1) で $\theta=1$ は境界。(2.21) と (2.23) が一致する場合で，同じ自己相関をもつ反転可能な表現は存在しない（$\rho_1=1/2$ は MA(1) の最大値）。
- **(f)**：AR 部分は単位根（第5章の単位根過程）。差分 $\Delta y_t=\varepsilon_t+0.5\varepsilon_{t-1}$ をとると定常かつ反転可能な MA(1) になる（ARIMA(0,1,1)）。

---

# 2.3 ARMA モデルの推定：2.3.1 最小2乗法

AR モデルを推定する最も基本的な方法は**最小2乗法** (OLS; ordinary least squares) である。AR(1) モデル
$$
y_t=c+\phi y_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{iid}(0,\sigma^2)
\tag{2.25}
$$
を**回帰モデル**とみて，$y_t$ を**被説明変数**，$\varepsilon_t$ を**誤差項**，$c$ と $y_{t-1}$ を**説明変数**と呼ぶ（$y_t$ を定数と $y_{t-1}$ に回帰する）。説明変数が定数以外に1つなら**単回帰モデル**，複数なら**重回帰モデル**。

任意の推定量 $\tilde c,\tilde\phi$ に対する**残差** $e_t=y_t-\tilde c-\tilde\phi y_{t-1}$ の**残差平方和** (SSR)
$$
\mathrm{SSR}:=\sum_{t=1}^{T}e_t^2=\sum_{t=1}^{T}(y_t-\tilde c-\tilde\phi y_{t-1})^2
\tag{2.26}
$$
を最小にするように $\tilde c,\tilde\phi$ を選ぶ。残差はモデルで説明できなかった部分なので，データに最もよく当てはまる係数を選ぶことになる。

---

# 正規方程式と OLS 推定量

(2.26) を $\tilde c,\tilde\phi$ で偏微分すると
$$
\frac{\partial\mathrm{SSR}}{\partial\tilde c}=-2\sum_{t=1}^{T}(y_t-\tilde c-\tilde\phi y_{t-1}),\qquad
\frac{\partial\mathrm{SSR}}{\partial\tilde\phi}=-2\sum_{t=1}^{T}y_{t-1}(y_t-\tilde c-\tilde\phi y_{t-1})
\tag{2.27}
$$
SSR が最小になる点では偏微分が0になるので，(2.27) の2式を0とおいた連立方程式（**正規方程式** normal equations）を解くと，OLS 推定量 $\hat c,\hat\phi$ が得られる：
$$
\begin{align}
\hat c&=\bar y_t-\hat\phi\bar y_{t-1} \tag{2.28}\\
\hat\phi&=\frac{\sum_{t=1}^{T}(y_t-\bar y_t)(y_{t-1}-\bar y_{t-1})}{\sum_{t=1}^{T}(y_{t-1}-\bar y_{t-1})^2} \tag{2.29}
\end{align}
$$
ここで $\bar y_t:=\frac1T\sum_{t=1}^{T}y_t$，$\bar y_{t-1}:=\frac1T\sum_{t=1}^{T}y_{t-1}$。$t=1$ の説明変数は $y_0$ なので，計算には**初期値 $y_0$ が必要**である（AR($p$) なら $p$ 個）。

---

# 【補足】正規方程式を解く

**第1式**：$\sum(y_t-\hat c-\hat\phi y_{t-1})=0$ を $T$ で割ると $\bar y_t-\hat c-\hat\phi\bar y_{t-1}=0$。これが (2.28)。

**第2式**：(2.28) を代入すると，残差は $y_t-\hat c-\hat\phi y_{t-1}=(y_t-\bar y_t)-\hat\phi(y_{t-1}-\bar y_{t-1})$ なので
$$
\sum_{t=1}^{T}y_{t-1}\left[(y_t-\bar y_t)-\hat\phi(y_{t-1}-\bar y_{t-1})\right]=0
$$
括弧の中の和は第1式より0なので，$y_{t-1}$ を $(y_{t-1}-\bar y_{t-1})$ に置き換えてよい：
$$
\sum(y_{t-1}-\bar y_{t-1})(y_t-\bar y_t)=\hat\phi\sum(y_{t-1}-\bar y_{t-1})^2
$$
これが (2.29)。$\blacksquare$

- $\hat\phi$ は「$y_{t-1}$ と $y_t$ の標本共分散 ÷ $y_{t-1}$ の標本分散」であり，標本1次自己相関 $\hat\rho_1$ とほぼ同じ量になる。

---

# 撹乱項の分散と OLS 推定量の性質

撹乱項の分散 $\sigma^2$ の OLS 推定量 $s^2$ は，OLS 残差に基づく不偏標本分散
$$
s^2:=\frac{1}{T-2}\sum_{t=1}^{T}(y_t-\hat c-\hat\phi y_{t-1})^2
\tag{2.30}
$$
で与えられる。$T$ ではなく $T-2$ で割るのは，2つの係数 $c,\phi$ をデータに合わせて推定したことで，残差が真の誤差よりも小さめになる分を補うためである。

---

<div class="thm">

**定理2.4（OLS 推定量の性質）**：定常な AR 過程で，$\varepsilon_t$ が期待値0・分散有限の iid 系列であるとき，OLS 推定量は

1. **一致推定量** (consistent estimator) である（$T\to\infty$ で真の値に収束）
2. 推定誤差を $\sqrt T$ 倍して基準化した $\sqrt T(\hat\phi-\phi)$ などは，**漸近的に正規分布**に従う（仮説検定に使える；第5章）
3. $\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$ のとき，一致推定量の中で漸近的に最小の分散共分散行列をもつ（**漸近有効性**）

</div>

証明は Hamilton (1994, 8.2節)，Brockwell and Davis (1991, 8章) を参照。

---

# OLS 推定量の注意点

回帰分析の標準的な仮定の下では，OLS 推定量は**不偏推定量**で，線形不偏推定量の中で分散が最小の**最良線形不偏推定量** (BLUE) となる（ガウス・マルコフの定理）。

しかし **AR 過程では，説明変数 $y_{t-1}$ が過去の誤差項 $\varepsilon_{t-1},\varepsilon_{t-2},\dots$ から作られており，それらと相関をもつ**ため，OLS 推定量は**不偏推定量にならない**。（したがって (2.30) の $s^2$ も不偏ではない。）

- 実際には，小標本で $\hat\phi$ は**下方にバイアス**をもつ（$E[\hat\phi]\approx\phi-(1+3\phi)/T$；次のシミュレーション）。
- それでも一致性と漸近正規性があるので，標本が大きければ推定や検定に問題なく使える。**$\varepsilon_t$ の分布を定めずに使える**利点もあり，OLS は時系列分析で最もよく使われる手法の1つである。
- 一方，ARMA，GARCH，マルコフ転換モデルは，過去の撹乱項・分散・状態といった**観測できない量を含むので，OLS を単純に適用できない**。その場合は最尤法が用いられる。

---

# AR(1) の OLS 推定量の小標本バイアス（シミュレーション）

$y_t=0.9y_{t-1}+\varepsilon_t$，$\varepsilon_t\sim\mathrm{iid}\,N(0,1)$ から長さ $T$ の系列を5000回発生させ，(2.29) の $\hat\phi$ を計算した。

<img src="assets/ts2-8-ols-bias.svg" width="1000" />

---

# 小標本バイアスの大きさ

| $T$ | $\hat\phi$ の平均 | バイアス | 近似式 $-(1+3\phi)/T$ |
|:--|--:|--:|--:|
| 25 | 0.731 | −0.169 | −0.148 |
| 100 | 0.860 | −0.040 | −0.037 |
| 400 | 0.891 | −0.009 | −0.009 |

- OLS 推定量は**下方にバイアス**をもつ（AR 過程では説明変数 $y_{t-1}$ が過去の誤差項と相関するため，不偏にならない）。
- バイアスは $T$ が大きくなるとほぼ $1/T$ の速さで消える ⇒ **一致性**（定理2.4(1)）。
- 分布は $\phi$ が1に近いほど左に歪む。$\phi=1$（単位根）ではさらに特殊な分布になる（第5章の DF 検定の背景）。
- 近似式 $E[\hat\phi]\approx\phi-(1+3\phi)/T$ は定数項を推定する場合の漸近展開（Kendall, 1954）。$T=25$ のような小標本では近似の精度も落ちる。

---

# 2.3.2 最尤法：コインの例

**最尤法**は，実際に得られた観測値が**最も得られやすくなる**ように，モデルのパラメータを選ぶ方法である。

表の出る確率が $p$ のコインを10回投げて表が8回出たとする。$p=0.1$ なら
$$
P(X=8\mid p=0.1)={}_{10}C_8\cdot0.1^8\cdot0.9^2=3.6\times10^{-7}
$$
とほぼ0であり，$p=0.1$ はよい推定値ではない。

**表2.1 コインの例における尤度の表**

| $p$ | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 尤度 | 0.000 | 0.000 | 0.001 | 0.011 | 0.044 | 0.121 | 0.233 | **0.302** | 0.194 |

表が8回出る確率は $p=0.8$ のとき最も高いので，$p$ の推定値を $0.8$ とする。このように，観測値が得られる確率を $p$ の関数とみたものを**尤度関数**（尤度），その対数を**対数尤度**という。

---

# コインの例：最尤推定値

<img src="assets/ts2-7-coin-likelihood.svg" width="560" />

対数をとっても最大になる $p$ は変わらず，積が和になって微分しやすいので，対数尤度を最大化する（$k=\log{}_{10}C_8$ は $p$ によらない定数）：
$$
\begin{align*}
\mathcal{L}(p)&:=\log\left[{}_{10}C_8\cdot p^8(1-p)^2\right]=k+8\log p+2\log(1-p)\\
\mathcal{L}'(p)&=\frac8p-\frac{2}{1-p}=0\quad\Longrightarrow\quad\hat p=0.8
\end{align*}
$$

---

# AR(1) モデルの尤度：条件付き分布による分解

最尤法では $\varepsilon_t$ の**分布を定める必要がある**（OLS との一番の違い）。ここでは $\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$，推定するパラメータは $\boldsymbol\theta:=(c,\phi,\sigma^2)^\top$。連続分布では1点の確率は0なので，**確率密度**を $\boldsymbol\theta$ の関数とみたものを尤度とする。

観測値は互いに独立ではないので，同時密度を各時点の密度の単純な積にはできない。そこで，$f_{X,Y}(x,y)=f_{X|Y}(x|y)f_Y(y)$ を使って条件付き密度の積に分解する。AR(1) の条件付き分布は直前の値にしか依存しないので
$$
f_{Y_2,Y_1|Y_0}(y_2,y_1|y_0;\boldsymbol\theta)=f_{Y_2|Y_1}(y_2|y_1;\boldsymbol\theta)\cdot f_{Y_1|Y_0}(y_1|y_0;\boldsymbol\theta)
$$
同様に繰り返すと $f(y_T,\dots,y_1|y_0;\boldsymbol\theta)=\prod_{t=1}^{T}f_{Y_t|Y_{t-1}}(y_t|y_{t-1};\boldsymbol\theta)$ となり，対数尤度は
$$
\mathcal{L}(\boldsymbol\theta)=\sum_{t=1}^{T}\log f_{Y_t|Y_{t-1}}(y_t|y_{t-1};\boldsymbol\theta)
\tag{2.31}
$$

---

# AR(1) モデルの対数尤度と最尤推定量

$y_t\mid y_{t-1}\sim N(c+\phi y_{t-1},\sigma^2)$ なので
$$
f_{Y_t|Y_{t-1}}(y_t|y_{t-1};\boldsymbol\theta)=\frac{1}{\sqrt{2\pi\sigma^2}}\exp\left[\frac{-(y_t-c-\phi y_{t-1})^2}{2\sigma^2}\right]
\tag{2.32}
$$
(2.32) を (2.31) に代入すると
$$
\mathcal{L}(\boldsymbol\theta)=-\frac T2\log(2\pi)-\frac T2\log(\sigma^2)-\sum_{t=1}^{T}\frac{(y_t-c-\phi y_{t-1})^2}{2\sigma^2}
$$
- $c,\phi$ を含むのは第3項だけなので，$c,\phi$ についての最大化は $\sum(y_t-c-\phi y_{t-1})^2$ の最小化と同じ ⇒ **係数の最尤推定量は OLS 推定量 (2.28)(2.29) そのもの**
- 撹乱項の分散の最尤推定量は
$$
\hat\sigma^2=\frac1T\sum_{t=1}^{T}(y_t-\hat c-\hat\phi y_{t-1})^2
\tag{2.33}
$$

---

# 【補足】$\hat\sigma^2$ の導出と OLS の $s^2$ との違い

$\mathrm{SSR}:=\sum(y_t-\hat c-\hat\phi y_{t-1})^2$ とおき，$\mathcal{L}$ を $\sigma^2$ で微分して0とおくと
$$
\frac{\partial\mathcal{L}}{\partial\sigma^2}=-\frac{T}{2\sigma^2}+\frac{\mathrm{SSR}}{2(\sigma^2)^2}=0
\quad\Longrightarrow\quad
\hat\sigma^2=\frac{\mathrm{SSR}}{T}
$$

| | 分母 | 由来 |
|:--|:--|:--|
| OLS の $s^2$ (2.30) | $T-2$ | 推定したパラメータ数で自由度を調整 |
| 最尤法の $\hat\sigma^2$ (2.33) | $T$ | 尤度の最大化 |

$T$ が大きければ両者の差は無視できる。

---

# 条件付き最尤法と一般の場合

**初期値の扱い**：$y_0$ は**所与**（すでに分かっている定数）として扱うことが多い。確率変数として扱うほうが正確だが，計算が複雑になるうえ，$T$ が大きければ $y_0$ の影響は無視できるからである。これを**条件付き最尤法**という。

**一般化**：(2.31) の条件付き分布を，それぞれのモデルから導かれる $y_t$ の条件付き分布に置き換えれば，ARMA や GARCH モデルにも同じ方法を使える。時点 $t-1$ までに利用可能な**情報集合**を $\Omega_{t-1}$ とすると
$$
\mathcal{L}(\boldsymbol\theta)=\sum_{t=1}^{T}\log f_{Y_t|\Omega_{t-1}}(y_t|\Omega_{t-1};\boldsymbol\theta)
\tag{2.34}
$$
を最大化する $\boldsymbol\theta$ が最尤推定量。MA・ARMA では，$\varepsilon_t$ を順に計算するために $\varepsilon$ の初期値も必要になるが，期待値の0を用いればよい。

---

# 最尤推定量の性質

<div class="thm">

**定理2.5（最尤推定量の性質）**：$y_t$ が定常かつ反転可能な ARMA($p,q$) 過程で，$\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$ とする。次数 $p,q$ は正しく，AR 特性方程式と MA 特性方程式は共通の解をもたないとする。このとき，最尤推定量は

1. 一致推定量である
2. 推定誤差を $\sqrt T$ 倍して基準化したものは，漸近的に正規分布に従う
3. 一致推定量の中で漸近的に最小の分散共分散行列をもつ

</div>

このうち 3 は，標本が大きいとき，最尤推定量よりばらつきの小さい一致推定量はないことを意味する。ただし，これは $\varepsilon_t$ の分布の仮定が正しい場合の性質である。証明は Brockwell and Davis (1991, 8章・10章) を参照。

---

# 2.4 ARMA モデルの選択

真のモデルが定常かつ反転可能な ARMA($p,q$) 過程であるとして，データに最適な ARMA モデルを決める（Box and Jenkins (1976) の考え方が基礎）。

1. **モデル候補の選択**（2.4.1 項）：標本自己相関と標本偏自己相関で候補を絞る（次数 $p,q$ の組み合わせは多く，すべてを推定するのは手間がかかるため）
2. **情報量規準による選択**（2.4.2 項）：候補を推定し，AIC・SIC で最適なモデルを選ぶ
3. **モデルの診断**（2.4.3 項）：残差に自己相関が残っていないかを検定する

各モデルの自己相関の性質（復習）：

- AR 過程と ARMA 過程の自己相関の絶対値は**指数的に減衰**
- MA($q$) 過程の自己相関は **$q+1$ 次以降0**

標本自己相関が $q+1$ 次から急に0になっていれば（**切断**），MA($q$) の可能性が高い。しかし，AR と ARMA はどちらも減衰するだけなので，**自己相関だけでは区別が難しい**。そこで，次の偏自己相関も用いる。

---

# 偏自己相関

<div class="def">

**定義（偏自己相関）**：$k$ 次偏自己相関 $\alpha_k$ は，$y_t$ と $y_{t-k}$ から間にある $y_{t-1},\dots,y_{t-k+1}$ の影響を取り除いたものの間の相関である。より正確には，$y_t$ を定数と $y_{t-1},\dots,y_{t-k}$ に**線形射影**したときの $y_{t-k}$ の係数で定義される。$k$ の関数とみたものを**偏自己相関関数**という。

</div>

- 例えば AR(1) の $y_t$ は $y_{t-2}$ を直接には含まないが，$y_{t-1}$ を通じて相関をもつ（$\rho_2=\phi_1^2$）。偏自己相関は，このような間接的な相関を除き，直接の関係だけを測る。
- **AR($p$)**：$y_t$ から $y_{t-1},\dots,y_{t-p}$ の影響を除くと自己相関のない $\varepsilon_t$ だけが残る ⇒ **$p+1$ 次以降の偏自己相関は0**
- **MA**：AR($\infty$) で書き直せるので無限の偏自己相関をもつが，AR 係数は指数的に減衰するので **偏自己相関も指数的に減衰**。ARMA も同様。

---

# 【補足】偏自己相関の計算

$y_t$ を $y_{t-1},\dots,y_{t-k}$ に射影した係数 $a_1,\dots,a_k$ は，**ユール・ウォーカー方程式と同じ形の連立方程式**
$$
\begin{bmatrix}1&\rho_1&\cdots&\rho_{k-1}\\ \rho_1&1&\cdots&\rho_{k-2}\\ \vdots&&\ddots&\vdots\\ \rho_{k-1}&\rho_{k-2}&\cdots&1\end{bmatrix}
\begin{bmatrix}a_1\\a_2\\\vdots\\a_k\end{bmatrix}=
\begin{bmatrix}\rho_1\\\rho_2\\\vdots\\\rho_k\end{bmatrix}
$$
を解いて得られ，$\alpha_k=a_k$（最後の係数）。$k=1,2$ では
$$
\alpha_1=\rho_1,\qquad \alpha_2=\frac{\rho_2-\rho_1^2}{1-\rho_1^2}
$$
**確認**：AR(1) では $\rho_2=\phi_1^2=\rho_1^2$ なので $\alpha_2=0$（2次以降の偏自己相関は0）。AR(2) では $\alpha_2=\phi_2$ となる（例2.3の $\rho_1,\rho_2$ を代入して確かめられる）。

---

# 標本偏自己相関とモデル候補

**標本偏自己相関** $\hat\alpha_k$ は，$y_t$ を定数と $y_{t-1},\dots,y_{t-k}$ に回帰したときの $y_{t-k}$ の **OLS 係数推定量**で与えられる。$y_t$ が iid 系列なら $\hat\alpha_k$ は漸近的に $N(0,1/T)$ に従うので，標本自己相関と同様に $\alpha_k=0$ を検定できる。

**表2.2 自己相関と偏自己相関の性質**

| モデル | 自己相関 | 偏自己相関 |
|:--|:--|:--|
| AR($p$) | 減衰していく | **$p+1$ 次以降0** |
| MA($q$) | **$q+1$ 次以降0** | 減衰していく |
| ARMA | 減衰していく | 減衰していく |

例えば，標本自己相関が減衰していく傾向があり，標本偏自己相関が4次以降0に近ければ AR(3) の可能性が高い。ただし，**MA と ARMA の偏自己相関はどちらも減衰するので，偏自己相関だけでは区別が難しい**。

---

# 自己相関と偏自己相関（図解）

<img src="assets/ts2-6-acf-pacf.svg" width="1080" />

- AR(2)：偏自己相関が3次以降0，MA(1)：自己相関が2次以降0
- ARMA(1,1)：どちらも減衰していく

---

# モデル候補選択の注意点

1. 標本自己相関・標本偏自己相関は**推定誤差を含む**。真の値が0でも推定値がちょうど0になることはまずなく，真の値が0でなくても有意にならないことは大いにある ⇒ **0かどうかの判断は慎重に**。
2. 「減衰している」と「切断されている」の差は微妙で，**判断は主観的にならざるを得ない**。
3. そもそも標本自己相関・標本偏自己相関だけでは **ARMA 過程の次数は決められない**。

⇒ 通常は，標本自己相関や標本偏自己相関で**可能性のあるモデルを多めに候補として残した**後，**客観的な基準**で最良のモデルを選ぶ。その客観的な基準を与えるのが**情報量規準**である。

---

# 2.4.2 情報量規準

**情報量規準** (information criterion) は最尤法の推定結果を基に最適なモデルを選択する客観的な基準であり，一般に
$$
\mathrm{IC}:=-2\mathcal{L}(\hat{\boldsymbol\theta})+p(T)k
\tag{2.35}
$$
で定義される。$\mathcal{L}(\hat{\boldsymbol\theta})$ は最大対数尤度，$T$ は標本数，$p(T)$ は $T$ の関数，$k$ は推定したパラメータの数。**情報量規準が最も小さいモデル**を最適なモデルとして選ぶ。

---

# 情報量規準の2つの項の意味

(2.35) の2つの項は，それぞれ次の意味をもつ。

- 第1項：**モデルの当てはまり**。モデルを複雑にすると必ず小さくなる。
- 第2項：モデルが複雑になることへの**ペナルティー**。パラメータが増えるほど，1つ1つの推定精度が下がるため。
- 第1項だけで選ぶと，常に最も複雑なモデルが選ばれてしまう。第2項を加えることで，当てはまりの改善がパラメータの増加に見合うかを評価する。

> 実際には第2項は平均対数尤度や事後確率の計算で必要になる項（AIC では平均対数尤度のバイアス補正）であり，「ペナルティー」はその解釈（小西・北川, 2004）。$T$ で割って定義する場合もある。

---

# AIC と SIC

$$
\begin{align*}
\mathrm{AIC}&:=-2\mathcal{L}(\hat{\boldsymbol\theta})+2k\qquad(\text{赤池情報量規準：}p(T)=2)\\
\mathrm{SIC}&:=-2\mathcal{L}(\hat{\boldsymbol\theta})+\log(T)\,k\qquad(\text{Schwarz 情報量規準，BIC：}p(T)=\log T)
\end{align*}
$$

- $\log T>2$，すなわち $T\geqq8$ なら SIC のほうがペナルティーが大きい ⇒ **SIC は AIC より小さいモデルを選ぶ傾向**。2つが同じモデルを選ぶとは限らない。
- 真のモデルを有限次の AR($p$) とすると，AIC が選ぶ $\hat p$，SIC が選ぶ $\tilde p$ について
$$
\lim_{T\to\infty}P(\hat p<p)=0,\quad \lim_{T\to\infty}P(\hat p>p)>0,\qquad \lim_{T\to\infty}P(\tilde p=p)=1
$$
標本数を増やすと真の次数を選ぶ確率が1に近づく性質を**一致性**という。SIC は一致性をもつが，AIC は真の次数より大きいモデルを選ぶ確率が0にならないので，一致性をもたない。

---

# AIC と SIC のどちらを使うか

SIC が優れているように見えるが，必ずしもそうではない。

- 真のモデルが AR($\infty$) の場合，**AIC はある種の漸近最適性をもつ**（標本数が大きいとき，予測誤差がほぼ最小になるモデルを選ぶ）。
- AIC が過大なモデルを選んでも，標本数が大きくなれば過大な部分のパラメータの最尤推定量は真の値0に収束するので，それほど大きな問題ではない。
- AIC と SIC が異なるモデルを選んだ場合，どちらを採用するかは難しく，**分析者に委ねられる部分が多い**。

AIC や SIC は後の章のより複雑なモデルにも適用できるが，その場合の性質は一般には分かっておらず，**慣例として用いられている**のが現状である。

---

# 2.4.3 モデルの診断

真のモデルでは $\varepsilon_t$ はホワイトノイズなので，選んだモデルが適切なら**残差 $\hat\varepsilon_t$ もほとんど自己相関をもたない**はず。

⇒ 1.4 節の方法で**残差の自己相関を検定**する。ただし，残差はデータに合うように計算されるので，真の $\varepsilon_t$ より自己相関が小さめに出る。そこで検定の自由度を下げる：

<div class="thm">

**命題（残差のかばん検定）**：$y_t$ が定常かつ反転可能な ARMA($p,q$) 過程で，$\varepsilon_t$ が分散有限の iid 系列とする。正しい次数で推定したモデルの残差から (1.11) の $Q(m)$ を計算すると，$T$ と $m$ が大きいとき（$m>p+q$），近似的に
$$
Q(m)\ \overset{a}{\sim}\ \chi^2(m-p-q)
$$
が成り立つ。証明は Box and Pierce (1970) を参照。

</div>

$Q(m)$ が $\chi^2(m-p-q)$ の95%点より大きければ帰無仮説を棄却し，残差に自己相関が残っていると判断する。その場合は，次数を増やすなどしてモデルを修正する。

---

# 例2.7：日本の経済成長率の分析（モデル候補）

例1.1の日本の経済成長率（鉱工業生産指数の成長率）で，モデル選択と診断を行う。

- **標本自己相関**：3期までが大きく，13〜15期も有意
- **標本偏自己相関**：4期までが大きく，11期と13期も有意

13期前後は季節的な要因も考えられるので，短期の自己相関（3期まで）と偏自己相関（4期まで）のモデル化に焦点をおく。

- 自己相関が4期以降0とみなす ⇒ **MA(3)**
- 偏自己相関が5期以降0とみなす ⇒ **AR(4)**
- どちらも減衰しているとみなす ⇒ **ARMA**（次数選択は難しいので ARMA(2,2) までを網羅的に推定）

候補：MA(3), AR(4), ARMA(1,1), ARMA(2,1), ARMA(1,2), ARMA(2,2)

---

# 例2.7：モデル選択と診断の結果

**表2.3 日本の経済成長率に対するモデル選択の結果**（AIC・SIC は $T$ で割った値）

| モデル | AR(4) | MA(3) | ARMA(1,1) | ARMA(2,1) | ARMA(1,2) | ARMA(2,2) |
|:--|--:|--:|--:|--:|--:|--:|
| AIC | **3.230** | 3.240 | 3.329 | 3.274 | 3.235 | 3.246 |
| SIC | 3.285 | 3.283 | 3.361 | 3.317 | **3.278** | 3.300 |

AIC では **AR(4)**，SIC では **ARMA(1,2)** が選択される。両方を診断する：

- 残差のコレログラムでは，どちらも8期に有意な自己相関が残るが，短期の自己相関はかなり説明できている
- 10期までのかばん検定：AR(4) は $\chi^2(10-4)=\chi^2(6)$ と比較して P 値 0.149，ARMA(1,2) は $Q(10)=11.32$ を $\chi^2(10-1-2)=\chi^2(7)$ と比較して P 値 0.125

どちらも「残差に自己相関がない」という帰無仮説を棄却できないので，**ともに適切なモデル**と判断し，どちらかを用いて予測などを行えばよい。

---

# 問題2.5・問題2.6：実データ・人工データによる確認

<div class="prob">

**問題2.5**：問題1.5のデータを用いて，(1) 表2.3と図2.5の結果を確認せよ，(2) AR(4) モデルと ARMA(1,2) モデルの残差について，10期までの自己相関をかばん検定で検定せよ。

**問題2.6**：ある ARMA 過程から人工的に発生させたデータ $y_1,y_2,y_3$ について，(1) 20期までの標本自己相関と標本偏自己相関を描け，(2) 候補となるモデルを挙げよ，(3) 各モデルを推定し AIC と SIC を表2.3のようにまとめよ，(4) 選択されたモデルで診断を行え，(5) $y_2,y_3$ でも同様のことを行え。

</div>

**解答の方針**：例2.7の手順（標本自己相関・偏自己相関 → 候補 → AIC/SIC → 残差のかばん検定，自由度 $m-p-q$）をそのまま適用する。

問題2.6 については，ARMA 過程から発生させたデータを使って，この手順を次のスライドから実際に行う。

---

# 問題2.6：人工データの標本自己相関と標本偏自己相関

真のモデルを伏せて，ある ARMA 過程から $T=300$ のデータを発生させた（問題2.6 の人工データの代わり）。

<img src="assets/ts2-9-bj-acf-pacf.svg" width="1080" />

- 標本自己相関・標本偏自己相関とも**減衰していく**ように見え，どちらも明確な切断はない
- ⇒ AR($p$)（$p\leqq3$），MA($q$)（$q\leqq3$），ARMA(2,2) までを候補とする

---

# 問題2.6：情報量規準による選択

各候補を最尤法で推定した結果（AIC・SIC は $T$ で割った値，$k$ は定数と $\sigma^2$ を含むパラメータ数）

| モデル | AR(1) | AR(2) | AR(3) | MA(1) | MA(2) |
|:--|--:|--:|--:|--:|--:|
| AIC | 2.946 | 2.883 | 2.856 | 3.153 | 2.933 |
| SIC | 2.983 | 2.933 | 2.918 | 3.190 | 2.982 |

| モデル | MA(3) | ARMA(1,1) | ARMA(2,1) | ARMA(1,2) | ARMA(2,2) |
|:--|--:|--:|--:|--:|--:|
| AIC | 2.909 | **2.845** | 2.849 | 2.848 | 2.854 |
| SIC | 2.970 | **2.895** | 2.911 | 2.910 | 2.928 |

- AIC・SIC ともに **ARMA(1,1)** を選択。ARMA(2,1)，ARMA(1,2) も AIC の差はわずか

---

# 問題2.6：推定結果と真のモデル

- 真のモデル：$y_t=0.4+0.6y_{t-1}+\varepsilon_t+0.5\varepsilon_{t-1}$，$\varepsilon_t\sim\mathrm{iid}\,N(0,1)$（$\mu=0.4/(1-0.6)=1$）
- ARMA(1,1) の推定値：$\hat\mu=1.077$，$\hat\phi_1=0.631$，$\hat\theta_1=0.452$，$\hat\sigma^2=0.977$
- 標本自己相関・偏自己相関だけでは次数が決まらなかったが，情報量規準は真の次数を選んだ。ただし AIC と SIC の差は小さく，別の乱数では ARMA(2,1) などが選ばれることもある（$T=300$ でも次数選択には不確実性がある）

> statsmodels の `ARIMA` が出力する `const` は定数項 $c$ ではなく**期待値 $\mu$** の推定値である（$\hat c=\hat\mu(1-\hat\phi_1)\approx0.40$）。

---

# 問題2.6：モデルの診断

<img src="assets/ts2-10-bj-resid.svg" width="940" />

| モデル | $Q(10)$ | 自由度 $10-p-q$ | P 値 |
|:--|--:|--:|--:|
| AR(1) | 29.07 | 9 | 0.001 |
| ARMA(1,1) | 11.00 | 8 | 0.202 |

AR(1) では残差に自己相関が残り棄却されるが，ARMA(1,1) は棄却されない ⇒ ARMA(1,1) は適切なモデル。

---

# 問題2.6：Python による実装

```python
import numpy as np
from scipy import stats
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import ArmaProcess
from statsmodels.tsa.stattools import acf, pacf

rng = np.random.default_rng(2010); T = 300
proc = ArmaProcess(ar=[1, -0.6], ma=[1, 0.5])     # (1 - 0.6L) y_t = (1 + 0.5L) e_t
y = 1.0 + proc.generate_sample(T, distrvs=rng.standard_normal, burnin=200)
print(acf(y, nlags=20)[1:], pacf(y, nlags=20, method="ols")[1:])

for p, q in [(1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 1), (1, 2), (2, 2)]:
    m = ARIMA(y, order=(p, 0, q), trend="c").fit()
    k = p + q + 2                                 # 定数・係数・sigma^2
    print(p, q, (-2 * m.llf + 2 * k) / T, (-2 * m.llf + np.log(T) * k) / T)
```

- `ArmaProcess` の AR 多項式は $1-\phi_1L-\cdots$ の係数（符号に注意）
- AIC・SIC は表2.3にそろえて $T$ で割っている

---

# 問題2.6：診断の実装

```python
m = ARIMA(y, order=(1, 0, 1), trend="c").fit()
r = acf(m.resid, nlags=10)[1:]                      # 残差の標本自己相関
Q = T * (T + 2) * np.sum(r**2 / (T - np.arange(1, 11)))   # (1.11)
df = 10 - 1 - 1                                     # m - p - q
print(Q, stats.chi2.sf(Q, df))                      # Q(10) と P 値
```

statsmodels の関数を使う場合：

```python
from statsmodels.stats.diagnostic import acorr_ljungbox
print(acorr_ljungbox(m.resid, lags=[10], model_df=2))   # model_df = p + q
```

- `model_df` を指定すると自由度が $m-p-q$ に修正される

---

# 第2章のまとめ

- **MA($q$)**：常に定常。自己相関は $q+1$ 次以降0。同じ自己相関をもつ過程が複数あるので**反転可能**なもの（MA 特性方程式の解がすべて単位円の外）を選ぶ。
- **AR($p$)**：AR 特性方程式の解がすべて単位円の外なら定常。自己相関は**ユール・ウォーカー方程式**に従い指数的に減衰し，循環も表現できる。
- **ARMA($p,q$)**：定常性は AR 部分，反転可能性は MA 部分で決まる。$q+1$ 次以降の自己相関はユール・ウォーカー方程式に従う。
- **推定**：AR は OLS（一致性はあるが小標本バイアス），一般には（条件付き）最尤法。正規分布の下で AR 係数の最尤推定量は OLS と一致。
- **モデル選択**：自己相関・偏自己相関（表2.2）で候補 → AIC・SIC → 残差のかばん検定（自由度 $m-p-q$）。

> **次回（第3章 予測）**：ARMA モデルを用いた予測の考え方と方法。
