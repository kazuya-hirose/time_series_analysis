---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第3章　予測'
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

### 第3章　予測

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第3章：本章のねらいと全体像

時系列モデルを使う大きな目的の1つは，**過去のデータから将来を予測する**ことである。第2章の ARMA モデルを使った予測の考え方と計算方法を学ぶ。

- **3.1 予測の基礎**：何をもって「良い予測」とするか（MSE と最適予測），本章の仮定
- **3.2 AR 過程の予測**：点予測・MSE・逐次予測，平均回帰性
- **3.3 区間予測**：正規分布に基づく区間予測，シミュレーションによる近似
- **3.4 MA 過程の予測**：無限個／有限個の観測値がある場合
- **3.5 ARMA 過程の予測**：AR と MA の組み合わせ

> 第1・2章と同様に，**章末問題は本文中の関連する箇所で解答**し，シミュレーションなどの追加の実験は**最後の付録**にまとめる。

---

# 3.1.1 予測の考え方：簡単な例

$y_t$ が定常 AR(1) 過程
$$
y_t=10+0.9y_{t-1}+\varepsilon_t
\tag{3.1}
$$
に従い，$\varepsilon_t$ は **確率 0.8 で 3，確率 0.2 で $-12$** をとる iid 系列（期待値 $0.8\cdot3+0.2\cdot(-12)=0$）とする。時点 $t$ で $y_t=110$ が観測されたとき，$y_{t+1}$ をどう予測するか？

| 予測 | 考え方 | 値 |
|:--|:--|--:|
| A | 過程の期待値 $\mu=10/(1-0.9)$ | $\hat y^{\mathrm A}_{t+1\mid t}=100$ |
| B | 最も起こりやすい値：$10+0.9\cdot110+3$（確率 0.8） | $\hat y^{\mathrm B}_{t+1\mid t}=112$ |
| C | $y_t=110$ を所与とした期待値：$10+0.9\cdot110+E[\varepsilon_{t+1}]$ | $\hat y^{\mathrm C}_{t+1\mid t}=109$ |

どれも自然な考え方に見えるが，値は異なる。どれが最も良いかを決めるには，予測の良さを測る基準が必要になる。

---

# 予測誤差は確率変数

予測誤差 $\hat e_{t+1|t}=y_{t+1}-\hat y_{t+1|t}$ で比べる。$y_{t+1}$ は 112（確率 0.8）か 97（確率 0.2）の2通り：

$$
\varepsilon_{t+1}=3\ (y_{t+1}=112):\quad
\hat e^{\mathrm A}=12,\quad \hat e^{\mathrm B}=0,\quad \hat e^{\mathrm C}=3
\tag{3.2}
$$
$$
\varepsilon_{t+1}=-12\ (y_{t+1}=97):\quad
\hat e^{\mathrm A}=-3,\quad \hat e^{\mathrm B}=-15,\quad \hat e^{\mathrm C}=-12
\tag{3.3}
$$

- 前者なら B，後者なら A が最も良い ⇒ **どの予測が最良かは $y_{t+1}$ の実現値次第**で，常に予測誤差を最小にする予測は存在しない。
- 予測する時点では $y_{t+1}$ がまだ分からないので，予測誤差は**確率変数**である。そのため，1回ごとの誤差の大きさではなく，起こりうる誤差を平均した大きさで予測を比べる。
- 経済・ファイナンスでは**平均2乗誤差** (MSE; mean squared error)，すなわち予測誤差の2乗の期待値を基準にすることが多い。

---

# 平均2乗誤差と最適予測

<div class="def">

**定義3.1（最適予測）**：MSE を最小にする予測を**最適予測** (optimal forecast) という。

</div>

- 予測誤差は正にも負にもなるので，単純な期待値では打ち消し合う ⇒ **2乗して符号の影響を除いてから**期待値をとる。
- 絶対値をとる**平均絶対誤差** (MAE) もあるが，MSE のほうが微分しやすく数学的に扱いやすいので，最適予測の議論ではほぼ MSE が使われる。

例の3つの予測の MSE は
$$
\begin{aligned}
\mathrm{MSE}(\hat y^{\mathrm A})&=0.8\times12^2+0.2\times(-3)^2=121\\
\mathrm{MSE}(\hat y^{\mathrm B})&=0.8\times0^2+0.2\times(-15)^2=45\\
\mathrm{MSE}(\hat y^{\mathrm C})&=0.8\times3^2+0.2\times(-12)^2=36
\end{aligned}
$$
となり，**予測 C が最適予測**である。

---

# 条件付き期待値

予測 A と C はどちらも「$y_{t+1}$ の期待値」だが値が違う。違いは**使っている情報**：

- 予測 A：$y_t=110$ を使わない期待値（条件なし期待値）$E[y_{t+1}]=100$
- 予測 C：$y_t=110$ を使った期待値＝**条件付き期待値** $E[y_{t+1}\mid y_t=110]=109$

$y_t=110$ を所与とした $y_{t+1}$ の**条件付き確率分布**は
$$
P(y_{t+1}=112\mid y_t=110)=0.8,\qquad P(y_{t+1}=97\mid y_t=110)=0.2
$$
条件付き期待値は，この分布で計算した期待値である。MSE が最小になる予測値を求めるため，予測値を $c$ とおくと
$$
\mathrm{MSE}(c)=0.8(112-c)^2+0.2(97-c)^2,\qquad
\frac{d\,\mathrm{MSE}(c)}{dc}=-1.6(112-c)-0.4(97-c)=0
$$
より $c=0.8\times112+0.2\times97=109$。**MSE を最小にする予測は条件付き期待値**であり，3つの候補の中で C が最良だったのは偶然ではない。

---

# 【補足】MAE を基準にすると最適予測は変わる

同じ例で **MAE**（予測誤差の絶対値の期待値）を計算すると
$$
\begin{aligned}
\mathrm{MAE}(\hat y^{\mathrm A})&=0.8\times12+0.2\times3=10.2\\
\mathrm{MAE}(\hat y^{\mathrm B})&=0.8\times0+0.2\times15=3.0\\
\mathrm{MAE}(\hat y^{\mathrm C})&=0.8\times3+0.2\times12=4.8
\end{aligned}
$$
となり，**MAE では予測 B が最良**になる。

- 一般に，MAE を最小にする予測は**条件付き中央値**であることが知られている。この例の条件付き分布の中央値は 112（＝予測 B）。
- **「最適予測」は評価基準に依存する**。本書（と以下）では MSE を基準とし，最適予測＝条件付き期待値とする。
- 正規分布のように対称な分布では，条件付き期待値と条件付き中央値は一致する。

---

# 3.1.2 表記と仮定

- 時点 $t$ で利用可能な情報集合 $\Omega_t:=\{y_t,y_{t-1},\dots,y_1\}$ を用いて，$h$ 期先の $y_{t+h}$ を予測する（$h$：予測期間）。
- 予測を $\hat y_{t+h|t}$，予測誤差を $\hat e_{t+h|t}:=y_{t+h}-\hat y_{t+h|t}$ と書く。
- MSE の正確な定義は（条件付き期待値を用いて）
$$
\mathrm{MSE}(\hat y_{t+h|t}):=E\!\left[(y_{t+h}-\hat y_{t+h|t})^2\mid\Omega_t\right]=E\!\left[\hat e_{t+h|t}^2\mid\Omega_t\right]
$$

条件付き期待値を $\mu_{t+h|t}:=E[y_{t+h}\mid\Omega_t]$ とすると，任意の予測の MSE は
$$
E\!\left[(y_{t+h}-\hat y_{t+h|t})^2\mid\Omega_t\right]=E\!\left[(y_{t+h}-\mu_{t+h|t})^2\mid\Omega_t\right]+E\!\left[(\mu_{t+h|t}-\hat y_{t+h|t})^2\mid\Omega_t\right]
\tag{3.4}
$$
右辺第1項は予測の選び方によらず，第2項は非負で $\hat y_{t+h|t}=\mu_{t+h|t}$ のとき0になる。よって，MSE を最小にする**最適予測は条件付き期待値**である。

---

# 問題3.1：(3.4) の確認

<div class="prob">

**問題3.1**：(3.4) を確認せよ。

</div>

**解答**：$y_{t+h}-\hat y_{t+h|t}=(y_{t+h}-\mu_{t+h|t})+(\mu_{t+h|t}-\hat y_{t+h|t})$ と分解して2乗すると
$$
E\!\left[(y_{t+h}-\hat y_{t+h|t})^2\mid\Omega_t\right]=E\!\left[(y_{t+h}-\mu_{t+h|t})^2\mid\Omega_t\right]+E\!\left[(\mu_{t+h|t}-\hat y_{t+h|t})^2\mid\Omega_t\right]+2C
$$
$$
C:=E\!\left[(y_{t+h}-\mu_{t+h|t})(\mu_{t+h|t}-\hat y_{t+h|t})\mid\Omega_t\right]
$$
予測 $\hat y_{t+h|t}$ も $\mu_{t+h|t}$ も $\Omega_t$ の関数なので，$\Omega_t$ を所与とすれば**定数**として期待値の外に出せる：
$$
C=(\mu_{t+h|t}-\hat y_{t+h|t})\,E\!\left[y_{t+h}-\mu_{t+h|t}\mid\Omega_t\right]=(\mu_{t+h|t}-\hat y_{t+h|t})\,(\mu_{t+h|t}-\mu_{t+h|t})=0. \qquad\blacksquare
$$

> 第2項も $\Omega_t$ の下では定数なので，$E[(\mu_{t+h|t}-\hat y_{t+h|t})^2\mid\Omega_t]=(\mu_{t+h|t}-\hat y_{t+h|t})^2$。

---

# 本章の仮定

最適予測は条件付き期待値だが，どのような過程でも計算できるわけではない。計算できるように，本章では以下を仮定する。

1. **$\varepsilon_t$ は正規ホワイトノイズ**（$\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$）。
   - 点予測の議論は $\varepsilon_t$ が**期待値0の iid 系列**なら成り立つ。区間予測には分布の仮定が必要なので正規分布を仮定する。
   - $\varepsilon_t$ がホワイトノイズであることだけを仮定するなら，以下の点予測は（条件付き期待値ではなく）**最適線形予測**と解釈できる。
2. $y_t$ は**定常かつ反転可能な ARMA($p,q$) 過程**で，$p,q$ と**パラメータの値は既知**。
   - 実際はデータから推定するが，推定誤差が予測に与える影響は扱いが難しい。まず予測の仕組みを理解するため，ここでは考えない（影響は付録の実験3で確認）。
3. $t\geqq p$，$t\geqq q$（予測に十分な観測値がある）。

---

# 3.2 AR 過程の予測：2つの基本的な結果

最適予測を求めるには，条件付き期待値 $E[y_{t+h}\mid\Omega_t]$ を計算すればよい。正規ホワイトノイズの仮定の下では，次の2つの結果を使って計算できる。

$$
E[y_\tau\mid\Omega_t]=y_\tau,\qquad \tau\leqq t
\tag{3.5}
$$
$$
E[\varepsilon_{t+k}\mid\Omega_t]=0,\qquad k>0
\tag{3.6}
$$

- (3.5)：情報集合に入っている**過去の $y$ の条件付き期待値は実際の値そのもの**（常に成立）。
- (3.6)：**将来の $\varepsilon$ の条件付き期待値は0**。$\varepsilon_t$ が期待値0の**独立**系列なら成立するが，ホワイトノイズ（無相関）だけでは，過去の値から将来の $\varepsilon$ を予測できる可能性が残るので，一般に成立しない。

**計算の手順**：$y_{t+h}$ を「過去の $y$」と「将来の $\varepsilon$」に分解し，過去の $y$ は実際の値，将来の $\varepsilon$ は0で置き換える。

---

# AR(1) 過程の1期先・2期先予測

$y_t=c+\phi_1y_{t-1}+\varepsilon_t$，$\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$ を考える。

**1期先**：$y_{t+1}=c+\phi_1y_t+\varepsilon_{t+1}$ より
$$
\hat y_{t+1|t}=c+\phi_1y_t,\qquad \hat e_{t+1|t}=\varepsilon_{t+1},\qquad \mathrm{MSE}(\hat y_{t+1|t})=E[\varepsilon_{t+1}^2]=\sigma^2
$$
（$\varepsilon_{t+1}$ は過去と独立なので，$\Omega_t$ を条件としても期待値は変わらない。）

**2期先**：$y_{t+2}$ の式に含まれる $y_{t+1}$ はまだ観測されていないので，上の式を代入して $y_t$ で表すと
$$
y_{t+2}=c+\phi_1y_{t+1}+\varepsilon_{t+2}=(1+\phi_1)c+\phi_1^2y_t+\varepsilon_{t+2}+\phi_1\varepsilon_{t+1}
$$
$$
\hat y_{t+2|t}=(1+\phi_1)c+\phi_1^2y_t,\qquad
\mathrm{MSE}(\hat y_{t+2|t})=E[(\varepsilon_{t+2}+\phi_1\varepsilon_{t+1})^2]=(1+\phi_1^2)\sigma^2
$$
予測できない撹乱項が1つ増える分だけ，2期先予測の MSE は1期先以上になる。

---

# AR(1) 過程の $h$ 期先予測

$y_{t+h}$ の式に $y_{t+h-1},y_{t+h-2},\dots,y_{t+1}$ の式を順に代入し，観測された $y_t$ と将来の $\varepsilon$ だけで表すと
$$
y_{t+h}=c\sum_{k=1}^{h}\phi_1^{k-1}+\phi_1^hy_t+\sum_{k=0}^{h-1}\phi_1^k\varepsilon_{t+h-k}
$$
将来の $\varepsilon$ を0で置き換えたものが最適予測，残った $\varepsilon$ の項が予測誤差なので
$$
\hat y_{t+h|t}=c\sum_{k=1}^{h}\phi_1^{k-1}+\phi_1^hy_t=\frac{(1-\phi_1^h)c}{1-\phi_1}+\phi_1^hy_t
\tag{3.7}
$$
$$
\mathrm{MSE}(\hat y_{t+h|t})=E\!\left[\left(\sum_{k=0}^{h-1}\phi_1^k\varepsilon_{t+h-k}\right)^2\right]=\sigma^2\sum_{k=0}^{h-1}\phi_1^{2k}=\frac{(1-\phi_1^{2h})\sigma^2}{1-\phi_1^2}
\tag{3.8}
$$

---

# 【補足】(3.7)(3.8) の計算

(3.8) の2つ目の等号は，$\varepsilon$ が互いに無相関なので交差項の期待値が0になることによる。等比級数の和 $\sum_{k=0}^{h-1}r^k=(1-r^h)/(1-r)$ を $r=\phi_1$，$r=\phi_1^2$ に使った。$\mu=c/(1-\phi_1)$ を使うと (3.7) は
$$
\hat y_{t+h|t}-\mu=\phi_1^h\,(y_t-\mu)
$$
と書け，**現在の期待値からの乖離が $\phi_1^h$ 倍に縮む**ことがわかる。

**確認**：$h=1,2$ とすると $\hat y_{t+1|t}=c+\phi_1y_t$，$\hat y_{t+2|t}=(1+\phi_1)c+\phi_1^2y_t$，MSE は $\sigma^2$，$(1+\phi_1^2)\sigma^2$ となり，前のスライドと一致する。

---

# AR(1) 過程の最適予測の性質

1. **予測は $y_t$ だけに依存する**：$y_{t-1},y_{t-2},\dots$ の情報があっても使われない。AR(1) は1期前の値しか含まないので，$y_t$ を知れば過去の値は将来について追加の情報をもたない。
2. **平均回帰性** (mean reverting)：$|\phi_1|<1$ より $\phi_1^h\to0$ なので
$$
\hat y_{t+h|t}\ \xrightarrow{h\to\infty}\ \frac{c}{1-\phi_1}=\mu
$$
予測期間が長くなるほど現在の情報は役に立たなくなり，予測は過程の期待値に近づく。定常 AR 過程は**長期的には平均の方向へ戻る**と期待される。
3. **MSE は $h$ について単調に増加**し（予測期間が長いほど予測は難しい），$\phi_1^{2h}\to0$ より
$$
\mathrm{MSE}(\hat y_{t+h|t})\ \xrightarrow{h\to\infty}\ \frac{\sigma^2}{1-\phi_1^2}=\gamma_0
$$
定常過程では MSE が際限なく大きくなることはなく，**過程の分散が上限**になる。

---

# AR(1) 過程の予測（図解）

<img src="assets/ts3-1-ar1-forecast.svg" width="1080" />

- 網かけは95%区間予測（3.3節）を表す。$\phi_1=0.5$ では予測が数期で $\mu$ に戻り，区間もすぐに $\pm1.96\sqrt{\gamma_0}$ に達する
- $\phi_1=0.9$ では戻りが遅く，$\mu$ からの乖離が半分になるまでに $\log0.5/\log0.9\approx6.6$ 期かかる

---

# AR($p$) 過程の1期先・2期先予測

$$
y_t=c+\phi_1y_{t-1}+\phi_2y_{t-2}+\cdots+\phi_py_{t-p}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)
\tag{3.9}
$$

**1期先**：$y_{t+1}=c+\phi_1y_t+\phi_2y_{t-1}+\cdots+\phi_py_{t-p+1}+\varepsilon_{t+1}$ (3.10) より
$$
\hat y_{t+1|t}=c+\phi_1y_t+\phi_2y_{t-1}+\cdots+\phi_py_{t-p+1},\qquad
\mathrm{MSE}(\hat y_{t+1|t})=E[\varepsilon_{t+1}^2]=\sigma^2
\tag{3.11}
$$
（MSE が (3.12)。）

**2期先**：$y_{t+1}$ を代入して過去の $y$ と将来の $\varepsilon$ に分けると
$$
\begin{aligned}
y_{t+2}&=c+\phi_1y_{t+1}+\phi_2y_t+\cdots+\phi_py_{t-p+2}+\varepsilon_{t+2}\\
&=(1+\phi_1)c+(\phi_1^2+\phi_2)y_t+(\phi_1\phi_2+\phi_3)y_{t-1}+\cdots+\phi_1\phi_py_{t-p+1}+\varepsilon_{t+2}+\phi_1\varepsilon_{t+1}
\end{aligned}
$$
$$
\hat y_{t+2|t}=(1+\phi_1)c+(\phi_1^2+\phi_2)y_t+(\phi_1\phi_2+\phi_3)y_{t-1}+\cdots+\phi_1\phi_py_{t-p+1}
\tag{3.13}
$$
MSE は $E[(\varepsilon_{t+2}+\phi_1\varepsilon_{t+1})^2]=(1+\phi_1^2)\sigma^2$。

---

# 逐次予測

3期先以降も過去の $y$ だけの式に直していくと，係数がどんどん複雑になる。そこで，1期先から順に予測し，式に現れる将来の $y$ を**すでに求めた予測値で置き換える**。これを**逐次予測**という。2期先なら
$$
\hat y_{t+2|t}=c+\phi_1\hat y_{t+1|t}+\phi_2y_t+\cdots+\phi_py_{t-p+2}
\tag{3.14}
$$
一般に
$$
\hat y_{t+h|t}=c+\phi_1\hat y_{t+h-1|t}+\phi_2\hat y_{t+h-2|t}+\cdots+\phi_p\hat y_{t+h-p|t},\qquad \hat y_{\tau|t}=y_\tau\ (\tau\leqq t)
$$

- **なぜ正しいか**：条件付き期待値は線形なので，$y_{t+h}=c+\sum\phi_iy_{t+h-i}+\varepsilon_{t+h}$ の両辺の $E[\cdot\mid\Omega_t]$ をとれば，そのまま上式になる（$E[\varepsilon_{t+h}\mid\Omega_t]=0$）。
- コンピュータなら $h$ が大きくても簡単に計算できる。
- ただし，逐次予測で求まるのは予測値だけで，予測誤差に含まれる $\varepsilon$ の係数は分からないので，**MSE は計算できない**。MSE は，後の【補足】で MA($\infty$) 表現を使って求める。

---

# 問題3.2：(3.13) と (3.14) の一致

<div class="prob">

**問題3.2**：(3.13) と (3.14) が一致することを確認せよ。

</div>

**解答**：(3.14) に (3.11) を代入する。
$$
\hat y_{t+2|t}=c+\phi_1\left(c+\phi_1y_t+\cdots+\phi_{p-1}y_{t-p+2}+\phi_py_{t-p+1}\right)+\phi_2y_t+\phi_3y_{t-1}+\cdots+\phi_py_{t-p+2}
$$
同じ $y$ の項をまとめると
| 項 | 係数 |
|:--|:--|
| 定数 | $c+\phi_1c=(1+\phi_1)c$ |
| $y_{t-j}$（$0\leqq j\leqq p-2$） | $\phi_1\phi_{j+1}+\phi_{j+2}$（$j=0$ なら $\phi_1^2+\phi_2$） |
| $y_{t-p+1}$ | $\phi_1\phi_p$ |

で (3.13) と一致。$\blacksquare$

---

# 定理3.1：AR($p$) 過程の最適予測の性質

<div class="thm">

**定理3.1（AR($p$) 過程の最適予測の性質）**：

1. 最適予測は**直近 $p$ 期**の値 $y_t,y_{t-1},\dots,y_{t-p+1}$ のみに依存する。
2. 予測期間が長くなるにつれて，過去の観測値の影響は**指数的に減衰**し，最適予測は**過程の期待値に収束**する。
3. 予測期間が長くなるにつれて，MSE は**単調に増大**し，**過程の分散に収束**する。

</div>

- (1) は，1期先予測が直近 $p$ 期の値だけで決まり，2期先以降もその値と予測値だけから計算されることから分かる。(2)(3) は次の【補足】で示す。
- 性質 (2) は，現在の値が期待値から離れていても，将来は期待値の方向へ戻ると予測されること，つまり AR($p$) 過程が**平均回帰的**であることを示している。

---

# 【補足】MA($\infty$) 表現による $h$ 期先 MSE と定理3.1の証明

定常 AR($p$) は $y_t=\mu+\sum_{j=0}^{\infty}\psi_j\varepsilon_{t-j}$（$\psi_0=1$）と書ける（2.2.1 項）。係数は $\psi_j=\phi_1\psi_{j-1}+\cdots+\phi_p\psi_{j-p}$（$\psi_{j}=0,\ j<0$）で逐次的に求まる。$y_{t+h}$ を将来と過去の撹乱項に分けると
$$
y_{t+h}=\mu+\underbrace{\sum_{j=0}^{h-1}\psi_j\varepsilon_{t+h-j}}_{\text{将来（予測できない）}}+\underbrace{\sum_{j=h}^{\infty}\psi_j\varepsilon_{t+h-j}}_{\text{過去（}\Omega_t\text{ からわかる）}}
$$
後者が最適予測と $\mu$ の差なので
$$
\hat e_{t+h|t}=\sum_{j=0}^{h-1}\psi_j\varepsilon_{t+h-j},\qquad
\mathrm{MSE}(\hat y_{t+h|t})=\sigma^2\sum_{j=0}^{h-1}\psi_j^2
$$
- **(3)**：$h$ とともに非負の項 $\sigma^2\psi_{h-1}^2$ が加わるので単調増加し，$\sigma^2\sum_{j=0}^{\infty}\psi_j^2=\gamma_0$ に収束する。
- **(2)**：$\hat y_{t+h|t}-\mu=\sum_{j\geqq h}\psi_j\varepsilon_{t+h-j}$ で，$\psi_j$ は指数的に減衰するので0に収束する。$\blacksquare$
- AR(1) では $\psi_j=\phi_1^j$ で (3.8) に一致する。

---

# 3.3 区間予測

- **点予測** (point forecast)：$y_{t+h}$ を1つの値で予測する（前節）。
- **区間予測** (interval forecast)：$y_{t+h}$ を含むと思われる区間を予測する。$y_{t+h}$ を $\alpha$% の確率で含む区間を予測することを **$h$ 期先 $\alpha$% 区間予測**という。

**区間予測の利点**
- 連続確率変数では，点予測が実際の値と一致する確率は0。区間予測なら**正しい値を含む確率**を評価できる。
- 予測の不確実性が，$y$ と同じ単位の**区間の長さ**で表されるので，2乗した単位をもつ MSE よりわかりやすい。
- 政策や戦略では「良い・普通・悪い」のシナリオを考えることが多い。点予測を普通，区間の上限と下限を良い・悪いシナリオに使える。

$y_{t+h}$ が区間に入る確率を計算するので，区間予測には期待値だけでなく，$\Omega_t$ を所与としたときの $y_{t+h}$ の**条件付き分布**が必要になる。

---

# 1期先区間予測

AR($p$) では (3.10) より，$\Omega_t$ を所与とすると確率的なのは $\varepsilon_{t+1}$ だけ。$\varepsilon_{t+1}$ は正規分布なので，$y_{t+1}$ の条件付き分布も正規分布で
$$
y_{t+1}\mid\Omega_t\ \sim\ N\!\left(\hat y_{t+1|t},\ \mathrm{MSE}(\hat y_{t+1|t})\right)
$$
（条件付き期待値＝最適予測 (3.11)，条件付き分散 $\mathrm{Var}[\varepsilon_{t+1}]=\sigma^2$＝MSE）。

$y\sim N(\mu,\sigma^2)$ なら $P(-1.96\leqq(y-\mu)/\sigma\leqq1.96)=0.95$，つまり $P(\mu-1.96\sigma\leqq y\leqq\mu+1.96\sigma)=0.95$ なので，**1期先95%区間予測**は
$$
\left(\hat y_{t+1|t}-1.96\sqrt{\mathrm{MSE}(\hat y_{t+1|t})},\ \ \hat y_{t+1|t}+1.96\sqrt{\mathrm{MSE}(\hat y_{t+1|t})}\right)
\tag{3.15}
$$

> 他の信頼水準では 1.96 を標準正規分布の両側点に置き換える（99%：2.58，90%：1.645）。

---

# 例3.1：AR(2) 過程の予測

$$
y_t=2+1.1y_{t-1}-0.3y_{t-2}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{iid}\,N(0,9)
$$
で，$y_{t-3}=11.6,\ y_{t-2}=9.5,\ y_{t-1}=16.5,\ y_t=19.0$ が観測されたとする。

**1期先**：(3.11)(3.12)(3.15) より
$$
\hat y_{t+1|t}=2+1.1\times19.0-0.3\times16.5=17.95\approx18.0,\qquad \mathrm{MSE}=9
$$
$$
95\%\text{区間：}(18.0-1.96\times3,\ 18.0+1.96\times3)=(12.1,\ 23.9)
$$

**【補足】2期先**（逐次予測と前の【補足】の $\psi_1=\phi_1=1.1$ を使う）：
$$
\hat y_{t+2|t}=2+1.1\times17.95-0.3\times19.0=16.05,\qquad \mathrm{MSE}=(1+1.1^2)\times9=19.89
$$
$$
95\%\text{区間：}16.05\pm1.96\sqrt{19.89}=(7.3,\ 24.8)
$$

---

# $h$ 期先区間予測とシミュレーション

$h$ 期先の予測誤差は正規分布に従う $\varepsilon_{t+1},\dots,\varepsilon_{t+h}$ の線形和で，$y_{t+h}\mid\Omega_t$ も正規分布なので，**$h$ 期先95%区間予測**は
$$
\left(\hat y_{t+h|t}-1.96\sqrt{\mathrm{MSE}(\hat y_{t+h|t})},\ \ \hat y_{t+h|t}+1.96\sqrt{\mathrm{MSE}(\hat y_{t+h|t})}\right)
\tag{3.16}
$$
AR($p$) の $h$ 期先 MSE は式の形では求めにくいので（厳密にはカルマンフィルター；Hamilton (1994)），**シミュレーションによる近似**を用いる：

1. 逐次予測で点予測 $\hat y_{t+1|t},\dots,\hat y_{t+h|t}$ を計算する
2. $\varepsilon^{(k)}_{t+1},\dots,\varepsilon^{(k)}_{t+h}\sim N(0,\sigma^2)$ を発生させ，$y_t,\dots,y_{t-p+1}$ を初期値にモデルを逐次シミュレートして $y^{(k)}_{t+h|t}$ を得る
3. 2 を $N$ 回繰り返し，$\mathrm{MSE}(\hat y_{t+h|t})\approx\frac1N\sum_{k=1}^{N}(y^{(k)}_{t+h|t}-\hat y_{t+h|t})^2$ を (3.16) に代入する

> $N$ を増やせば精度は任意に上げられる。【補足】の $\sigma^2\sum\psi_j^2$ なら**厳密な** MSE が簡単に求まる（付録の実験1で比較）。

---

# 問題3.3：AR(1) 過程の予測

<div class="prob">

**問題3.3**：$y_t=0.5y_{t-1}+\varepsilon_t$，$\varepsilon_t\sim\mathrm{iid}\,N(0,4)$ で，観測値が順に $-1.5,-2.2,-2.6,-1.5,2.9,2.5,-0.6,-0.6,1.5,4.0$ のとき，(1) 1期先点予測と MSE，(2) 1期先95%区間予測，(3) 2期先点予測と MSE，(4) 2期先95%区間予測を求めよ。(5) 観測値が $0.5,-1.5,-0.6,2.5,-1.9,1.1,-0.8,-0.3,1.2,4.0$ のとき，どの解答が変わるか。

</div>

**解答**：$c=0$，$\phi_1=0.5$，$\sigma^2=4$，最新の観測値 $y_t=4.0$。(3.7)(3.8) より

1. $\hat y_{t+1|t}=0.5\times4.0=2.0$，$\mathrm{MSE}=\sigma^2=4$
2. $2.0\pm1.96\times2=(-1.92,\ 5.92)$
3. $\hat y_{t+2|t}=0.5^2\times4.0=1.0$，$\mathrm{MSE}=(1+0.5^2)\times4=5$
4. $1.0\pm1.96\sqrt5=(-3.38,\ 5.38)$
5. **どの解答も変わらない**。AR(1) の予測は最新の観測値 $y_t$ だけに依存し（定理3.1(1)），$y_t=4.0$ は同じ。MSE は観測値に依存しない。$\blacksquare$

---

# 問題3.4：AR(2) 過程の予測

<div class="prob">

**問題3.4**：$y_t=1.1+0.3y_{t-1}-0.4y_{t-2}+\varepsilon_t$，$\varepsilon_t\sim\mathrm{iid}\,N(0,9)$ で，観測値が順に $-0.1,1.8,-1.5,0.5,1.6,2.0,0.1,-2.2,0.8,2.1$ のとき，(1) 1期先点予測，(2) 1期先95%区間予測，(3) 2期先点予測を求めよ。(4) 観測値が $-0.8,1.1,0.2,-0.3,-2.2,0.9,1.3,-0.5,-0.2,2.1$ のとき，どの解答が変わるか。

</div>

**解答**：直近2期 $y_t=2.1$，$y_{t-1}=0.8$ だけを使う（定理3.1(1)）。

1. $\hat y_{t+1|t}=1.1+0.3\times2.1-0.4\times0.8=1.41$
2. $1.41\pm1.96\times3=(-4.47,\ 7.29)$
3. 逐次予測 (3.14)：$\hat y_{t+2|t}=1.1+0.3\times1.41-0.4\times2.1=0.683$
4. $y_{t-1}$ が $0.8\to-0.2$ に変わるので**点予測はすべて変わる**：$\hat y_{t+1|t}=1.81$，区間 $(-4.07,\ 7.69)$，$\hat y_{t+2|t}=0.803$。**区間の幅（MSE $=9$）は変わらない**。$\blacksquare$

> 参考：2期先の MSE は $(1+\phi_1^2)\sigma^2=1.09\times9=9.81$，95%区間は $0.683\pm6.14$。

---

# 3.4 MA 過程の予測

反転可能な MA 過程を考える。最適予測が条件付き期待値であることは変わらない。しかし，MA 過程は**観測できない $\varepsilon$ の線形和**なので，まず過去の $\varepsilon$ の値を観測された $y$ から求める必要があり，その分だけ手順が増える。

**3.4.1 無限個の観測値がある場合**：反転可能な MA 過程は AR($\infty$) 表現 $y_t=\sum_{k=1}^{\infty}\eta_ky_{t-k}+\varepsilon_t$ をもつので，$\Omega_t=\{y_t,y_{t-1},\dots\}$ なら
$$
\varepsilon_t=y_t-\sum_{k=1}^{\infty}\eta_ky_{t-k}
\tag{3.17}
$$
として**過去の $\varepsilon$ を復元できる**。無限個の観測値は現実には得られないが，この場合は $\varepsilon$ を正確に復元できるので，まずここで予測の考え方を確かめ，有限個の場合は 3.4.2 項で扱う。

---

# 過去の撹乱項が観測できる場合の予測

$\{y_t,y_{t-1},\dots\}$ と $\{\varepsilon_t,\varepsilon_{t-1},\dots\}$ は同じ情報をもつので，(3.5)(3.6) に加えて
$$
E[\varepsilon_\tau\mid\Omega_t]=\varepsilon_\tau,\qquad \tau\leqq t
\tag{3.18}
$$
が使える。MA 過程の $y_{t+h}$ は将来か過去の $\varepsilon$ しか含まないので，(3.6)(3.18) だけで最適予測が求まる。

- AR 過程では $y_{t+h}$ を「過去の $y$ と将来の $\varepsilon$」に書き直す必要があったが，MA 過程ではその必要がない。

> ここで**反転可能性**（2.2.2 項）が効いている：反転可能でないと (3.17) の和が収束せず，$\varepsilon$ を過去の $y$ から復元できない。

---

# MA(2) 過程の予測

$$
y_t=\mu+\varepsilon_t+\theta_1\varepsilon_{t-1}+\theta_2\varepsilon_{t-2},\qquad \varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)
\tag{3.19}
$$

| $h$ | $y_{t+h}$ | 最適予測 $\hat y_{t+h\mid t}$ | MSE |
|:--|:--|:--|:--|
| 1 | $\mu+\varepsilon_{t+1}+\theta_1\varepsilon_t+\theta_2\varepsilon_{t-1}$ | $\mu+\theta_1\varepsilon_t+\theta_2\varepsilon_{t-1}$ (3.20) | $\sigma^2$ (3.21) |
| 2 | $\mu+\varepsilon_{t+2}+\theta_1\varepsilon_{t+1}+\theta_2\varepsilon_t$ | $\mu+\theta_2\varepsilon_t$ | $(1+\theta_1^2)\sigma^2$ |
| 3 | $\mu+\varepsilon_{t+3}+\theta_1\varepsilon_{t+2}+\theta_2\varepsilon_{t+1}$ (3.22) | $\mu$ | $(1+\theta_1^2+\theta_2^2)\sigma^2=\gamma_0$ |

- 最適予測は，$y_{t+h}$ の式で将来の $\varepsilon$ を0，過去の $\varepsilon$ を (3.17) で求めた値に置き換えたものである。
- $\varepsilon_t,\varepsilon_{t-1}$ は (3.17) で求めるので，1・2期先予測は**過去のすべての観測値に依存する**（AR とは対照的）。
- 3期先以降は将来の $\varepsilon$ しか含まないので，予測は**過程の期待値 $\mu$**，MSE は**過程の分散 $\gamma_0$** になる。区間予測は AR と同様に (3.16) で作れる。

---

# 定理3.2：MA($q$) 過程の最適予測の性質

<div class="thm">

**定理3.2（MA($q$) 過程の最適予測の性質）**：

1. $q$ 期先までの最適予測は**すべての観測値** $y_t,y_{t-1},\dots$ に依存する。
2. $q+1$ 期先以上の予測は単に**過程の期待値に等しい**。
3. $q$ 期先までの予測の MSE は $h$ とともに単調に増大し，$q+1$ 期先以上の予測の MSE は**過程の分散に等しい**。

</div>

**【補足】証明**：$y_{t+h}=\mu+\sum_{j=0}^{q}\theta_j\varepsilon_{t+h-j}$（$\theta_0=1$）を将来（$j<h$）と過去（$j\geqq h$）に分けると
$$
\hat y_{t+h|t}=\mu+\sum_{j=h}^{q}\theta_j\varepsilon_{t+h-j},\qquad
\mathrm{MSE}(\hat y_{t+h|t})=\sigma^2\sum_{j=0}^{\min(h,q+1)-1}\theta_j^2
$$
$h\geqq q+1$ では第1式の和が空になり $\hat y=\mu$，MSE は $\sigma^2\sum_{j=0}^{q}\theta_j^2=\gamma_0$（定理2.1）。$\blacksquare$

---

# AR と MA の予測の比較

<img src="assets/ts3-2-mse-compare.svg" width="900" />

| | AR($p$) | MA($q$) |
|:--|:--|:--|
| 予測が依存する観測値 | 直近 $p$ 期のみ | すべての観測値 |
| 予測の長期的な振る舞い | 指数的に $\mu$ へ近づく | $q+1$ 期先で**ちょうど** $\mu$ |
| MSE | 徐々に $\gamma_0$ に近づく | $q+1$ 期先で**ちょうど** $\gamma_0$ |

---

# 3.4.2 有限個の観測値しかない場合の予測

実際には $\Omega_t=\{y_t,y_{t-1},\dots,y_1\}$ しかない。MA(2) 過程 (3.19) で考える。

- **3期先以降**：将来の $\varepsilon$ しか含まないので，無限個の場合と同じく $\hat y=\mu$，MSE $=\gamma_0$。
- **1期先・2期先**：$\varepsilon_t,\varepsilon_{t-1}$ が必要だが，$y_1$ より前の観測値がないので正確には求まらない。そこで，**標本期間以前の $\varepsilon$ を期待値の0とみなし**，$\varepsilon_t=y_t-\mu-\theta_1\varepsilon_{t-1}-\theta_2\varepsilon_{t-2}$ から逐次的に近似値を計算する：
$$
\begin{aligned}
\hat\varepsilon_1&=y_1-\mu,\qquad \hat\varepsilon_2=y_2-\mu-\theta_1\hat\varepsilon_1\\
\hat\varepsilon_3&=y_3-\mu-\theta_1\hat\varepsilon_2-\theta_2\hat\varepsilon_1,\qquad
\hat\varepsilon_4=y_4-\mu-\theta_1\hat\varepsilon_3-\theta_2\hat\varepsilon_2,\ \dots
\end{aligned}
$$
求めた $\hat\varepsilon$ を使って，無限個の場合と同様に予測する。

- 標本期間以前の $\varepsilon$ を0とするのは，標本期間以前の $y$ を期待値 $\mu$ とおくことと同じ。
- AR($\infty$) 表現の係数 $\eta_k$ は指数的に減衰するので，**標本数が大きければ初期値の影響は小さい**。ただし予測や MSE は**近似**になる。

---

# 【補足】初期値を0とした近似の誤差

MA(1)（$\mu=0$）で確かめる。真の値は $\varepsilon_t=y_t-\theta_1\varepsilon_{t-1}$，近似値は $\hat\varepsilon_t=y_t-\theta_1\hat\varepsilon_{t-1}$（$\hat\varepsilon_0=0$）なので，誤差 $d_t=\hat\varepsilon_t-\varepsilon_t$ は
$$
d_t=-\theta_1d_{t-1},\quad d_0=-\varepsilon_0\qquad\Longrightarrow\qquad d_t=-(-\theta_1)^t\varepsilon_0
$$
- 反転可能（$|\theta_1|<1$）なら誤差は**指数的に0に近づく**。
- $|\theta_1|$ が1に近いと誤差がなかなか消えない（付録の実験2）。$|\theta_1|>1$ なら誤差は発散する ⇒ **反転可能な表現を選ぶ理由**の1つ。
- 1期先予測 $\hat y_{t+1|t}=\theta_1\hat\varepsilon_t$ の誤差も $\theta_1d_t$ で，MSE は $\sigma^2+\theta_1^2E[d_t^2]\geqq\sigma^2$。初期値の影響の分だけ近似の $\sigma^2$ より大きい。
- **カルマンフィルター**を使うと，有限個の観測値の下での厳密な条件付き期待値と MSE が計算できる（Hamilton (1994)；statsmodels の `ARIMA` もこれを用いる）。

---

# 問題3.5：MA(2) 過程の予測

<div class="prob">

**問題3.5**：$y_t=0.1+\varepsilon_t+0.3\varepsilon_{t-1}+0.4\varepsilon_{t-2}$，$\varepsilon_t\sim\mathrm{iid}\,N(0,1)$ で，観測値が順に $0.5,1.1,1.9,0.7,1.6,-0.3,0.1,-0.4,0.8,-0.1$ のとき，(1) 1期先，(2) 2期先，(3) 3期先の点予測を求めよ。(4) 最初の観測値が $0.3$ のとき，どの解答が変わるか。

</div>

**解答**：$\varepsilon$ の初期値を0として $\hat\varepsilon_t=y_t-0.1-0.3\hat\varepsilon_{t-1}-0.4\hat\varepsilon_{t-2}$ を逐次計算すると

| $t$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| $\hat\varepsilon_t$ | 0.400 | 0.880 | 1.376 | −0.165 | 0.999 | −0.634 | −0.210 | −0.184 | 0.839 | −0.378 |

1. $\hat y_{t+1|t}=0.1+0.3\hat\varepsilon_{10}+0.4\hat\varepsilon_9=0.1-0.113+0.336=0.322$
2. $\hat y_{t+2|t}=0.1+0.4\hat\varepsilon_{10}=-0.051$
3. $\hat y_{t+3|t}=\mu=0.1$

---

# 問題3.5 (4) の解答

$y_1=0.3$ に変えると $\hat\varepsilon_1=0.2$ となり，その後の $\hat\varepsilon$ もすべて変わる：

| $t$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| $\hat\varepsilon_t$ | 0.200 | 0.940 | 1.438 | −0.207 | 0.987 | −0.613 | −0.211 | −0.192 | 0.842 | −0.376 |

- **(1)(2) が変わる**：$\hat y_{t+1|t}=0.324$（元は 0.322），$\hat y_{t+2|t}=-0.050$（元は −0.051）。MA 過程の $q$ 期先までの予測は**すべての観測値に依存する**（定理3.2(1)）。
- ただし変化はごくわずか：最初の観測値の影響は AR($\infty$) 係数の減衰によって急速に小さくなる（10期後の $\hat\varepsilon$ の変化は 0.002）。
- **(3) は変わらない**：$q+1=3$ 期先以上は $\mu=0.1$（定理3.2(2)）。$\blacksquare$

> 問題3.3〜3.5を並べると，**AR は直近 $p$ 期だけ，MA はすべての観測値**に依存するという違い（定理3.1・3.2）を確かめる問題になっている。

---

# 3.5 ARMA 過程の予測

$y_{t+h}$ を過去の $y$，過去の $\varepsilon$，将来の $\varepsilon$ で表し，将来の $\varepsilon$ だけを0で置き換える。過去の $\varepsilon$ は，MA 過程と同様に初期値を0として逐次的に求める。

**ARMA(1,1)**：$y_t=c+\phi_1y_{t-1}+\varepsilon_t+\theta_1\varepsilon_{t-1}$，$\varepsilon_t\sim\mathrm{iid}\,N(0,\sigma^2)$
$$
\hat\varepsilon_2=y_2-c-\phi_1y_1,\quad \hat\varepsilon_3=y_3-c-\phi_1y_2-\theta_1\hat\varepsilon_2,\quad \hat\varepsilon_4=y_4-c-\phi_1y_3-\theta_1\hat\varepsilon_3,\ \dots
$$
$y_{t+1}=c+\phi_1y_t+\varepsilon_{t+1}+\theta_1\varepsilon_t$ より，1期先予測と（近似的な）MSE は
$$
\hat y_{t+1|t}=c+\phi_1y_t+\theta_1\hat\varepsilon_t,\qquad \mathrm{MSE}\approx\sigma^2
$$
$h\geqq2$ では，$\varepsilon_{t+h},\varepsilon_{t+h-1}$ がどちらも将来の値で0に置き換わるので，AR(1) と同じ形で
$$
\hat y_{t+h|t}=c+\phi_1\hat y_{t+h-1|t}\qquad(h\geqq2)
\tag{3.23}
$$
95%区間予測は 3.3 節のシミュレーションで求められる。

---

# 【補足】ARMA(1,1) 過程の $h$ 期先予測と MSE

**点予測**：(3.23) を繰り返し使うと，$\mu=c/(1-\phi_1)$ として
$$
\hat y_{t+h|t}-\mu=\phi_1^{h-1}\left(\hat y_{t+1|t}-\mu\right)
$$
1期先で MA 部分が効いた後は，**AR(1) と同じく指数的に $\mu$ に戻る**（定理2.3「$q+1$ 次以降は AR と同じ」の予測版）。

**MSE**：MA($\infty$) 表現 $(1-\phi_1L)y_t=c+(1+\theta_1L)\varepsilon_t$ の係数は
$$
\psi_0=1,\qquad \psi_j=\phi_1^{j-1}(\phi_1+\theta_1)\quad(j\geqq1)
$$
なので，前の【補足】の公式 $\mathrm{MSE}=\sigma^2\sum_{j=0}^{h-1}\psi_j^2$ から
$$
\mathrm{MSE}(\hat y_{t+h|t})=\sigma^2\left[1+(\phi_1+\theta_1)^2\frac{1-\phi_1^{2(h-1)}}{1-\phi_1^2}\right]
\ \xrightarrow{h\to\infty}\ \frac{1+2\phi_1\theta_1+\theta_1^2}{1-\phi_1^2}\sigma^2=\gamma_0
$$
（極限は問題2.4(4) の $\gamma_0$ と一致）。この MSE を (3.16) に代入すれば，シミュレーションをしなくても区間予測が作れる。

---

# 第3章のまとめ

- **最適予測**：MSE を基準とすると，最適予測は**条件付き期待値** $E[y_{t+h}\mid\Omega_t]$（(3.4)，問題3.1）。基準を MAE にすると条件付き中央値になる。
- **計算の原則**：$y_{t+h}$ を過去の $y,\varepsilon$ と将来の $\varepsilon$ に分け，過去は実際の値，将来の $\varepsilon$ は0とする。AR は**逐次予測**が便利。
- **AR($p$)**：予測は直近 $p$ 期のみに依存し，指数的に $\mu$ に戻る（**平均回帰**）。MSE は単調増加して $\gamma_0$ に収束。
- **MA($q$)**：予測はすべての観測値に依存し，$q+1$ 期先以降は $\mu$，MSE は $\gamma_0$。有限標本では $\varepsilon$ の初期値を0として近似。
- **区間予測**：$\hat y_{t+h|t}\pm1.96\sqrt{\mathrm{MSE}}$。$h$ 期先 MSE は MA($\infty$) 係数で $\sigma^2\sum_{j<h}\psi_j^2$ と計算できる（シミュレーションでも近似可能）。

> **次回（第4章 VAR モデル）**：多変量の時系列モデルと，予測・因果性・インパルス応答。

---

# 付録：追加の実験

本文の内容をシミュレーションと実装で確認する。

- **実験1**：例3.1 の区間予測，厳密な MSE とシミュレーションによる MSE の比較（3.3 節）
- **実験2**：MA 過程で $\varepsilon$ の初期値を0とした近似の誤差（3.4.2 項）
- **実験3**：パラメータを推定した場合の区間予測の被覆率（本章の仮定「パラメータは既知」の影響）
- **実験4**：statsmodels による予測と問題の確認

図と数値はすべて `scripts/make_figs_chapter3.py` で再生成できる。

---

# 実験1：例3.1 の10期先までの予測

<img src="assets/ts3-3-ex31-fan.svg" width="940" />

| $h$ | 1 | 2 | 3 | 5 | 10 |
|:--|--:|--:|--:|--:|--:|
| 点予測 | 17.95 | 16.05 | 14.26 | 11.89 | 10.18 |
| MSE（厳密：$9\sum\psi_j^2$） | 9.00 | 19.89 | 27.34 | 33.34 | 34.81 |
| MSE（シミュレーション，$N=10000$） | 9.01 | 19.99 | 27.16 | 32.51 | 33.47 |

---

# 実験1 の解釈

- シミュレーションによる MSE は厳密な値とよく一致し，$N$ を増やせば誤差はさらに小さくなる（$N=10000$ でも相対誤差は数%程度）。
- 点予測は $\mu=2/(1-1.1+0.3)=10$ に，MSE は $\gamma_0\approx34.8$ に収束していく（定理3.1(2)(3)）。
- この AR(2) は AR 特性方程式 $1-1.1z+0.3z^2=(1-0.5z)(1-0.6z)$ の解が $z=2,\ 1.67$ の定常過程で，2つの実数解なので予測は振動せずに単調に $\mu$ に戻る。
- 95%区間：$h=1$ で $(12.1,\ 23.8)$，$h=2$ で $(7.3,\ 24.8)$，$h=10$ で $(-1.4,\ 21.8)$。長期では $\mu\pm1.96\sqrt{\gamma_0}=(-1.6,\ 21.6)$ に近づく。

> シミュレーションの利点は，誤差の分布が正規分布でない場合や GARCH のような非線形モデルにもそのまま使えること（区間の端点は疑似標本の分位点で作ればよい）。

---

# 実験2：撹乱項の初期値を0とする影響

<img src="assets/ts3-4-init-eps.svg" width="960" />

- 誤差は $|\theta_1|^t|\varepsilon_0|$ の速さで減衰する：$\theta_1=0.5$ では10期後に $10^{-3}$ 程度だが，$\theta_1=0.9$ では40期後でも $10^{-2}$ 程度残る
- MA 根が単位円に近いほど，有限標本での近似は悪くなる

---

# 実験3：パラメータを推定した場合の区間予測

AR(1)（$\phi=0.8$，$\sigma=1$）から長さ $T$ の系列を発生させ，OLS で推定したパラメータを使って 95% 区間予測を作り，実際の値が区間に入る割合（被覆率）を1000回の試行で調べた。

| $T$ | 推定値を使用：$h=1$ | 推定値を使用：$h=5$ | 真の値を使用：$h=1$ | 真の値を使用：$h=5$ |
|:--|--:|--:|--:|--:|
| 30 | 0.909 | 0.872 | 0.946 | 0.957 |
| 100 | 0.935 | 0.930 | 0.945 | 0.956 |
| 400 | 0.940 | 0.946 | 0.943 | 0.958 |

- 真の値なら被覆率はほぼ 95%（モンテカルロ誤差 ±1.4% 程度）。推定値を使うと小標本・長期で **95% を下回る**：(3.16) は推定誤差の不確実性を含まず区間が狭すぎ，$\hat\phi$ の下方バイアス（第2章の実験1）もある。
- $T$ が大きいと影響は消える ⇒ 「パラメータは既知」の仮定は大標本では妥当。

---

# 実験4：statsmodels による予測

```python
import numpy as np
from statsmodels.tsa.arima.model import ARIMA

# 問題3.5：パラメータを固定して（推定せずに）予測する
y = np.array([0.5, 1.1, 1.9, 0.7, 1.6, -0.3, 0.1, -0.4, 0.8, -0.1])
model = ARIMA(y, order=(0, 0, 2), trend="c")
res = model.filter([0.1, 0.3, 0.4, 1.0])   # mu, theta1, theta2, sigma^2
fc = res.get_forecast(3)
print(fc.predicted_mean)          # [0.3214, -0.0507, 0.1]
print(fc.var_pred_mean)           # 各期先の MSE
print(fc.conf_int(alpha=0.05))    # 95% 区間予測 (3.16)
```

- `filter` はパラメータを推定せずに与えた値で計算する（推定するなら `fit()`）
- statsmodels は**カルマンフィルター**で有限標本の厳密な条件付き期待値を計算するので，1期先予測は 0.3214 となり，$\varepsilon$ の初期値を0とした近似（0.322）とわずかに異なる
- 2期先の MSE は $1+\theta_1^2=1.09$，3期先以降は $\gamma_0=1.25$ となる
