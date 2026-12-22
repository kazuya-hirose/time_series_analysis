---
marp: true
paginate: true
math: katex
theme: beamer
size: 16:9
header: '計量時系列分析 勉強会'
footer: '第6章　見せかけの回帰と共和分'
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

### 第6章　見せかけの回帰と共和分

テキスト：沖本竜義 (2010)『経済・ファイナンスデータの計量時系列分析』朝倉書店

---

# 第6章：本章のねらいと全体像

- **見せかけの回帰**：無関係の単位根過程の間に，あたかも有意な関係があるように見える現象 ⇒ 気づかないと，存在しない関係を「発見」してしまうので，単位根過程を分析する際には必ず確認する必要がある
- **共和分**：単位根過程を用いて変数間の**均衡関係**を記述する手法 ⇒ 消費と所得のように，個別には平均に戻らなくても，互いに離れすぎない変数の分析に使える

構成：
- **6.1 見せかけの回帰** / **6.2 共和分**：定義・例・解釈
- **6.3 Granger 表現定理**：共和分システムはベクトル誤差修正モデル (VECM) で表現できる
- **6.4 共和分関係の推定**：OLS と Johansen の方法
- **6.5 共和分の検定**：Engle–Granger 検定，トレース検定，最大固有値検定

> これまでと同様に，**章末問題は本文中の関連する箇所で解答**し，シミュレーションなどの実験も関連する箇所で示す。

---

# 6.1 見せかけの回帰：魅力的な系列？

株価の予測は非常に難しい（**効率的市場仮説**：株価は利用可能なすべての情報を反映）。株価に説明力をもち，**将来の値まで既知の系列**があれば非常に魅力的である。

G7 国の MSCI 株価の対数 $p_t$ と，どんなに先の値でも手に入る変数 $x_t$ について，2003年1月〜2008年4月の日次データで
$$
p_t=\alpha+\beta x_t+\varepsilon_t
\tag{6.1}
$$
を推定した結果（表6.1）：

| 国 | CA | FR | GE | IT | JP | UK | US |
|:--|--:|--:|--:|--:|--:|--:|--:|
| $\hat\beta$ | $-0.019$ | $-0.015$ | $-0.017$ | $-0.012$ | $-0.010$ | $-0.011$ | $-0.007$ |
| P 値 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| $R^2$ | 0.558 | 0.472 | 0.456 | 0.446 | 0.359 | 0.440 | 0.378 |

負の関係が統計的に有意で，$R^2$ も 0.36〜0.56 と説明力が高い ⇒ この $x_t$ にいくら払うか？

---

# 種明かし：$x_t$ はランダムウォーク

実は $x_t$ は
$$
x_t=x_{t-1}+\varepsilon_t,\qquad \varepsilon_t\sim\mathrm{iid}\,N(0,1)
\tag{6.2}
$$
に従って**コンピュータで発生させたランダムウォーク**。株価と関係があるはずがないが，表6.1 は実際の結果である。

**原因**：説明変数と被説明変数がともに単位根過程なのに，定常過程を前提とした通常の $t$ 検定を使ったためである。

---

# 独立なランダムウォークどうしの回帰

2つの独立なランダムウォーク
$$
x_t=x_{t-1}+\varepsilon_{1t},\ \ \varepsilon_{1t}\sim\mathrm{iid}(0,\sigma_1^2),\qquad
y_t=y_{t-1}+\varepsilon_{2t},\ \ \varepsilon_{2t}\sim\mathrm{iid}(0,\sigma_2^2)
$$
を使い，このことを確かめる。回帰モデル
$$
y_t=\alpha+\beta x_t+\varepsilon_t
\tag{6.3}
$$
では，$x_t$ と $y_t$ は独立なので真の値は $\beta=0$ である。通常なら，$\beta=0$ は5%検定で5%程度しか棄却されないはずである。しかし，次に見るように，$T$ が大きいとほとんどの場合に棄却されてしまう。

---

# 見せかけの回帰の漸近理論

(6.3) の OLS 推定量について（Phillips, 1986）
$$
\begin{align}
\begin{pmatrix}T^{-1/2}\hat\alpha\\ \hat\beta\end{pmatrix}&\ \xrightarrow{L}\ \begin{pmatrix}\sigma_1h_1\\(\sigma_1/\sigma_2)h_2\end{pmatrix} \tag{6.4}\\
\begin{pmatrix}h_1\\h_2\end{pmatrix}&:=\begin{pmatrix}1&\int W_2(r)dr\\ \int W_2(r)dr&\int W_2^2(r)dr\end{pmatrix}^{-1}\begin{pmatrix}\int W_1(r)dr\\ \int W_2(r)W_1(r)dr\end{pmatrix}\notag
\end{align}
$$
（$W_1,W_2$ は独立な標準ブラウン運動。(6.4) は添字1を被説明変数，2を説明変数とする Phillips の記法。上の $x$：$\sigma_1$，$y$：$\sigma_2$ の定義に合わせると $\hat\beta\to(\sigma_2/\sigma_1)h_2$）

- $\hat\alpha$ は $\sqrt T$ の速度で**発散**，$\hat\beta$ は 0 ではなく**ある確率変数に収束** ⇒ どちらも一致推定量ではない
- そのため $t$ 統計量は**発散**し，$T$ が大きいとほぼ確実に $\alpha=0$，$\beta=0$ が棄却される

**【補足】** (6.4) は OLS 推定量で $\sum x_t\sim T^{3/2}$，$\sum x_t^2\sim T^2$，$\sum x_ty_t\sim T^2$ のオーダーをそろえ，汎関数中心極限定理を適用したもの。

---

# 【注意】決定係数について

見せかけの回帰では「$R^2$ が漸近的に1に収束する」と説明されることがあるが，Phillips (1986) の結果は
- **$R^2$ は退化しない確率変数に分布収束する**（1には収束しない）
- 収束するのは **Durbin–Watson 統計量で，$\mathrm{DW}\xrightarrow{p}0$**（残差が単位根過程なので強い正の自己相関をもつ）

シミュレーション（独立な RW，$T=400$）でも，$R^2$ の中央値は 0.17，$R^2>0.3$ となる割合は 34%。$R^2$ が大きな値になりやすいことは確かだが，1に近づくわけではない。

**実務上の目安**（Granger and Newbold, 1974）：$R^2>\mathrm{DW}$ なら見せかけの回帰を疑え。

---

# 見せかけの回帰の定義と回避法

<div class="def">

**定義6.1（見せかけの回帰）**：単位根過程 $y_t$ を定数と $y_t$ と関係のない単位根過程 $x_t$ に回帰すると，$x_t$ と $y_t$ の間に有意な関係があり，回帰の説明力が高いように見える現象を**見せかけの回帰** (spurious regression) という。

</div>

（ここでいう「関係」とは，正確には次節の共和分の関係のこと。）Granger and Newbold (1974) がシミュレーションで発見し，Phillips (1986) が解析的に証明した。

**回避法1：ラグ変数を回帰に含める**
$$
y_t=\alpha+\beta_1x_t+\beta_2x_{t-1}+\beta_3y_{t-1}+\varepsilon_t
$$
$y_t$ の持続的な動きが $y_{t-1}$ で説明されるので，無関係な $x_t$ は有意にならない。ラグを含む VAR にも，この問題はない。ただし単位根 VAR ではグレンジャー因果性検定を含む一部の検定が有効でない（第5章）。

**回避法2：差分をとって定常過程にしてから解析する**：$\Delta y_t=\alpha+\beta\Delta x_t+\varepsilon_t$

---

# 見せかけの回帰（図解）

<img src="assets/ts6-1-spurious.svg" width="1000" />

- 水準の回帰では，$T$ が大きくなるほど $H_0:\beta=0$ の棄却率が上がる（$T=800$ で90%）
- ラグを含めた回帰・差分の回帰では，棄却率はほぼ名目の5%に保たれる

---

# 見せかけの回帰の棄却率

独立な2つの標準ランダムウォーク，各 $T$ で2000回，$|t|>1.96$ の割合：

| $T$ | 25 | 50 | 100 | 200 | 400 | 800 |
|:--|--:|--:|--:|--:|--:|--:|
| 水準の回帰 (6.3) | 0.556 | 0.669 | 0.768 | 0.841 | 0.882 | 0.903 |
| ラグを含めた回帰 | 0.076 | 0.061 | 0.055 | 0.051 | 0.054 | 0.052 |
| 差分の回帰 | 0.067 | 0.058 | 0.050 | 0.053 | 0.054 | 0.052 |

- 水準の回帰の棄却率は $T$ とともに1に近づく（$t$ 統計量が $\sqrt T$ の速度で発散するため）
- $T=400$ の水準の回帰の $R^2$：中央値 0.172，$R^2>0.3$ の割合 33.5%（1には収束しない）
- ラグを含めた回帰では $x_t$ の係数の $t$ 検定は正しいサイズをもつ（$x_t$ と $x_{t-1}$ の係数を $\Delta x_t$ と $x_{t-1}$ の係数に書き直せば，検定する係数は定常な説明変数の係数になる。5.3 節と同じ論理）

---

# 差分をとる前の注意

差分をとれば見せかけの回帰は避けられるが，次の2つの場合には，差分をとることで**誤ったモデルを使う**ことになる。

**1. 差分をとった変数が実際には定常の場合**
- **過剰差分**：差分をとる必要がないのにとると，水準がもつ情報（平均からどれだけ離れているか）が失われる
- 過剰差分をとった系列は**反転可能でない**（例：$x_t=\varepsilon_t$ なら $\Delta x_t=\varepsilon_t-\varepsilon_{t-1}$ は MA 単位根）
- ⇒ 差分をとる前に**単位根検定**で慎重に判断する

**2. 元の回帰が見せかけの回帰ではなく共和分の関係の場合**
- 差分だけを使うと，2つの変数が均衡から離れたときに戻ろうとする動きを捉えられない。この動きを含むモデル（VECM，6.3 節）が必要
- ⇒ 元の回帰が見せかけの回帰かどうかを的確に判断する必要がある

---

# 見せかけの回帰の判別法

$x_t,y_t$ が単位根過程のとき，(6.3) の誤差項 $\varepsilon_t$ は単位根過程にも定常過程にもなりうる。

- $\varepsilon_t$ が**単位根過程** ⇒ $x_t$ と $y_t$ の関係は**見せかけの回帰**
- $\varepsilon_t$ が**定常過程** ⇒ $x_t$ と $y_t$ の間には**共和分の関係**がある

$x$ と $y$ の間にはこの**2通りの関係しか存在しない** ⇒ $\varepsilon_t$ に単位根検定を行えばよい。

$\alpha,\beta$ が未知なら $\varepsilon_t$ も未知なので，**OLS 残差 $\hat\varepsilon_t$** を用いる。ただし $\hat\varepsilon_t$ は推定値なので，**通常の単位根検定とは異なる棄却点**を用いる必要がある（**Engle–Granger 共和分検定**，6.5 節）。

**【補足】なぜ棄却点が変わるか**：OLS は残差平方和を最小にするように $\hat\beta$ を選ぶので，残差 $\hat\varepsilon_t$ は**できるだけ定常に見えるように**作られている ⇒ 通常の DF の棄却点を使うと「共和分あり」と判断しすぎる（6.5 節の[シミュレーション](#41)：名目5%で15%）。

---

# 問題6.1：単位根過程どうしの回帰

<div class="prob">

**問題6.1**：$x_t$ と $y_t$ がともに単位根過程に従い，$x_t$ を定数と $y_t$ に回帰すると有意な関係があることがわかった。(1) $x_t$ と $y_t$ の間に共和分関係があることを確認するにはどうすればよいか。(2) 共和分関係がないとすると，$x_t$ と $y_t$ はどのような関係にあるか。(3) 共和分関係がないとすると，どのように解析をすればよいか。

</div>

**解答**：
- **(1)** 回帰 $x_t=\alpha+\beta y_t+\varepsilon_t$ の **OLS 残差 $\hat\varepsilon_t$ に単位根検定**を行い（Engle–Granger 検定），単位根の帰無仮説が棄却されれば共和分あり。棄却点は通常の DF 分布ではなく**残差用の棄却点**（MacKinnon）を使う。あるいは VECM に基づく Johansen の検定を行う
- **(2)** 回帰の誤差項が単位根過程 ⇒ **見せかけの回帰**。有意な関係は見かけ上のもので，$x_t$ と $y_t$ の間に長期的な均衡関係はない（どんな線形和も I(1)）
- **(3)** **差分系列** $\Delta x_t,\Delta y_t$（定常）を用いて回帰や VAR を行う。あるいは水準のラグ変数を含めたモデル（VAR）を用いる（ただしグレンジャー因果性検定には注意）

---

# 問題6.4：見せかけの回帰の確認

<div class="prob">

**問題6.4**：MSCI データと同数の (1) 正規ホワイトノイズ $wn_t$，(3) ランダムウォーク $rw_t$（$rw_0=0$）を作成し，G7 の対数株価 $p_t$ について (2) $p_t=\alpha+\beta wn_t+\varepsilon_t$，(4) $p_t=\alpha+\beta rw_t+\varepsilon_t$，(5) $p_t=\alpha+\beta_1rw_t+\beta_2rw_{t-1}+\beta_3p_{t-1}+\varepsilon_t$ を推定し，表6.1 と同様の表を作成せよ。また見せかけの回帰の現象が見られるか答えよ。

</div>

---

# 問題6.4 の解答

データの代わりに，共通ファクターをもつドリフト付き RW で7か国の対数株価を作成（$T=1390$）：

| 国 | CA | FR | GE | IT | JP | UK | US |
|:--|--:|--:|--:|--:|--:|--:|--:|
| (2) $wn$：P 値 / $R^2$ | .084/.002 | .242/.001 | .163/.001 | .168/.001 | .123/.002 | .437/.000 | .193/.001 |
| (4) $rw$：P 値 / $R^2$ | .000/.427 | .000/.532 | .000/.185 | .000/.334 | .000/.383 | .000/.555 | .000/.588 |
| (5) $\beta_1$ の P 値 | .345 | .863 | .837 | .596 | .788 | .808 | .711 |

- (2) 定常な $wn_t$ への回帰：有意でなく $R^2\approx0$ ⇒ 見せかけの回帰は**起きない**
- (4) 単位根過程 $rw_t$ への回帰：すべて有意，$R^2$ も大きい ⇒ **見せかけの回帰**
- (5) ラグを含めると有意でなくなる ⇒ 見せかけの回帰は**回避**される

---

# 6.2 共和分：和分過程の線形和

- 定常過程の線形和 ⇒ 必ず定常
- 単位根過程と定常過程の線形和 ⇒ 必ず単位根過程
- 一般に $d_1>d_2$，$y_{1t}\sim\mathrm I(d_1)$，$y_{2t}\sim\mathrm I(d_2)$ なら，線形和は必ず $\mathrm I(d_1)$

では，**単位根過程どうしの線形和**はどうか。必ず単位根過程になりそうだが，2つの過程が同じ確率的トレンドをもつと，それが打ち消し合って定常過程になることがある。

<div class="def">

**定義6.2（共和分）**：$x_t,y_t$ を I(1) 過程とする。$ax_t+by_t$ が I(0) 過程となるような $a,b$ が存在するとき，$x_t$ と $y_t$ の間には**共和分** (cointegration) の関係がある（**共和分している**）という。より一般に $\mathbf y_t$ を I(1) 過程として，$\mathbf a^\top\mathbf y_t$ が I(0) となる $\mathbf a$ が存在するとき，$\mathbf y_t$ は共和分しているという。$(a,b)^\top$ や $\mathbf a$ を**共和分ベクトル**という。

</div>

（$\mathbf y_t$ のすべての成分が I(1) のとき $\mathbf y_t$ は I(1) 過程。1つの成分が I(1) で他が I(1) または I(0) のときも I(1) と呼ぶ場合がある。）

---

# 共和分ベクトルの基準化

共和分ベクトルは**一意には定まらない**：$(a,b)^\top$ が共和分ベクトルなら $(2a,2b)^\top$ も共和分ベクトル。

⇒ 通常は何らかの**基準化条件**を課す：
- $a=1$ や $a_1=1$ のように，ある成分を1とする
- $\sqrt{a^2+b^2}=1$ や $\sqrt{\mathbf a^\top\mathbf a}=1$ のように，長さを1とする

3変数以上では，基準化しても共和分ベクトルが一意に定まらないこともある ⇒ 共和分ベクトルが**複数**ある場合（例6.4）。

以下の例では，$u_{1t},u_{2t},u_{3t},u_{4t}$ を互いに独立な定常過程，$w_{1t},w_{2t}$ を互いに独立な単位根過程とする。

---

# 例6.1〜例6.3

**例6.1**：$x_t=\alpha w_{1t}+u_{1t}$，$y_t=\beta w_{1t}+u_{2t}$ ⇒ ともに I(1) だが
$$
x_t-\frac{\alpha}{\beta}y_t=u_{1t}-\frac{\alpha}{\beta}u_{2t}\sim\mathrm I(0)
$$
⇒ 共和分あり，共和分ベクトルは $(1,-\alpha/\beta)^\top$。$x_t$ と $y_t$ がもつ**共通の確率的トレンド $w_{1t}$ が，線形和をとると消える**ので，定常になる。

**例6.2**：$x_t=w_{1t}+u_{1t}$，$y_t=w_{2t}+u_{2t}$ ⇒ 任意の $a$ に対して $x_t-ay_t$ は I(1)（$w_{1t}-aw_{2t}$ が残る）⇒ 共和分なし，$y_t$ を $x_t$ に回帰すると見せかけの回帰。

**例6.3**：
$$
x_t=w_{1t}+u_{1t},\qquad y_t=w_{2t}+u_{2t},\qquad s_t=w_{1t}+w_{2t}+u_{3t}
\tag{6.5}
$$
どの2変数の間にも共和分関係はないが，$x_t+y_t-s_t=u_{1t}+u_{2t}-u_{3t}\sim\mathrm I(0)$ ⇒ 3変数では共和分ベクトル $(1,1,-1)$ で共和分する。**共和分関係の有無は含まれる変数に依存する**。

---

# 例6.4：複数の共和分関係

$$
x_t=w_{1t}+u_{1t},\quad y_t=w_{2t}+u_{2t},\quad s_t=w_{1t}+2w_{2t}+u_{3t},\quad v_t=2w_{1t}+w_{2t}+u_{4t}
\tag{6.6}
$$
- $\mathbf a=(1,2,-1,0)^\top$ と $\mathbf b=(2,1,0,-1)^\top$ は1次独立な共和分ベクトル
- それ以外の共和分ベクトルは $\mathbf a$ と $\mathbf b$ の線形和で必ず表現できる。例：$\mathbf c=(3,0,1,-2)^\top=-\mathbf a+2\mathbf b$

⇒ $x_t,y_t,s_t,v_t$ の間には **2個の共和分関係**がある。

一般に，$n$ 変数間には最大で $n-1$ 個の共和分関係（1次独立な共和分ベクトル）が存在しうる。共和分関係の個数を**共和分ランク**という。

**【補足】共和分ベクトルの求め方**：$\mathbf a^\top\mathbf y_t$ の中の**確率的トレンドの係数が0**になればよい。(6.6) では $\mathbf a=(a_1,a_2,a_3,a_4)^\top$ について
$$
w_{1t}\text{ の係数}:\ a_1+a_3+2a_4=0,\qquad w_{2t}\text{ の係数}:\ a_2+2a_3+a_4=0
$$
4変数に2本の制約 ⇒ 解空間は2次元 ⇒ 共和分ランク2（＝変数の数 − 共通トレンドの数）。

---

# 問題6.2：(6.6) の共和分ベクトル

<div class="prob">

**問題6.2**：(6.6) のシステムについて，(1) $\mathbf a=(1,2,-1,0)^\top$ と $\mathbf b=(2,1,0,-1)^\top$ が共和分ベクトルであることを確認せよ。(2) $\mathbf a$ と $\mathbf b$ 以外の共和分ベクトルを見つけ，それが $\mathbf a$ と $\mathbf b$ の線形和で書けることを確認せよ。

</div>

**解答**：
**(1)**
$$
\begin{aligned}
\mathbf a^\top\mathbf y_t&=x_t+2y_t-s_t=(w_{1t}+u_{1t})+2(w_{2t}+u_{2t})-(w_{1t}+2w_{2t}+u_{3t})=u_{1t}+2u_{2t}-u_{3t}\sim\mathrm I(0)\\
\mathbf b^\top\mathbf y_t&=2x_t+y_t-v_t=2w_{1t}+w_{2t}-(2w_{1t}+w_{2t})+2u_{1t}+u_{2t}-u_{4t}=2u_{1t}+u_{2t}-u_{4t}\sim\mathrm I(0)
\end{aligned}
$$
**(2)** 補足の制約を満たすものを探す。$a_1=0$ とすると $\mathbf d=(0,3,-2,1)^\top$：
$$
3y_t-2s_t+v_t=3w_{2t}-2w_{1t}-4w_{2t}+2w_{1t}+w_{2t}+(\cdots)=3u_{2t}-2u_{3t}+u_{4t}\sim\mathrm I(0)
$$
$\mathbf d=c_1\mathbf a+c_2\mathbf b$ の第1・第4成分から $c_1=2,c_2=-1$：$2\mathbf a-\mathbf b=\mathbf d$。$\blacksquare$

---

# 問題6.3：共和分ランクと共和分ベクトル

<div class="prob">

**問題6.3**：$y_{1t}=w_{1t}+u_{1t}$，$y_{2t}=2w_{1t}+u_{2t}$，$y_{3t}=w_{2t}+u_{3t}$，$y_{4t}=w_{1t}+2w_{2t}+u_{4t}$（すべて I(1)）について，(1) $y_1,y_2$，(2) $y_1,y_3$，(3) $y_1,y_2,y_3$，(4) $y_1,\dots,y_4$ の間には何個の共和分関係が存在するか。存在するなら1次独立な共和分ベクトルの組を答えよ（はじめの0でない成分が1になるように基準化）。

</div>

**解答**：$\mathbf a^\top\mathbf y_t$ の $w_{1t},w_{2t}$ の係数を0にする。$w_1$：$a_1+2a_2+a_4=0$，$w_2$：$a_3+2a_4=0$（次スライド）。

---

# 問題6.3 の解答


| 変数 | 制約 | 個数 | 共和分ベクトル |
|:--|:--|:--|:--|
| (1) $y_1,y_2$ | $a_1+2a_2=0$ | 1個 | $(1,-\tfrac12)$ |
| (2) $y_1,y_3$ | $a_1=0,\ a_3=0$ | 0個 | なし（$w_1,w_2$ は独立） |
| (3) $y_1,y_2,y_3$ | $a_1+2a_2=0,\ a_3=0$ | 1個 | $(1,-\tfrac12,0)$ |
| (4) $y_1,\dots,y_4$ | $a_1+2a_2+a_4=0,\ a_3+2a_4=0$ | 2個 | $(1,-\tfrac12,0,0)$，$(0,1,4,-2)$ |

確認：$y_2+4y_3-2y_4=2w_1+4w_2-2w_1-4w_2+(\cdots)\sim\mathrm I(0)$。共和分ランク＝変数の数 − 共通トレンドの数（(1) $2-1$，(2) $2-2$，(3) $3-2$，(4) $4-2$）。

---

# 共和分関係の解釈：均衡関係

- $x_t,y_t$ は単位根過程 ⇒ 個別には平均回帰的でなく，長期的な予測の MSE は限りなく大きくなる
- しかし共和分していれば $z_t:=y_t-ax_t$ が定常 ⇒ $z_t$ は**平均回帰的**で，長期的な挙動を一定の精度で予測できる

⇒ $(x_t,y_t)$ の組み合わせは，長期的には $y_t-ax_t-b$ が0になる方向に動く傾向がある（$b:=E[z_t]$）。**共和分は $y_t=ax_t+b$ という均衡関係**を表す。

<img src="assets/ts6-2-cointegrated.svg" width="820" />


---

# 例6.5・例6.6：消費関数と購買力平価

**例6.5（ケインズ型の消費関数）**：$c_t=\alpha+\beta y_t$ (6.7)（$y_t$：所得，$c_t$：消費，$\alpha$：基礎消費，$\beta$：限界消費性向）
- 消費も GDP も単位根過程に従うことが多い ⇒ 回帰で有意な関係が得られても，見せかけの回帰の可能性がある
- 消費関数が正しければ $y_t$ と $c_t$ は共和分し，**その共和分関係が消費関数**となる ⇒ 共和分の検定と共和分関係の解釈で検証できる

**例6.6（購買力平価 (PPP) 仮説）**：為替レートで同じ通貨に換算すれば，各国の物価水準はほぼ等しくなる（**一物一価の法則**）。$PJP_t$：日本の物価，$PUS_t$：アメリカの物価，$E_t$：円ドルレートとすると
$$
PJP_t\approx E_t\times PUS_t\quad\Longrightarrow\quad pjp_t\approx e_t+pus_t
\tag{6.8}
$$
（小文字は対数）。PPP が成り立てば $pjp_t=e_t+pus_t+z_t$，$z_t\sim\mathrm I(0)$ ⇒ $(pjp_t,pus_t,e_t)$ が共和分ベクトル $(1,-1,-1)$ で共和分。例6.3 のように**3変数を考えて初めて**共和分関係が成立する。

---

# 例6.7：リスクプレミアムとフィッシャー効果

社債の名目金利 $r_t$，国債の名目金利 $i_t$，インフレ率 $\pi_t$（いずれも単位根過程と仮定）。

- **リスクプレミアム** $r_t-i_t$：社債には信用リスクがあるため一般に正。景気などで変動するが平均回帰的で定常 ⇒
$$
r_t=\alpha_1+i_t+u_{1t},\qquad u_{1t}\sim\mathrm I(0)
$$
- **フィッシャー効果**：名目金利が変化しても，平均的に実質金利（＝名目金利 − インフレ率）は変化しない ⇒
$$
i_t=\alpha_2+\pi_t+u_{2t},\qquad u_{2t}\sim\mathrm I(0)
$$

⇒ $(r_t,i_t,\pi_t)$ には例6.4 のように **2つの共和分関係**（共和分ランク2）が存在することが期待される。共通の確率的トレンドはインフレ率の1つだけ。

（6.5 節の[数値例](#45)で，このシステムを発生させて Johansen の方法で分析する。）

---

# 6.3 Granger 表現定理：簡単な共和分システム

$$
\begin{cases}
y_{1t}=\gamma y_{2t}+u_{1t},&u_{1t}\sim\mathrm{W.N.}(\sigma_1^2)\\
y_{2t}=y_{2,t-1}+u_{2t},&u_{2t}\sim\mathrm{W.N.}(\sigma_2^2)
\end{cases}
\tag{6.9}
$$
$y_{2t}$ はランダムウォーク，$y_{1t}$ は I(1) と I(0) の和で I(1)，$y_{1t}-\gamma y_{2t}=u_{1t}\sim\mathrm I(0)$ ⇒ 共和分ベクトル $(1,-\gamma)^\top$。

**VAR 表現**：行列で書くと
$$
\begin{pmatrix}1&-\gamma\\0&1\end{pmatrix}\mathbf y_t=\begin{pmatrix}0&0\\0&1\end{pmatrix}\mathbf y_{t-1}+\mathbf u_t
\ \Longrightarrow\ 
\mathbf y_t=\begin{pmatrix}0&\gamma\\0&1\end{pmatrix}\mathbf y_{t-1}+\boldsymbol\varepsilon_t,\qquad
\boldsymbol\varepsilon_t=\begin{pmatrix}u_{1t}+\gamma u_{2t}\\u_{2t}\end{pmatrix}
\tag{6.10}
$$
（(6.11) が $\boldsymbol\varepsilon_t$）。AR 特性方程式は
$$
|\mathbf I_2-\boldsymbol\Phi_1z|=\begin{vmatrix}1&-\gamma z\\0&1-z\end{vmatrix}=1-z=0
$$
⇒ VAR 表現は**単位根をもつ**（$y_{1t},y_{2t}$ が単位根過程なので自然な結果。問題4.2 と同じ構造）。

---

# 差分系列の VMA 表現は反転不可能

差分系列を考えると，(6.9)(6.11) より $\Delta y_{2t}=u_{2t}=\varepsilon_{2t}$，
$$
\Delta y_{1t}=\gamma\Delta y_{2t}+\Delta u_{1t}=\gamma\varepsilon_{2t}+\varepsilon_{1t}-\gamma\varepsilon_{2t}-(\varepsilon_{1,t-1}-\gamma\varepsilon_{2,t-1})=\varepsilon_{1t}-\varepsilon_{1,t-1}+\gamma\varepsilon_{2,t-1}
$$
（$u_{1t}=\varepsilon_{1t}-\gamma\varepsilon_{2t}$ を使った）。よって
$$
\Delta\mathbf y_t=\boldsymbol\varepsilon_t+\begin{pmatrix}-1&\gamma\\0&0\end{pmatrix}\boldsymbol\varepsilon_{t-1}
\tag{6.12}
$$
MA 特性方程式は
$$
|\mathbf I_2+\boldsymbol\Psi_1z|=\begin{vmatrix}1-z&\gamma z\\0&1\end{vmatrix}=1-z=0
$$
⇒ VMA 表現は**単位根をもち反転不可能**である。反転可能でないと撹乱項を過去の値で表せないので，差分系列は VAR で表現できない。

⇒ **共和分システムの差分系列に VAR を当てはめると，モデルが誤って特定化される**。これは共和分をもたない単位根 VAR 過程との大きな違い。

---

# ベクトル誤差修正モデル (VECM)

差分の VAR に足りない項を見つけるため，水準の VAR (6.10) の両辺から $\mathbf y_{t-1}$ を引くと
$$
\Delta\mathbf y_t=\begin{pmatrix}-1&\gamma\\0&0\end{pmatrix}\mathbf y_{t-1}+\boldsymbol\varepsilon_t=\boldsymbol\zeta_0\mathbf y_{t-1}+\boldsymbol\varepsilon_t
\tag{6.13}
$$
さらに $\boldsymbol\zeta_0$ は
$$
\boldsymbol\zeta_0=-\begin{pmatrix}1\\0\end{pmatrix}\begin{pmatrix}1&-\gamma\end{pmatrix}=-\mathbf b\mathbf a^\top
\quad\Longrightarrow\quad
\Delta\mathbf y_t=-\mathbf b\mathbf a^\top\mathbf y_{t-1}+\boldsymbol\varepsilon_t
\tag{6.14}
$$
と分解できる。

---

(6.14) の各項は次のように解釈できる。

- $\mathbf a=(1,-\gamma)^\top$ は**共和分ベクトル** ⇒ $\mathbf a^\top\mathbf y_{t-1}$ は**均衡からの乖離**
- $-\mathbf b\mathbf a^\top\mathbf y_{t-1}$ は乖離が大きくなったとき**均衡に戻る力**を表す。$\mathbf b$ は**調整速度と方向**
- この項を**誤差修正項**，(6.14) を**ベクトル誤差修正モデル (VECM)** という
- VECM に含まれるのは差分 $\Delta\mathbf y_t$ と乖離 $\mathbf a^\top\mathbf y_{t-1}$ で，**どちらも定常** ⇒ 通常の漸近理論が使える

**【補足】** (6.9) では $\mathbf b=(1,0)^\top$：$y_1$ が乖離の全部（1期で）を修正し，$y_2$ は修正に関わらない（$y_2$ が共通トレンドを担う）。

---

# 定理6.1：Granger 表現定理

Granger (1983) が初めて示した（**Granger 表現定理**）。

<div class="thm">

**定理6.1（VAR($p$) 表現をもつ共和分システムの性質）**：VAR($p$) 表現をもつ共和分システム $\mathbf y_t$ は以下の性質をもつ。
1. VAR($p$) 表現は単位根をもつ　2. $\Delta\mathbf y_t$ の VMA 表現は反転不可能　3. $\Delta\mathbf y_t$ の VAR 表現は存在しない
4. $\mathbf y_t$ は次の VECM($p-1$) で表現できる：
$$
\begin{aligned}
\Delta\mathbf y_t&=\boldsymbol\zeta_1\Delta\mathbf y_{t-1}+\cdots+\boldsymbol\zeta_{p-1}\Delta\mathbf y_{t-p+1}+\boldsymbol\alpha+\boldsymbol\zeta_0\mathbf y_{t-1}+\boldsymbol\varepsilon_t\\
&=\boldsymbol\zeta_1\Delta\mathbf y_{t-1}+\cdots+\boldsymbol\zeta_{p-1}\Delta\mathbf y_{t-p+1}+\boldsymbol\alpha-\mathbf{BA}^\top\mathbf y_{t-1}+\boldsymbol\varepsilon_t
\end{aligned}
$$
$\mathbf A,\mathbf B$ は $n\times h$ 行列，$\mathbf A^\top\mathbf y_t\sim\mathrm I(0)$ は $h$ 個の共和分関係，$h=\mathrm{rank}(\boldsymbol\zeta_0)$。
5. VECM は定常な変数のみを含み，$|\mathbf I_n-\boldsymbol\zeta_1z-\cdots-\boldsymbol\zeta_{p-1}z^{p-1}|=0$ の解はすべて単位円の外

</div>

---

# 【補足】VECM の係数と共和分ランク

VAR($p$)：$\mathbf y_t=\boldsymbol\alpha+\boldsymbol\Phi_1\mathbf y_{t-1}+\cdots+\boldsymbol\Phi_p\mathbf y_{t-p}+\boldsymbol\varepsilon_t$ は，ADF 回帰（問題5.4）と同様に
$$
\boldsymbol\zeta_0:=-(\mathbf I_n-\boldsymbol\Phi_1-\cdots-\boldsymbol\Phi_p),\qquad
\boldsymbol\zeta_k:=-(\boldsymbol\Phi_{k+1}+\cdots+\boldsymbol\Phi_p)\ \ (k=1,\dots,p-1)
$$
として VECM の形に書き直せる。$z=1$ を代入すると $|\mathbf I_n-\boldsymbol\Phi_1-\cdots-\boldsymbol\Phi_p|=|-\boldsymbol\zeta_0|$ なので，単位根の有無は $\boldsymbol\zeta_0$ が特異かどうかで決まる。

| $\mathrm{rank}(\boldsymbol\zeta_0)$ | $\mathbf y_t$ の性質 | 適切なモデル |
|:--|:--|:--|
| $h=0$ | 共和分なしの I(1) | 差分の VAR |
| $0<h<n$ | 共和分ランク $h$（共通トレンド $n-h$ 個） | VECM |
| $h=n$ | 定常（I(0)） | 水準の VAR |

- $h=0$ なら $\boldsymbol\zeta_0=\mathbf 0$ で誤差修正項が消え，差分の VAR になる
- $0<h<n$ なら $\boldsymbol\zeta_0=-\mathbf{BA}^\top$ と分解でき，$\mathbf A^\top\mathbf y_{t-1}$ が定常 ⇒ 左辺の $\Delta\mathbf y_t$ と同じく，右辺もすべて定常な項になる

---

# 6.4 共和分関係の推定：OLS

$\mathbf y_t$ に1つの共和分関係が期待される場合，共和分ベクトルを $\mathbf a=(1,-\gamma_2,\dots,-\gamma_n)^\top$ と基準化し
$$
y_{1t}=\alpha+\gamma_2y_{2t}+\gamma_3y_{3t}+\cdots+\gamma_ny_{nt}+z_t
\tag{6.15}
$$
を OLS で推定するのが最も基本的な方法。

- 単位根過程を単位根過程に回帰しているので，$\hat\gamma_i$ は通常の漸近理論（$\sqrt T$ の速度で正規分布に収束）には従わない
- しかし見せかけの回帰とは対照的に，$\hat\gamma_i$ は **$T$ の速度で真の値に収束**する（**超一致性**，次のシミュレーション）

---

# 共和分ベクトルの超一致性（シミュレーション）

(6.9) 型（$\gamma=0.8$，$u_{1t}$ は AR(1)）で $y_{1t}=\alpha+\gamma y_{2t}+z_t$ を OLS 推定（3000回）。比較のため，説明変数を定常な AR(1) にした通常の回帰も示す。

| $T$ | 50 | 100 | 200 | 400 | 800 |
|:--|--:|--:|--:|--:|--:|
| 共和分：$\mathrm{sd}[\hat\gamma]$ | 0.110 | 0.059 | 0.031 | 0.016 | 0.008 |
| 定常回帰：$\mathrm{sd}[\hat\gamma]$ | 0.164 | 0.115 | 0.082 | 0.058 | 0.041 |

- 共和分回帰では $T$ が2倍になると標準偏差が**半分**（$T$ の速度），定常回帰では $1/\sqrt2$ 倍（$\sqrt T$ の速度）
- 共和分回帰の平均は 0.800〜0.801 で，偏りもほとんどない
- ただし $\hat\gamma$ の $t$ 統計量は一般に標準正規分布に従わない（$u_{1t}$ と $\Delta y_{2t}$ の相関や $u_{1t}$ の自己相関があると非標準的）⇒ 推論には DOLS や FM-OLS などの修正が必要

---

# OLS 推定におけるモデル特定化の誤り

**モデル特定化の誤りに注意**：
- 複数の共和分関係がある場合，推定された共和分ベクトルが**期待していた関係を表すとは限らない**。例えば2つの均衡関係があっても，OLS で得られるのはそれらを混ぜ合わせた1つの関係だけである
- 共和分関係がないと (6.15) は**見せかけの回帰**
- $y_{1t}$ が共和分関係に含まれない場合，本来0である $y_1$ の係数を1に固定することになり，正しい関係を推定できない
- 特定化の誤りがなくても，**どの変数を左辺に置くか（基準化）**で推定値が異なる

---

# Johansen の方法：VECM の最尤推定

Johansen (1988, 1991) の方法は，システムが $h$ 個の共和分関係をもつと仮定し，VECM に基づいて**複数の共和分関係を同時に推定**する。共和分ベクトルが張る**基底**を推定するので，OLS のように基準化で推定値が変わることはなく，特定化の誤りも起こりにくい。
$$
\Delta\mathbf y_t=\boldsymbol\zeta_1\Delta\mathbf y_{t-1}+\cdots+\boldsymbol\zeta_{p-1}\Delta\mathbf y_{t-p+1}+\boldsymbol\alpha-\mathbf{BA}^\top\mathbf y_{t-1}+\boldsymbol\varepsilon_t,\qquad \boldsymbol\varepsilon_t\sim\mathrm{iid}\,N(\mathbf 0,\boldsymbol\Sigma)
\tag{6.16}
$$
VECM(1) の対数尤度は
$$
\begin{aligned}
\mathcal L=-\frac{Tn}{2}\log(2\pi)-\frac T2\log|\boldsymbol\Sigma|
-\frac12\sum_{t=1}^T&\big[(\Delta\mathbf y_t-\boldsymbol\zeta_1\Delta\mathbf y_{t-1}-\boldsymbol\alpha+\mathbf{BA}^\top\mathbf y_{t-1})^\top\\
&\times\boldsymbol\Sigma^{-1}(\Delta\mathbf y_t-\boldsymbol\zeta_1\Delta\mathbf y_{t-1}-\boldsymbol\alpha+\mathbf{BA}^\top\mathbf y_{t-1})\big]
\end{aligned}
\tag{6.17}
$$
問題は $\mathbf A$ をどう求めるか：**$\Delta\mathbf y_t$ のうち $\Delta\mathbf y_{t-1}$ で説明できない部分**と，**$\mathbf A^\top\mathbf y_{t-1}$ から $\Delta\mathbf y_{t-1}$ と無相関な部分を抽出したもの**が最大の相関をもつような $\mathbf A$ を求めればよい 。2組の変数の線形和どうしの相関を最大にするこの問題を，**正準相関分析**という。

---

# Johansen の手順

<div class="thm">

**Johansen の手順**
1. $\Delta\mathbf y_t$ に関する VAR($p-1$) モデル
$\Delta\mathbf y_t=\boldsymbol\pi_0+\boldsymbol\Pi_1\Delta\mathbf y_{t-1}+\cdots+\boldsymbol\Pi_{p-1}\Delta\mathbf y_{t-p+1}+\mathbf u_t$ (6.18) を推定し，残差を $\hat{\mathbf u}_t$ とする
2. $\mathbf y_{t-1}$ を定数と $\Delta\mathbf y_{t-1},\dots,\Delta\mathbf y_{t-p+1}$ に回帰したモデル (6.19) を推定し，残差を $\hat{\mathbf v}_t$ とする
3. $\hat{\mathbf u}_t$ と $\hat{\mathbf v}_t$ の上から $h$ 個の正準相関と正準変数を求める：
   - a) 標本分散共分散行列 $\hat{\boldsymbol\Sigma}_{VV}:=\frac1T\sum\hat{\mathbf v}_t\hat{\mathbf v}_t^\top$，$\hat{\boldsymbol\Sigma}_{UU}:=\frac1T\sum\hat{\mathbf u}_t\hat{\mathbf u}_t^\top$，$\hat{\boldsymbol\Sigma}_{UV}:=\frac1T\sum\hat{\mathbf u}_t\hat{\mathbf v}_t^\top$，$\hat{\boldsymbol\Sigma}_{VU}=\hat{\boldsymbol\Sigma}_{UV}^\top$
   - b) $\hat{\boldsymbol\Sigma}_{VV}^{-1}\hat{\boldsymbol\Sigma}_{VU}\hat{\boldsymbol\Sigma}_{UU}^{-1}\hat{\boldsymbol\Sigma}_{UV}$ の上から $h$ 個の固有値 $\hat\lambda_1>\cdots>\hat\lambda_h$ と基準化した固有ベクトル $\hat{\mathbf a}_1,\dots,\hat{\mathbf a}_h$ を求める
4. $\hat{\mathbf A}:=(\hat{\mathbf a}_1\ \cdots\ \hat{\mathbf a}_h)$ とする

</div>

$\hat{\mathbf A}^\top\mathbf y_{t-1}$ が計算できるので，残りの係数は通常の線形回帰で推定できる。

---

# 【補足】なぜ固有値問題になるのか

手順1・2は $\Delta\mathbf y_{t-k}$ と定数の影響を**取り除く**（Frisch–Waugh の定理）。すると (6.16) は
$$
\hat{\mathbf u}_t=-\mathbf B\mathbf A^\top\hat{\mathbf v}_t+\boldsymbol\varepsilon_t
$$
という回帰に帰着する。$\mathbf A$ を固定して $\mathbf B$ と $\boldsymbol\Sigma$ について尤度を最大化すると（集中化尤度）
$$
\hat{\mathbf B}=-\hat{\boldsymbol\Sigma}_{UV}\mathbf A(\mathbf A^\top\hat{\boldsymbol\Sigma}_{VV}\mathbf A)^{-1},\qquad
|\hat{\boldsymbol\Sigma}(\mathbf A)|=|\hat{\boldsymbol\Sigma}_{UU}|\cdot\frac{|\mathbf A^\top(\hat{\boldsymbol\Sigma}_{VV}-\hat{\boldsymbol\Sigma}_{VU}\hat{\boldsymbol\Sigma}_{UU}^{-1}\hat{\boldsymbol\Sigma}_{UV})\mathbf A|}{|\mathbf A^\top\hat{\boldsymbol\Sigma}_{VV}\mathbf A|}
$$
これを最小にする $\mathbf A$ は一般化固有値問題 $|\lambda\hat{\boldsymbol\Sigma}_{VV}-\hat{\boldsymbol\Sigma}_{VU}\hat{\boldsymbol\Sigma}_{UU}^{-1}\hat{\boldsymbol\Sigma}_{UV}|=0$ の上位 $h$ 個の固有ベクトルで，最大化された尤度は
$$
\mathcal L_{\max}=\text{定数}-\frac T2\log|\hat{\boldsymbol\Sigma}_{UU}|-\frac T2\sum_{i=1}^h\log(1-\hat\lambda_i)
$$
- $\hat\lambda_i$ は**正準相関の2乗**（$0\leqq\hat\lambda_i<1$）
- この式から，6.5 節の尤度比検定統計量 $-T\sum\log(1-\hat\lambda_i)$ が直ちに得られる

---

# VECM を推定する際に決めること

**共和分の個数**：購買力平価のような理論が示す均衡関係の数から決めることが多い。理論から決まらない場合は 6.5 節の検定を利用する。

**定数項・トレンド項**：
- VECM の定数項：VECM は差分に対する表現なので，定数項を含むとデータは**線形トレンド**をもつ（ドリフト付き RW と同じ）⇒ 変数がトレンドをもたなければ不要，線形トレンドをもてば含める。2次のトレンドなら VECM にトレンド項（経済データでは稀）
- 共和分関係の定数項・トレンド項：共和分関係が0でない期待値をもつか，トレンドをもつかで決める（理論が役立つ）

**VECM の次数**：AIC や SIC などの情報量規準を用いることが多い。

**インパルス応答・分散分解**：VECM は差分の VAR に誤差修正項を加えたモデル ⇒ VAR と同様に計算できる。**再帰的構造**が仮定されるので，変数はできる限り外生性の高い順に並べる。

---

# 6.5 共和分の検定：共和分ベクトルが既知の場合

共和分しているかどうかは，$\mathbf a^\top\mathbf y_t$ が定常かどうかで決まる。理論から共和分ベクトル $\mathbf a$ が分かっていれば $\mathbf a^\top\mathbf y_t$ を直接計算できるので，検定は最も容易になる。

例：PPP 仮説では $(pjp_t,pus_t,e_t)$ が $(1,-1,-1)$ で共和分 ⇒
$$
q_t:=pjp_t-e_t-pus_t
$$
を計算し，$q_t$ に**通常の単位根検定**を行えばよい。$q_t$ は**実質為替レート**の対数（対数実質為替レート）。

- 共和分ベクトルが既知なので推定誤差はなく，DF 分布の棄却点をそのまま使える
- $q_t$ はトレンドをもたず，平均が0とは限らないので，単位根検定は [場合2] を用いる

---

# Engle–Granger 共和分検定

**共和分関係が1つで未知の場合**：共和分ベクトルを $\mathbf a=(1,-\gamma_2,\dots,-\gamma_n)^\top$ と基準化し
$$
y_{1t}=\alpha+\gamma_2y_{2t}+\cdots+\gamma_ny_{nt}+z_t
\tag{6.20}
$$
の OLS 残差 $\hat z_t$ に単位根検定を行う。
- 単位根の帰無仮説が棄却されれば共和分あり，棄却できなければ共和分なし（(6.20) は見せかけの回帰）
- 帰無仮説は「残差が単位根過程＝共和分なし」。残差は定常に見えやすいように推定されているので，**通常の単位根検定より小さい棄却点**を使う
- 共和分関係が定数を含むか，データがトレンドを含むかによっても漸近分布が変わるので，それに応じた棄却点を選ぶ
- 棄却点は (6.20) の**説明変数の個数（システムの変数の数）**にも依存する

**問題点**（推定のときと同様）：$y_{1t}$ が共和分関係に含まれないと特定化の誤り。誤りがなくても**基準化（左辺の変数の選択）によって検定結果が異なる**可能性がある。

---

# Engle–Granger 検定統計量の分布（シミュレーション）

<img src="assets/ts6-3-eg-dist.svg" width="720" />

$T=250$，20000回（共和分なし）の分位点：

| | 1%点 | 5%点 | 10%点 |
|:--|--:|--:|--:|
| 既知の共和分ベクトル（DF [場合2]） | $-3.46$ | $-2.88$ | $-2.58$ |
| OLS 残差（Engle–Granger，2変数・定数あり） | $-3.93$ | $-3.36$ | $-3.07$ |

DF の5%点 $-2.88$ を Engle–Granger 検定に使うと，共和分がないのに **14.7%** で「共和分あり」と判断してしまう（MacKinnon の漸近5%点は約 $-3.34$）。

---

# Johansen の検定：トレース検定と最大固有値検定

**トレース検定**：$H_0$：多くとも $h$ 個の共和分関係 vs $H_1$：すべての変数が定常。$H_0$ では $h+1$ 番目以降の正準相関はすべて0 ⇒ $H_0:\lambda_{h+1}=0$，$H_1:\lambda_n>0$。
$$
CR_{tr}:=-T\sum_{i=h+1}^{n}\log(1-\hat\lambda_i)
$$
Johansen (1988) は，VECM と共和分関係がともに定数項とトレンド項を含まない場合，$CR_{tr}$ の漸近分布が
$$
\mathbf Q:=\left[\int_0^1\mathbf W(r)d\mathbf W(r)^\top\right]^\top\left[\int_0^1\mathbf W(r)\mathbf W(r)^\top dr\right]^{-1}\left[\int_0^1\mathbf W(r)d\mathbf W(r)^\top\right]
\tag{6.21}
$$
のトレースの分布に一致することを示した（$\mathbf W$：$n-h$ 次元標準ブラウン運動）。

**最大固有値検定**：$H_0$：多くとも $h$ 個 vs $H_1$：$h+1$ 個。$CR_{me}:=-T\log(1-\hat\lambda_{h+1})$，漸近分布は $\mathbf Q$ の最大固有値の分布。

---

# Johansen の検定の使い方

- 検定統計量が対応する分布の棄却点より大きければ，「多くとも $h$ 個」の帰無仮説を棄却
- 漸近分布は **VECM や共和分関係が定数項・トレンド項を含むかどうかに依存** ⇒ 推定するモデルに応じて棄却点を変える

**共和分ランクの決め方**：$h=0$ から始め，「多くとも $h$ 個」が棄却されたら，共和分はもっと多いとみて $h$ を1つ増やす。最初に棄却されなくなった $h$ を共和分の個数とする。
- 5%検定を繰り返すので，全体としては5%の検定になっていない
- 全体の有意水準を5%に合わせるのは難しいので，**2つの検定をすべての $h$ で行い，結果を総合して決める**ことが多い

---

# 【補足】定数項の扱いと棄却点

**定数項の扱いで棄却点が大きく変わる**（5%点，MacKinnon–Haug–Michelis, 1999）：

| $n-h$ | 3 | 2 | 1 |
|:--|--:|--:|--:|
| VECM に定数項（データに線形トレンド） | 29.80 | 15.49 | 3.84 |
| 定数項は共和分関係の中だけ（トレンドなし） | 35.19 | 20.26 | 9.16 |

トレンドのないデータに前者を使うと最後の検定で過剰に棄却する（次の数値例：名目5%で30%）。

---

# Johansen の方法の数値例（例6.7 型）

$\pi_t$：ドリフトなし RW，$i_t=1.5+\pi_t+u_{2t}$，$r_t=1+i_t+u_{1t}$（$u$ は AR(1)），$T=400$，VECM のラグ2：

| $H_0$ | rank $\leqq0$ | rank $\leqq1$ | rank $\leqq2$ |
|:--|--:|--:|--:|
| トレース統計量（VECM に定数） | 93.90 | 36.30 | 5.76 |
| 5%点 | 29.80 | 15.49 | 3.84 |
| トレース統計量（定数は共和分関係内） | 94.03 | 36.41 | 5.86 |
| 5%点 | 35.19 | 20.26 | 9.16 |
| 500回の棄却率（VECM に定数） | 1.000 | 1.000 | **0.296** |
| 500回の棄却率（定数は共和分関係内） | 1.000 | 1.000 | 0.064 |

---

# Johansen の方法の数値例：解釈

- データにトレンドがないのに「VECM に定数」の棄却点を使うと，真のランク2を**ランク3（すべて定常）と誤判定**しやすい
- 定数を共和分関係内に制約したモデルで推定した $\hat{\mathbf A}$（statsmodels の基準化）は $(1,0,-1.099)$，$(0,1,-1.079)$，定数 $-2.63,-1.61$ ⇒ $r_t\approx2.63+1.10\pi_t$，$i_t\approx1.61+1.08\pi_t$（真は $2.5+\pi_t$，$1.5+\pi_t$）。2つの共和分関係の**基底**が推定されている

---

# 問題6.5：PPP 仮説の検証

<div class="prob">

**問題6.5**：ppp.xls（1974年1月〜2006年12月の月次 CPI と為替レート）を用いて，(1) 日米の CPI と円ドルレートの対数系列 $lcpijp,lcpius,lexjp$ を作成し，(2) ADF 検定を行え。(3) 対数実質為替レート $lrexjp_t=lcpijp_t-lcpius_t-lexjp_t$ を作成せよ。(4) PPP 仮説は $lrexjp$ に関してどのようなことを示唆するか。(5) $lrexjp$ に ADF 検定を行い，PPP 仮説を支持しているか答えよ。(6) 共和分ベクトルが $(1,-1,-1)$ に等しいという制約を課して VECM を推定し，PPP 仮説を検定せよ（ラグ次数6）。(7) 同様にカナダ・イギリスとアメリカの間で検証せよ。

</div>

---

# 問題6.5 (2)(4)(5) の解答

**解答**（データは入手できないため方針と解釈。シミュレーションは[この後](#50)で示す）：
- **(2)** 対数 CPI はトレンドをもつので [場合3]，対数為替レートは [場合2]。いずれも単位根を棄却できないのが典型的
- **(4)** PPP が成立するなら $lrexjp_t$ は**定常（I(0)）** ⇒ 平均回帰的で，長期的には一定の水準に戻る
- **(5)** トレンドのない定常性の検定なので [場合2]。単位根を**棄却できれば PPP を支持**。棄却できなければ，長期的にも PPP からの乖離が残る（または検出力不足）

---

# 問題6.5 (6)(7) の解答

- **(6)** 共和分ベクトルの制約は，ランク1の VECM で $H_0:\mathbf a\propto(1,-1,-1)^\top$ を**尤度比検定**する。制約下の固有値は
$$
\tilde\lambda:=\frac{\mathbf a_0^\top\hat{\boldsymbol\Sigma}_{VU}\hat{\boldsymbol\Sigma}_{UU}^{-1}\hat{\boldsymbol\Sigma}_{UV}\mathbf a_0}{\mathbf a_0^\top\hat{\boldsymbol\Sigma}_{VV}\mathbf a_0},\qquad
LR:=T\left[\log(1-\tilde\lambda)-\log(1-\hat\lambda_1)\right]\ \xrightarrow{L}\ \chi^2(n-1)=\chi^2(2)
$$
  （$n-1=2$ は基準化後の $\mathbf a$ の自由なパラメータ数）。**棄却されなければ** PPP の共和分ベクトルと整合的。ただし前提として共和分ランク1（Johansen の検定で $h=0$ が棄却されること）が必要
- **(7)** カナダ・イギリスについても (1)〜(6) を繰り返す。結果は国によって異なりうるので，**国ごとに解釈**する

---

# 問題6.5：各検定の検出力（シミュレーション）

$lexjp=lcpijp-lcpius-q$（CPI はドリフト付き RW），$T=396$，ラグ6，400回の棄却率：

| $q_t$：AR(1) / RW | ADF($lrexjp$) | Johansen $h=0$ | $\mathbf a=(1,-1,-1)$ の LR |
|:--|--:|--:|--:|
| （参考）$\phi=0.5$ | 1.000 | 1.000 | 0.115 |
| $\phi=0.95$（PPP 成立） | 0.850 | 0.253 | 0.287 |
| $\phi=0.98$（PPP 成立） | 0.207 | 0.117 | 0.475 |
| RW（PPP 不成立） | 0.072 | 0.090 | — |

- **ベクトルが既知の ADF 検定**は Johansen の検定より検出力が高い（85% vs 25%）
- 平均回帰が遅い（$\phi=0.98$）と，どの検定もほとんど PPP を検出できない
- LR 検定は $H_0$ が正しくても過大に棄却（共和分が弱いほど悪化。$T=2000$，$\phi=0.95$ なら約6%）

---

# 問題6.5：解釈上の注意

**注意**：実質為替レートの平均回帰は非常に遅い（半減期が数年）。約400か月のデータでは
- 単位根検定・Johansen の検定の**検出力が低い**
- 制約の LR 検定は**名目より大きく棄却しがち**（共和分が弱いと $\chi^2$ 近似が悪い）

⇒ 検定結果を PPP の採否に直結させず，**推定された調整速度や半減期**も合わせて解釈する。

---

# statsmodels による共和分分析

```python
import numpy as np
from statsmodels.tsa.stattools import coint, adfuller
from statsmodels.tsa.vector_ar.vecm import VECM, coint_johansen, select_coint_rank

# Engle–Granger 検定（y1 を y2, y3 に回帰した残差の単位根検定，MacKinnon の P 値）
stat, pval, crit = coint(Y[:, 0], Y[:, 1:], trend="c")

# 共和分ベクトルが既知の場合：q_t = a0' y_t に通常の ADF 検定
q = Y @ np.array([1.0, -1.0, -1.0])
print(adfuller(q, regression="c", autolag="AIC")[1])

# Johansen：det_order=0 は VECM に定数項（データに線形トレンド）
jo = coint_johansen(Y, det_order=0, k_ar_diff=2)
print(jo.lr1, jo.cvt[:, 1])          # トレース統計量と5%点
print(jo.lr2, jo.cvm[:, 1])          # 最大固有値統計量と5%点
print(select_coint_rank(Y, det_order=0, k_ar_diff=2).summary())

# VECM の推定："ci" は定数項を共和分関係の中に制約（トレンドのないデータ）
res = VECM(Y, k_ar_diff=2, coint_rank=2, deterministic="ci").fit()
print(res.beta, res.alpha)           # 共和分ベクトル A と調整係数（-B に相当）
```

---

# 第6章のまとめ

- **見せかけの回帰**：独立な単位根過程を回帰すると，$\hat\beta$ は一致性をもたず $t$ 統計量は発散 ⇒ 有意で $R^2$ も大きく見える。**ラグを含める**か**差分をとる**ことで回避
- **共和分**：I(1) 過程の線形和が I(0) になる関係。共通の確率的トレンドが消える。**均衡関係**を表す。共和分ランク＝変数の数 − 共通トレンドの数
- **Granger 表現定理**：共和分システムの VAR は単位根をもち，差分の VAR は存在しない ⇒ **VECM** $\Delta\mathbf y_t=\cdots-\mathbf{BA}^\top\mathbf y_{t-1}+\boldsymbol\varepsilon_t$（$\mathbf A$：共和分ベクトル，$\mathbf B$：調整速度）
- **推定**：OLS は超一致だが基準化・特定化に注意。**Johansen の方法**は正準相関（固有値問題）で共和分ベクトルの基底を最尤推定
- **検定**：ベクトルが既知なら通常の単位根検定。未知なら **Engle–Granger**（残差用の棄却点），**トレース検定・最大固有値検定**（定数項・トレンド項で棄却点が変わる）

> **次回（第7章 GARCH モデル）**：ボラティリティの変動のモデル化。
