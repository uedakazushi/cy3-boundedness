# Calabi–Yau 三次元多様体の有界性

2026-12-31　研究一式 v6.3　[研究方針](research/PLAN.md) から再開する。正本はこのリポジトリの `main`。

複素数体上の滑らかな連結射影三次元多様体で $K_X\simeq\mathcal O_X$、$H^1(\mathcal O_X)=H^2(\mathcal O_X)=0$ を仮定する。主問題は **Picard 数が一のとき、$b_3$ の上界から原始豊富類 $H$ の次数 $H^3$ の上界を導けるか**。一般の場合は未解決である。単連結性を必要とする主張には個別に明記する。

**直径に比例する尺度での十分条件。** [短い整三次類稿の系17.7](papers/sections/circle.tex) は $b_3$ を固定し、各変形型の全変形方向を含む代数族を一つずつ選ぶ。体積 $1/6$ の Ricci 平坦計量の直径が発散するどの列でも、部分列上で直径に比例する尺度に次のいずれかの積領域があれば $H^3$ は有界である。計量を積と一様に比較できることを仮定する。

- 開区間上で、[第16節](papers/sections/interval.tex) の五次元の冪零多様体の有限アフィン商がつぶれる。
- 開区間上で、[第17節](papers/sections/circle.tex) の四次元多様体上の円周束がつぶれる。例えば四次元の部分が Ricci 平坦 Kähler 計量をもつ K3 曲面で、円の長さと K3 曲面の直径が零に近づき、接続の曲率の上限とその直径の積が有界な場合を含む。
- 実二次元の球上で、四次元トーラス、または交換子代数が一次元で Kähler 類の制限が零の冪零多様体がつぶれる。

剛性的な $b_3=2$ も含む。一様な比較のもとでの二つの独立な周期の構成と Dai–Liu の系1.9を使う。**直径の発散からこの仮定を導く問題は未解決**である。

**小さい冪零ファイバーから得る整三次類。** [短い整三次類稿第14節](papers/sections/nil-coframe.tex) と [第15節](papers/sections/nil-periods.tex) は、体積 $1/6$ の Ricci 平坦計量を定数倍すると、実二次元の単位球と左不変計量をもつ冪零多様体の有限アフィン商との積に一様に比較できる領域 $U$ を扱う。有限被覆上での直径が十分小さければ、線型部分は自明である。ファイバーの直径を $l$、交換子代数の次元を $t$ とすると、ある非零の整三次類 $v$ で
$$ \|v\|^2\le C l^{2+t(t+1)/2},\qquad
       \|v^{30}\|/\|v\|\ge c\sqrt{\mathrm{Vol}(U)} . $$
体積は元の計量で測る。$b_3=2$ も許す。こうした領域が直径発散時に必ず存在するかは未解決である。

**全ての $g=b_3/2\ge2$ での積分評価。** [短い整三次類稿第12節](papers/sections/scales.tex) は、全変形方向を含む次元 $h^{2,1}$ の代数族で $\sup_S\lambda_1\ge c_g R(S)^{-1/2}$ を示す。$\lambda_i$ は三次の自由整格子の Hodge ノルムの逐次極小値、$R(S)$ は Hodge 計量の Weil–Petersson 計量に関する跡の平均。第一極小値が全点で小さければ、高次の極小値の一つが指定範囲にある部分の積分だけで評価できる。[第11節](papers/sections/two-minima.tex) は $b_3=4$ でこの積分に点ごとの $\lambda_1^2$ を掛けられることも示す。この局所化した積分の上界は未解決である。

**同じ変形での極小値の同時指定。** [第13節](papers/sections/prescribed.tex) は各点に長さ $e$ 以下で $(3,0)$ 成分の比が一定以上の非零整三次類がある場合を扱う。$0<r_2\le\cdots\le r_g\le1$ で $e/r_2$ が十分小さければ、ある点で $\lambda_i$ は $r_i$ の定数倍の範囲に全て同時に入り、最短直線は $(3,0)+(0,3)$ に近い。同じ点の全接方向で Hodge 計量は Weil–Petersson 計量の $(r_2/e)^2$ 倍の正の定数倍以上になる。系13.2は底が実二次元と三次元のトーラス積崩壊の両方を許した場合の必要条件を与える。

**変形で除ける崩壊。** [短い整三次類稿第10節](papers/sections/period-weights.tex) では $g=b_3/2\ge2$、$\tau>0$ に対し、長さ $e(g,\tau)>0$ 以下の全ての整三次類が張る実空間 $E$ を扱う。変形を選んで、$E$ 全体が実一次元以下で $(3,0)+(0,3)$ 成分に近いか、$E$ 全体で $(3,0)$ 成分の比が $\tau$ 未満となるようにできる。後者の次元にも制限があり、$b_3\le12$ ならどちらの場合も $\dim E\le1$。これで底が実二次元で体積に正の下界をもつ [第7節](papers/sections/collapse.tex) のトーラス積崩壊を、その変形上で排除できる。直径発散からの積領域の構成と、短い類が一本しかない場合が残る。

**第三 Betti 数と第二 Chern 数からの評価。** [主稿第22節](papers/sections/low-sections.tex) で $d=H^3$、$c=Hc_2(X)$ とすると
$$ d\ge8000,\quad b_3\ne4 \quad\Longrightarrow\quad
     d\le\max\left\{\frac c2,\frac{81c^3}{2(4-b_3)^2}+\frac{64}{243}\right\} . $$
また、一次元閉部分スキーム $Z$ で $b=HZ$、$p_a(Z)\ge2$ なら、$d\ge8000$ の下で $6d<49b^3-5b^2$ を得る。非常に一般の $G\in|2H|$ で $\mathrm{Pic}(G)$ を捩れで割った群が $H|_G$ で生成されることを使う。$d\ge25000$ で $|H|$ が自由なら $|H|$ 自身で同じ結論が得られ、両方の上界がさらに改善する。**$c$ の上界を $b_3$ から得る問題と $b_3=4$ の場合が残る。**

**次数が大きいときの小さい倍数。** [主稿第21節](papers/sections/primitive-clusters.tex) では $d=H^3\ge8000$ なら **$|H|$ の一般元は滑らか、$|2H|$ は基点自由、$3H$ は非常に豊富** であることを示す。より一般に、$k\ge1$ で $kH$ が長さ $k$ 以下の零次元部分スキームを分離しないのは、$HE=p_a(E)=1$ の整曲線 $E$ 上の $kH$ に線形同値な有効 Cartier 因子である場合に限り、その場合は必ず失敗する。該当する $E$ は有限本で相異なるものは交わらない。乗数イデアル、曲線の分離定理、主稿第15節を組み合わせる。

**二倍の偏極での帰着。** [Hodge 軌跡稿第16節](papers/sections/double-surface.tex) では、滑らかな $S\in|2H|$ 上に $D\in\mathrm{Pic}(S)$ があれば
$$ a=DH>0,\quad D^2+2a>0\quad\Longrightarrow\quad d=H^3\le\max\{2^{78},10a^3\} . $$
$D$ の有効性は不要。証明では普遍拡大を二つの安定な商に分け、[主稿第20節](papers/sections/primitive-sections.tex) の点の同時分離から、小さい $D$ を曲線の差で表す。大きい $d$ に対して滑らかな曲面は取れる。条件を満たし $a$ が $b_3$ で抑えられるような $D$ をもつ曲面の存在は未解決である。

**原始曲面一つを使う評価。** [主稿第19節](papers/sections/primitive-extension.tex) で $S\equiv H$ は有効因子、$D$ は $S$ 上の Cartier 因子とする。$E=2D-S|_S$ とおくと
$$ H^3\le\max\{-6E^2,22|EH|+2112\} . $$
$S$ は特異でもよい。$EH=0$ かつ $d=H^3>1$ なら $-E^2\ge d/3-8(6d)^{2/5}$。曲面そのものの存在は Riemann–Roch から従う。$b_3$ から一つの $E$ の交点数を抑えるところが未解決である。証明には第一 Chern 類が原始的な拡大の安定性と主稿定理18.1を使う。

**一つの曲面上の直交類による帰着。** [Hodge 軌跡稿第15節](papers/sections/parity.tex) では $d=H^3$、$n\ge8192$ とする。滑らかな $S\in|nH|$ 上で整 Hodge 類を $H$ の直交補に射影し、得られる格子 $\Lambda_S$ に交点形式の負号をつける。初めから直交する類 $D$ をとり、$D+2\Lambda_S$ の中で $\pm D$ 以外の二乗長が $-D^2+1$ 以上であることを求める。曲面とこのような類を動かし $-D^2>0$ の最小値を $\tau_n$ とすると
$$ d\le2048\tau_n^2/n^3,\qquad \lim_{n\to\infty}\tau_n^2/n^3=d . $$
従って各 $X$ で **一つの** $n$ と一つの $D$ について $-D^2/n^{3/2}$ を $b_3$ だけで抑えれば十分である。その構成が未解決である。$n\ge2^{26}d$ なら最小値を与える類は互いに交わらない同次数の二つの連結被約曲線の差となる。

**任意の重複度の曲線による帰着。** [主稿第15節](papers/sections/frobenius-genus.tex) では、一次元閉部分スキーム $Z\subset X$ で $b=HZ$、$d=H^3$、$\gamma=p_a(Z)-1$ とおき、
$$ \gamma\ll (b/d^{1/3})^{3/2}+b^2/d,\qquad
   \gamma\ge1 \ \Longrightarrow\ d<225b^3/14 $$
を示す。重複度も次数に含め、非被約構造、複数の成分、埋め込まれた点を許す。生成点で局所完全交差なら $\gamma\ge1$ から $d\le10b^3$ を得る。$b\le d$ かつ $\gamma\ge1$ なら任意の $Z$ で $d<26b^3/\gamma^2$。一般曲面上の点の分離と正標数での Frobenius の反復を使う。従って $b_3$ から算術種数二以上の $Z$ 一つの次数を抑えればよい。

**曲面上の交点数でも使える評価。** [Hodge 軌跡稿第13節](papers/sections/affine.tex) の系13.3では、$n\ge8192$、滑らかな $S\in|nH|$、$D\in\mathrm{Pic}(S)$ に対し
$$ a=DH>0,\quad \Gamma=(D^2+na)/2>0\quad\Longrightarrow\quad d\le10a^3 . $$
$a\le d$ なら $d<16a^3/\Gamma^2$ となる。$D$ の有効性は不要。特に $n=8192$ でもよい。このような $D$ の最小次数を Betti 数から抑える問題が残る。

**階数に依存しない Chern 指標の上界。** [主稿第17節](papers/sections/weighted-restriction.tex) は滑らかな射影曲面で、捩れなし層の整曲線の正規化への制限を扱う。[第18節](papers/sections/frobenius-chern.tex) では $X$ 上の傾き半安定な捩れなし層 $V$ について、$c_1(V)\equiv\operatorname{rk}(V)\lambda H$、$z_i=[e^{-\lambda H}\operatorname{ch}V]_i$、$K=-Hz_2/d^{1/3}$ として
$$ \int_X z_3\le(13/2)K^{3/2}+2K^2/d^{1/3} $$
を示す。反射的なら左辺に絶対値を付けられ、$K\le d^{2/3}$ なら右辺の第二項は不要である。特に $c=Hc_2(X)$ について
$$ b_3\ne4 \quad\Longrightarrow\quad d\le\max\{1,c,144c^3/(4-b_3)^2\}. $$
[第13節](papers/sections/all-restrictions.tex) では $c/d^{1/3}\le10^{-12}$ なら $b_3=4$ で、全曲線上で余接束の傾きを抑える。従って $c$ が有界で $d\to\infty$ なら有理曲線の $H$ 次数は少なくとも $\sqrt d$ の正の定数倍となる。$b_3$ による $c$ の上界は得られていない。

**交点数だけによる帰着。** [Hodge 軌跡稿第14節](papers/sections/spectrum.tex) では滑らかな $S\in |nH|$ と整 Hodge 類 $D$ を動かす。$L=H|_S$ とし、$DL=0$ で $N=-D^2>0$ の $2n$ での剰余が $[4n/3,3n/2]$ に入る最小の $N$ を $s_n$ とする。定理14.1は
$$ H^3\le\lim_{n\to\infty}s_n^2/n^3\le 4H^3/3 $$
を与え、$H^3>6$ なら左は等号。従って各 $X$ で任意に大きい $n$ に対し $s_n\le F(b_3)n^{3/2}$ を示せれば $H^3\le F(b_3)^2$ となる。この一様上界が未解決である。Hodge 軌跡の次元や曲面の Picard 数を指定する必要はない。

**直交する最短類による帰着。** [同第12節](papers/sections/orthogonal.tex) では整 Hodge 類を $L$ の直交補に射影する。射影格子で最短の非零ベクトルのうち、射影前から $L$ に直交するものの二乗長の最小値を、滑らかな $S$ も動かして $\lambda_n$ とする。$n\ge8192$ が 8 の倍数なら
$$ n^2H^3/4096 < \lambda_n \le (n-8)(n-n/8)H^3 . $$
この最小化では Hodge 軌跡の次元を問わない。$n=8192$ に固定して $\lambda_n$ を $b_3$ で抑えることが残る。

**実パラメータによる帰着。** [同第9節](papers/sections/pencil.tex) では $S\in|136H|$ に固定する。偏極変形を許し、線形系内の局所次元が $(b_3-2)/2$ 以下の解も採用する。$\sqrt2-1$ から残る有限個の有理例外と区間の両端までの距離を $R_\theta$ とすれば $(516256/3)H^3\le b_3+4/R_\theta$。$R_\theta$ に $b_3$ だけで決まる正の下界を与える問題も残る。

## 原稿と検証資料

| 資料 | 内容 |
| --- | --- |
| [主稿](papers/cy3-boundedness.tex) | 正規化次数からの算術種数評価、低次数曲線の配置と多重構造。第9節は全次数の種数評価、第10節は整数の重みを付けた曲線の種数と交点の漸近評価。第11節は任意の重複度での小次数の種数、第12–13節は半安定束の制限。[第14節](papers/sections/normalized-schemes.tex) は標数零で曲線の特異点を同時に評価し、[第15節](papers/sections/frobenius-genus.tex) は任意の重複度で種数を評価する。[第16節](papers/sections/one-layer.tex) では曲面上で重複する成分の寄与を三次元内の厚みを変えて評価する。第17–18節は特異曲線の正規化への制限と半安定な捩れなし層の第三 Chern 指標。第19節では原始的な行列式をもつ拡大により、$b/d$ が半整数で $b=d/2$ または $b\ge64d$ なら $\gamma\le b^2/(2d)+b/2-d/24+(6d)^{2/5}$ を示し、捻りの一次コホモロジーも扱う。第20節は一点での重複度と複数の曲線上の点の同時分離。第21節は零次元部分スキームの分離の障害と最小の曲線次数。第22節は低い次数の一般切断の Picard 群と種数・第二 Chern 数の評価。付録で Xu の対称微分の構成を階数一で証明する。 |
| [普遍被覆と整三次形式](papers/cover-cubic.tex) | 被覆上の三重積から商の原始次数と基本群の位数を評価する。被覆上の半豊富性、II 型収縮の除外、三重積の変化、被覆が階数二のときの変形と双有理写像を扱う。 |
| [曲面の Hodge 軌跡](papers/hodge-loci.tex) | Hodge 軌跡の局所次元を含む漸近公式、局所計数、一様横断性、次数一の高さ。第10–15節は曲線への制限、判別式の小さい類の一意な曲線表示、直交する最短類、固定した次数での一次式、二乗長の剰余、二倍を法とする最短類を扱う。第16節は二倍の偏極での曲線表示。 |
| [変形と短い整三次類](papers/short-classes.tex) | $n=h^{2,1}>0$ の全変形方向を含む代数族で、第一極小値 $\lambda\le\epsilon$ の点の Weil–Petersson 体積比を $(n+1)R(S)\epsilon^{1/18}$ で抑える。$R(S)$ は Hodge 計量の跡の平均。[第5節](papers/sections/ramification.tex) は境界の零点と階数一のモノドロミー、[第7節](papers/sections/collapse.tex) はトーラス崩壊の積領域を扱う。[第8節](papers/sections/angles.tex) は $b_3=4,6$ で一定体積以上かつ底が実二次元の積崩壊を変形により排除し、[第9節](papers/sections/quotient.tex) は二つの類と周期の面積の条件を境界に降ろす。[第10節](papers/sections/period-weights.tex) は周期の差で最大値原理を強め、全ての $b_3\ge4$ に同じ崩壊の排除を拡張する。[第11節](papers/sections/two-minima.tex) は $b_3=4$ での二つの極小値と積分比を扱う。第12–13節で一般の $g$ における積分の局所化と極小値の同時指定、第14–16節で局所的な冪零多様体の崩壊と整周期、第17節で四次元多様体上の円周束の崩壊と調和関数の流束を扱う。原始次数への応用は追加仮定付き。 |
| [nef 類と変形型](papers/nef-classes.tex) | 任意の Picard 数での整 nef 類の移動、負の極端半直線の独立性と次数評価、非偏極変形型の有限性と射影的有界性の同値。 |
| [Li I・II の証明の検討と補足](research/li-review.tex) | [I](https://arxiv.org/abs/2612.42527v1)・[II](https://arxiv.org/abs/2612.44207v1) 初版の全節を扱う独立の検証ノート。原文の論証、参照の訂正、補足、外部入力を区別する。 |

上の論文は研究段階の独立稿であり、査読済みではない。[整構造](research/rank-one.md)・[Hodge 軌跡の検証](research/hodge-check.md)・[普遍被覆の検証](research/cover.md)・[多重曲線](research/thickenings.md)・[逐次極小値の証明案](research/lattice.md)・[nef 類と文献比較](research/nef.md) に原稿外の情報を集めた。

## 再生成

TeX Live の LuaLaTeX、LuaTeX-ja（ltjsarticle と和文フォント）、標準の数学・表組パッケージ、latexmk を用いる。リポジトリ直下で実行する。

```sh
latexmk
latexmk papers/cy3-boundedness.tex
latexmk research/li-review.tex
```

最初のコマンドが全6文書を、後の二つは指定した文書だけを組版する。PDF と SyncTeX は `build/` に出力する。VS Code ではリポジトリ直下を開き、LaTeX Workshop の既定レシピを使う。本文の文献表はソースに含めてある。

Python 3.10 以上と SymPy を使用し、最適化オプションを付けずに実行する。

```sh
python3 research/check.py
python3 research/check_cover.py
python3 research/check_li.py
```

順に主稿・Hodge 軌跡稿・短い整三次類稿の補助計算（全次数の種数評価の差分と残余、対称冪と外冪の Chern 指標、ジェットの積分、全成分の同時解消での不等式、Frobenius 引き戻し、重み付き交点数、種数評価の定数、旗の各段の次数を変えた基本変換、非分裂拡大の傾きの差、原始的な拡大と正整数の分割、点の分離の定数と局所の長さの分割、低い切断次数での係数、周期の重みの Hessian と小さい階数、階数二での微分評価と時間積分の係数、四・五次元の冪零 Lie 代数の二形式の外微分、流束の外積恒等式、独立な丸めでの自己交差数の期待値、二倍を法とする二乗長の差、Wronskian、Pell 解、双曲基底の復元を含む）、整三次形式7例の恒等式・降下の等号例・三重積の展開、Li I・II の多項式計算と有限列挙を検算する。幾何学的証明の形式検証は含まない。

### Li 検証資料の対象版

頁と行番号を照合するための配布ソースの SHA-256 を示す。別版では定理番号と仮定も照合する。

- I の `reducible_cup_cubics_secant_1226.tex` は `c2682ae4b55c600aea5ec07a318a86aae1eedc7591ee03c6595daaa6d9b5b24b`。
- II の `cy3_cubic_descent_simply_connected.tex` は `640c6a5d1cde1a908aa65c78b7b2086c8ba4421141411f9f587ff284e877c9c9`。
