# Calabi–Yau 三次元多様体の有界性

2027-01-02　研究一式 v26.4　[研究方針](research/PLAN.md) から再開する。正本はこのリポジトリの `main`。

複素数体上の滑らかな連結射影三次元多様体で $K_X\simeq\mathcal O_X$、$H^1(\mathcal O_X)=H^2(\mathcal O_X)=0$ を仮定する。主問題は **Picard 数が一のとき、$b_3$ の上界から原始豊富類 $H$ の次数 $H^3$ の上界を導けるか**。一般の場合は未解決である。単連結性を必要とする主張には個別に明記する。

## 何を抑えればよいか

$H$ は捩れを除いた Picard 群の正の生成元、$d=H^3$、$c=Hc_2(X)$ とする。$d\ge8000$ について [主稿第22節](papers/sections/low-sections.tex) では次を示す。

- $b_3\ne4$ なら
  $$d\le\max\left\{\frac c2,\frac{81c^3}{2(4-b_3)^2}+\frac{64}{243}\right\}.$$
  この評価から次数を抑えるには $c$ の上界が必要で、$b_3=4$ の場合も残る。
- $p_a(Z)\ge2$ の一次元閉部分スキームがあれば、$b=HZ$ として $6d<49b^3-5b^2$。**各多様体でこのような $Z$ を一つ、$b_3$ だけに依存する次数以下で作れば十分**である。非被約でもよい。

[曲面の直交類](papers/sections/parity.tex) と [普遍被覆の整三次形式](papers/cover-cubic.tex) を使う帰着もある。これらを含む定理ごとの仮定と証明の場所は [結果索引](research/results.md) にまとめた。

## 反例列に必要な条件

$b_3$ が有界で $d\to\infty$ と仮定する。$H/d^{1/3}$ の Ricci 平坦計量の直径を $D$ とすると、Dai–Liu [系1.9](https://arxiv.org/abs/2612.26793v2) により $D\to\infty$。[極限双対性稿系29.2](papers/sections/one-phase.tex) の変形点を選ぶと、直径一での測度付き集積極限の本質次元は一、二、三に限られる。

**[トーラスの変化稿定理91.1](papers/sections/excluding-three-dimensional-limits.tex) は、このうち三を除外する。** 同定理が使う Xingying Li らの外部結果を仮定する。剛体の場合には点を変えない。さらに [曲面の指標稿定理1.5、系1.6](papers/sections/surface-characters-setting.tex) を合わせると、**閉区間と閉円板と同相な本質次元二の空間** だけが残る。三を仮定すると、[同稿定理100.1](papers/sections/closing-the-collection-of-integral-motions.tex) により、二つの短い整三次類の周期の面積に [変形点の条件](papers/sections/all-scales.tex) と矛盾する下界が得られる。各稿に論証を記した段階で、外部結果の証明全体の検証、査読、形式検証は未了である。

**この変形点では [枠の展開稿定理98.1](papers/sections/diameter-curvature.tex) により**
$$D_i^4 c_i/d_i^{1/3}\longrightarrow\infty,\qquad d_i=o(D_i^{12}c_i^3).$$
$b_3=4$ も含む。従って同じ変形点で $D^4 c/d^{1/3}$ の上界もあれば、原始次数は有界である。この量は直径一での曲率の二乗平均の定数倍であり、Betti 数だけからの上界は得られていない。

[熱流と展開稿定理128.1](papers/sections/exclude-rectangle.tex) により、この量が有界な反例列は直径一で閉区間に収束する。そこで [枠の展開稿定理96.1](papers/sections/interval-contradiction.tex) と、それを強めた [同稿定理120.1](papers/sections/interval-many-balls.tex) を使う。直径を除く最大の長さを $r_i$ とすると、曲率の上界の仮定なしに
$$\liminf_i r_i^{14/5}\int|\mathrm{Rm}|^{7/5}d\mu_i>0,\qquad \liminf_i r_iD_i>0$$
が必要である。$\mu_i$ は確率体積測度である。$r_i\to0$ は [Xingying Li の定理9.1–9.2](https://hexagonmath.org/2612.03531v2) の球体積による。[系129.1](papers/sections/interval-curvature-measure.tex) は任意の正の割合を占める集合から中心を選び、半径が $r_i$ の固定倍の互いに素な多数の球で局所下界を与える。

**さらに [テンソルの近似稿定理82.1](papers/sections/seven-fifths-divergence.tex) により、指定した変形点で**
$$\int_{X_i}|\mathrm{Rm}(g_i)|^{7/5}\,d\mu_i\longrightarrow\infty.$$
従ってこの曲率の $7/5$ 乗平均の上界と $b_3$ の上界があれば $d$ は有界である。[系82.2](papers/sections/seven-fifths-divergence.tex) により、曲率が $\rho^{-2}$ 以上となる領域の確率体積が、ある $\alpha>14/5$ で全ての $0<\rho<1$ に対して $C\rho^\alpha$ 以下でも十分である。本質次元二を除く証明では、[平坦軌道体への帰着](papers/sections/surface-seven-fifths.tex)、[辺での流束](papers/sections/surface-flux-low.tex)、[最初の指標による二次類の三重積](papers/sections/first-angular-obstruction.tex) と [第二の指標を反転させる経路上の整三次類](papers/sections/reflected-graph-sum.tex) を使う。Betti 数だけでこの曲率の条件を外す部分が残る。

球 $B_{16a}(x)$ の普遍被覆で持ち上げの半径 $a$ の球の体積を $a^6$ で割った値を $W(x,a)$ とする。[同稿定理88.1](papers/sections/covering-volume-divergence.tex) により、ある $v>0$ と $\alpha>14/5$ で全ての $0<a\le1$ について $W(x,a)<v$ となる点の確率外測度が $Ca^\alpha$ 以下なら、やはり $d$ は有界である。反例列が閉区間に崩壊するなら [定理90.1](papers/sections/covering-length-interval.tex) により固定半径で全中心の体積比が零に近づく。本質次元三なら [定理91.1](papers/sections/covering-length-three.tex) が小さい半径までの局所被覆に制約を与える。

三次コホモロジーの Hodge ノルムの第一極小値を $\lambda_1$ とする。指定した変形点で閉区間以外に収束すれば、[極限双対性稿定理105.1](papers/sections/diameter-branches.tex) により
$$ d=o\!\left(\frac{D^{12}}{\log^3(2+c)}\right) \quad\Longrightarrow\quad \lambda_1=o\!\left(D^{-1}+\frac{d^{1/6}}{D^2}\right). $$
特に $\lambda_1$ に正の下界があれば $c\to\infty$ である。$d=O(D^6)$ かつ $\liminf D\lambda_1>0$ なら、[同稿系100.3](papers/sections/fourth-minimum.tex) により、残る極限の距離空間は長さ一の閉区間である。

本質次元二では [曲面の指標稿定理1.1](papers/sections/surface-characters-setting.tex) が、最初の二方向が水平面の $J$ 倍だけである場合を除き、最短線に沿って一つまたは二つの水平な方向を与えるポテンシャルを構成する。曲率の積分上界は要らない。係数は格子の変換と向きに依存する。[同稿定理1.3、1.4](papers/sections/surface-characters-setting.tex) により、選んだ変形点の二次元極限では、二次元 Euclid 正則点の補集合は Hausdorff 次元が少なくとも $7/23$ で二次元測度は零になる。第一が円周の場合も含む。[同稿定理53.1](papers/sections/the-subharmonic-logarithm-in-isothermal-coordinates.tex) と [定理57.1](papers/sections/excluding-closed-surfaces-as-collapsed-limits.tex) は、等温座標上の劣調和関数を使って内部の特異点を越えて正の発散の式を示し、境界のない場合を除く。[境界での流束](papers/sections/a-boundary-distribution-for-the-four-fields.tex) の扱いが残る。[同稿定理1.7、1.8](papers/sections/surface-characters-setting.tex) により、円板の内部の接錐は一意であり、非正則点は内部で局所有限である。直線または格子を一周させて円錐角を制限する。二次元または三次元の全格子を用いる場合、密度の三乗は内部で優調和である。[同稿定理1.9、1.10](papers/sections/surface-characters-setting.tex) は一般に内部での密度の連続性と、境界に向かう等温座標での密度の平均減衰率の上界を与える。[同稿定理1.11、1.12](papers/sections/surface-characters-setting.tex) により、共形座標でほとんど全ての境界点で距離の接空間は一意で閉半平面となる。どの極限でも密度は法線方向だけに依存して三乗が凹になり、質量の局所次元の上極限は $7/3$ 以下である。 [定理1.13](papers/sections/surface-characters-setting.tex) は境界の垂線上で長さの係数と密度に極限があり、密度の境界値が正なら測度付きの接空間も一意となることを示す。 [定理1.14](papers/sections/surface-characters-setting.tex) は $m(B_R)/R^{7/3}$ に正または無限大の極限を与え、有限なら接空間の密度を法線座標の三分の一乗の定数倍に決める。 [定理1.15](papers/sections/surface-characters-setting.tex) は一つの上三角行列による変換後に境界で格子とポテンシャルの極限を与える。 [定理1.16](papers/sections/surface-characters-setting.tex) は第一のトーラスが水平面の $J$ 倍を含むときに、境界のポテンシャルを使って重みつきの流束を積分する。 [定理1.17](papers/sections/surface-characters-setting.tex) はこの場合に境界値の符号と面積による容量に関する選択肢を与える。 [定理1.18](papers/sections/surface-characters-setting.tex) は扇形の接空間での容量を求め、境界値がほとんど至る所で非負ならば必要となる接空間の形と開き角を制限する。 [定理1.19](papers/sections/surface-characters-setting.tex) はさらに扇形だけが現れる点ではこの集中を除く。 [定理1.20](papers/sections/surface-characters-setting.tex) は二つの同心球の質量と面積を熱核から比較し、例外集合に必要な次元の下界を $(11-\sqrt6)/10$ に上げる。 [定理1.21](papers/sections/surface-characters-setting.tex) はこの次元と境界座標の次数の下界を同時に強める。 [定理1.22](papers/sections/surface-characters-setting.tex) は集中する部分で、極も直線もなく、基点を動かしても同じ境界点に現れる二次元の接空間が必要になることを示す。 [定理1.23](papers/sections/surface-characters-setting.tex) は集中に必要な境界点と接空間で新しく基点に選ぶ点について、球の直径と半径の二倍の差に冪による下界を与える。 [定理1.24](papers/sections/surface-characters-setting.tex) は等温座標で長さの変分を平均して最短線の指数形式を評価し、全格子を使う二つの場合に円板の内部の円錐点が高々一つであることを示す。 [定理1.25、1.26](papers/sections/surface-characters-setting.tex) は双対な接続で展開した最短線の弦の内積に下界を与え、全格子を使う場合の実数値の原始関数の内部極値を一つの極小までに限る。 [定理1.27](papers/sections/surface-characters-setting.tex) は二つの弦の内積を分けた各項に下界を与え、原始関数の内部極小点があれば境界も含めた唯一の最小点になることを示す。 [定理1.28](papers/sections/surface-characters-setting.tex) は場の長さの逆数に弱二乗評価を与え、原始関数の最大値集合の各連結成分で正の境界流束を検出する。

[円板の接空間稿定理1.1、1.2](papers/sections/disk-tangents-setting.tex) により、円板の境界を拡大して本質次元二の極限が得られれば、境界も収束し、極限は閉半平面と同相であるか平坦な帯に等長である。正の流束から選ぶ直線を含まない接空間には前者だけが残る。 [定理1.3](papers/sections/disk-tangents-setting.tex) は全格子の二つの場合で、例外点から離れた境界の二次元拡大極限を、原始関数の拡大を一座標として平面に固有に埋め込む。[定理1.4](papers/sections/disk-tangents-setting.tex) で面積比に正の下界のある尺度における最大点の近くの正の流束を定量化する。[定理1.5](papers/sections/disk-tangents-setting.tex) は円板に残る四つの場合で、境界流束を一周の増分が正の連続関数の分布微分として表す。[定理1.6](papers/sections/disk-tangents-setting.tex) では第一の場合の初到達点に置く測度を分解する。[定理1.7](papers/sections/disk-tangents-setting.tex) により、第一、三の場合の埋め込みで境界の像は面積零であり、二つの勾配は強収束し直交する。[定理1.8](papers/sections/disk-tangents-setting.tex) では、この埋め込みの平面像の内部で、計量の二係数に関する二階の不等式を得る。[定理1.9](papers/sections/disk-tangents-setting.tex) により、極限の密度は内部で局所 Hölder 連続であり、その二乗は縦の各切片で変数を替えると凹になる。[定理1.10](papers/sections/disk-tangents-setting.tex) は境界の像が座標軸に平行な辺である部分から、等温座標の退化点の集中を除く。[定理1.11](papers/sections/disk-tangents-setting.tex) は対数核を用い、全内点でのユークリッド平面への収束と、曲線の長さの等式を与える。[定理1.12](papers/sections/disk-tangents-setting.tex) では密度の二乗の二階微分に関する行列の不等式から、内部で横方向の微分を抑える。

閉区間の場合は [区間の円筒稿定理1.1–1.26](papers/sections/interval-cylinders-setting.tex) により、球体積で定める六つの長さ $1\ge r_i\ge u_i\ge s_i\ge t_i\ge v_i$ に対して $s_i/r_i\to0$ が必要である。区間の内部で長さ $r_i$ に拡大した円筒のコンパクト因子は本質次元一または二である。曲率の積分上界は仮定しない。三次元の因子では直線の単位ベクトル $e$ の $J$ 倍が円筒に垂直であることから、規格化した周期が実一次独立な整三次類を二つ作れる。二次元の因子は位相的球面か平坦なトーラスであり、一次元の因子では長さに関する密度の三乗が内側で凹であり、$v_i/s_i\to0$ が必要である。この因子が円周なら $s_i/u_i\to0$、$t_i/s_i\to0$ であり、第四の円周が軸の $J$ 倍に沿う。$u_i/r_i\to0$ で $u_i\asymp t_i$ なら $c\sqrt{r_i/d_i}\le v_i\le C u_i^2/r_i$ であり、$d_i r_i\ge c(r_i/u_i)^4\to\infty$ が必要である。二次元の因子が現れる $u_i\asymp r_i$ の場合、さらに $t_i/s_i\to0$ で、次の長さに現れる円周は直線の $J$ 倍に沿う。この場合、次数の発散を仮定し、トーラスの変化稿の等位面の構成を使うと、この円筒の接三平面は Lagrange 平面である。次数の仮定によらず、$v_i/t_i\to0$ ならこの因子は平坦トーラスまたはその反転商、$v_i\asymp t_i$ なら有限集合の外で整モノドロミーをもつ特殊 Kähler 曲面となる。六次元の Hessian の強収束と軸の調和関数を使うと、$(s_i/r_i)\log(s_i/t_i)=O(1)$ の下で $t_i=O(r_i s_i)$ となる。さらに $u_i\asymp r_i$ なら、対数の条件なしで $d_i r_i\ge c(s_i/t_i)(t_i/v_i)^2\to\infty$ を得る。これは反例列が満たすべき下界である。区間の密度を $\varrho$、第四の円周の周長を $L$ とすれば、質量を変数として $(\varrho/L)^{3/2}$ と $\varrho L$ が凹である。円筒の接三平面が Lagrange 平面であることを同稿定理1.7の外部入力または上記の対数条件で得ると、次数の規格化に上界を課さずに曲面の面積が密度に比例する。$v_i\asymp t_i$ なら、周長が密度に比例し、長さに関して密度の二乗が凹になる。軸とその $J$ 倍が張る平面の面積形式の原始成分が、固有値が零に近づく余閉な原始実 $(1,1)$ 形式で近似できる。$v_i/t_i\to0$ なら、質量に関し $(\varrho/L)^2$ が凹、長さに関し $\varrho^{5/7}$ が凹になる。対数条件があれば、$v_i\asymp t_i$ では密度の二乗は一次関数であり、直径単位の調和座標の Hessian が内部で二乗強収束する。$r_i s_i/t_i$ も有界なら密度は狭義単調である。最後の二つの長さの比によらず、同稿定理1.7の外部入力または対数条件の下で、余閉な原始実 $(1,1)$ 形式の最小固有値と関数の最小正固有値の比の上極限は、一より絶対定数だけ小さい。

## 本質次元三を仮定した場合の中間結果

本質次元三では [極限双対性稿定理168.1](papers/sections/exclude-tilted-circle.tex) が最初の円周の方向を決定し、[同稿定理169.1](papers/sections/normal-circle-degree.tex) が次を示す。
$$ c_i\longrightarrow\infty,\qquad d_i\ge c_*\frac{D_i^{12}}{\min\{\log(2+c_i),\log(2+D_i)\}^3} .$$
この必要条件には第一極小値の下界や特異集合の次元の仮定は要らない。[同稿系170.1](papers/sections/three-collapse-consequences.tex) を参照。
[同稿定理180.1](papers/sections/four-thirds-balls.tex) により本質次元三ならば、第四の長さ $t$ に対し曲率の $4/3$ 乗平均は $\exp(a/t)$ 以上になる。[テンソルの近似稿定理92.1](papers/sections/geodesic-concentration.tex) はこの集中を極限の正則点に持ち込み、独立な二点を結ぶ最短線が正の確率で当たる、正の二次元 Hausdorff 内容をもつ集合を得る。[定理98.1](papers/sections/rank-at-fourth-length.tex) では円周が見える長さで短い閉路の群の階数が一以下になる。[定理110.1](papers/sections/first-loss-length.tex) は第五と第六の長さが同程度の場合に、同じ中心で二本の閉路が独立に残る半径を定数倍の $D^{-4/3}/(1+\log D)$ で下から抑える。[定理112.1](papers/sections/two-length-window.tex) と [系121.1](papers/sections/degree-and-extended-window.tex) は第五の長さが $o(D^{-2}t^{-1/5})$ なら、二本の閉路を含む局所的な二次元トーラスの族を構成する。

[定理122.1](papers/sections/symplectic-torus-slices.tex) と [定理131.1](papers/sections/common-torus-class.tex) は三次元の極限で最後の長さの比に条件を課さず、同じ整係数の類を表すシンプレクティックな二次元トーラスが体積の大半の点を通ることを示す。Kähler 形式を面積形式で割った値は一様に一に近づき、偏極の制限の次数は第一の円周に由来する整数 $n$ と一致する。正則曲線の存在はここからまだ得られていない。

[曲率の拡大極限稿定理1.1](papers/sections/split-peak-setting.tex) は曲率有界で崩壊する拡大極限が二方向を分裂するとき、各固定半径の球で曲率が一様に零に近づくことを示す。[定理10.1](papers/sections/quantitative-two-splittings.tex) は、曲率で決めた半径 $r$ の大きい固定倍の球で二方向の分裂近似と曲率上界があれば、元の体積による曲率の二乗積分が少なくとも定数倍の $r^2$ 必要なことを示す。[定理13.1](papers/sections/flat-tube-at-a-level.tex) は曲率上界を一つの等位面の近くに限った場合の横方向の平行移動商を与え、[定理19.1](papers/sections/loss-on-a-level.tex) は各半径での分裂と曲率の積分に条件を課して、曲率を制御できる半径が消える場合の高曲率点の方向を決定する。

[同稿定理22.1](papers/sections/small-complex-cores.tex) は Picard 数一を使い、局所被覆の強擬凸領域でコンパクトな因子を除く条件を与える。[定理27.1](papers/sections/isolated-quotient-limit.tex) は非崩壊の Ricci 平坦な局所の正規被覆で、非自明な孤立平坦商の頂点の球への収束を除く。[定理28.1](papers/sections/local-cover-energy.tex) はこの被覆で曲率の二乗積分が小さいときの正則性を示す。[命題32.1](papers/sections/axis-energy-cost.tex) は余次元四の平坦な商への非崩壊の収束で、単位球での二乗積分に $32\pi^3/|\Gamma|$ の下界を得る。

[定理42.1](papers/sections/two-levels-and-four-mass.tex) と [定理44.1](papers/sections/two-directions-at-first-transition.tex) は三次元極限の集中点の近くで、二つの調和座標のほとんどの値について、初めて四次元球から離れる半径における二方向の分裂を与える。[定理47.1](papers/sections/transition-flat-torus.tex) はこの半径で非崩壊なら二次元トーラス、崩壊しても二方向が複素直線から離れれば円周との積を得る。

[定理48.1](papers/sections/flat-four-dimensional-holonomy.tex) は四次元の平坦な開集合のホロノミーが垂直な二平面上の非零の離散部分群を保つ特殊ユニタリ変換に延びることを示す。[定理55.1](papers/sections/flat-cone-angles-on-four-limits.tex) は $\mathbb R^2$ と平坦な二次元の錐の積が極限になるとき、円錐角の候補を八つに制限する。[定理56.1](papers/sections/four-dimensional-limits-with-two-lines.tex) は二方向が分裂する本質次元四の極限の横の面積比を決める。[系63.1](papers/sections/dimension-of-the-first-exit.tex) は定理44.1の半径での極限を本質次元五か六に絞る。[定理64.1](papers/sections/global-test-on-five-limits.tex) は五次元の点付き極限で密度の対数の Laplacian を下から抑え、[系72.1](papers/sections/parabolic-orthogonal-factor.tex) は二直線に直交する因子の体積増大に条件を課して密度一定性を得る。[定理73.1](papers/sections/a-circle-in-the-split-five-limit.tex) は横の二座標を使った積分でこの条件を検証し、[定理81.1](papers/sections/classification-at-the-first-radius.tex) は最初の変化での極限を四次元 Euclid 空間と円周または二次元トーラスの積に分類する。[定理86.1](papers/sections/a-lipschitz-torus-radius.tex) と [定理90.1](papers/sections/persistence-of-the-top-character.tex) は中心を動かしたときに変化の小さい半径と、短い閉路を検出する一次類を与える。[定理91.1](papers/sections/transport-on-a-harmonic-level.tex) は横の面積に条件を置いて一つの等位面の近傍で短い閉路を同時に検出する。[定理101.1](papers/sections/norms-of-the-transported-characters.tex) はその一次類の代表の微分を重み付きで評価する。[定理111.1](papers/sections/bounds-for-the-area-weight.tex) は第五の長さと半径の比、逆比と面積の重みの任意の有限次数の積分を抑え、[定理121.1](papers/sections/persistence-of-a-single-character.tex) は最後の長さが一定の冪だけ短い場合に等位面の近くで一つの指標を与える。

[定理122.1](papers/sections/regularity-with-vanishing-volume.tex) は三次元以上の Euclid 球への近似と体積比の $p$ 乗に比例する曲率の二乗積分の条件で、任意の $p>2$ について内部の正則性を示す。[定理129.1](papers/sections/wide-neighborhoods-of-levels.tex) と [定理130.1](papers/sections/tori-through-every-level-center.tex) は最後の二つの長さが近い場合、例外を除いた等位面の各中心で二次元トーラスの積近傍を与える。[定理132.1](papers/sections/moving-both-characters-of-a-torus.tex) と [定理142.1](papers/sections/derivatives-at-both-lengths.tex) はこの場合に二つの指標を動かし、局所基底での微分に対し二つの長さを用いた評価を与える。

[トーラスの変化稿定理1.1](papers/sections/torus-variation-setting.tex) は等位面のスカラー曲率を発散と誤差に分解し、元の二つの調和関数の Hessian を用いて積分評価を与える。[定理9.1](papers/sections/area-and-the-energy-of-the-lattice.tex) と [定理10.1](papers/sections/a-logarithmic-test-for-the-lattice.tex) は曲面上のトーラス束に不変計量を仮定して、底の距離球の面積と格子の変化を同時に評価する。[定理12.1](papers/sections/small-period-coordinates.tex) と [定理20.1](papers/sections/one-action-along-the-level.tex) は最後の二つの長さが近い場合に等位面の内側で一つのトーラス作用を構成し、[定理28.1](papers/sections/uniform-bounds-on-the-base.tex) は商曲面の距離球の面積比と格子の変化の二乗積分を上から抑える。[定理29.1](papers/sections/a-planar-region-in-the-quotient.tex) は周囲の固定した小球にある全ての点を含む内在球で、この二乗積分が零に近づくことを示す。[定理40.1](papers/sections/a-fixed-pair-of-integral-characters.tex) は小球の等位面で一つの整数基底を固定して、二つの指標の微分を第五、第六の長さで積分評価する。[定理51.1](papers/sections/three-coordinates-on-a-product-with-a-circle.tex) は三座標を固定した線に沿い第五の長さでの格子と枠を同定する。[定理61.1](papers/sections/a-character-in-the-frame-on-a-level.tex) は長さの比に条件を課さず、縦横の線の交点で指標の向きを決め、微分の枠での成分を等位面で二乗平均評価する。[定理71.1](papers/sections/a-single-character-all-around-the-circle.tex) は第一の円周を一周する角座標に対し重み付きの積分と端の整数のずれを評価する。[定理81.1](papers/sections/moving-one-of-the-horizontal-coordinates.tex) は一つの水平座標を動かしたときの三形式の積分と複素体積形式との対を求める。[命題96.1](papers/sections/parameters-shared-at-the-joints.tex) で全ての分点を選び、[定理100.1](papers/sections/closing-the-collection-of-integral-motions.tex) で整三次類を構成し、[第101節](papers/sections/the-two-fine-periods-give-a-contradiction.tex) で三次元の仮定から矛盾を得る。

## 原稿と検証資料

| 資料 | 内容 |
| --- | --- |
| [主稿](papers/cy3-boundedness.tex) | 正規化次数からの算術種数評価、低次数曲線の配置と多重構造。第9節は全次数の種数評価、第10節は整数の重みを付けた曲線の種数と交点の漸近評価。第11節は任意の重複度での小次数の種数、第12–13節は半安定束の制限。[第14節](papers/sections/normalized-schemes.tex) は標数零で曲線の特異点を同時に評価し、[第15節](papers/sections/frobenius-genus.tex) は任意の重複度で種数を評価する。[第16節](papers/sections/one-layer.tex) では曲面上で重複する成分の寄与を三次元内の厚みを変えて評価する。第17–18節は特異曲線の正規化への制限と半安定な捩れなし層の第三 Chern 指標。第19節では原始的な行列式をもつ拡大により、$b/d$ が半整数で $b=d/2$ または $b\ge64d$ なら $\gamma\le b^2/(2d)+b/2-d/24+(6d)^{2/5}$ を示し、捻りの一次コホモロジーも扱う。第20節は一点での重複度と複数の曲線上の点の同時分離。第21節は零次元部分スキームの分離の障害と最小の曲線次数。第22節は低い次数の一般切断の Picard 群と種数・第二 Chern 数の評価。付録で Xu の対称微分の構成を階数一で証明する。 |
| [普遍被覆と整三次形式](papers/cover-cubic.tex) | 被覆上の三重積から商の原始次数と基本群の位数を評価する。第二 Chern 数と位数の同時評価も示す。被覆上の半豊富性、II 型収縮の除外、三重積の変化、被覆が階数二のときの変形と双有理写像を扱う。第11–26節は被覆の因子収縮がある場合の有界性、第27–28節は小収縮の必要性と体積の有界な整類の利用。 |
| [曲面の Hodge 軌跡](papers/hodge-loci.tex) | Hodge 軌跡の局所次元を含む漸近公式、局所計数、一様横断性、次数一の高さ。第10–15節は曲線への制限、判別式の小さい類の一意な曲線表示、直交する最短類、固定した次数での一次式、二乗長の剰余、二倍を法とする最短類を扱う。第16節は二倍の偏極での曲線表示。 |
| [区間への崩壊と円筒](papers/interval-cylinders.tex) | 区間の内部での整周期の位相、余次元一のカレントの双対と辺のコサイクル、最初の短い長さで五次元と六次元の円筒の除外、固定点での拡大、三次元の因子と等長変換の商曲面の直線束、因子の熱流と二つの周期による四次元の円筒の除外、残る因子の密度と角度、二次元の因子の上の二つの長さの角座標、円筒の Lagrange 平面、格子の逆冪和と因子の特殊 Kähler 計量、Hessian の強収束と二つの長さの比の制限、符号つきの周期と原始次数の必要条件、交叉形式と区間上の密度、面積と周長の変化、質量に関する傾きと原始二形式の固有値、流れに沿う経路の平均、離れた高さの間の等式と傾き、平坦トーラスの二つの整数方向と凹性、余閉な原始二形式と関数の固有値の比較、完全二形式の混合成分と軸の複素直線、密度と面積の比例、密度の二乗の二階微分と Hessian の差、二種類の移動の平均と Dirichlet 固有値の比較、一次元の因子での四つの長さと垂直方向の括弧、三次元トーラス上の最後の円周の曲率と偏極次数。 |
| [円板の境界での拡大極限](papers/disk-tangents.tex) | 位相的閉円板の境界の収束、小さい閉曲線と有界な範囲での埋め方、極限の単連結性と境界弧の収束、直線のない接空間の位相、面積比を用いた境界弧の直径評価、面積に関する補正と二座標による平面への固有な埋め込み、場の幾何平均と最大点の各尺度での流束、四つの場合の境界流束の原始関数、初到達点の測度の分解、埋め込みの面積と二つの勾配の強収束、計量の二係数に対する二階の不等式、密度の内部正則性と一方向の凹性、境界の辺と退化点集合、内部の距離の対数ポテンシャルによる評価、密度の二階微分の行列。 |
| [二次元への崩壊と水平な微分](papers/surface-characters.tex) | 曲率の上界を仮定しない二次元の極限での格子の変化、二つの角の外積の移動、実部と虚部、水平な微分の対称性と跡、密度と面積の収束、二つの測度の Poisson 方程式、特異集合の次元の下界、等温座標での対数の劣調和性、閉曲面の除外と円板の境界での流束、内部の円錐角、格子がある場合の密度の優調和な冪、内部での密度の連続性と境界での平均減衰率、境界の距離の接空間の一意性と密度の三乗、質量の局所次元、境界座標の距離微分、垂線上の密度の極限と接線方向の微分の積分、質量と半径の $7/3$ 乗の比較と扇形での円錐点の除外、境界に向かう指標格子とポテンシャル、重みつきの流束の積分と境界の容量、扇形の開き角と点集合の次元、球平均による流束の評価、熱核のエントロピーと質量比、Kähler 計量による二つの発散の比較、境界の零集合の次元と接空間の極、閉球の直径と測度付き接空間の基点の変更、最短線の第二変分と内点の円錐点の個数、双対な展開の変位と原始関数の内部極値、片側の積分と大域的最小値、場の長さの逆数と最大値集合での流束。 |
| [トーラスの周期の変化](papers/torus-variation.tex) | 調和関数の外積と単位法線、等位面のスカラー曲率、トーラス束の不変計量、底の距離球の面積と固定した一次類の長さ、角座標の平滑化、等位面に沿うトーラス作用、線分の逆像と内在球の Euler 標数、等周不等式、全ての一次類の長さの比、三座標を固定した線での枠、指標の向きと微分の成分、円周一周の貼り合わせ、水平の一座標の移動、周期の主項の和、本質次元三の除外。 |
| [曲率の拡大極限](papers/split-peaks.tex) | 二方向の分裂と非崩壊、局所等長変換の固定点と変位、横方向の Killing 場の長さ、曲率の二乗積分と二次元内容、集中点からの距離、等位面に沿う平坦性と平行移動商、法線方向の高曲率点、被覆内の因子の交点数、強擬凸領域と接触リンク、局所被覆での曲率の二乗積分と正則性、整四次類からの体積下界と切断、最初に四次元球から離れる半径での分裂、四次元の平坦な領域でのホロノミーと円錐角、三つの余閉な形式と面積比、五次元の密度の対数と熱核、横の二座標での積分と最初の変化の分類、半径と Kähler 角、短い閉路の持続、等位面上での一次類の移動と微分の補正、熱核の対角値と第五の長さ、体積比の冪と曲率の正則性、等位面の各中心での積近傍、二つのトーラスを結ぶ円筒と二つの指標。 |
| [テンソルの近似と二次元極限](papers/tensor-limits.tex) | 曲率の $3/2$ 乗と $7/5$ 乗の平均が有界な崩壊。接続の熱流による二乗積分の回復、規格化した Hessian による法線成分の検出、水平射影の近似と密度一定性、垂直な微分と三次形式の消滅、接錐の熱流と角の分類、辺の反射と格子の保存、二つの曲率積分による長さの制約、係数付き経路と二次類の三重積、角の移動による整三次類、反射の固定軸の周りの符号と曲率の発散、球の普遍被覆の体積と短い閉路の階数、最短線上での集中と正則点の二次元内容、トーラスの指標が残る半径、四座標によるトーラスの族、共通の整係数の類と面積。 |
| [枠の展開](papers/frame-development.tex) | 曲率の $3/2$ 乗平均の消滅と Kähler 三次元での $7/5$ 乗平均、テンソルの熱流、枠での同時分布と運動群の商、平行テンソルの実現と二階微分までの近似、熱核の列の切断と対角の跡。区間への崩壊で最初に見えるトーラスの有限商、整三次類と長さの下界、回転が保つ短い格子と原始閉路の比較、二方向にわたる角の補正と固定点の必要性。有限群の正則表現と接続を変えた熱核の跡、固定点での体積比較、区間の両端での二形式、錐点を越える角の貼り合わせ、同時反転する勾配の比較、二つの管での周期と曲率の下界。 |
| [熱流と展開](papers/signed-development.tex) | 符号をもつ平行枠と平坦な商、曲率の集中、反射の半周期と三角形の排除、法線の二重被覆、二つの円周束の Euler 類と長方形の排除、閉区間への帰着。 |
| [鏡の反射と格子](papers/mirror-lattice.tex) | Ricci 平坦計量の熱核の交換子、無向直線の流束と反射の整数性、三次元の逆像と Euler 数、相対二次鎖の移動と内点の錐点の排除。 |
| [非崩壊 RCD 空間の双対性](papers/limit-duality.tex) | 実係数での余次元一の双対性と小球上のコチェインの評価。Whitney 形式、勾配の階数と重み付き切断。方向微分からの指数可積分性、三次元の複素直線、角座標の周期、円周束の Euler 数、第二の指標による交叉数、対数密度の変化、拡大極限の次元、曲面上の固定点、二つの指標の混合した冪、半空間での原始関数の境界値、交代形式の発散、最初の円周、回転した勾配の評価、固定点の近くの周期、一本の勾配と対数平均の変化、三次元での第一の円周の決定と第二 Chern 数、切り口での一次平均と Hessian の Lorentz ノルム、型ごとの射影と曲率の $4/3$ 乗積分、四次元での二つの周期と五次元の排除。 |
| [変形と短い整三次類](papers/short-classes.tex) | $n=h^{2,1}>0$ の全変形方向を含む代数族で、第一極小値 $\lambda\le\epsilon$ の点の Weil–Petersson 体積比を $(n+1)R(S)\epsilon^{1/18}$ で抑える。$R(S)$ は Hodge 計量の跡の平均。[第5節](papers/sections/ramification.tex) は境界の零点と階数一のモノドロミー、[第7節](papers/sections/collapse.tex) はトーラス崩壊の積領域を扱う。[第8節](papers/sections/angles.tex) は $b_3=4,6$ で一定体積以上かつ底が実二次元の積崩壊を変形により排除し、[第9節](papers/sections/quotient.tex) は二つの類と周期の面積の条件を境界に降ろす。[第10節](papers/sections/period-weights.tex) は周期の差で最大値原理を強め、全ての $b_3\ge4$ に同じ崩壊の排除を拡張する。[第11節](papers/sections/two-minima.tex) は $b_3=4$ での二つの極小値と積分比を扱う。第12–13節で一般の $g$ における積分の局所化と極小値の同時指定、第14–16節で局所的な冪零多様体の崩壊と整周期、第17節で四次元多様体上の円周束の崩壊と調和関数の流束、第18節で全ての短い長さでの周期の面積、第19節で実三次元の底のファイバー類の比較、第20節で正則点の小球の整類と Kähler 形式、第21節で滑らかな閉極限上の閉形式、第22–23節で正則点を拡大したときの平坦な極限と周期、第24–25節で閉路に沿う小球の比較と二つの尺度での周期、第26–27節でトーラスの体積の積と原始次数の必要条件、第28–38節で局所的な積領域と円周束、第39–54節で境界、商特異点と共通半径の球、第55–63節で周期格子と滑らかな閉極限、第64–69節で正則部分の閉路積分とモノドロミーを扱う。原始次数への応用は追加仮定付き。 |
| [変形空間の境界と Weil–Petersson 計量](papers/boundary-periods.tex) | 境界で射影変換の方向を除いた変形の計量の下界から、正規化写像の微分の消滅位数で積分比を抑える。短い整三次類稿の第5、12、18、86–87節を使う。 |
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

最初のコマンドが全16文書を、後の二つは指定した文書だけを組版する。PDF と SyncTeX は `build/` に出力する。VS Code ではリポジトリ直下を開き、LaTeX Workshop の既定レシピを使う。本文の文献表はソースに含めてある。

Python 3.10 以上と SymPy を使用し、最適化オプションを付けずに実行する。

```sh
python3 research/check.py
python3 research/check_cover.py
python3 research/check_li.py
```

順に主稿・Hodge 軌跡稿・短い整三次類稿・境界稿・極限双対性稿・鏡と格子稿・熱流と展開稿・枠の展開稿・テンソルの近似稿・曲率の拡大極限稿・トーラスの変化稿・曲面の指標稿・円板の接空間稿・区間の円筒稿の補助計算（全次数の種数評価の差分と残余、対称冪と外冪の Chern 指標、ジェットの積分、全成分の同時解消での不等式、Frobenius 引き戻し、重み付き交点数、種数評価の定数、旗の各段の次数を変えた基本変換、非分裂拡大の傾きの差、原始的な拡大と正整数の分割、点の分離の定数と局所の長さの分割、低い切断次数での係数、周期の重みの Hessian と小さい階数、階数二での微分評価と時間積分の係数、四・五次元の冪零 Lie 代数の二形式の外微分、流束の外積恒等式、部分空間上の跡と指数重みの定数、三つの勾配の複素 Gram 行列式、四次元の二形式の自乗、平行三形式の縮約と周期の正規化、各尺度での体積と交点数の係数、シンプレクティックな二平面に対する平均の補正、円周束の Euler 類の積と直径の指数、四次元・五次元での平行形式の積、角座標の貼り合わせの外微分と三次形式の位相、水平成分の補正と動径方向の密度の積分、独立な丸めでの自己交差数の期待値、二倍を法とする二乗長の差、Wronskian、Pell 解、双曲基底の復元、六角形の二つの平滑化での制限行列の階数、境界での次元と Euler 標数の等式、局所接空間の次元の関係と解析的な切り口の例、三角形の辺の相殺、余因子行列の微分、向きによる符号と二つの周期の積、三次元での符号と密度、全実三平面での角座標の縮約と対称性の階数、Lagrange 平面での外微分と発散、動径関数の二乗積分の差と積の指数、平面内の微分、交叉数の規格化、尺度と密度の指数、第五の長さでの係数、全域木での補正、移動の誤差、隣接する区間での確率、曲率による打ち切り、四次元の回転、平面での跡、冪零な括弧の平方、水平射影の微分、三次形式の曲率項、円板の錐角の組合せ、無向直線の作用素の跡、三角形の列挙、Euler 数の符号、被覆の指数、指標の変更と半回転の固有空間の列挙、第三の指標の補正と平均の係数、円周の持ち上げと捩れを消すための整数倍、相対二次鎖の被覆と接続の外積、符号作用とアフィン対合、二軌道の跡と体積比、二乗積分の増大率と半周期、例外球と射影の反復、切断と跡零の行列、有限被覆と反射の符号、例外の寄与の指数、同時反転の商の距離、トーラス上の原始形式と二乗平均、反射と捩れ、大きな球の切断の指数、五座標の切り口の係数、二つの角の変更と符号、共通の切り口の面積の係数、テンソルの方向の恒等式と回転の合成、有限群の固定点数と三次類の係数、閉路の移送と長さの指数、二つの横断方向での周期の行列式、正則表現と接続の変更、錐点での指数と両端での符号、切り口の積分と三角形での定数の和、両端の平行移動と三つの周期、第四の格子での面積と曲率の指数、規格化した組の微分、三次形式の作用と円板の候補、反射と指数二の例、球の体積と各段の冪、係数付き経路と流束、三座標の移動と周期の虚部、往復における指標の符号、円筒上のヤコビアン、密度による切断、周期と固定した切り口の尺度、第五の長さと次数の係数、横方向の成分と対数平均の等式、二つの指標と密度の指数、交代形式の発散と次数の指数、二方向の微分とノルムの補正、失われた跡と区間上の積分の係数、重み付き切断の指数と次数、Hessian の高さと確率の指数、Kähler 三次元での二つの射影と三乗の跡の補正、テンソルの勾配と階数の重み、二階微分の分布の指数、熱核の切断と随伴の係数、第四の長さまでの和の指数、二次元での四乗上界と辺での流束の指数、局所被覆の球と切断の指数、最短線の通過確率と体積の指数、同心球の和と重心細分の縮小率、最後の円周までの体積と面積の指数、四つの値を固定したときの確率と細長いトーラスの計量、特殊ユニタリ作用と Killing 場の長さの等式、等位面への射影と二次元内容の係数、境界の周囲の幅と次数の範囲、特殊ユニタリ枠での接続と曲率の係数、二平面の傾きと切断の指数、垂直な格子の回転の位数と円錐角、横方向の三つの二形式の二乗和、五次元での熱核と切断の係数、横の二座標の補間と五点の内積、三つの球の体積と双対基底、等位面での細分と整数行列、角座標の補正と複素体積形式との内積、五つの勾配と半径の比の指数、次元の増加と積近傍の幅の指数、円筒上の縮約と双対格子の長さ、原始二形式の星とスカラー曲率の係数、対数の切断、周期方向の平均と微分の指数、線分の表示と距離球の積分、共形変換と面積の比、三つの値を固定したときの小球平均の指数、歩幅の比較と周期行列、弧の重なりと一周の整数、一座標の移動の係数と局所補題の定数、三つの移動の向きと体積の指数、二つの角の外積と周期の虚部、六次元の Hessian の二成分と跡の係数、面積の評価と特異集合の次元の指数、垂直な二次形式と正則化の係数、等温座標の二つの Hessian と対数の打ち消し、内部の円錐角と格子から得る行列の曲率の式、方向ごとの不等式と円筒の平均の係数、半平面での座標と面積の正規化、二進の半径での指数、垂線上での重み付きの式と四乗根の指数、水平平均の六乗と割線の比較、格子の上三角行列と外積への作用、境界積分の重みと球の費用、座標の振幅の指数、扇形の開き角の閾値、対数平均と被覆の指数、熱核のエントロピーの平方完成、二つの発散と三次形式の成分の消去、試験の補正と零集合の被覆の指数、面積比による補正と球の直径の指数、最短線の第二変分と指数形式の平方完成、双対な変位の内積と両端での指数、片側の積分の重みと指数関数の剰余、逆数の積分と局所評価の指数、回転の運搬と二つの座標の指数、流束の局所評価と正則化した対数の係数、一方向の平方と四つの流束の指数、初到達点への制限と被覆の指数、二座標の面積と流束の係数、接続の非対角成分と二つの重み、密度の減衰と二階の式の変換、勾配の小さい冪と被覆の指数、対数核と二つの測度の係数、双対な Hessian の行列と畳み込みの指数、円筒上の二つの周期の尺度と位相の回転、三つの自己双対二形式の縮約と整数方向、三平面での符号と熱流の指数、垂直接続の回転と密度の冪、円筒の軸方向の補正と曲面の跡、帯での曲率と第五の長さの換算、角座標の水平微分と二つの面積の換算、格子の反転と判別式の係数、六次元の Hessian と格子上の誤差の換算、格子の境界と角の向き、偏極との交点数の換算、曲面の交叉形式と区間上の二つの跡、反可換成分の符号と質量に関する傾きの規格化、弱極限の跡と交叉積、離れた高さの間の規格化、二つの凹関数と行列式、余閉な原始形式の直交分解、円周の増分と四形式の符号、面積と密度の比例後の微分と端の冪、移動の平均と切断、帯の四元数の行列と旗、三次元トーラスの曲率の外積と長さの換算を含む）、整三次形式7例の恒等式・降下の等号例・三重積の展開・被覆次数の定数と正規化、Li I・II の多項式計算と有限列挙を検算する。幾何学的証明の形式検証は含まない。

### Li 検証資料の対象版

頁と行番号を照合するための配布ソースの SHA-256 を示す。別版では定理番号と仮定も照合する。

- I の `reducible_cup_cubics_secant_1226.tex` は `c2682ae4b55c600aea5ec07a318a86aae1eedc7591ee03c6595daaa6d9b5b24b`。
- II の `cy3_cubic_descent_simply_connected.tex` は `640c6a5d1cde1a908aa65c78b7b2086c8ba4421141411f9f587ff284e877c9c9`。
