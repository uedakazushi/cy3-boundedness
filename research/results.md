# 主問題への帰着と証明の所在

[研究方針](PLAN.md) ｜ [原稿一覧と再現手順](../README.md) ｜ [証明の点検と障害](rank-one.md)

複素数体上の滑らかな連結射影三次元多様体で $K_X\simeq\mathcal O_X$、$H^1(\mathcal O_X)=H^2(\mathcal O_X)=0$ を仮定する。主問題は **Picard 数が一のとき、$b_3$ の上界から原始豊富類 $H$ の次数 $H^3$ の上界を導けるか**。一般の場合は未解決である。単連結性を必要とする主張には個別に明記する。

$d=H^3$、$c=Hc_2(X)$、$D$ は $H/d^{1/3}$ の Ricci 平坦計量の直径とする。崩壊を調べるときは計量をさらに直径一にし、体積を全質量一にしている。変形点の選択と外部入力を含めた各命題の仮定はリンク先に記す。一般の含意の証明は得られていない。

- [区間への崩壊と円筒](#区間への崩壊と円筒)
- [曲率の上界を課さない二次元の極限](#曲率の上界を課さない二次元の極限)
- [本質次元三の除外と等位面上の周期](#本質次元三の除外と等位面上の周期)
- [曲率の拡大極限と整一次類](#曲率の拡大極限と整一次類)
- [商の近似と曲率の集中](#商の近似と曲率の集中)
- [三次元を仮定した中間結果](#三次元を仮定した中間結果)
- [二次元極限の密度とテンソルの近似](#二次元極限の密度とテンソルの近似)
- [枠の上での熱流](#枠の上での熱流)
- [辺の反射と長方形](#辺の反射と長方形)
- [鏡と内点の錐角](#鏡と内点の錐角)
- [本質次元二と曲率](#本質次元二と曲率)
- [本質次元三と曲率](#本質次元三と曲率)
- [測度付き極限と双対性](#測度付き極限と双対性)
- [普遍被覆と収縮](#普遍被覆と収縮)
- [位相曲面と直線束](#位相曲面と直線束)
- [変形空間の境界](#変形空間の境界)
- [閉区間と一形式](#閉区間と一形式)
- [正則部分と軌道体](#正則部分と軌道体)
- [トーラスの長さと周期](#トーラスの長さと周期)
- [変形点と整三次類](#変形点と整三次類)
- [小さい倍数と第二 Chern 数](#小さい倍数と第二-chern-数)
- [曲面上の類と曲線の種数](#曲面上の類と曲線の種数)
- [Chern 指標と Hodge 軌跡](#chern-指標と-hodge-軌跡)
- [補助結果と文献への入口](#補助結果と文献への入口)

## 区間への崩壊と円筒

**二次元トーラスの後の長さと交点数。** [区間の円筒稿定理1.29](../papers/sections/interval-cylinders-setting.tex) で同稿の区間極限と変形点の仮定を置く。$u_i/r_i\to0$ で $u_i\asymp s_i$、$t_i/u_i\to0$、$t_i\asymp v_i$ なら $c r_i/(d_i u_i)\le t_i\le C u_i^2/r_i$ となり、$d_i r_i\ge c(r_i/u_i)^3\to\infty$ が必要である。 [命題280.1](../papers/sections/a-polarization-class-on-a-tube-around-one-circle.tex) では第一のトーラスの円周に沿って第二の指標を運び、[命題283.1](../papers/sections/a-nontrivial-curvature-at-a-second-visible-angle.tex) では二つの角の上で曲率の非消滅を示す。長さの両側の評価には対数条件を置かない。Xu の第二 Chern 数の上界と曲率に関する中心の選択の下で、[命題287.1](../papers/sections/the-linear-density-cube-for-two-successive-two-tori.tex) は $u_i^4/(r_i t_i^2)\to0$ なら密度の三乗が一次関数であることを示す。一方、$v_i/t_i\to0$ なら [命題281.1](../papers/sections/the-two-degree-tests-after-a-first-two-torus.tex) は $d_i u_i v_i^2/(r_i t_i)$ の正の下界を逃れうる二つの角の方向を制限する。

**帯の上の Hessian の集中と曲率の整数の保存。** [区間の円筒稿定理1.27、1.28](../papers/sections/interval-cylinders-setting.tex) は同稿の区間極限と変形点の仮定に $u_i/r_i\to0$ を加える。[命題261.1](../papers/sections/the-distribution-of-the-transverse-gradient-in-the-bochner-measure.tex) で横方向の調和座標の Hessian の二乗の集中について、勾配の長さの二乗を極限の値で割った変数 $s$ の分布は $[0,1]$ 上の $2s\,ds$ である。[命題262.1](../papers/sections/strong-convergence-of-the-strip-hessian-below-exponent-two.tex) で二乗未満の強収束を得る。$u_i\asymp t_i$ かつ $r_i v_i/u_i^2$ が正の有限値に収束すれば [系265.1](../papers/sections/locally-finitely-many-slopes-of-the-cubed-density.tex) で密度の三乗は区分一次で傾きは共通の正定数の非零整数倍となる。$u_i\asymp t_i$ の下でさらに次を得る。この場合、Xu の第二 Chern 数の上界を使って曲率測度の条件も中心に課すと、$u_i^3/(r_i v_i)\to0$ なら密度の三乗は一次関数であり、一次性が失敗すれば $d_i r_i^3\ge c(r_i/u_i)^6\to\infty$ が必要となる。 [命題271.1](../papers/sections/constancy-of-the-integer-through-an-interpolation.tex) で二つの角のトーラス上で曲率の整数を比較し、[命題273.1](../papers/sections/an-affine-cube-from-the-curvature-integral.tex) で異なる二点の傾きを比較する。

**三つの長さが同程度のときの偏極と曲率。** [区間の円筒稿定理1.26](../papers/sections/interval-cylinders-setting.tex) は同稿の区間極限と変形点の仮定の下で次を示す。$u_i/r_i\to0$ で $u_i\asymp t_i$ なら $c\sqrt{r_i/d_i}\le v_i\le C u_i^2/r_i$ であり、$d_i r_i\ge c(r_i/u_i)^4\to\infty$ が必要である。 [命題249.1](../papers/sections/a-four-class-over-the-three-torus.tex) は実二座標と二つの指標から作る四次類を偏極と交叉させて下界を得る。[命題256.1](../papers/sections/a-constant-representative-for-the-curvature-of-the-last-circle.tex) では実二座標の値を選んだ管上で最後の角の差を平均し、三次元トーラス上の定数係数の整周期の曲率を作る。$r_i v_i/u_i^2$ が零から離れるとき、[命題257.2](../papers/sections/a-nonzero-integer-on-the-three-torus.tex) で離れた帯との交叉によりこの曲率は零でなく、[命題258.1](../papers/sections/the-kernel-of-the-curvature-on-the-three-torus.tex) で核が $Je$ 方向となる。ここから $v_i$ の上界と $Je$ 方向の周期を得る。曲率積分の上界や対数条件は仮定しない。

**一次元の因子の密度と角座標。** [区間の円筒稿定理1.25](../papers/sections/interval-cylinders-setting.tex) は $u_i/r_i\to0$ で $v_i/s_i\to0$ を示す。[命題239.1](../papers/sections/the-three-vertical-eigenvalues-on-a-strip.tex) では四つの長さの旗を使って一次元の因子の密度 $\rho(y)$ の三乗の凹性を得る。[命題241.1](../papers/sections/a-fixed-central-direction-on-the-one-dimensional-factor.tex) により非零の括弧の像は帯全体で固定した直線に入り、[命題244.1](../papers/sections/the-signed-square-in-a-fixed-quaternionic-direction.tex) は二つの方向の二乗強収束を与える。[命題245.1](../papers/sections/the-phases-at-two-lengths-on-the-flat-strip.tex) は位相を最初の二つの角に共通に選ぶ。[系247.1](../papers/sections/the-second-circle-is-the-complex-axis.tex) は因子が円周なら $s_i/u_i\to0$、$t_i/s_i\to0$ で、第四の円周が軸の $J$ 倍の方向にあることを示す。

**対数条件によらない固有値の比較。** [区間の円筒稿定理1.24](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$ と同稿定理1.7の外部入力または $(s_i/r_i)\log(s_i/t_i)=O(1)$ の下で、余閉な原始実 $(1,1)$ 形式と関数の最小正固有値の比の上極限を一より絶対定数だけ小さく抑える。[命題226.1](../papers/sections/two-averages-of-the-motion-in-the-long-direction.tex) は実三座標の移動と角の微分を含む移動の平均により、二形式と三形式をそれぞれの外微分と同時に二乗近似する。[命題231.1](../papers/sections/a-vertical-component-and-its-weak-derivative.tex) の弱微分と [命題233.1](../papers/sections/a-strong-realization-of-the-dirichlet-test-space.tex) の原始形式を用い、[命題235.1](../papers/sections/testing-the-case-of-equality-with-a-cutoff.tex) と [命題236.1](../papers/sections/an-alternative-proof-of-strict-spectral-separation.tex) で等号に近づくことを除く。[第237節](../papers/sections/the-minimax-inequality-without-the-logarithmic-condition.tex) では区間の Dirichlet 問題による上界を全ての番号で与える。$v_i\asymp t_i$ のときにはさらに一つ先の番号まで同じ上界となる。

**面積の比例と密度の二乗。** [区間の円筒稿定理1.23](../papers/sections/interval-cylinders-setting.tex) は定理1.22と同じ仮定である。[命題219.1](../papers/sections/the-ratio-of-density-to-area-is-constant.tex) は実三座標の周期の保存から $\mathcal A=a_{\mathrm K}\varrho$ を示す。[命題220.1](../papers/sections/two-improved-powers-of-the-interval-density.tex) により、質量について $(\varrho L)^{3/2}$、長さについて $v_i\asymp t_i$ なら $\varrho^2$、$v_i/t_i\to0$ なら $\varrho^{5/7}$ が凹となる。さらに対数条件の下、前者では [命題221.1](../papers/sections/the-defect-of-the-square-of-the-density.tex) と [系222.1](../papers/sections/an-affine-density-square-and-a-strong-hessian-limit.tex) により $\varrho^2$ は一次関数で、直径単位の Hessian が二乗強収束する。後者では [命題223.1](../papers/sections/the-proportional-area-and-the-separated-fifth-circle.tex) により $J_0$ は $\varrho/(LL_2^2)$ に比例し、正で定数でなければ $L^2L_2^2$ は $J_0$ について凹である。[系224.1](../papers/sections/bounds-at-a-zero-of-the-projective-denominator.tex) は端で $J_0$ が消える場合に $\varrho$ の消滅と冪の評価を与える。

**次数の規格化の上界を使わない密度の制限。** [区間の円筒稿定理1.22](../papers/sections/interval-cylinders-setting.tex) では $u_i\asymp r_i$ とし、同稿定理1.7の外部入力または $(s_i/r_i)\log(s_i/t_i)=O(1)$ を仮定する。[補題204.1](../papers/sections/an-increment-of-zero-mean-on-the-fourth-circle.tex) で円周に沿う変位を選び、[命題208.1](../papers/sections/exactness-of-the-mixed-component-on-the-cylinder.tex) で完全二形式の混合成分から曲面上に局所系係数の完全一形式を得る。$v_i\asymp t_i$ なら [命題212.1](../papers/sections/the-circle-length-without-an-upper-degree-bound.tex) で $L$ は $\varrho$ に比例し、長さについて $-D_t^2\varrho\ge\varrho|(\log\mathcal A)'|^2\,dt$ となる。[命題216.1](../papers/sections/a-coclosed-approximation-to-the-complex-axis.tex) と [系217.1](../papers/sections/a-small-eigenvalue-with-a-prescribed-direction.tex) は軸の複素直線の面積形式の原始成分を小さい固有値の余閉な原始実二形式で近似する。$v_i/t_i\to0$ なら [命題213.1](../papers/sections/the-unobserved-line-when-the-last-lengths-split.tex) で質量について $(\varrho/L)^2$、長さについて $\varrho^{1/3}$ が凹である。対数の条件があれば、[系214.1](../papers/sections/a-constant-that-no-longer-needs-integral-periods.tex) により前者の場合の $\mathcal A\varrho'$ または後者の場合の $N$ は一定となる。

**余閉な原始二形式と関数との固有値の差。** [区間の円筒稿定理1.21](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$、$(s_i/r_i)\log(s_i/t_i)=O(1)$ を仮定する。直径一で余閉な原始実 $(1,1)$ 形式の最小固有値を $\nu_{1,i}$、関数の最小正固有値を $\lambda_{0,i}$ とすると、絶対定数 $\epsilon>0$ について $\limsup_i\nu_{1,i}/\lambda_{0,i}\le1-\epsilon$ である。[命題193.1](../papers/sections/the-horizontal-volume-as-a-limit-of-closed-forms.tex) で任意の高さの重みを掛けた水平体積を閉形式で近似し、[補題194.1](../papers/sections/an-orthogonal-decomposition-of-exact-three-forms.tex) で調和射影を引いた差を分解する。[命題198.1](../papers/sections/the-value-on-the-last-two-directions-of-a-primitive.tex) と [補題199.1](../papers/sections/two-components-and-a-boundary-value-at-zero-mass.tex) の二つの成分の式から [命題201.1](../papers/sections/the-minimax-comparison-for-coclosed-primitive-forms.tex) で全ての固有値の上界を得る。$v_i\asymp t_i$ で $T$ が一定、または $v_i/t_i\to0$ で定理1.19の $b=0$ なら $\nu_{1,i}\to0$。それ以外では [命題202.2](../papers/sections/strict-comparison-with-the-first-eigenvalue-of-functions.tex) で角のずれから生じる混合項を用いる。スペクトルに対する必要条件である。

**第五の格子が階数一のときの二つの平方。** [区間の円筒稿定理1.19、1.20](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$、$v_i/t_i\to0$、$(s_i/r_i)\log(s_i/t_i)=O(1)$ の場合を扱う。$T=\varrho L$、$S=\mathcal A^2 L/\varrho$ とし、質量を変数として $P'=1/\sqrt{S T}$ とおく。[命題180.1](../papers/sections/a-constant-on-the-diameter-after-an-averaging-in-time.tex) で角のずれから射影直線に値をとる定数を定め、[命題182.1](../papers/sections/the-exclusion-of-an-interior-pole.tex) で分母 $J_0=a+bP$ の零を内部から除く。[命題184.1](../papers/sections/the-two-squares-in-the-defect-of-concavity.tex) と [命題185.1](../papers/sections/a-second-concavity-when-the-calibration-vanishes.tex) により $T^{3/2}|J_0|^{-6/5}$ と $T|J_0|^{-8/9}$ は凹である。さらに $r_i s_i/t_i$ と $d_i r_i v_i^2/(s_i t_i)$ がともに有界なら、[命題186.1](../papers/sections/an-integral-direction-on-the-translation-torus.tex) で得る行列式と [命題189.1](../papers/sections/the-extra-square-in-the-commuting-part.tex) の平方の項を用いて $(\varrho/L)^2$ が凹となり、長さを変数として $\varrho^{1/3}$ が凹となる。

**離れた高さの比較と質量による微分。** [区間の円筒稿定理1.18](../papers/sections/interval-cylinders-setting.tex) では $u_i\asymp r_i$、$v_i\asymp t_i$、$(s_i/r_i)\log(s_i/t_i)=O(1)$ を仮定する。質量を変数として $T=\varrho L$、$S=\mathcal A^2 L/\varrho$ とおくと $\sqrt S\,T'=k_0$ は区間全体で一定となる。[補題166.1](../papers/sections/all-times-in-units-of-the-fourth-length.tex) で長い流れの全時刻で小球を比較し、[補題168.1](../papers/sections/the-sign-detected-by-the-axis-form.tex) で符号を決め、[命題169.1](../papers/sections/the-real-period-over-a-long-band.tex) で周期を計算する。[系171.2](../papers/sections/widening-the-support-in-the-three-real-directions.tex) の原始形式と合わせ、[命題172.1](../papers/sections/an-equation-for-two-different-heights.tex) の等式を得る。$T$ は内部で $C^{1,1}$ 級で凹、$T^{3/2}$ は凸である。$r_i s_i/t_i$ が有界なら $k_0\ne0$ であり最大点は一方の端である。$d_i r_i v_i^2/(s_i t_i)$ が有界なら [系174.1](../papers/sections/one-maximum-at-an-end-and-no-jumps-of-the-slope.tex) から長さに関する $\mathcal A\varrho'$ が一定となる。両端での反射や消滅は未解決である。

**二次元の第五の格子と左右の傾き。** [区間の円筒稿定理1.17](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$、$v_i\asymp t_i$、$(s_i/r_i)\log(s_i/t_i)=O(1)$、$r_i s_i/t_i=O(1)$ の下で、質量を変数として $T=\varrho L$、$S=\mathcal A^2 L/\varrho$ とおくと、ある一定の $C_*>0$ で $C_*S(T'_\pm)^2$ が全ての内点で正整数になることを示す。[補題144.1](../papers/sections/the-trace-on-a-shrinking-band-of-the-interval.tex) の単調性により縮む帯での跡を回復し、[命題152.1](../papers/sections/the-expected-integral-along-a-flow.tex) で管の積分を流れの始点と分点の変位について平均する。[命題153.1](../papers/sections/a-common-real-multiple-for-all-graphs.tex) で独立なグラフを比較し、[命題156.1](../papers/sections/recovery-of-a-class-with-local-coefficients.tex) で局所系に値をとる類を決める。[補題157.1](../papers/sections/pairing-a-square-integrable-form-with-a-real-period.tex) の交叉積から [命題158.1](../papers/sections/the-integer-shift-at-a-continuity-level.tex) の角のずれの式が従う。[第160節](../papers/sections/monotonicity-between-the-two-ends-and-the-maximum.tex) では $T$ の最大点に向かって $S$ は非減少、$S/T$ は非増加となり、面積は両端で有限の極限をもつ。この段階で局所有限となる傾きの跳びは、定理1.18で除かれる。

**質量による傾きと二形式の固有値。** [区間の円筒稿定理1.15、1.16](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$ の場合を扱う。$(s_i/r_i)\log(s_i/t_i)=O(1)$ かつ $r_i s_i/t_i=O(1)$ なら、質量を変数とする $T=\varrho L$ の微分はほとんど至る所で零にならない。[補題136.1](../papers/sections/the-excess-of-the-antilinear-hessian.tex) で反可換成分の余りを計算し、[命題138.1](../papers/sections/the-ratio-of-an-integer-to-the-first-cost.tex) でその消滅時に角座標のずれを求める。[命題140.1](../papers/sections/one-more-integer-when-the-mass-function-is-affine.tex) により、$T$ が一次関数の区間で実周期に整数性が出る。[命題141.1](../papers/sections/the-boundary-values-of-the-two-concave-functions.tex) は端での評価を与える。[命題143.1](../papers/sections/local-affinity-and-the-small-eigenvalue.tex) からは、対数の条件なしで、周長と密度が一つの開区間で比例すれば、直径一での原始実 $(1,1)$ 形式の最小固有値が零に収束する。固有値の一様な正の下界は未証明。

**区間内部の密度、面積と円周の長さ。** [区間の円筒稿定理1.13、1.14](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$ のとき、密度 $\varrho$ と第四の円周の周長 $L$ から、質量を変数とする凹関数 $(\varrho/L)^{3/2}$ と $\varrho L$ を得る。[命題125.1](../papers/sections/continuity-of-the-area-and-the-circle-length.tex) で曲面の面積 $\mathcal A$ と周長を熱核で同定する。[命題129.1](../papers/sections/the-limit-of-the-second-derivative-along-the-circle.tex) は円周方向の二階微分の弱極限を与え、[命題131.1](../papers/sections/the-two-bochner-measures-in-one-dimension.tex) は Hessian の二成分の二乗を計算する。二つの凹性の証明は [命題132.1](../papers/sections/two-concave-functions-in-the-mass-coordinate.tex) にある。$v_i\asymp t_i$ かつ $d_i r_i v_i^2/(s_i t_i)=O(1)$ なら、[命題117.1](../papers/sections/the-determinant-pairing-on-the-punctured-surface.tex) と [命題121.1](../papers/sections/an-integral-square-for-the-mass-per-circle.tex) の交叉形式と整数性で周長が密度に比例する。従って [第133節](../papers/sections/concavity-of-the-density-in-the-quantized-case.tex) で長さに関して $-\varrho''\ge\varrho|(\log\mathcal A)'|^2$、調和座標の近似では $dd^cf_i\to0$ を局所二乗で得る。Xingying Li の式(20.6)と De Philippis–Gigli の定理1.2を使う。区間全体での共役関数の存在は示していない。

**第五の指標の二つの実周期と原始次数の下界。** [区間の円筒稿定理1.11、1.12](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$ の場合に、次数の発散や曲率積分の上界を仮定せず $d_i r_i\ge c(s_i/t_i)(t_i/v_i)^2\to\infty$ を示す。対数の条件 $(s_i/r_i)\log(s_i/t_i)=O(1)$ の下では、[補題98.1](../papers/sections/an-estimate-for-two-dimensional-grids-with-free-ends.tex) の格子上の二乗和の評価と [命題101.1](../papers/sections/a-vanishing-intersection-for-the-first-circle.tex) で円筒の接平面が Lagrange 平面になる。[補題102.1](../papers/sections/the-real-kernel-of-the-circulation.tex) と [系103.1](../papers/sections/the-limit-of-the-direction-of-the-integer-map.tex) でずれの比を決め、[命題106.1](../papers/sections/computing-the-polarization-on-the-second-sweep.tex) はもう一つの周期を交点数で検出する。$d_i r_i^2(v_i/t_i)^2$ が有界なら、複素周期群は長方形の格子の有限指数部分群となる。対数の条件を外した下界には、[補題109.1](../papers/sections/a-random-path-of-four-real-values.tex) の四つの値の移動と [命題112.1](../papers/sections/a-fourth-integral-class-without-a-logarithmic-condition.tex) の整四次類を用いる。[命題113.1](../papers/sections/a-bound-from-the-primitive-polarization-on-a-thin-tube.tex) が交点数の計算である。次数が発散する列の排除は未解決である。

**円筒の二つの長さの比。** [区間の円筒稿定理1.9、1.10](../papers/sections/interval-cylinders-setting.tex) は閉区間の場合、$u_i\asymp r_i$ のとき、次数の発散や曲率積分の上界を使わず、$(s_i/r_i)\log(s_i/t_i)=O(1)$ から $t_i=O(r_i s_i)$ を導く。[命題80.1](../papers/sections/the-full-hessian-in-the-six-dimensional-frame.tex) の六次元の Hessian の強収束から [命題86.1](../papers/sections/moving-three-values-at-the-logarithmic-threshold.tex) で必要な一様可積分性を得る。Lagrange 平面の場合は [系83.1](../papers/sections/a-local-potential-for-the-lagrangian-cylinder.tex) が局所ポテンシャルによる二乗近似を与える。[補題84.1](../papers/sections/a-two-form-from-the-long-harmonic-coordinate.tex) は長い区間に沿う調和関数から二形式を作る。[補題90.2](../papers/sections/a-nearly-closed-average-in-space-and-time.tex) と [命題95.1](../papers/sections/a-bound-for-all-partial-integer-shifts.tex) で外微分の誤差を抑え、[補題96.1](../papers/sections/an-integer-recovered-from-a-small-real-bound.tex) で角座標の整数のずれの総和を決める。$t_i=O(r_i s_i)$ の場合の除外と対数の条件の解消は残る。

**第五の長さの格子と二次元の因子の計量。** [区間の円筒稿定理1.8](../papers/sections/interval-cylinders-setting.tex) は閉区間の場合、$u_i\asymp r_i$ のとき、次数の発散を仮定せずに曲面の計量を制限する。[補題67.1](../papers/sections/inversion-of-a-transported-covector.tex) と [命題68.1](../papers/sections/holomorphic-tensors-on-the-compact-cross-section.tex) は可測な格子の逆冪和から正則テンソルを作る。$v_i/t_i\to0$ なら [系71.1](../papers/sections/the-four-cone-points-of-the-signed-field.tex) は平坦トーラスかその反転商を与える。$v_i\asymp t_i$ なら [命題72.1](../papers/sections/two-eisenstein-series-in-the-tangent-bundle.tex) の判別式は正則接束の十二乗の切断であり、零点の外で [命題73.1](../papers/sections/periods-of-the-smooth-cubic-on-the-regular-set.tex) の整周期による特殊 Kähler 計量を得る。[命題76.1](../papers/sections/the-possible-angles-on-the-compact-cross-section.tex) は零点の位数と角度、滑らかな領域での曲率積分の関係を示す。Sun–Zhang [2108.12991v2](https://arxiv.org/abs/2108.12991v2) 定理5.2の K3 曲面の列とは初期の仮定が異なる。近似空間上の整数のずれや大域的なファイブレーションの存在は未解決である。

**閉区間の内部で三次元の円筒が現れる場合の Lagrange 平面。** [区間の円筒稿定理1.7](../papers/sections/interval-cylinders-setting.tex) は定理1.6と同じ仮定の下、二次元の因子の接平面における Kähler 形式の係数が零であることを示す。[命題57.1](../papers/sections/the-signed-coefficient-on-a-two-coordinate-level.tex) は二つの座標を固定した等位面の符号つき係数を使い、[命題58.1](../papers/sections/recovering-the-orbit-area-on-lines.tex) は三つの座標を固定した線で軌道の面積を回復する。[補題61.1](../papers/sections/a-linear-term-for-one-visible-period.tex) と [補題62.1](../papers/sections/the-same-term-from-the-small-flat-fiber.tex) で同じ水平一次式を取り出し、[命題63.1](../papers/sections/subtracting-one-linear-function-on-the-level.tex) でそれを引いた後、[命題64.1](../papers/sections/two-real-motions-with-a-tilted-plane.tex) で第五の指標と第一の円周に対する実周期を別々に評価する。係数零の場合には二次元の局所類と偏極との交叉数の非消滅は得られていない。トーラスの変化稿と曲率の拡大極限稿における等位面の構成に依存する。

**二次元の因子には複素直線からの傾きが必要。** [区間の円筒稿定理1.6](../papers/sections/interval-cylinders-setting.tex) は、$d_i\to\infty$ と $u_i\asymp r_i$ を仮定し、曲率の拡大極限稿とトーラスの変化稿での等位面の構成に用いた外部結果の下、第一極小値が $o(D_i^{-3/5})$ で第二極小値は正の下界をもつことを示す。[命題47.1](../papers/sections/the-fifth-length-over-a-first-cylinder.tex) が第五の長さに対する格子を与え、[命題48.1](../papers/sections/the-obstruction-from-a-second-angular-lattice.tex) で一つの実周期が非零になる。[補題50.1](../papers/sections/local-curvature-at-the-fourth-length-of-an-interval.tex) で Xu の第二 Chern 数の評価を用いて局所の曲率の二乗積分を抑え、[補題52.1](../papers/sections/the-normalizations-for-two-families-of-levels.tex) で等位面の構成の仮定を確認する。[命題53.1](../papers/sections/putting-the-second-angles-along-a-finite-graph.tex) と [補題54.1](../papers/sections/the-integer-correction-in-strip-units.tex) は、接平面が複素直線ならこの周期を短い整三次類で実現できることから矛盾を得る。

**区間の内部で曲面の次に現れる円周の方向。** [区間の円筒稿定理1.5](../papers/sections/interval-cylinders-setting.tex) は $u_i\asymp r_i$ の場合に $t_i/s_i\to0$ を示し、次の長さに現れる円周を軸の $J$ 倍の方向に決める。[命題36.1](../papers/sections/the-conformal-logarithm-and-the-normal-hessian.tex) は等温座標での対数の Laplacian によって垂直接続の成分を二乗積分で抑え、[補題37.1](../papers/sections/heat-frames-on-the-strip-without-a-complex-plane.tex) は容量零の集合の外で熱流の勾配の枠を与える。[補題40.2](../papers/sections/a-phase-for-angular-and-surface-periods.tex) は軸成分を含む周期の式を与える。[命題42.1](../papers/sections/the-harmonic-projection-for-moving-angles.tex) では Xingying Li の角座標の移動について調和三形式の局所的な質量を使い、調和射影を $O(\sqrt{V_i}/(r_i s_i))$ に抑える。[命題43.1](../papers/sections/a-real-differential-for-the-angular-characters.tex) で軸の項を除いた実原始関数を作り、[命題44.1](../papers/sections/a-character-defined-up-to-simultaneous-sign.tex) と [命題45.1](../papers/sections/the-trace-for-a-real-plane-of-characters.tex) で発散の式により格子の方向を決める。

**区間の内部の円筒に残る計量と角度。** [区間の円筒稿定理1.4](../papers/sections/interval-cylinders-setting.tex) は本質次元一または二のコンパクト因子では直線方向の $J$ 倍が円筒に垂直となることを示す。[補題29.1](../papers/sections/a-linear-rotation-without-a-hodge-minimum.tex) は直交四空間での一点ごとの回転により、垂直成分を残した Bochner 不等式に必要な評価を与える。[命題31.1](../papers/sections/the-speed-near-an-end-orbit.tex) で固定点の近くの軌道の速度を調べ、[命題32.1](../papers/sections/the-constant-angle-and-the-intrinsic-surface.tex) で二次元の因子を面積の定数倍をもつ位相的球面または平坦なトーラスに限る。[命題33.1](../papers/sections/angle-and-minimum-of-the-third-integral-lattice.tex) では変形点の条件と Betti 数の上界を使い、接平面が複素直線でないときの第一極小値と第二極小値を分ける。[命題34.1](../papers/sections/the-density-on-a-one-dimensional-cross-section.tex) は一次元の因子の密度の三乗根の凹性を示す。

**区間の内部で残る因子は一次元または二次元。** [区間の円筒稿定理1.3](../papers/sections/interval-cylinders-setting.tex) で、区間極限について曲率の積分上界なしで $s_i/r_i\to0$ を示す。[補題20.1](../papers/sections/a-hessian-measure-on-the-cross-section.tex) は三次元の因子上で熱流の Hessian の二乗の測度を円筒から移す。[命題21.1](../papers/sections/the-rank-test-with-functions-on-the-cross-section.tex) は勾配の階数に対する二つの試験を与え、[命題22.1](../papers/sections/two-poles-and-the-product-of-a-tangent-with-a-line.tex) は二本の直線と円筒の軸に短い整三次類稿定理39.1を使い、密度を掛けた切断を作る。[補題23.1](../papers/sections/integral-relations-on-a-strip-of-the-cylinder.tex) は因子上の球を動かして得る二形式を直線座標の微分と掛けて整三次類を作る。[命題24.1](../papers/sections/the-signed-differential-of-the-first-two-form.tex) と [補題25.1](../papers/sections/the-second-two-form-and-its-weighted-dual.tex) で二つの成分を扱い、[命題26.1](../papers/sections/a-positive-integral-in-three-horizontal-dimensions.tex) は全ての周期が実一直線にあると仮定して矛盾を得る。

**三次元の因子と流れの固定点。** [区間の円筒稿定理1.2](../papers/sections/interval-cylinders-setting.tex) は Picard 数一の下で、円筒のコンパクト因子が三次元ならば直線方向の $J$ 倍の水平射影が消えることを示す。$b_3$ の上界は使わない。[補題11.1](../papers/sections/top-degree-tests-on-the-compact-factor.tex) は最高次の閉カレントに密度を掛けて向きを決める。[命題14.1](../papers/sections/excluding-a-fixed-point-by-rescaling-a-bounded-flow.tex) は小球の質量が半径の本質次元乗に一様に比較できる場合に、速さに正の下界がある測度を保つ等長変換の流れの固定点を排除する。[命題16.1](../papers/sections/a-circle-preserving-a-nonzero-test-in-the-quotient.tex) は局所的な角座標を用いて有限の安定化群をもつ円周を選び、[第17節](../papers/sections/the-surface-quotient-and-a-line-bundle.tex) と [補題18.1](../papers/sections/a-nonzero-period-on-the-surface-quotient.tex) で商の本質次元と位相から直線束の矛盾を得る。

**区間の内部での最初の短い長さ。** [区間の円筒稿定理1.1](../papers/sections/interval-cylinders-setting.tex) で閉区間への崩壊の最初の拡大について、曲率の積分上界なしでコンパクト因子の本質次元を三以下に限る。[補題2.1](../papers/sections/a-common-centre-for-the-first-cylinder.tex) と [命題3.1](../papers/sections/the-area-of-two-periods-in-rescaled-units.tex) は全調和三形式の局所質量を用い、長さ $r_i$ での有界な試験から得る整三次類のノルムを $O(\sqrt{V_i}/r_i^2)$ で抑える。[命題6.1](../papers/sections/the-direction-of-the-periods-in-the-first-cylinder.tex) はこの範囲で正則体積形式の周期の消える位相を共通に選ぶ。[補題7.1](../papers/sections/an-edge-cocycle-for-a-current-of-codimension-one.tex) は余次元一の閉カレントの双対を Whitney 形式で近似し、[命題8.1](../papers/sections/the-last-scale-cannot-be-the-first-in-an-interval.tex) は Picard 数一から六次元の円筒を除く。[命題9.1](../papers/sections/two-independent-compactly-supported-tests-in-dimension-five.tex) は五次元の円筒で二つの周期の面積の正の下界を与える。

## 曲率の上界を課さない二次元の極限

**平面での二階微分の行列と密度の変化。** [円板の接空間稿定理1.12](../papers/sections/disk-tangents-setting.tex) は第一、三の場合で $A=R_u,\ T=R_v/G$ が平面像の内部で局所有界かつ局所有界変動となることを示す。[第107–110節](../papers/sections/components-of-gradients-in-the-two-unit-directions.tex) で双対な接続の Hessian 全体の不等式を移す。[第111–114節](../papers/sections/the-vertical-derivative-of-the-product-in-the-equation.tex) では縦方向の凹性と対数核の縦微分を用い、$E_v,G_v$ の横線上の積分を抑える。[第115、116節](../papers/sections/size-of-the-three-second-order-measures.tex) は行列値測度の大きさを評価し、内部のコンパクト部分において距離 $d$ が小さい二点での密度の差を $C d\sqrt{\log(1/d)}$ で抑える。

**対数ポテンシャルと内点の接空間。** [円板の接空間稿定理1.11](../papers/sections/disk-tangents-setting.tex) により、第一、三の場合に境界で拡大して得る空間の全ての内点の接空間はユークリッド平面である。[第98–101節](../papers/sections/a-logarithmic-kernel-for-a-hoelder-continuous-coefficient.tex) で $G$ を局所的に $\mathcal K=-G_{uu}-E_{vv}$ の対数ポテンシャルと Hölder 連続な剰余で表す。[第102–106節](../papers/sections/upper-and-lower-bounds-for-short-interior-distances.tex) で二点間の距離と二つの測度を評価し、平面内の任意の絶対連続曲線の逆像に長さの等式を与える。係数の無限大となる集合の次元は零以下で、距離の漸近挙動から各原子の質量が決まる。境界での計量の同じ正則性は未証明である。

**境界の辺と等温座標の退化点。** [円板の接空間稿定理1.10](../papers/sections/disk-tangents-setting.tex) により、第一、三の場合の二次元拡大極限で、境界の像が座標軸に平行な辺の近くでは、拡大前の退化点集合の $\alpha$ 次元の内容が $\alpha>2/5$ に対して消える。[第89–91節](../papers/sections/the-length-of-every-straight-coordinate-segment.tex) で一方向の凹性を使い、境界に沿う座標の Laplacian を抑える。[第92–95節](../papers/sections/passing-an-extra-square-in-the-bochner-inequality.tex) で垂直成分も残した Bochner 不等式から勾配の長さの小さい冪を評価し、[第96、97節](../papers/sections/application-to-straight-pieces-of-the-planar-boundary.tex) で境界上の二つの振幅に適用する。最大点での振幅の比較には第一の場合と境界値の符号、面積比の下界を使う。

**密度の内部正則性と縦の切片の凹性。** [円板の接空間稿定理1.9](../papers/sections/disk-tangents-setting.tex) により、第一、三の場合の二次元拡大極限で、規格化した密度は内部で正かつ局所 Hölder 連続であり、有界球で境界からの距離の $2/5$ 乗に比例する下界を持つ。二つの計量係数 $E,G$ の対数は平面の内部で局所 $W^{1,2}$ に属し、密度の二乗 $R=E/G$ は $R_{uu}+(R^2)_{vv}/2\le0$ を満たす。各縦の切片で $G\,dv$ を積分した変数に関し $R$ は凹である。[第80–82節](../papers/sections/the-hessian-measure-of-the-density-and-the-length-of-its-gradient.tex) で密度の勾配を強収束させ、[第86–88節](../papers/sections/vertical-concavity-of-the-density.tex) で双対な接続の一方向の不等式を移す。境界での正の下界や水平な切片での同じ凹性は主張しない。

**二座標の計量と正の測度。** [円板の接空間稿定理1.8](../papers/sections/disk-tangents-setting.tex) で、第一、三の場合に、拡大極限の平面像の内部で $-\partial_{uu}G-\partial_{vv}E$ が非負測度になることを示す。$E,G$ は座標の勾配の長さの逆二乗である。[系76.1](../papers/sections/the-only-source-of-defect-and-its-size.tex) はこの測度を、二つの長さの積が任意に小さい範囲で対数の微分の重み付き二乗積分と比較する。極限前の接続の平坦性から極限でこの測度が消えるとは未証明である。

**拡大した二座標の面積公式。** [円板の接空間稿定理1.7](../papers/sections/disk-tangents-setting.tex) は第一、三の場合に、一方の勾配の長さの二乗をかけた極限測度の押し出しが、像の平面の面積の定数倍であることを示す。定数は極限の密度の単位球での幾何平均である。小円の巻数と閉曲線の埋め方から次数の絶対値を一に決め、ヤコビアンの極限により正の符号を得る。境界の像の面積も零であり、二つの座標の勾配は強収束し直交する。[定理69.1](../papers/sections/the-weak-limit-of-the-flux-in-planar-coordinates.tex) により、滑らかな平面の試験を二座標に合成したとき、流束の極限は像の指示関数の分布微分で定まる。全ての接空間の平坦性や、像の周長の有限性は未証明である。

**初到達点の測度の分解。** [円板の接空間稿定理1.6](../papers/sections/disk-tangents-setting.tex) は第一のトーラスが水平面の $J$ 倍を含む場合に、各境界弧で $h=\pm H_\partial$ のそれまでの最大値 $G$ をとり、その増分を表す測度を分解する。[補題56.1](../papers/sections/restricting-a-distribution-to-the-record-set.tex) は境界分布の差を回転した原始関数を用いて $G=h$ の部分に制限する。[定理57.1](../papers/sections/the-two-parts-of-the-record-measure.tex) の絶対連続部分はこの部分での通常の境界値で決まり、[定理59.1](../papers/sections/the-precise-carrier-of-the-singular-records.tex) の特異部分は $D_3$ に集中する。境界値の符号は仮定しない。[系60.1、60.2](../papers/sections/the-increments-outside-the-ordinary-boundary-measure.tex) は正の増分に必要な初到達点と、原始関数の局所絶対連続性の十分条件を与える。

**四つの流束の境界上の原始関数。** [円板の接空間稿定理1.5](../papers/sections/disk-tangents-setting.tex) は正の境界流束が任意の近傍で現れる点の集合に、四つの場合すべてで $\mathcal H^\gamma$ の正の下界を与える。[命題46.1の表](../papers/sections/the-four-local-bounds-for-the-flux.tex) の $\gamma$ は順に $(11-\sqrt6)/10+\varepsilon$、$(9-\sqrt6)/10$、$(9-\sqrt6)/10+\varepsilon$、$(3-\sqrt{5/3})/2$。[補題47.1](../papers/sections/a-bounded-correction-with-zero-boundary-flux.tex) の有界な場で発散を補正し、[定理49.1](../papers/sections/the-period-and-the-arc-formula.tex) で境界の被覆直線上に一周の増分が正の連続関数をとる。[定理50.1](../papers/sections/positive-variation-and-a-record-set.tex) は各値に初めて達する点に全増分と同じ質量の正の測度を置く。[命題51.1](../papers/sections/the-second-coordinate-on-an-oriented-boundary-arc.tex) で二座標の第二成分と各弧上で照合する。

**一つの最大点の各尺度での正の流束。** [円板の接空間稿定理1.4](../papers/sections/disk-tangents-setting.tex) は全格子の二つの場合に、面積比に正の下界のある最大点の球で、非負の $1/r$-Lipschitz 試験による最大流束を半径と回転した場の長さの幾何平均の積で上下から評価する。[定理36.1](../papers/sections/a-lipschitz-test-at-an-almost-maximum.tex) は最大値に近い場合にも使える。[定理40.1](../papers/sections/a-bound-for-covering-costs-relative-to-a-large-ball.tex) は二つの場の幾何平均の比を正則化の長さを変えて抑える。第一のトーラスが水平面の $J$ 倍を含み、内向き成分の境界値がほとんど至る所非負なら、[定理42.1、系42.2](../papers/sections/a-uniform-content-lower-bound-near-a-maximum.tex) により、座標の勾配が退化する集合の規格化した Hausdorff 内容に正の下界があり、その最大点での全ての二次元接空間に直線も極もない。

**二つの値による二次元拡大極限の埋め込み。** [円板の接空間稿定理1.3](../papers/sections/disk-tangents-setting.tex) は全格子を使う二つの場合で、例外点までの距離に比べて小さい尺度の境界での二次元拡大極限を平面に固有に埋め込む。第一座標は大域的な原始関数の拡大である。[定理27.1](../papers/sections/a-local-separation-estimate-for-a-pair-of-primitives.tex) は双対な接続と両端付近での逆数の評価を用い、[定理29.1](../papers/sections/two-coordinates-up-to-a-vanishing-error.tex) は補正した場を使って二点を区別できる距離を明示する。[定理31.1](../papers/sections/an-embedding-of-each-rescaled-limit-into-the-plane.tex) で有界球上の距離の $9/5$ 乗の下界と $1/5$ 乗の上界を示す。[系32.1、33.1](../papers/sections/the-oscillation-of-each-coordinate.tex) は面積比が正の下界をもつ尺度で各座標の振幅と最大点付近での減少を評価する。

**境界を拡大した二次元極限の位相。** [円板の接空間稿定理1.1、1.2](../papers/sections/disk-tangents-setting.tex) は最短線をもつ閉円板で境界の直径が発散するとき、境界に基点をおいた曲面極限に対して境界自体の収束を示す。極限が本質次元二の $\mathrm{RCD}(0,N)$ 空間なら閉半平面と同相であるか平坦な帯に等長である。[定理11.1](../papers/sections/all-far-components-meet-the-boundary.tex) は有界な球の内部にある閉曲線が一様に有界な範囲で埋まることを示す。[系15.1](../papers/sections/topology-of-the-tangents-needed-for-positive-flux.tex) で正の流束を担う集合から選ぶ直線のない接空間に適用すれば閉半平面と同相である。Bruè–Deng、Gigli、Kitabeppu–Lakzian に依存する。 [定理16.1](../papers/sections/a-uniform-filling-radius-from-a-lower-area-ratio.tex) は一つの半径の面積比に下界を課して閉曲線を埋める範囲を一様にし、[定理17.1](../papers/sections/two-area-ratios-and-a-boundary-arc.tex) は二つの半径の下界で境界弧の直径を評価する。ここには Xingying Li の結果に依存する面積の収束を使う。

**場の長さの小さい値の分布と正の流束。** [曲面の指標稿定理1.28](../papers/sections/surface-characters-setting.tex) は全格子の二つの場合で $p=|\nabla B|$ に対し $p^{-1}\in L^{2,\infty}(m)$ を示す。[定理346.1](../papers/sections/weak-endpoints-for-the-four-lengths.tex) は例外点の外で $p,w^{-\epsilon}p$ と各逆数に正規化した局所弱三乗または弱四乗評価を与える。[定理349.1](../papers/sections/a-distribution-law-for-the-vanishing-field.tex) により $p^{-1}\notin L^{12/5}$ なら例外点 $b_*$ が唯一の最小点で、$m\{p<t\}\asymp m(B_t(b_*))$ である。[定理352.1](../papers/sections/a-positive-boundary-test-near-the-maximum-set.tex) は原始関数の最大値集合の各連結成分で正の流束を検出できる点を与える。$Z$ の場合はその任意の近傍で [系353.1](../papers/sections/a-local-boundary-alternative-at-the-maximum.tex) を使える。

**原始関数を支える一次式と閉円板全体での最小値。** [曲面の指標稿定理1.27](../papers/sections/surface-characters-setting.tex) では、双対な展開の弦の内積を時間の順序によって分け、それぞれを最短線の長さの二乗の $1/80$ 以上とする。[定理331.1](../papers/sections/a-uniform-lower-bound-for-each-ordered-integral.tex) は指数形式と重みつきの一次元の評価を使う。[定理333.1](../papers/sections/a-supporting-inequality-for-the-primitive.tex) は原始関数と一次式との差を両側から評価し、[系335.1](../papers/sections/a-global-quadratic-lower-bound-at-an-interior-minimum.tex) は内部極小点がある場合の一意な大域的最小値と二次の上下界を与える。二つの座標が一価で所定の展開を与えるという追加仮定の下では [命題337.1](../papers/sections/a-convex-extension-when-both-developments-exist.tex) により凸関数への延長がある。

**双対な二つの展開の内積と原始関数の内部極値。** [曲面の指標稿定理1.25、1.26](../papers/sections/surface-characters-setting.tex) のうち [定理312.1](../papers/sections/the-positive-pairing-of-the-two-developed-chords.tex) は $J\mathcal H\subset E$ で、ほとんど全ての最短線を二つの接続で展開した弦の内積を長さの二乗で上下から抑える。全格子を使う二つの場合には [定理315.1](../papers/sections/the-cost-of-moving-an-endpoint-to-an-interior-time.tex) が境界を含む二球で勾配の長さを比較する。[定理324.1](../papers/sections/an-interior-extremum-of-each-affine-primitive.tex) は原始関数の内部の局所極値点を高々一点に限り、そこで距離の二乗の半分を主要項とする極小を与える。内部に円錐点があればそれがこの極小点である。

**最短線の指数形式と内点の円錐点の個数。** [曲面の指標稿定理1.24](../papers/sections/surface-characters-setting.tex) は格子の二つの場合に、円板内部の非正則点を高々一つに限る。[定理297.1](../papers/sections/a-scalar-index-inequality-along-minimizing-segments.tex) の最短線に沿う第二変分の評価は同稿の二次元の全ての場合で成り立つ。[命題299.1](../papers/sections/a-primitive-of-each-of-the-two-affine-fields.tex) は二つの場合に大域的な原始関数を与える。[定理302.1](../papers/sections/an-index-estimate-with-the-norm-of-the-field.tex) は密度の平方根またはその逆数を掛けた勾配を指数形式に入れる。[定理306.1](../papers/sections/at-most-one-cone-point-in-the-interior-of-the-disc.tex) は円錐点での回転と組み合わせる。仮定は $J\mathcal H\subset A$ または $J\mathcal H\subset E$ かつ第一のトーラスが $J\mathcal H$ に入らない円周である。

**流束が集中する点と拡大極限に残る球の直径の上界。** [曲面の指標稿定理1.23](../papers/sections/surface-characters-setting.tex) は $J\mathcal H\subset A$ のとき、流束の集中に必要な集合で、十分小さい全ての球の直径が $2r-r^{1+\beta}$ 以下となることを示す。$\beta=8/15$ が使える。[定理284.1](../papers/sections/iterating-the-cover-between-two-lengths.tex) は距離関数の正則化で被覆を始め、直線が現れる尺度の間で費用を減らす。[定理289.1](../papers/sections/a-measured-tangent-with-many-terminal-points.tex) では接空間内にも同じ指数で最短線の途中に来ない点が正の次元だけ必要になる。これらの点に基点を移した測度付き空間も同じ境界点の測度付き接空間である。

**境界の勾配の零集合と極をもたない接空間。** [曲面の指標稿定理1.22](../papers/sections/surface-characters-setting.tex) は $J\mathcal H\subset E$ で、境界の等温座標の勾配が消える点のうち、二次元の接空間に限ってもどれもが直線または極をもつような点の次元を $2/5$ 以下に抑える。[定理265.1](../papers/sections/boundary-zeros-against-general-laplacian-tests.tex) は任意の Laplacian の試験で零集合を覆う。[定理274.1](../papers/sections/repointing-a-tangent-at-many-boundary-zeros.tex) では、残る点のある接空間に、基点を取り直しても同じ点の接空間となる正の次元の閉集合を得る。[定理276.1](../papers/sections/a-two-dimensional-tangent-without-any-pole.tex) と [命題277.1](../papers/sections/divergence-of-the-corrected-entropy-at-a-residual-point.tex) は $J\mathcal H\subset A$ でこの条件を流束の集中と密度の消滅に結び付ける。

**熱核の等号条件と二つの発散。** [曲面の指標稿定理1.21](../papers/sections/surface-characters-setting.tex) は第一のトーラスの方向が水平面の $J$ 倍を含む場合を扱う。[定理258.1](../papers/sections/uniform-strictness-in-the-entropy-estimate.tex) により、全ての中心と $0\le\rho\le 1$ で場の長さと密度の球平均の指数 $x_\rho$ を一様に小さくできる。[系259.1](../papers/sections/a-strict-increase-of-the-required-dimension.tex) は正の流束と境界値の非負性の下で、扇形以外の接空間をもつ点に必要な次数と次元の下界を同時に上げる。改善幅の数値は得ていない。

**任意の中心での質量と面積の比較。** [曲面の指標稿定理1.20](../papers/sections/surface-characters-setting.tex) は Xingying Li の熱核のエントロピーに垂直成分の評価を加え、全ての二次元極限の同心二球で質量比を $c(r/R)^3$、面積比を $c(r/R)^{1+\sqrt{3/2}}$ 以上とする。$J\mathcal H\subset E$ なら指数は $12/5$ と $1+\sqrt{6/5}$ となる。$J\mathcal H\subset A$ のとき [定理235.1](../papers/sections/a-relative-estimate-for-the-mass-of-the-field.tex) で場の長さの球平均を比較する。境界値の第一成分が共形座標でほとんど至る所非負なら、扇形以外の距離の接空間をもつ点のうち、座標の次数が $1+(9-\sqrt6)/(10(5-\sqrt{21}))$ 以上となるものだけで $(11-\sqrt6)/10$ 次元 Hausdorff 測度が正となる。一般の境界での集中と符号は未解決である。

**扇形だけが現れる点での流束の集中の排除。** [曲面の指標稿定理1.19](../papers/sections/surface-characters-setting.tex) は $J\mathcal H\subset A$ の場合に、境界値の第一成分が負となる点が共形座標で零測度なら、扇形以外の距離の接空間をもつ境界点が少なくとも $(7-\sqrt3)/8$ 次元必要であることを示す。同じ点で開き角が変わる場合を含める。Honda–Sun の調和関数の勾配評価を使って [命題212.1](../papers/sections/bounded-mean-oscillation-of-the-logarithm-of-the-field.tex) で場の長さの対数の平均振動を抑える。[命題223.1](../papers/sections/two-kinds-of-estimates-for-a-fixed-step.tex) により、球の個数が増える尺度では場の長さと密度の積の対数の増加を小さくし、被覆全体の費用を零に近づける。一般の接空間での排除と境界値の符号は未解決である。

**扇形の接空間と境界の容量。** [曲面の指標稿定理1.18](../papers/sections/surface-characters-setting.tex) により、境界の一点で全ての距離の接空間が開き角 $a$ 以上の Euclid 扇形なら、角度の一意性を仮定せずに面積比の逆数の対数半径での平均から座標の減少の次数を得る。[定理208.1](../papers/sections/a-dimension-bound-at-points-with-sector-tangents.tex) で次数 $P>1$ 以上の点の次元は $(\pi/a-P)/(\pi/a-1)$ 以下、$P>\pi/a$ なら空となる。$J\mathcal H\subset A$ で境界値の第一成分が負となる点が共形座標で零測度なら、少なくとも $(7-\sqrt3)/8$ 次元の境界点で、扇形以外の接空間があるか、閉半平面と角度が $40$ 度未満の扇形の両方が現れる。一般の境界点でこの二つを除くことが残る。

**境界での流束と容量の条件。** [曲面の指標稿定理1.17](../papers/sections/surface-characters-setting.tex) は $J\mathcal H\subset A$ で境界ポテンシャルの第一成分が負となる点が共形座標で正の測度をもつか、座標の変化の次数が $(13+\sqrt{21})/8$ 以上となる境界点が元の距離で少なくとも $(7-\sqrt3)/8$ 次元あることを示す。[命題188.1](../papers/sections/density-dependent-improvement-of-the-order.tex) は質量の減少が遅い場合に指数を上げる。[定理193.1](../papers/sections/a-capacity-test-for-the-normal-component.tex) により後者には、面積の Dirichlet 積分で測った容量と半径の逆数の対数との積の上極限が $8\pi/(13+\sqrt{21})$ 以下であることが必要である。該当する例外集合の有無は未解決である。

**重みつきの境界積分と小さい勾配への集中。** [曲面の指標稿定理1.16](../papers/sections/surface-characters-setting.tex) は $J\mathcal H\subset A$ の場合に、発散が二の場から重みつきの境界公式を得る。[定理170.1](../papers/sections/a-range-of-powers-of-the-tangential-speed.tex) は $J\mathcal H\subset E$ の下で接線座標の勾配の長さ $s$ の冪を抑える。[定理174.1](../papers/sections/the-trace-of-the-normal-component-with-a-power.tex) と [定理175.1](../papers/sections/an-integration-formula-for-the-boundary-values-of-the-potential.tex) で $\theta_*=(5-\sqrt{21})/2<\theta\le1$ に対して重み $s^\theta$ で積分する。[定理177.1](../papers/sections/a-sufficient-condition-for-the-unweighted-trace.tex) は重みを外す十分条件を与える。[系181.1](../papers/sections/a-local-alternative-on-each-boundary-arc.tex) により、接線の $J$ 倍に対応する境界ポテンシャルがほとんど至る所零なら、ある小弧の $0<y<\delta,\ \delta<s<2\delta$ での質量は全ての十分小さい $\delta$ に対し $c\delta^{6\theta_*}$ 以上である。

**境界に向かう格子と二つのポテンシャル。** [曲面の指標稿定理1.15](../papers/sections/surface-characters-setting.tex) では、第一の指標と、第一が円周のときの商空間の第二の指標を同時に運ぶ。[定理159.1](../papers/sections/the-integrable-matrix-after-changing-the-variables.tex) は上三角行列で移した後の輸送の可逆な極限を与える。[定理162.1](../papers/sections/the-directions-of-the-characters-in-the-old-frame.tex) は密度の境界値が零なら、元の長さが有界な指標を高々一つの原始方向に制限する。[命題163.1](../papers/sections/the-limit-of-the-two-potentials-on-the-normal-segment.tex) と [定理164.1](../papers/sections/the-leading-terms-of-the-angular-potentials.tex) が二つのポテンシャルの極限と主項を与え、[定理167.1](../papers/sections/two-types-of-terms-in-the-boundary-flux.tex) では流束の四つの式を垂線上で表す。境界全体の積分への移行と反射による制限は未解決である。

**境界の球での質量の比と三分の一乗の下界。** [曲面の指標稿定理1.14](../papers/sections/surface-characters-setting.tex) はほとんど全ての垂線で $w\ge c_b y^{1/3}$ を示す。[定理143.1](../papers/sections/a-relative-concavity-estimate-for-the-cube.tex) は各尺度で密度の三乗を凹関数で相対誤差 $O(r^{1/40})$ 以内に近似し、[定理145.1](../papers/sections/the-critical-ratio-on-the-normal-segment.tex) が $w^3/y$ の正または無限大の極限を与える。[定理146.1](../papers/sections/comparison-with-the-boundary-half-ball-at-a-critical-point.tex) は $m(B_R)/R^{7/3}$ の極限と対応させ、有限なら測度付きの接空間が密度 $Y_1^{1/3}$ の定数倍の閉半平面となることを示す。[定理149.1](../papers/sections/absence-of-cone-points-in-interior-sectors.tex) で境界のこの点に向かう任意の固定した内向きの扇形では十分近くに円錐点がない。[系151.1](../papers/sections/the-borderline-integral-of-the-tangential-energy.tex) は接線方向の誤差を密度で割った積分の各段の二乗和を抑える。

**境界の垂線に沿う密度の極限。** [曲面の指標稿定理1.13](../papers/sections/surface-characters-setting.tex) は、面積の Neumann 問題から作る境界座標でほとんど全ての垂線に沿い、長さの係数に正の有限な極限があり、密度の極限が半円板の面積に対する球の質量の極限と一致することを示す。[命題132.1](../papers/sections/approximation-by-a-concave-function-on-each-scale.tex) は各尺度で密度の四乗根を凹関数で近似し、[定理134.1](../papers/sections/the-lower-bound-for-the-density-on-a-normal-segment.tex) で球との比較、[命題135.1](../papers/sections/strong-convergence-of-the-density-in-the-boxes.tex) で正規化した密度の強収束を得る。[命題138.1](../papers/sections/integrable-errors-along-a-normal-segment.tex) は垂線上で接線方向の対数微分の絶対積分を抑える。密度の境界値が正なら測度付き接空間も一意となる。

**ほとんど全ての境界点での距離の接空間の一意性。** [曲面の指標稿定理1.12](../papers/sections/surface-characters-setting.tex) は共形座標でほとんど全ての境界点で、全ての尺度の列に沿い距離の極限が閉半平面になり、面積比が $1/2$ に収束することを示す。[定理113.1](../papers/sections/a-third-power-at-every-half-plane-tangent.tex) は各極限の密度の三乗の凹性を与える。[定理119.1](../papers/sections/a-distance-criterion-on-changing-scales.tex) により境界で接線方向の座標の勾配から距離を比較する。[命題122.1](../papers/sections/the-bounds-on-the-ancestors-of-a-failing-radius.tex) で二進の尺度での比較を保ち、[定理124.1と系124.2](../papers/sections/a-unique-metric-half-plane-and-the-mass-ratios.tex) で質量の局所次元の上下極限を $[2,7/3]$ に収める。[系125.1](../papers/sections/boundary-chords-in-the-neumann-chart.tex) は境界座標の逆写像の距離微分を与える。測度付き接空間の一意性は未解決である。

**境界点での閉半平面の出現。** [曲面の指標稿定理1.11](../papers/sections/surface-characters-setting.tex) は、共形座標に関してほとんど全ての境界点で、接空間の少なくとも一つが Euclid 閉半平面であることを示す。[第95節](../papers/sections/choosing-scales-for-the-boundary-half-plane.tex) で点を固定して尺度を選び、[第97節](../papers/sections/vanishing-variation-of-the-rescaled-length.tex) で境界に沿う面積の調和関数の勾配を正規化する。[第98節](../papers/sections/exponential-moments-on-the-open-half-plane.tex) は逆数も含む長さの収束を与える。[定理101.1](../papers/sections/the-cube-of-the-limiting-profile.tex) により、極限測度の密度は法線方向だけに依存して、その三乗は非減少かつ凹である。

[命題105.1](../papers/sections/no-ball-beyond-the-image-of-the-open-half-plane.tex) は、二つの空間での Dirichlet 積分の比較により内部の像から離れた球を除く。[定理107.1](../papers/sections/exclusion-of-shortcuts-on-the-limiting-boundary.tex) で Bruè–Deng の測地線の定理を用いて境界を通る近道を除き、[命題108.1](../papers/sections/convergence-of-the-centres-and-the-measures.tex) で境界点を基点に戻す。境界近くの全ての尺度の比較と格子の反射は、この議論の範囲に含めていない。

**内部での連続性と境界に向かう平均。** [曲面の指標稿定理1.9、1.10](../papers/sections/surface-characters-setting.tex) で体積密度 $w$ は内部で正かつ連続な代表をもち、境界近くの挙動には等温座標での上界がある。[定理78.1](../papers/sections/the-directional-inequality-in-planar-coordinates.tex) は方向ごとの Bochner 不等式である。[第81節](../papers/sections/the-oscillation-controlled-by-the-trace-free-hessian.tex) で円環での振動を混合微分で抑え、[第82節](../papers/sections/a-limit-for-the-mean-at-a-conical-point.tex) で円周平均の極限をとる。全格子を用いる場合には、[定理84.1](../papers/sections/the-dual-connection-and-a-concave-square.tex) で双対な接続による密度の二乗の Hessian が非正となる。

[第85節](../papers/sections/an-isothermal-chart-for-the-double-of-the-disc.tex) で二重化した円板の共形座標をとり、[第87節](../papers/sections/a-tangential-coordinate-obtained-from-a-poisson-equation.tex) で実軸に沿う座標を面積の方程式から作る。円筒で幅を $y=e^{-t}$ とすると、[命題92.1](../papers/sections/sublinear-growth-of-the-planar-factor.tex) は長さの係数の対数がほとんど全ての垂線で $o(t)$ となることを示す。[定理93.1、系94.1](../papers/sections/a-bound-for-the-mean-rate-of-decay.tex) は $-\log w$ の固定した滑らかな角度平均の上界 $4t/11+O(t^{2/3})$ を与える。境界点ごとの上極限や、距離が半平面に収束することはまだ示していない。

**円板の内点の接錐と密度。** [曲面の指標稿定理1.7](../papers/sections/surface-characters-setting.tex) で内部の全ての点の接錐は一意な平坦円錐となる。非正則点は内部で局所有限であり、その角度は $\pi/3,\pi/2,2\pi/3,\pi,4\pi/3,3\pi/2,5\pi/3$ のいずれかである。水平な直線を用いる場合には $\pi$ だけになる。角度は [定理64.1](../papers/sections/a-unique-cone-at-every-interior-point.tex) の面積比と [定理70.1](../papers/sections/the-possible-angles-in-the-interior.tex) の一周の変換で求める。

[定理73.1](../papers/sections/level-curves-and-the-mass-of-the-laplacian.tex) と [系74.1](../papers/sections/the-logarithm-of-the-metric-away-from-cone-points.tex) は一般の等高線での変換を使って円錐点以外で計量の対数の微分を二乗可積分にする。第一の空間が $J\mathcal H$ を含む場合、または第一が $J\mathcal H$ に含まれない直線で第二までで $J\mathcal H$ を含む場合には、[定理75.1](../papers/sections/the-matrix-equation-on-the-space-of-lattices.tex) で全格子の空間の行列の式を得る。[定理77.1](../papers/sections/a-superharmonic-power-of-the-volume-density.tex) により密度の三乗は円錐点を含む内部で優調和となる。境界の正則性は得ていない。

**閉曲面の除外。** [曲面の指標稿定理1.5、系1.6](../papers/sections/surface-characters-setting.tex) により、選んだ変形点で極限は閉区間または閉円板と同相な本質次元二の空間である。Xingying Li、Bruè–Deng などの引用した結果に依存する。曲率の積分上界を仮定しない。閉円板では平坦性や反射の正則性を結論しない。

[同稿第41節](../papers/sections/isothermal-discs-in-the-interior-of-the-surface.tex) から Rajala、Ikonen の結果を使って等温座標をとり、面積についての Poisson 方程式の二つの解でこれを近似する。[定理53.1](../papers/sections/the-subharmonic-logarithm-in-isothermal-coordinates.tex) で座標の勾配の二乗長を密度で割った商の対数が劣調和となる。[定理56.1](../papers/sections/the-positive-flux-in-the-interior.tex) は、座標の勾配が小さいところも含む内部で発散の式を示す。[定理57.1](../papers/sections/excluding-closed-surfaces-as-collapsed-limits.tex) で格子の位置に応じた四つの正の発散を使い、球面と実射影平面を除く。[命題58.1](../papers/sections/a-boundary-distribution-for-the-four-fields.tex) は、境界の近傍に残る流束の極限を与える。

**二つの測度の Poisson 方程式。** [曲面の指標稿定理34.1](../papers/sections/an-improved-square-for-the-density-gradient.tex) は、最後の複素直線に制限した垂直ブロックの二乗長を密度の対数の方向微分の二乗と対称三次形式の跡の二乗に分ける。四つの長さによる旗と熱核の変分を使い、格子の向きと曲率の積分に仮定を置かない。[命題35.1](../papers/sections/both-powers-of-the-volume-density.tex) は密度の逆数の弱二乗評価と、密度の六乗未満の球上の評価を与える。

[命題36.1](../papers/sections/the-dirichlet-space-for-area.tex) で面積に関する Dirichlet 積分の定義域を決める。[命題37.1](../papers/sections/a-regularization-of-the-area-laplacian.tex) の正則化に対し、[命題38.1](../papers/sections/control-of-the-intrinsic-hessian.tex) で内在的な Hessian と垂直成分の一様上界を得る。[定理39.1](../papers/sections/passage-to-the-area-poisson-equation.tex) は面積に関する Poisson 方程式の解にこの上界の一部を移す。[系40.2](../papers/sections/a-criterion-for-returning-to-the-measured-laplacian.tex) で、二つの解の勾配の特異値が比較できれば、右辺が消える開集合上で元の測度の Laplacian が局所二乗可積分である。

**長さの比を仮定しない特異集合の次元。** [曲面の指標稿定理1.3、1.4](../papers/sections/surface-characters-setting.tex) を参照。選んだ変形点の列の二次元極限では、二次元 Euclid 正則点の補集合は Hausdorff 次元が少なくとも $7/23$ で、二次元 Hausdorff 測度は零である。下界は第一のトーラスが水平二平面の $J$ 倍を含むとき $(7-\sqrt3)/8$、最初の二方向を含む空間 $E$ もこれを含まないとき $(19-\sqrt{105})/16$ となる。高々可算の特異点だけをもつ極限は除かれる。境界をもつ曲面は一般に残る。

[定理23.1](../papers/sections/area-without-the-volume-density.tex) は本質次元二のコンパクトな $\mathrm{RCD}(0,6)$ 空間で面積を抑える。Han の改良 Bochner 不等式、Xingying Li の密度の方向微分と熱エントロピーを用い、[命題22.1](../papers/sections/reverse-holder-estimates-for-the-density.tex) で密度の逆数の小球での逆 Hölder 不等式を示す。[命題31.1](../papers/sections/hausdorff-area-of-the-nonregular-set.tex) で面積の評価を球全体に移す。[定理32.1](../papers/sections/convergence-of-area-under-changing-the-scale.tex) で、尺度を変えた場合にも本質次元二が保たれれば面積が収束し、一次元になれば消える。ここでも Xingying Li の本質次元が同じ場合の対数密度の収束を用いる。

[補題25.1](../papers/sections/a-pointwise-exhaustion-in-the-heat-frames.tex) は除く球の半径の冪和を抑えて、残した閉集合で密度の下界と熱勾配の階数を回復する。[定理26.1](../papers/sections/nonremovable-sets-for-a-positive-divergence.tex) では、流束を面積で積分して特異集合の次元を下から抑える。[系27.3](../papers/sections/shifting-the-weight-of-a-normal-direction.tex)、[命題28.1](../papers/sections/the-longest-circle-and-a-signed-potential.tex)、[命題29.1](../papers/sections/two-components-on-the-second-torus.tex)、[命題30.1](../papers/sections/lower-bounds-for-every-surface-limit.tex) で、第一の円周の方向、第二の格子の次元、周期の実位相に応じて正の発散を与える場を選ぶ。

**二次元 Euclid 正則点の外側の大きさ。** [曲面の指標稿定理1.2](../papers/sections/surface-characters-setting.tex) は第一のトーラスの方向が水平二平面の $J$ 倍を含むとき、正則点の補集合の Hausdorff 次元が $1/2$ 以上、密度に正の本質的下界があれば $2/3$ 以上となることを示す。[定理18.1](../papers/sections/a-field-with-constant-divergence-in-the-frames.tex) の一価の場は枠上で発散二であり、長さは弱三乗、密度を掛けた長さは弱四乗の評価を満たす。[定理19.1](../papers/sections/loss-of-rank-for-two-heat-gradients.tex) で特異点を囲む球の費用に正の下界を得る。境界のある曲面はこれだけでは除外できない。

[命題13.1](../papers/sections/scalar-integration-on-a-collapsed-surface.tex) によりスカラーの熱勾配の方向の微分を積分する。[補題14.1](../papers/sections/an-estimate-with-a-shifted-trace.tex) では跡を引いて Poisson 方程式を解き、熱半群の上界で端点の誤差も抑える。[命題15.1](../papers/sections/integrability-of-a-transported-length.tex) は符号を除いて運ばれる指標の長さを評価する。最初の二方向を含む $E$ が水平面の $J$ 倍を含む場合、[補題16.1](../papers/sections/the-normal-plane-and-the-last-complex-line.tex) は垂直な最後の複素直線での二固有値を決め、[命題17.1、系17.2](../papers/sections/two-parts-of-the-ambient-hessian.tex) は密度の逆数の弱四乗評価を与える。[定理20.1](../papers/sections/signed-gradients-and-levels-on-a-surface.tex) は符号をもつ一本の勾配のときに成立する評価である。

**二つの角座標から得られる水平な微分。** [曲面の指標稿定理1.1](../papers/sections/surface-characters-setting.tex) で、本質次元二の平坦商の最初の二方向を含む空間 $E$ は、水平二平面の $J$ 倍に等しいか、これと残る複素直線の実一方向との直和の中にある。第二の場合には、一つまたは二つの水平な方向を与えるポテンシャルがある。向きと係数格子は最短線に沿って運ぶ。二つの長さの比は問わない。

[命題3.1](../papers/sections/moving-the-marked-quotients-at-two-scales.tex) と [補題4.1](../papers/sections/an-equation-for-the-two-normal-spaces.tex) は Xingying Li の平行移動商と熱核の変分を使う。[命題5.1](../papers/sections/transporting-a-vertical-covector.tex) は密度を掛けた複素周期の保存、[命題6.1](../papers/sections/a-common-phase-at-the-two-scales.tex) は実位相の存在を示す。[補題8.1](../papers/sections/integral-motion-of-a-torus-two-form.tex) では二つの指標を使う移動の二倍の整数性を示す。[命題10.1](../papers/sections/the-imaginary-part-of-a-horizontal-displacement.tex) は第一の円周を持ち上げる場合の余分な実成分を周期の虚部で消す。[定理11.1](../papers/sections/the-linear-equations-for-horizontal-fields.tex) で三つの閉二形式の台と整三次類の周期面積を使い、辺積分をポテンシャルの差にする。[第12節](../papers/sections/a-symmetric-derivative-and-its-trace.tex) は枠での共変微分の対称性と測度に関する跡の消滅を示す。

## 本質次元三の除外と等位面上の周期

**変形点を選んだ後の三次元極限の除外。** [トーラスの変化稿定理91.1](../papers/sections/excluding-three-dimensional-limits.tex) は、同定理に記した外部入力の下で、$b_3$ 有界かつ $d\to\infty$ のとき、[短い整三次類稿第18節](../papers/sections/all-scales.tex) の点で本質次元一、二に絞る。剛体の場合には点を変えない。

三次元を仮定する。[命題96.1](../papers/sections/parameters-shared-at-the-joints.tex) で分点を共有する有限個の移動を選ぶ。[命題98.1](../papers/sections/adding-the-estimates-over-the-graph.tex) と [命題99.1](../papers/sections/adding-the-displacements-in-the-horizontal-frame.tex) は全辺での誤差を評価する。[定理100.1](../papers/sections/closing-the-collection-of-integral-motions.tex) は各頂点での釣り合いを使って二つの整三次類を得る。直径一での体積を $V_i$、第五の長さを $s_i$ とし、$\varepsilon_i=V_i/s_i^2\to0$ とおく。実コホモロジー空間での外積のノルムは $O(\varepsilon_i)$、二つの周期の面積は少なくとも定数倍の $\varepsilon_i$ になる。[第101節](../papers/sections/the-two-fine-periods-give-a-contradiction.tex) でこれが変形点の条件と矛盾する。

[第102節](../papers/sections/what-remains-below-essential-dimension-three.tex) に残る閉区間と本質次元二について記す。以下の三次元に固有の主張は、除外の論証の中での必要条件、または別の仮定で使える補助結果である。

**水平の一座標の移動。** [トーラスの変化稿定理81.1](../papers/sections/moving-one-of-the-horizontal-coordinates.tex) は同稿定理71.1の角座標を用い、水平の三座標のうち二つを共通にして残る一つを動かす。この移動で得る三形式に対し、調和三形式の長さを重みとした積分上界と複素体積形式との対の主項を示す。端で必要な条件を [補題82.1](../papers/sections/bounds-on-the-end-sections.tex) で評価する。

[補題84.1](../papers/sections/shrinking-the-forms-in-the-horizontal-directions.tex) は先に時間方向に積分し、符号つきの領域の積分に帰着する。[補題88.1](../papers/sections/the-current-winding-number-at-a-joint.tex) は原始偏極との交叉数から途中の整数を一様に抑える。[補題90.1](../papers/sections/finitely-many-choices-at-each-index.tex) は分点の変数を共有する場合の局所補題である。同稿命題96.1でこの補題を適用する。

**第一の円周の一周にわたる角座標。** [トーラスの変化稿定理71.1](../papers/sections/a-single-character-all-around-the-circle.tex) は同稿定理61.1の設定で、二つの水平座標の値を固定し、第一の円周の一周にわたって角座標をつなぐ。微分と指定した枠の成分との差を非負の連続関数で重み付けして一乗積分し、重みの二乗積分で評価する。

[補題73.1](../papers/sections/a-lift-along-a-short-strip.tex) は角座標の差を実数に持ち上げ、[補題74.1](../papers/sections/placing-the-seams-on-the-circle.tex) は重みに応じてつなぐ位置を選ぶ。[命題76.1](../papers/sections/a-character-on-a-three-coordinate-tube.tex) は三座標を固定した端に基準の角座標を与え、[第79節](../papers/sections/an-integer-once-around-the-circle.tex) で一周後の整数を評価する。三次類を作るためには、この端の比較と積分評価を辺ごとに合わせる必要がある。

**等位面上での向きと枠の成分。** [トーラスの変化稿定理61.1](../papers/sections/a-character-in-the-frame-on-a-level.tex) は同稿定理51.1の下でさらに例外の値を除き、残った各等位面の内側で、第五の長さの格子の基底に対応する角座標を選ぶ。最後の二つの長さの比には条件を課さない。周囲での微分の各成分は第五の長さを掛けて等位面の上で二乗平均収束する。

[命題65.1](../papers/sections/a-single-row-on-the-grid.tex) は縦横の線の交点を使って整数の周期を同定し、[命題66.1](../papers/sections/bounds-for-the-marked-rows.tex) は線の外での微分の二乗積分を評価する。[補題67.1](../papers/sections/an-ambient-family-of-local-lifts.tex) と [命題68.1](../papers/sections/correcting-the-angles-near-the-lines.tex) は周囲での平均収束を等位面上の評価に移す。[系70.1](../papers/sections/intersecting-an-additional-line.tex) は水平座標を一つ入れ替えるときの比較を与える。この比較を同稿第71–90節で用いる。

**三座標を固定した線での標識。** [トーラスの変化稿定理51.1](../papers/sections/three-coordinates-on-a-product-with-a-circle.tex) は三次元極限で最短線に沿う標本をとり、近くの四次元球で四つの座標のうち三つの値を固定する。例外の値を除けばその線の逆像の近くでは、第五の長さの単位で、辺上の格子と枠をもつ積が極限となる。長さの比の対数を含む条件を要しない。

[補題54.1](../papers/sections/an-estimate-for-the-inverse-images-of-three-values.tex) は体積の下界がある球で小球平均を評価する。[命題55.1](../papers/sections/the-frame-on-three-coordinate-levels.tex) は熱核の対角値から必要な下界を確認する。[系60.1](../papers/sections/two-families-of-lines-in-a-level.tex) で二つの調和座標を共通に使い、等位面の中で交差する二族の線を得る。

**等位面ごとに固定した整数基底。** [トーラスの変化稿定理40.1](../papers/sections/a-fixed-pair-of-integral-characters.tex) は同稿定理29.1の下でさらに例外の値を除き、固定した小球にある等位面の全体で一つの基底を用いる。二つの指標の周囲での微分にそれぞれ第五、第六の長さを掛けると、その長さと逆数は規格化した面積で全ての有限の正の指数について定数と比較できる。定数からの差の積分は零に近づく。

[定理41.1](../papers/sections/small-divergence-in-the-gauss-curvature.tex) は $K=\operatorname{div}W+q$ で $\int(|W|^2+|q|)$ が小さい平面型の曲面で等周不等式を与える。[命題46.1](../papers/sections/the-distortion-of-all-characters.tex) は全ての一次類の長さの比を同時に評価し、[命題49.1](../papers/sections/one-integer-basis-for-the-whole-region.tex) はこれを周囲での微分の長さに移す。

**商曲面の格子の変化の消滅。** [トーラスの変化稿定理29.1](../papers/sections/a-planar-region-in-the-quotient.tex) は同稿定理20.1の仮定の下で例外の値をさらに除き、周囲の固定した小球にある全ての点を含む商曲面の内在的な距離球で、格子の変化の二乗積分が零に近づくことを示す。[系39.1](../papers/sections/a-disk-with-small-lattice-energy.tex) は同じ領域の Gauss 曲率を発散と誤差で表す。

[命題32.1](../papers/sections/a-degree-one-map-of-the-base.tex) は平面の円板への次数一の写像を与え、[補題33.1](../papers/sections/almost-all-chords-of-the-base.tex) は線分の逆像からほとんどの点対での内在的な距離の収束を示す。[補題35.1](../papers/sections/strong-convergence-of-distance-differentials.tex) で距離を用いた切断の微分を比較し、[命題37.1](../papers/sections/the-euler-term-for-intrinsic-balls.tex) で距離球の Euler 標数の項を使う。

**等位面上のトーラス作用と固定した一次類。** [トーラスの変化稿定理12.1](../papers/sections/small-period-coordinates.tex) は曲率の拡大極限稿定理129.1の長さの条件で、各積近傍の角座標を平滑化する。周期方向に平均した計量との差は、任意の固定階の微分について第五の長さの任意の正の冪以下となる。[同稿定理20.1](../papers/sections/one-action-along-the-level.tex) は等位面の内側で一つのトーラス作用を構成し、計量を平均したときのスカラー曲率の誤差を抑える。

[定理28.1と系28.2](../papers/sections/uniform-bounds-on-the-base.tex) で、例外を除いた等位面上の商曲面について、内在的な距離球の面積比と格子の変化の二乗積分に一様な上界を得る。従って、同じ一次類を固定したときの長さの対数の勾配も二乗積分で抑えられる。

**等位面のスカラー曲率と格子の変化。** [トーラスの変化稿定理1.1](../papers/sections/torus-variation-setting.tex) は Ricci 平坦 Kähler 三次元多様体の二つの調和関数の等位面に対し、スカラー曲率を発散と誤差の和で表す。値について積分したとき、発散をとる場の二乗積分と誤差の一乗積分は元の二関数の Hessian の二乗積分で抑えられる。[系5.1](../papers/sections/two-slices-with-a-common-error.tex) は多数の球に同時に適用できる条件を与える。

[定理9.1](../papers/sections/area-and-the-energy-of-the-lattice.tex) は曲面上の二次元トーラスの主束に不変計量を仮定して、底の球の面積と格子の変化を抑える。[定理10.1](../papers/sections/a-logarithmic-test-for-the-lattice.tex) と [系11.1](../papers/sections/variations-of-a-fixed-character.tex) はさらに底の距離球の面積に Euclid 平面での値からの下界を置き、固定した一次類の長さの対数の変化を二乗積分で評価する。

## 曲率の拡大極限と整一次類

**二つの整一次類の移動。** [曲率の拡大極限稿定理132.1](../papers/sections/moving-both-characters-of-a-torus.tex) は定理129.1と同じ長さの条件で、一つの等位面の近くにトーラス値写像を与える。各中心のトーラスへの制限は微分同相である。各一次類の微分の長さに対し $A/\operatorname{area}\Sigma$ を掛けると、ファイバー上の調和代表の二乗平均の平方根に一様な相対誤差で一致する。

[補題135.1](../papers/sections/the-cylinder-between-two-small-tori.tex) の円筒で二つの格子を比較し、[補題139.1](../papers/sections/averages-on-the-small-tori.tex) はその上の積分で角座標のずれを処理する。[定理142.1](../papers/sections/derivatives-at-both-lengths.tex) は局所基底で二つの微分に第五、第六の長さをそれぞれ掛けた量とその逆数の任意の有限次数の積分上界を与える。トーラスの変化稿第40節で固定した基底に移る。

**体積比が消える球での曲率評価。** [曲率の拡大極限稿定理122.1](../papers/sections/regularity-with-vanishing-volume.tex) は Picard 数一で三次元以上の Euclid 球に十分近い球を扱う。体積比を $v=r^{-6}\operatorname{vol} B_r$ とすると、任意の $p>2$ に対し $E=r^{-2}\int_{B_r}|\mathrm{Rm}|^2\le\delta(p)v^p$ なら内部で $r^{2+j}|\nabla^j\mathrm{Rm}|\le C_j(p)\sqrt{E/v}$ となる。[命題125.1](../papers/sections/first-exit-in-the-curvature-window.tex) は [枠の展開稿定理1.1](../papers/sections/frame-setting.tex) で得る商の回転を排除して次元を上げる。

[定理129.1](../papers/sections/wide-neighborhoods-of-levels.tex) と [定理130.1](../papers/sections/tori-through-every-level-center.tex) は $\zeta=l/b\ge\rho^\beta$ がある $\beta<7/5$ で成り立てば、例外集合を増やした後の各等位面の各中心でシンプレクティックな二次元トーラスの積近傍を与える。[命題131.1](../papers/sections/comparison-of-the-two-fiber-areas.tex) で直径は $R$ と比較でき、面積は $(1+o(1))U$ となる。正則曲線であることは未証明である。

**第五の長さでの微分評価。** [曲率の拡大極限稿定理111.1](../papers/sections/bounds-for-the-area-weight.tex) は $b=t/B$ を単位とした第五の長さ $\rho=s/b$ と変化の半径 $R$ の比、逆比と $U/A$ を、中心によって異なる半径の球に広げた上で任意の有限次数の積分で抑える。[系120.1](../papers/sections/uniform-bounds-by-small-powers.tex) によりこれらは一様に $\rho^{o(1)}$ である。

[定理121.1](../papers/sections/persistence-of-a-single-character.tex) で $l/s\le\rho^\alpha$ がある $\alpha>0$ について成り立てば、各等位面の近くの一つの整一次類の代表の微分は第五の長さを掛けた後に一つの共通の関数で抑えられ、その任意の有限次数の積分が有界である。

**等位面の整一次類の微分。** [曲率の拡大極限稿定理101.1](../papers/sections/norms-of-the-transported-characters.tex) は定理91.1の二つの場合ともに、局所の整数基底で書いた角座標の微分に $A_i R_i/U_i$ を掛けたものを一様に抑え、二乗平均には正の下界を与える。$A_i$ は共通の二次類の Kähler 面積である。$A_i/U_i$ の正の下界は要らない。

[補題105.1](../papers/sections/the-triangle-for-averaging.tex) の三角形での相殺により、[命題106.1](../papers/sections/flat-constants-for-the-local-characters.tex) は角座標の補正に必要な定数を与える。[補題107.1](../papers/sections/horizontal-correction-of-the-character.tex) で実四座標の一次式を引き、[系110.1](../papers/sections/complex-rotation-of-a-local-period.tex) は複素体積形式との局所的な対の実部と虚部の直交性と長さを求める。

**等位面上での一次類の移動。** [曲率の拡大極限稿定理91.1](../papers/sections/transport-on-a-harmonic-level.tex) は二つの調和関数の例外でない一つの等位面で $q_i=U_i/R_i^2$ を調べる。ある固定した球内の等位面で $q_i\le2\delta$ なら一つ、$q_i\ge\delta$ なら二つの整一次類を、内側の等位面の近傍にとれる。どの中心でもこれらが長さ $R_i$ 以下の閉路を同時に検出する。近傍の幅は局所の $R_i$ の定数倍である。

[命題94.1](../papers/sections/coning-on-the-level.tex) の重心細分で基底変更と角座標の整数のずれを解消する。[命題100.1](../papers/sections/comparison-in-the-overlap-region.tex) は二つの条件が重なる領域での基底変更を制約する。

**変化の半径と短い閉路。** [曲率の拡大極限稿定理82.1](../papers/sections/flatness-between-the-two-radii.tex) は定理44.1の半径と外側の半径の間のどの尺度でも四次元 Euclid 空間とその測度への収束を与える。[定理86.1](../papers/sections/a-lipschitz-torus-radius.tex) は四次元球からのずれを半径で積分し、上からの近似で Lipschitz 定数が零に近づく正の半径 $R_i$ を作る。指定した二つの調和座標の例外的な値を除いた中心で用いる。

[命題87.1](../papers/sections/stationary-ball-volumes.tex) の三つの球の体積から得る $U_i$ は、近い中心で比が一に近づく。[定理89.1](../papers/sections/transverse-area-at-the-change-of-scale.tex) は共通の二次類の Kähler 面積と $U_i$ との比を、失われる二平面の Kähler 角によって表す。[定理90.1](../papers/sections/persistence-of-the-top-character.tex) は $R_i$ の定数倍以下の長さの閉路と、$R_i$ との比が発散する半径の球上でその閉路に一をとる整一次類を与える。$U_i/R_i^2$ に正の下界があれば二組を得る。

**最初に四次元球から離れる半径での分類。** [曲率の拡大極限稿定理81.1](../papers/sections/classification-at-the-first-radius.tex) は、定理44.1の極限を $\mathbb R^4\times T^j$、$j=1,2$ に限る。$T^j$ は平坦なトーラスで、直径は四次元球からのずれの閾値 $\eta$ の一倍以上64倍以下である。二つの調和座標の像の面積が零に近づく例外を除いて使える。閉路が大きい球で独立に残ることまでは示していない。

[定理73.1](../papers/sections/a-circle-in-the-split-five-limit.tex) は平行な特殊ユニタリ構造をもつ閉六次元多様体の列の点付き極限が本質次元五で二本の直線を分裂し、大きい全ての球が一定の精度で四次元球に近いならば、四次元 Euclid 空間と円周の積になることを示す。[補題76.1](../papers/sections/equality-of-transverse-integrals.tex) の等式と [補題77.1](../papers/sections/measure-detected-by-the-integral.tex) の下界から直交因子の球の測度の二次増大を得て、系72.1と [命題80.1](../papers/sections/the-group-in-a-split-five-limit.tex) の群の分類を使う。

**五次元の密度の対数。** [曲率の拡大極限稿定理64.1](../papers/sections/global-test-on-five-limits.tex) は六次元の平行な特殊ユニタリ構造をもつ閉多様体の列の点付き測度つき極限 $Y$ の本質次元が五なら、密度の対数 $W$ は局所 Sobolev 関数であり $\Delta W\ge |dW|^2$、二直線を分裂すれば $\Delta W\ge2|dW|^2$ であることを示す。Xingying Li 命題14.3の試験関数の条件を、[熱核の積分の評価](../papers/sections/density-entropy-without-diameter.tex)、[勾配の階数](../papers/sections/rank-on-noncompact-five-limits.tex) と [切断の除去](../papers/sections/positive-density-integration.tex) で外す。

[系72.1](../papers/sections/parabolic-orthogonal-factor.tex) は $Y=\mathbb R^2\times Z$ で直交因子の測度が $\sum_{j\ge1}4^j/\mu(B_{2^j})=\infty$ を満たせば、$W$ が一定で $Z$ は測度の定数倍を除き非崩壊 $\mathrm{RCD}(0,3)$ であることを示す。

**二方向を分裂する本質次元四の極限。** [曲率の拡大極限稿定理56.1と系56.2](../papers/sections/four-dimensional-limits-with-two-lines.tex) は平行な特殊ユニタリ構造をもつ閉六次元多様体の点付き測度つき極限が本質次元四で $\mathbb R^2\times Z$ と分裂するとき、測度が四次元 Hausdorff 測度の定数倍となり、$Z$ が非崩壊 $\mathrm{RCD}(0,2)$ 空間であることを示す。[三つの交代形式](../papers/sections/three-alternating-limit-tensors.tex) の発散と [命題59.1](../papers/sections/trace-on-a-two-plane.tex) の跡の計算を使う。各点の面積密度は定理55.1の八つの値に限られ、無限遠の面積比が $5/6$ より大きければ平面である。

[定理62.1](../papers/sections/gap-for-a-split-four-limit.tex) により本質次元四以下の同じ分裂をもつ極限では、大きい半径を単位として四次元 Euclid 球に十分近づくなら、極限自体が四次元 Euclid 空間である。[系63.1](../papers/sections/dimension-of-the-first-exit.tex) は三次元への崩壊の集中点の近くで、定理44.1の最初の半径での極限が本質次元五または六となることを示す。

**四次元の平坦な極限でのホロノミー。** [曲率の拡大極限稿定理48.1](../papers/sections/flat-four-dimensional-holonomy.tex) は平行な特殊ユニタリ構造をもつ閉六次元多様体の点付き測度つき極限で、距離と測度が局所的に四次元 Euclid 距離と Lebesgue 測度の定数倍になる連結開集合を考える。そのホロノミーは六次元の特殊ユニタリ作用に延長され、垂直な二平面で共通の非零の離散加法部分群を保つ。Picard 数や体積の下界に条件を置かない。

[熱核の微分の係数](../papers/sections/separated-derivatives-on-flat-patches.tex) には Xingying Li 第18節を用いる。[跡](../papers/sections/trace-at-an-intermediate-time.tex) の [中間値](../papers/sections/a-lattice-from-the-trace.tex) で一つの長さを選び、[垂直な平面の回転](../papers/sections/vertical-holonomy-in-two-dimensions.tex) を制限する。[定理55.1](../papers/sections/flat-cone-angles-on-four-limits.tex) は $\mathbb R^2\times C_\theta$ が点付き極限なら $\theta/(2\pi)\in\{1/6,1/4,1/3,1/2,2/3,3/4,5/6,1\}$ を示す。

**二つの調和座標の分裂が続く半径。** [曲率の拡大極限稿補題38.1](../papers/sections/integral-radius-in-four-dimensions.tex) は四次元 Euclid 球に近い半径 $h$ の球で、局所的な四次類の Poincaré 双対と Kähler 形式のペアリングの絶対値 $A$ を用い、体積に $c A h^4$ の下界を与える。[命題41.1](../papers/sections/projecting-singular-balls.tex) と [定理42.1](../papers/sections/two-levels-and-four-mass.tex) は Cheeger–Naber の特異半径を用い、面積が消える値を除いて二つの座標の分裂が、四次元球から初めて離れる半径の小さい倍数まで続くことを示す。座標の線形変換を許す。

[命題43.1](../papers/sections/concentration-and-outer-class.tex) と [定理44.1](../papers/sections/two-directions-at-first-transition.tex) は三次元極限の集中点にこれを適用する。良い値の上では最初に四次元球から離れる半径 $r$ は $c\sqrt{s l}\le r=o(t)$ を満たし、その単位で二方向が分裂し曲率の二乗積分は消える。[命題45.1](../papers/sections/smallest-transition-radius.tex)、[命題46.1](../papers/sections/tilt-at-first-transition.tex) と [定理47.1](../papers/sections/transition-flat-torus.tex) は非崩壊なら極限が $\mathbb R^4\times T^2$ となることと Kähler 形式の積分の値を示す。崩壊しても二平面が複素直線から離れれば $\mathbb R^4\times S^1$ を得る。

**局所被覆での小さい曲率の二乗積分。** [曲率の拡大極限稿定理28.1](../papers/sections/local-cover-energy.tex) は Picard 数一で平行な特殊ユニタリ構造をもつ射影三次元多様体の開集合の正規被覆で、$\operatorname{vol} B_r\ge v r^6$、$E=r^{-2}\int_{B_r}|\mathrm{Rm}|^2dV\le\epsilon(v)$ なら内側の半径 $r/2$ の球で $r^{2+j}|\nabla^j\mathrm{Rm}|\le C_j(v)\sqrt E$ を示す。閉 $16r$ 球がコンパクトであることを仮定する。

[境界の接続](../papers/sections/relative-chern-integral.tex) を [三次元球面商](../papers/sections/sphere-transgression.tex) 上で積分し、[切り口](../papers/sections/cutting-a-quotient-axis.tex) を動かすと [命題32.1](../papers/sections/axis-energy-cost.tex) により $\mathbb R^2\times(\mathbb R^4/\Gamma)$ への非崩壊の収束で $\liminf E\ge32\pi^3/|\Gamma|$ となる。[接錐](../papers/sections/cones-with-vanishing-energy.tex) をとって [残る錐の分類](../papers/sections/flat-singular-strata.tex) と孤立商の排除を合わせる。[定理36.1](../papers/sections/downstairs-small-energy.tex) は元の球での二乗平均を用いる。[系37.1](../papers/sections/energy-at-controlled-radii.tex) は三次元極限の集中点で、最後の長さ $l$ の固定倍の球上で $l^{2+j}|\nabla^j\mathrm{Rm}|\le C_j D^{-5/2}t^{-3/4}$ を与える。

**被覆内の強擬凸領域と孤立商。** [曲率の拡大極限稿定理22.1](../papers/sections/small-complex-cores.tex) は Picard 数一の滑らかな射影三次元多様体の開集合の正規被覆を扱う。強擬凸領域の中のコンパクトな正次元解析集合が、直径より境界までの距離が大きい部分に収まれば、領域内に [コンパクトな因子](../papers/sections/pulling-back-a-prime-divisor.tex) はない。[四次コホモロジー](../papers/sections/fourth-homology-of-the-domain.tex) は消え、Kähler 形式が境界で完全なら領域は Stein である。

[系25.1](../papers/sections/contact-links-in-covers.tex) では Zhou の Weinstein 充填の障害を使う。[球面商の環状領域](../papers/sections/round-annuli-in-covers.tex) を除くことにより、[定理27.1](../papers/sections/isolated-quotient-limit.tex) は Ricci 平坦で非崩壊のとき、非自明な孤立平坦商の頂点の球への収束を除外する。これは曲率の積分に上界を課さず、被覆の次数を制限しない。

**等位面に沿う極限。** [曲率の拡大極限稿定理13.1](../papers/sections/flat-tube-at-a-level.tex) では二つの調和関数による分裂を仮定する。曲率上界を一つの等位面から距離一未満に限っても、単位球の体積または各固定球での曲率の二乗積分が零に近づけば、この範囲の内部で曲率が消える。[等位面上の上限](../papers/sections/returns-on-a-level.tex) を使い、[法線方向](../papers/sections/flatness-in-normal-directions.tex) に平坦性を伝える。[内在距離](../papers/sections/intrinsic-level-distances.tex) での [指数写像](../papers/sections/exponential-map-of-the-level.tex) を使うと、横方向の極限は [平行移動による商](../papers/sections/subgroup-on-the-level.tex) である。

[定理19.1](../papers/sections/loss-on-a-level.tex) は二つの条件を等位面の上で全ての小半径 $r$ に要求する。一つは行列の変更を許す二方向の分裂、もう一つは $r^{-2}\int_{B_r}|\mathrm{Rm}|^2dV$ の小ささである。曲率を制御できる半径が消えるなら、極限は崩壊し、半径を決める高曲率点は等位面に垂直な方向にある。[系20.1](../papers/sections/location-of-tube-loss.tex) は等位面をその方向へ動かすと半径が一次で減少することを示す。[命題21.1](../papers/sections/projecting-tube-loss.tex) で二番目の条件は小面積の例外を除いて成立する。

**二方向が分裂する曲率の拡大極限。** [曲率の拡大極限稿定理1.1](../papers/sections/split-peak-setting.tex) は平行な $\mathrm{SU}(3)$ 構造をもつ完備六次元多様体で、拡がる球で曲率が有界、単位球の体積が零に近づき、極限が $\mathbb R^2$ を分裂するとき、各固定球で曲率が一様に零に近づくことを示す。指数写像の [帰還写像](../papers/sections/return-maps-on-normal-balls.tex) を [等位面](../papers/sections/fixed-slice-return.tex) 上で調べる。[極限の Killing 場の長さの逆二乗](../papers/sections/transverse-killing-length.tex) は調和であり、[対数勾配の上限](../papers/sections/supremum-over-returns.tex) をとると平行性が従う。

[定理10.1](../papers/sections/quantitative-two-splittings.tex) は $r=|\mathrm{Rm}(p)|^{-1/2}$ の十分大きい固定倍の球での二方向の分裂近似と曲率上界を仮定する。このとき $B_r(p)$ で元の体積による曲率の二乗積分は $c_*r^2$ 以上である。[系11.1](../papers/sections/two-split-content.tex) はそのような球の和集合の二次元内容を抑える。[定理12.1](../papers/sections/curvature-selection-near-tori.tex) は三次元極限での集中点の集合との距離 $b$ に対し $r\le Cb/D$ を与える。点の選び直しで $b/r$ が大きくなる可能性と、分裂近似が失われる可能性がある。

## 商の近似と曲率の集中

**トーラスに共通の整係数の類。** [テンソルの近似稿定理122.1](../papers/sections/symplectic-torus-slices.tex) は本質次元三で、最後の二つの長さの比に条件を置かず、シンプレクティックな二次元トーラスを構成する。[第五の長さでの四つの値](../papers/sections/projection-at-fifth.tex) を同時に選ぶと、[半径ごとの誤差の和](../papers/sections/four-slice-probability.tex) が幾何級数で抑えられ、[最後の円周](../papers/sections/last-model-on-slice.tex) と [逆像の連結性](../papers/sections/circle-on-four-slice.tex) が分かる。[面積](../papers/sections/area-on-four-slice.tex) は $(Q+o(1))V/t$ で、[第二基本形式の二乗積分](../papers/sections/bending-on-four-slice.tex) は $o(l/s)$ となる。[細長い場合の計量](../papers/sections/flat-metric-on-four-slice.tex) と [体積で選んだ点での存在](../papers/sections/four-slices-on-edges.tex) も得る。

[定理131.1](../papers/sections/common-torus-class.tex) はトーラスのホモロジー類を [四次元の球での局所的な類](../papers/sections/regular-ball-class.tex) により [最初の円周の指標](../papers/sections/changing-the-radius.tex) と同定する。[独立な二点](../papers/sections/torus-class-on-edges.tex) を使うと、一つの整係数の類で体積の大半の点を通れる。これらのトーラスへの偏極の制限は全て同じ次数 $n$ をもつ。[局所的な積束の場合](../papers/sections/two-length-class.tex) はその全てのファイバーで同じ類を得る。[系136.1](../papers/sections/torus-near-concentration.tex) は集中点の近くに互いに距離 $s$ 以上のこのようなトーラスを少なくとも $c_*t/s^3$ 個与える。正則曲線の存在は未証明である。

**最後の二つの長さと局所的なトーラスの族。** [テンソルの近似稿定理112.1](../papers/sections/two-length-window.tex) は $s^2/l+Ms^4/l\to0$ の下で、第五の長さ $s$ より大きい半径で二本の閉路が独立に残ることを示す。[五次元での体積の比較](../papers/sections/fifth-sixth-balls.tex) によって [最小の長さでの平坦性](../papers/sections/last-radius-flat.tex) を得て、[曲率の評価](../papers/sections/curvature-in-the-window.tex) を [一定倍の近傍](../papers/sections/regular-neighborhood.tex) に延ばす。[四座標](../papers/sections/smooth-coordinate-lifts.tex) の [ファイバー](../papers/sections/two-torus-levels.tex) は [内在直径が $Cs$ 以下](../papers/sections/fiber-diameter.tex) の二次元トーラスとなる。[系120.1](../papers/sections/two-length-loss.tex) が局所被覆での体積の下界を与え、[系121.1](../papers/sections/degree-and-extended-window.tex) により $s=o(D^{-2}t^{-1/5})$ で仮定が満たされる。

**第五の長さの閉路が残る半径。** [テンソルの近似稿定理101.1](../papers/sections/retained-fifth-characters.tex) は、三次元の極限で最短線の近くの球上に第五の長さでのトーラスの指標を延ばす。[局所四乗上界](../papers/sections/local-heat-fourth.tex) と [同心球の和](../papers/sections/nested-ball-fourth.tex) によって [全中心での体積比較](../papers/sections/profiles-in-small-balls.tex) と [揃った格子](../papers/sections/uniform-fifth-limits.tex) を得る。[複体の細分](../papers/sections/filling-by-subdivision.tex) で [角座標の整数のずれ](../papers/sections/angle-cocycle-on-balls.tex) を消すと [標準基底を与える閉路](../papers/sections/detecting-fifth-loops.tex) が残る。[命題109.1](../papers/sections/two-length-rank.tex) で集中点の集合もこの条件で選べる。第五と第六の長さが同程度なら [定理110.1](../papers/sections/first-loss-length.tex) が二本の閉路の独立性が初めて失われる半径に定数倍の $D^{-4/3}/(1+\log D)$ という下界を与え、[系111.1](../papers/sections/small-scale-regularity.tex) はその内側で半径を単位にした曲率の一様な減衰を示す。

**極限の正則点での曲率集中。** 本質次元三なら、[テンソルの近似稿定理92.1](../papers/sections/geodesic-concentration.tex) は第四の長さ $t_i$ の定数倍の球で曲率の $4/3$ 乗積分が $\exp(c/t_i)$ 以上となる中心の集合 $K_i$ を与える。[最短線の全時刻での評価](../papers/sections/curvature-along-edges.tex) と [二つの周期による通過点](../papers/sections/two-period-hitting.tex) を使い、[異なる長さでの平坦性](../papers/sections/flat-edge-scales.tex) を保って [点を選ぶ](../papers/sections/uniform-hitting-centers.tex)。[命題97.1](../papers/sections/regular-rank-barrier.tex) では大きい半径で短い閉路の階数が二以下、[定理98.1](../papers/sections/rank-at-fourth-length.tex) では $t_i$ と同程度の半径で近くの特定の中心では一以下となる。[命題99.1](../papers/sections/energy-at-hit-points.tex) は $K_i$ 上の確率測度に球の半径の二乗による上界を与える。[第100節](../papers/sections/limit-hitting-measure.tex) により、極限の集合 $K$ の各点は正則で、二次元 Hausdorff 内容が正となり、独立に選んだ二点を結ぶ最短線が正の確率で $K$ に当たる。

**球の普遍被覆での体積と階数。** [テンソルの近似稿命題83.1](../papers/sections/local-power-bound.tex) は Naber–Zhang [定理2.7、補題2.9](https://arxiv.org/abs/1412.1326v2) と [正の内容を残す接錐](../papers/sections/tangent-content.tex)、[三本の直線の分裂](../papers/sections/three-lines-regularity.tex) で指数二未満の局所評価を導く。[補題86.1](../papers/sections/local-covering-volume.tex) が重複度を比較し、[命題87.1](../papers/sections/covering-length-moment.tex) で元の球の曲率の積分を被覆での体積下界が成り立つ長さの負の冪に移す。$b_3$ が有界で原始次数が発散すると、[定理88.1](../papers/sections/covering-volume-divergence.tex) により確率質量が $a^{14/5}/(1+|\log a|)^{1+\epsilon}$ を超える領域の近くで、半径 $2a$ から一まで一様に局所被覆の体積比が消える。[命題89.1と系89.2](../papers/sections/covering-rank-criterion.tex) は同じ領域で短い閉路の群の階数が最大にならないことを示す。[定理90.1](../papers/sections/covering-length-interval.tex) は閉区間の場合に固定半径で全中心にこの条件を課し、[定理91.1](../papers/sections/covering-length-three.tex) は本質次元三のとき多数の離れた球で指数関数的に小さい半径まで体積比を抑える。

**曲率の $7/5$ 乗平均。** [テンソルの近似稿定理63.1](../papers/sections/surface-seven-fifths.tex) は二次元極限で曲率の $7/5$ 乗平均が有界ならば、極限が面積の定数倍を測度とする平坦軌道体であることを示す。[熱流](../papers/sections/surface-tensor-inputs.tex) と [枠成分の収束](../papers/sections/surface-rough-components.tex) を使い、[接続](../papers/sections/lower-surface-connection.tex)、[微分の二乗積分](../papers/sections/lower-energy-recovery.tex)、[法線の検出](../papers/sections/lower-normal-detection.tex)、[定理69.1](../papers/sections/lower-surface-density.tex) の密度一定性を得る。[二つの四乗上界](../papers/sections/surface-fourth-powers.tex) と [三次形式の部分積分](../papers/sections/lower-cubic-pairing.tex) で [定理72.1](../papers/sections/lower-surface-vanishing.tex) の消滅を得た。[円板への帰着](../papers/sections/lower-orbifold.tex) の後、[跡の微分](../papers/sections/surface-odd-gradient.tex) と [流束](../papers/sections/surface-flux-low.tex) で格子の保存を示し、[測度](../papers/sections/surface-low-weights.tex) と [体積比](../papers/sections/surface-low-volumes.tex) で [第一の円周](../papers/sections/surface-first-mark.tex) を決める。[経路](../papers/sections/surface-low-paths.tex) で [指標の符号](../papers/sections/surface-low-signs.tex) を比較して [定理81.1](../papers/sections/surface-low-graph.tex) で円板を排除した。従って $b_3$ 有界、原始次数発散の列では、[定理82.1](../papers/sections/seven-fifths-divergence.tex) により指定した変形点で直径一の曲率の $7/5$ 乗平均は発散する。同系82.2は大きい曲率が必要な半径の範囲と質量を与える。

**第一の長さでの局所下界。** 閉区間に崩壊する列では、[枠の展開稿定理120.1](../papers/sections/interval-many-balls.tex) により、任意の $\eta>0$ に対しある $R\ge1,\delta>0$ があり、質量 $\eta$ 未満の例外を除いた全ての中心で、半径 $Rr_i$ の球における $(r_i^2|\mathrm{Rm}|)^{7/5}$ の平均が $\delta$ 以上である。[交換子の局所化](../papers/sections/twist-localization.tex) と [調和テンソルの微分](../papers/sections/zero-offset-harmonic.tex) により、[多数の中心](../papers/sections/first-local-centers.tex) での小ささから [正則部分の格子](../papers/sections/local-lattice-transfer.tex)、[高さの帯](../papers/sections/interval-low-cones.tex) と [同時反転](../papers/sections/interval-low-sign.tex) の比較ができる。[第四の長さ](../papers/sections/fourth-low-sum.tex) まで半径の $3/10$ 乗を使って足し、[二つの周期](../papers/sections/local-interval-periods.tex) を比較した。[系129.1–2](../papers/sections/interval-curvature-measure.tex) は任意の正の割合をもつ集合を中心とする定数倍の $1/r_i$ 個の互いに素な球と、区間の極限測度の絶対連続性を与える。

**接続を変えた熱核の跡。** [枠の展開稿定理111.1](../papers/sections/lower-twist-target.tex) は有限群に沿って接続を変えたとき、曲率の $7/5$ 乗と枠の微分の $14/5$ 乗を使って、熱核の跡の振動を熱時間の平方根と球の半径の比によらず抑える。[核の列](../papers/sections/kernel-column-family.tex) をまとめ、[空間と時間の不等式](../papers/sections/column-weighted-energy.tex) から [勾配が大きい部分](../papers/sections/column-parabolic-cut.tex) と [切断の動く部分](../papers/sections/column-transition.tex) を抑える。[交換子](../papers/sections/twist-moving-cut.tex) で [短い熱時間](../papers/sections/small-kernel-rows.tex) から出る因子は $s^{-1/2}$ であり、[対角での随伴](../papers/sections/lower-twist-diagonal.tex) と合わせて [系119.1](../papers/sections/lower-twist-oscillation.tex) の中央値の比較を得る。

**長さの二乗を用いた評価。** [枠の展開稿定理107.1](../papers/sections/norm-square-test.tex) は、[二つの指数](../papers/sections/two-tensor-exponents.tex) をまとめて、テンソルの勾配には $14/5$ 乗、関数の Hessian には $8/3$ 乗の重みなしの上界を与える。後者では $|df|+|d\Delta f|$ が有界であればよく、極限双対性稿定理179.1で用いた $\int|\nabla^2\Delta f|$ の上界は不要である。[二階微分の分布](../papers/sections/tensor-weak-endpoint.tex) と [高い側の評価](../papers/sections/local-tensor-recovery.tex) を使い、[同稿定理110.2](../papers/sections/tensor-gradient-convergence.tex) で定理99.1の商上の滑らかなコンパクト台の同変テンソルを近似し、一階の誤差を $L^{14/5}$ で、二階の誤差を弱 $L^{7/5}$ で零に近づける。

**Kähler 三次元での枠の展開。** [枠の展開稿定理99.1](../papers/sections/seven-fifths-setting.tex) は、基点の単位球で規格化して各固定球の $\int|\mathrm{Rm}|^{7/5}\,dm_i\to0$ を仮定し、実六次元の閉 Ricci 平坦 Kähler 多様体の極限をユークリッド運動群の閉部分群によるユークリッド空間の商として表す。[二種類の対称化](../papers/sections/tensor-complex-projection.tex) と [階数一の部分での消滅](../papers/sections/rank-one-gradient.tex) を使って [重みを残した勾配評価](../papers/sections/weighted-tensor-heat.tex) を得る。[高い切断での二階微分](../papers/sections/heat-high-level.tex) を抑え、[同稿定理104.1](../papers/sections/cutoff-commutator.tex) と [系105.1](../papers/sections/seven-fifths-quotient.tex) で熱流と微分の交換および座標の勾配を回復する。定理96.1の曲率の指数の変更は含まない。

## 三次元を仮定した中間結果

**曲率の $4/3$ 乗と Hessian の $8/3$ 乗。** [極限双対性稿定理179.1](../papers/sections/four-thirds-curvature.tex) は閉 Ricci 平坦 Kähler 三次元多様体で、確率体積測度を使い $|du|+|\Delta u|+|d\Delta u|\le L$、$\int|\nabla^2\Delta u|\le L$ として
$$ \int|\nabla^2u|^{8/3}\le C_L\left(1+\int|\mathrm{Rm}|^{4/3}\right) $$
を示す。[型ごとの射影](../papers/sections/kahler-hessian-symbol.tex) と [実の全対称化](../papers/sections/two-hessian-projections.tex) を比較し、[三乗の跡による発散の補正](../papers/sections/corrected-hessian-divergence.tex) を行う。[同稿命題181.1](../papers/sections/four-thirds-derivative.tex) は三階の微分に弱 $L^{4/3}$ 評価を与える。[定理180.1](../papers/sections/four-thirds-balls.tex) は選んだ変形点で本質次元三ならば、離れた少なくとも $c_*/t^2$ 個の半径 $Rt$ の球の各々で $|\mathrm{Rm}|>\exp(a/t)$ の部分に曲率の $4/3$ 乗積分が $\exp(a/t)$ 以上必要になることを示す。$t$ は直径一での第四の長さ。従って本質次元三では $4/3$ 乗平均が発散する。

**一つの球の中で必要な高さの数。** [極限双対性稿定理174.1](../papers/sections/many-hessian-levels.tex) は、選んだ変形点で本質次元三のとき、第四の長さ $t$ の定数倍の互いに素な球を $c_0/t^2$ 個以上選び、各球で一つの熱試験の Hessian の長さ $T$ が $2^\ell\le T<2^{\ell+1}$ となる範囲が少なくとも $c_0/t$ 個必要となることを示す。添字は有限個から選び、各 $i$ で全ての球に共通である。$M=\min\{1/s,\sqrt{\mathcal B}\}$、$J=1+\log^+(tM)$ とすると、$\exp(a_0/t)\le 2^\ell<M$ で、各範囲の二乗積分は $c_0^2t/J^2$ 以上となる。[同稿定理175.1](../papers/sections/lorentz-hessian.tex) は $\|T\|_{2,1}\ge c_*/\sqrt t$、任意の $p>1$ で $\int T^2\log^p(2+T)\,dm\ge c_p/t^p$ を与える。[Bochner 公式による一次平均への帰着](../papers/sections/linear-motion-cost.tex)、[指示関数での和](../papers/sections/dyadic-motion-levels.tex)、[局所条件](../papers/sections/local-level-cost.tex) を使う。

**三次元の極限における第一の円周と次数。** [極限双対性稿定理168.1](../papers/sections/exclude-tilted-circle.tex) は第一の円周の方向が $-J\xi$ であることを示す。$\xi$ は水平三平面内の複素直線の単位法線である。[同稿定理169.1](../papers/sections/normal-circle-degree.tex) と [系170.1](../papers/sections/three-collapse-consequences.tex) は、選んだ変形点で本質次元三なら
$$ c_i\to\infty,\qquad d_i\ge c_*D_i^{12}/N_i^3,\qquad N_i=\min\{\log(2+c_i),\log(2+D_i)\} $$
を与える。$b_3=4$ を含み、整三次類の第一極小値の下界や特異集合の次元条件は要らない。第四と第五の長さに $s_i\le t_i\exp(-a/t_i)$ が必要であり、整四次類と偏極の正の交叉数 $n_i$ に対して $d_i\asymp n_i^3D_i^{12}t_i^3$、$c_i/n_i\ge t_i^{-1}\exp(a/t_i)$ となる。定数は列に依存してよい。同稿定理154.1の重み付き二乗評価と定理164.1の対数平均から [二本の勾配が残る点](../papers/sections/rank-two-precise-trace.tex)、[密度の小さい部分での費用](../papers/sections/weighted-cutoff-cost.tex)、[発散の延長](../papers/sections/critical-product-trace.tex) を経て、同稿定理148.1の第二の場合を排除し、同稿定理147.1を使う。以下の傾いた円周についての結論はこの背理法の中間結果である。

**勾配が一本残る点での密度の減少。** [極限双対性稿定理164.1](../papers/sections/sublinear-log-density.tex) では、熱試験の Gram 成分と水平 Kähler 形式の値が精密値をもち、後者が全て零で一本の勾配は残る点で、密度の対数平均が $o(\log(1/r))$ となることを示した。特に任意の $a>0$ で球内の $w<r^a$ の部分の割合は半径の正の冪以下の定数倍となる。二次元に落ちた拡大で [二つの跡の二乗](../papers/sections/missing-trace-energy.tex) を Bochner 公式で抑え、[一次元の端での積分](../papers/sections/interval-log-derivative.tex)、同稿定理159.1、[半径による三つの場合](../papers/sections/three-scale-alternatives.tex) と [隣接する半径での差の和](../papers/sections/shifts-of-log-averages.tex) を使う。

**回転の固定点と一点での勾配の値。** [極限双対性稿定理159.1](../papers/sections/no-full-transverse-tangent.tex) は、熱試験の組による水平 Kähler 形式の値が全て零で一本の勾配が残る点で、三次元のままその勾配の横方向成分が零に近づく拡大を排除した。[二つの Hessian の熱核による評価](../papers/sections/heat-bracket-transfer.tex) により [拡大の基点が回転の共通固定点となること](../papers/sections/fixed-point-at-a-single-center.tex) を導く。Bruè–Deng 定理1.3、[固定点の近くの周期](../papers/sections/periods-near-fixed-points.tex) と [単位速度の流れに対する矛盾](../papers/sections/unit-speed-obstruction.tex) を使う。この点での熱試験の精密値を仮定し、特異集合に載せた測度の増大率を仮定しない。

**傾いた円周での二乗可積分性。** [極限双対性稿定理154.1](../papers/sections/tilted-square-integrability.tex) では定理148.1の第二の場合に、最初の円周の指標 $\lambda$ の垂直な複素直線への射影 $\lambda_{\mathcal W}$ が二乗可積分であることを示した。実際には $w|\lambda|$ の正の冪も掛けられる。定理146.1により二を超える冪は全て不可積分である。[第二の指標の修正](../papers/sections/tilted-covectors.tex) を用いて、[回転した勾配の積分公式](../papers/sections/rotated-path-rule.tex) と [二方向の微分](../papers/sections/tilted-derivatives.tex) を組み合わせ、[二つの線型条件](../papers/sections/two-projection-defects.tex) によるノルムの減少を [Poisson 方程式の補正](../papers/sections/rotated-correction.tex) に使った。

**三次元の極限での次数と第四の長さ。** [極限双対性稿定理148.1](../papers/sections/three-degree-threshold.tex) は、選んだ変形点で三次元に崩壊すれば $D^{3/2}t\to\infty$、$d/D^{15/2}\to\infty$ となることを示す。$t$ は直径一での第四の長さ。[定理146.1](../papers/sections/first-circle.tex) は最初のトーラスが円周で交叉数の規格化極限が非零になることを示す。円周の方向が $\mathbb R\nu$ の場合は [定理147.1](../papers/sections/second-angular-rank.tex) が第五の長さで二つの独立な周期を与え、$c\to\infty$、$d\ge c_*D^{12}/\min(\log(2+c),\log(2+D))^3$。残る場合は $D^3t\lambda_1\to0$、$\liminf\lambda_2>0$ であり、角座標の指標の $\mathcal W$ 成分は弱二乗に属し、二乗を超えるどの冪でも可積分ではない。[交代形式の発散](../papers/sections/transverse-divergence.tex)、[積の消える集合の切断](../papers/sections/vanishing-product-cutoff.tex)、[横方向の熱試験](../papers/sections/global-angular-trace.tex) による。定理142.1、定理134.1、定理114.1および各節に記載した外部結果を用いる。

**横方向の原始関数の境界値。** [極限双対性稿定理142.1](../papers/sections/vanishing-on-faces.tex) では、三つの勾配の枠の外で、横方向の原始関数 $u$ と熱試験の勾配の長さとの積が消えることを示した。対象は $m(B_s)/s^p$ で球上の質量を抑えた測度で $0<p<2$。[終端をもつ座標の移動](../papers/sections/transverse-caps.tex) を Xingying Li 第17.3節の方程式に加えて [半空間への拡大がある点での消滅](../papers/sections/half-space-primitive.tex) を得る。[枠上の符号](../papers/sections/signed-transverse-primitive.tex) を取り、[二本の分裂方向による分類](../papers/sections/two-splittings.tex) と同稿定理126.1を用いる。極限空間の向き付け可能性や半空間の一定密度を仮定しない。

**密度の減少指数と次数。** 本質次元三で $E(a)$ を、角座標の障害となる集合 $F_\epsilon$ のうち熱試験の全勾配の長さの精密値が零で、密度の球上の上限の下極限指数が $a$ 以下の部分とする。[極限双対性稿定理136.2](../papers/sections/zero-rank-orders.tex) と [系137.2](../papers/sections/one-gradient-decay.tex) で、$\dim_{\mathrm H}E(1/(\sqrt{21}-1))<2-1/(\sqrt{12}-1)+2\epsilon$ なら $d\ge c_*D^{15/2}$、$\dim_{\mathrm H}E(1/2)\le3/2$ なら $c\to\infty$、$d\ge c_*D^{12}/\log^3(2+c)$ を示した。[直交する二つの指標](../papers/sections/two-orthogonal-characters.tex) が使える場合、[弱型評価](../papers/sections/trace-endpoint.tex) により [弱 $2\sqrt2$ 乗と弱 $2\sqrt3$ 乗](../papers/sections/weighted-angular-endpoints.tex) を得る。[混合した冪](../papers/sections/mixed-angular-powers.tex) は $|\alpha|^q w^{-p(q)}$ が弱一乗となる $p(q)=q-1+\sqrt{9-3q^2/4}$ を与える。同稿定理126.1、熱流による距離関数の近似と Poisson 方程式を使用。

**全ての熱試験の勾配が消える部分への集中。** 本質次元三で、熱試験の勾配の複素直線への射影が二方向を張らない集合に集中し、$\lambda(B_s)\le C m(B_s)/s^p$、$0<p<2$ を満たす有限正測度を考える。[極限双対性稿定理126.1](../papers/sections/zero-rank-setting.tex) は、この測度に関してほとんど至る所で全ての試験の勾配の長さの精密値が零となることを示す。[測度と分裂座標の拡大](../papers/sections/moving-splitting-gradient.tex)、[回転した流れ](../papers/sections/rotated-splitting-flow.tex)、[熱試験で検出した固定点](../papers/sections/limits-of-heat-brackets.tex)、[曲面上の固定点の孤立性](../papers/sections/fixed-points-on-surfaces.tex) を使う。外部入力は同稿定理125.1のほか Xingying Li 命題10.3の証明と Bruè–Deng [定理1.3](https://arxiv.org/abs/2606.19189v1)。[同稿系131.2](../papers/sections/vanishing-of-all-tests.tex) では、Hausdorff 次元 $3/2$ 以下の集合の外で一本以上の勾配が残るなら $c\to\infty$、$d\ge c_*D^{12}/\log^3(2+c)$ が従う。

**一本の勾配と拡大極限の本質次元。** 本質次元三で水平三平面に複素直線があり、対数密度の球平均が負の無限大に向かう点を考える。熱試験 $v$ の勾配の長さの精密値が正で $r^2\operatorname{Av}_{B_r}|\mathcal S(v)|^2=O(r^{2a})$、$a>0$ とする。[極限双対性稿定理125.1](../papers/sections/persistence-of-dimension.tex) は、この点の全ての拡大極限が直線と本質次元二の空間の積になることを示す。$\mathcal S$ は持ち上げた Hessian の弱極限である。[横方向の成分と密度の積](../papers/sections/weighted-transverse-component.tex) の微分と [中央値](../papers/sections/logarithmic-balls.tex) により、[横方向の成分が消える](../papers/sections/normal-decay.tex) ことも得る。二次元に落ちる場合の [跡の計算](../papers/sections/lost-horizontal-trace.tex) と [対数平均の変化](../papers/sections/logarithmic-dimension-drop.tex) を使う。Xingying Li 第9、11、18、20節、RCD 空間の分裂と一次元の分類に依存する。

**三次元に必要な次数の下界。** 指定した変形点で本質次元三とする。$t,s$ を直径一での第四、第五の長さとすると、[極限双対性稿定理117.1](../papers/sections/fifth-intersection.tex) と [定理118.1](../papers/sections/cubic-diameter.tex) により
$$s\le C d^{1/3}/D^4,\qquad d\ge c_*D^3/t^3,\qquad d/D^3\to\infty.$$
さらに $N_*=\min(\log(2+c),\log(2+D))$ として $d=o(D^{12}/N_*^3)$ なら $\lambda_1=o(d^{1/3}/D^4)$。最初の角方向で偏極を検出できないとき、[第二の指標を射影して運び](../papers/sections/second-vertical-character.tex)、[第五の長さまでの管](../papers/sections/tube-at-fifth-length.tex) から整四次類を作る。Xingying Li 第9–10、18、20節と同稿定理103.2、114.1を使う。

**三次元における $D^{15/2}$ と第一極小値。** 指定した変形点で本質次元三とする。$N_*=\min(\log(2+c),\log(2+D))$ ならば、[極限双対性稿定理114.1](../papers/sections/shorter-minimum.tex) で
$$d=o(D^{12}/N_*^3)\quad\Longrightarrow\quad\lambda_1=o(D^{-3/2}+d^{1/3}D^{-4}).$$
従って $\liminf D^{3/2}\lambda_1>0$ ならば $d\ge c_*D^{12}\min(\lambda_1^3,N_*^{-3})$、$d/D^{15/2}\to\infty$ である。[同稿定理106.1](../papers/sections/bracket-and-lengths.tex) は、第四から第六の長さを $t,s,v$ として、垂直な括弧が正の測度の部分で非零ならば $v\le Cts$ を示す。[三座標の値の選択](../papers/sections/fixed-level.tex) で得る [円周束](../papers/sections/vertical-circle.tex) の上で [Euler 数と三形式の積分](../papers/sections/fibre-wedges.tex) を比較し、[値に関する平均](../papers/sections/fibre-averaging.tex) と [中心に関する平均](../papers/sections/bracket-vanishing.tex) で弱極限の括弧を得る。Xingying Li 第9–10、18、20節と短い整三次類稿の近似を用いる。

**閉区間以外での直径と次数。** [極限双対性稿定理105.1](../papers/sections/diameter-branches.tex) は指定した変形点で $N=\log(2+c)$ として、本質次元二・三で
$$d=o(D^{12}/N^3)\quad\Longrightarrow\quad \lambda_1=o(D^{-1}+d^{1/6}/D^2)$$
を示す。$\liminf D\lambda_1>0$ なら $d\ge c_*D^{12}\min(\lambda_1^6,N^{-3})$ であり、$\liminf\lambda_1>0$ なら $c\to\infty$ である。三次元の最初の角が指定の一本なら、$tJ\to0$ のとき [定理104.1](../papers/sections/fifth-spacing.tex) で第五の長さ $s$ に対し $\lambda_1=o(\sqrt V/s)$ が必要である。$J=1+\log^+\min(t/s,t\sqrt{1+D^4 c/d^{1/3}})$。二次元では [短い整三次類稿定理90.2](../papers/sections/last-curvature.tex) と [同稿系91.3](../papers/sections/surface-chern.tex) を用いる。

**垂直な括弧の位置。** 本質次元三で [極限双対性稿定理103.2と系103.3](../papers/sections/angular-bracket-image.tex) は垂直な括弧の像が $\mathbb R\nu$ に入るとき、最初の角はその直線であり、括弧が零になることを示す。第五の長さで二つの実一次独立な極限の周期が得られ、$tJ$ に正の下界があり $c\to\infty$ である。小球の質量に追加条件を課さない。[指標の弱二乗評価](../papers/sections/weak-angular-bound.tex) と [密度の切断](../papers/sections/density-test.tex) に [Xingying Li 第22節と補題23.2](https://hexagonmath.org/2612.03531v2) の跡と Poisson 方程式の議論を用いる。

**三次元の第一極小値と閉区間への帰着。** 指定した変形点の三次コホモロジーの Hodge ノルムの第一極小値を $\lambda_1$ とする。[極限双対性稿定理100.1と系100.2](../papers/sections/fourth-minimum.tex) は本質次元三で第四の長さを $t$ とすると、最初のトーラスが水平面の複素直線の直交補方向を $J$ で移した一本の場合を除き、$D^3t\lambda_1\to0$、$D\lambda_1\to0$ を与える。[定理99.1](../papers/sections/angular-spacing.tex) では一つの原始指標から来る周期の閉群が実直線の全体になる。[補題96.1](../papers/sections/regular-heat-paths.tex) で熱試験の勾配による流れを用い、[系97.2](../papers/sections/scalar-path-rule.tex) で各指標の可積分性を示し、[補題98.1](../papers/sections/cylinder-characters.tex) で円筒の二つの関数のヤコビアンを積分する。二次元の [短い整三次類稿定理34.1](../papers/sections/diameter-power.tex) と合わせて、$d=O(D^6)$ かつ $\liminf D\lambda_1>0$ なら長さ一の閉区間だけが残る。密度の下界も曲率の積分の上界も課さない。

**全ての候補で曲率の $3/2$ 乗平均が発散。** $b_3$ が有界で原始次数が発散し、[極限双対性稿系29.2](../papers/sections/one-phase.tex) の変形点を選ぶとする。[テンソルの近似稿定理62.1と系62.2](../papers/sections/curvature-mean-divergence.tex) は、直径一での曲率の $3/2$ 乗平均が無限大に発散することを示す。一次元は [枠の展開稿定理96.1](../papers/sections/interval-contradiction.tex)、三次元は [極限双対性稿定理74.3](../papers/sections/curvature-obstruction.tex) を用いる。以下の二次元での候補の分析は背理法の途中である。[テンソルの近似稿補題56.1](../papers/sections/short-controlled-paths.tex) と [命題58.1](../papers/sections/last-regular-centre.tex) で反射の手前まで積分を抑えて進む。[命題59.1](../papers/sections/sign-between-first-and-second.tex) と [命題60.1](../papers/sections/link-around-reflection.tex) で短い閉路に沿って第二の指標を反転させる。[定理61.1](../papers/sections/reflected-graph-sum.tex) では水平変位の寄与が帰りに加算され、定理55.1に反する。Betti 数だけからこの曲率積分の上界を導く問題は未解決である。

## 二次元極限の密度とテンソルの近似

**第二の指標を運ぶ経路の条件。** [テンソルの近似稿補題47.1](../papers/sections/two-angular-periods.tex) で、二つの整三次類のノルムの上界をそれぞれ $\sqrt V/r$、$\sqrt V/(ru)$ の定数倍とすると、同じ規格化で周期の面積は消える。[補題48.1](../papers/sections/second-torus-graph.tex) は辺で反射が符号を替える指標と水平変位の組合せが非零となる経路の組を極限で与える。[第49–52節](../papers/sections/curve-control-measure.tex) は近似列の経路上の集中と角座標を扱う。[補題53.1](../papers/sections/integral-transgression.tex) で角と三座標を移動して整三次類を作り、[命題54.1](../papers/sections/path-period-control.tex) で調和射影のノルムと周期の虚部を評価する。[定理55.1](../papers/sections/second-path-criterion.tex) は近似列で所定の条件を満たす経路の水平変位の和が消えることを示す。

**最初のトーラスは複素直線内の円周。** [テンソルの近似稿定理37.1](../papers/sections/first-angular-obstruction.tex) で、水平面 $\mathcal H$ とその $J$ 倍に直交する複素直線を $\mathcal W$ とすれば、$E_1\subset\mathcal W$、$\dim E_1=1$、$E_2\subset J\mathcal H$、$u=o(r)$。下記の変形点と曲率の $3/2$ 乗平均の上界を用い、四つの長さの間に追加条件を課さない。[命題38.1](../papers/sections/balanced-flat-graph.tex) で辺に終点を置く係数付き経路を選び、[命題40.1](../papers/sections/uniform-first-scale.tex) で最初の長さでの全ての中心を比較する。[命題44.1](../papers/sections/first-intersection-step.tex) と [定理45.1](../papers/sections/transport-angular-path.tex) で経路に沿う閉二形式を作る。Kähler 形式の二乗との交点数と三つの台の比較により $E_1$ の $J\mathcal H$ 成分を排除し、[第46節](../papers/sections/first-direction-in-line.tex) で整三次周期による制限と合わせる。

**二つの曲率積分と指数二の障害。** 下記の変形点で、曲率の $3/2$ 乗平均が有界なとき、[テンソルの近似稿補題29.1](../papers/sections/two-curvature-measures.tex) の規格化前の曲率の二乗積分は $O(D^{-2})=o(u)$ である。ここで $r\ge u\ge s\ge v$ は直径一と同程度の二つを除く長さである。[定理31.1](../papers/sections/marked-ball-volumes.tex) で熱核から拡大した球の質量と平行移動を比較し、[命題32.1](../papers/sections/first-slice-at-edge.tex) と [命題34.1](../papers/sections/second-slice-at-edge.tex) で一座標と二座標の値を選ぶ。[定理35.1](../papers/sections/free-critical-involution.tex) は長さの比の条件の下で半周期の移動を示す。[定理36.1](../papers/sections/orthogonal-critical-edges.tex) により三角形または内点の錐角が $2\pi/3$ なら $\liminf (rs)^{1/3}\log(s/v)>0$ が必要である。

**辺の反射と垂直格子。** [テンソルの近似稿命題22.1](../papers/sections/critical-translation-data.tex) と [定理27.1](../papers/sections/edge-flux-lattice.tex) は、曲率の $3/2$ 乗平均に上界がある二次元への崩壊で、各尺度の平行な垂直格子が直線の辺の反射で保たれることを示す。接続を変えた熱核の二つの成分の差に法線を掛け、[補題24.1](../papers/sections/odd-twisted-trace.tex) で微分の一乗平均を評価する。[補題25.1](../papers/sections/translation-trace-limit.tex) と [命題26.1](../papers/sections/edge-trace-inside.tex) は内点での極限を同定する。変形点の選択を加えると、[命題28.1](../papers/sections/critical-lattice-directions.tex) により、平行でも直交でもない二辺があれば第二の長さの段に $J$ を掛けた水平面全体が現れ、少なくとも一方で接線の $J$ 倍への格子の射影がその直線上の格子の指数二の拡大になる。

**三次形式の消滅と円板の候補。** 同じ曲率の仮定の下で、[テンソルの近似稿定理10.1](../papers/sections/vertical-derivative-cubic.tex) は枠の曲率と垂直な接続の消滅を示す。[補題11.1](../papers/sections/vertical-integration.tex) は垂直な微分を含む場合に積分内で微分を交換する。[定理12.1](../papers/sections/cubic-integration.tex) で三次形式を部分積分し、[定理15.1](../papers/sections/cubic-heat-energy.tex) で熱流から微分の二乗上界を得る。[定理17.1](../papers/sections/critical-flat-surface.tex) で有限個の錐点を除く平坦性を得て、[定理18.1](../papers/sections/heat-on-plane-cones.tex) で錐の最初の角のモードを六次元で滑らかにして成長の次数が整数となることを示す。[命題20.1](../papers/sections/tangent-plane-group.tex) が接錐の射影を与える群を同定する。$b_3$ 有界で $d_i\to\infty$、下記の変形点を選ぶと、[定理21.1](../papers/sections/critical-orbifold-disc.tex) の八種類の円板だけが残る。

**半平面を含むときの密度。** 本質次元二で直径一の曲率の $3/2$ 乗平均が有界なら、[テンソルの近似稿定理1.1](../papers/sections/limit-tensor-setting.tex) により極限の測度は面積の定数倍である。変形点の選択も第三 Betti 数の上界もこの命題には要らない。[補題3.1](../papers/sections/limit-tensor-smoothing.tex) で規格化した微分の二乗積分を評価し、[定理4.1](../papers/sections/tensor-energy-recovery.tex) で微分の一乗近似から二乗積分を保つ近似に移る。[命題6.1](../papers/sections/second-jet-detection.tex) は二つの Hessian を共通の長さで割って法線方向を検出する。[定理8.1](../papers/sections/surface-projector-lift.tex) で水平射影にこの近似を適用し、[第9節](../papers/sections/critical-surface-density.tex) で微分を交換する。

## 枠の上での熱流

**曲率の二乗平均の発散。** $b_3$ が有界で原始次数 $d_i\to\infty$ と仮定する。[枠の展開稿定理98.1](../papers/sections/diameter-curvature.tex) により、[極限双対性稿系29.2](../papers/sections/one-phase.tex) の変形点で $D_i^4 c_i/d_i^{1/3}\to\infty$、すなわち $d_i=o(D_i^{12}c_i^3)$ である。$b_3=4$ も含む。同じ点でこの曲率量が有界なら原始次数は有界である。曲率の上界を Betti 数から得ることは未解決である。

**閉区間のときの下界。** 直径一で閉区間に収束する場合、[枠の展開稿定理96.1](../papers/sections/interval-contradiction.tex) が $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i$ に正の下界を与える。[系97.1](../papers/sections/interval-curvature.tex) で $d_i\le C(r_iD_i)^{12}c_i^3$ と $\liminf r_iD_i>0$ を得る。以下の区間の必要条件はこの下界の背理法の中間段階である。[補題89.1](../papers/sections/fourth-torus-setting.tex) と [命題95.1](../papers/sections/fourth-angles.tex) で、第四の格子の同じ指標から、正の倍率を除き $i$ 倍の関係にある極限周期を得る。[補題90.1](../papers/sections/two-selected-coordinates.tex) で二座標を選んで [定理91.1](../papers/sections/fourth-marked-volume.tex) の小球の和を抑え、[定理94.1](../papers/sections/fourth-rectangle.tex) で長い閉路と第三の円周の積を使う。

**反射による区間の第三の方向。** 下記の条件の下で、[枠の展開稿定理88.1](../papers/sections/third-is-normal.tex) は $r_i\gg u_i\gg s_i\gg t_i$ と、最初の四方向が向きを除いて $e,z,Jz,Je$ になることを示す。従って $d_i\ge cD_i^{12}(r_i u_i s_i)^3$、$d_i/D_i^{6/5}\to\infty$。[定理78.1](../papers/sections/oscillation-sign-decay.tex) は同時反転する勾配の積の振動を制御し、[定理81.1](../papers/sections/regularity-down-to-third.tex) で二座標を第三の長さまで保つ。[命題83.1](../papers/sections/end-to-end-coordinates.tex) は両端の平行移動のずれを含めて長い平坦な商を作る。その円環により [命題87.1](../papers/sections/one-long-period.tex) で第一の方向を外した周期が得られる。ここで $d_i$ に対する不等式は下界である。

**錐点のある球面の排除。** 直径一で閉区間に収束し、下記の変形点の条件と $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i\to0$ が成り立つとする。[枠の展開稿定理73.1](../papers/sections/slower-interval.tex) で $u_i=o(r_i)$ かつ $s_i=o(u_i)$。最初のコンパクト因子は選んだ中心で円周の反射による閉区間となる。[命題64.1](../papers/sections/third-marked-volume.tex) で第三の長さまで球を比較する。[補題69.1](../papers/sections/prism-on-cap.tex) で錐点を囲む鎖の和の完全性を示し、[定理71.1](../papers/sections/constants-with-caps.tex) で角の微分を貼る。[定理72.1](../papers/sections/wedge-on-cap.tex) により、第三の長さで $Je$ が現れるならば初めの二方向は複素直線を張る。反射の場合も [命題65.1](../papers/sections/third-full-rotation.tex) により第三の格子が反射で保たれる。曲率の追加仮定なしに、$r_i$ と $u_i$ または $u_i$ と $s_i$ が同程度なら [系73.2](../papers/sections/slower-interval.tex) の下界が必要になる。

**反射による閉区間の両端。** 下記の区間への崩壊と変形点の条件で $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i\to0$ とする。[枠の展開稿定理63.1](../papers/sections/two-reflected-directions.tex) は、一次元の反射の場合も $s_i=o(u_i)$、初めの二方向は $\langle e,Je\rangle^\perp$ に入ることを示す。[定理53.1](../papers/sections/volume-through-cones.tex) では選んだ高さで、次の長さまで正則点と固定点の球の体積比に下界 $1/|H|$ を得る。[定理55.1](../papers/sections/nearest-axis.tex) は反射が次の格子を保つことを示す。[定理58.1](../papers/sections/exclude-invariant-axis.tex) で不変な指標を排除し、[命題62.1](../papers/sections/second-torus-periods.tex) で二形式を両端に延ばす。従って $s_i\asymp u_i$ なら $\liminf r_iD_i(c_i/d_i^{1/3})^{1/4}>0$ となる。

**有限回転を含む小球の検出。** [枠の展開稿定理45.1](../papers/sections/twist-diagonal.tex) は、曲率の $3/2$ 乗平均が局所的に消え、枠が有限群 $H$ の違いを除いて決まるとき、正則表現と定ベクトルで接続を変え、その熱核の跡から平行移動の群上の確率測度を得る。[補題46.1](../papers/sections/twist-marking.tex) は比較先の群を $H$ が保つとき、跡の比がその群を決めることを示す。[定理49.1・系49.2](../papers/sections/twist-averages.tex) は球の半径を縮めるときの中央値の変動を、枠の微分の三乗と曲率の $3/2$ 乗の積分で評価する。いずれも一般の Ricci 平坦多様体での結果である。

**区間の次に残る固定点。** 下記の曲率と変形点の仮定で、[枠の展開稿補題24.1](../papers/sections/typical-lift.tex) のように選んだ中心では、[定理41.1](../papers/sections/first-singular.tex) により、最初のコンパクト因子は円周を反射で割った閉区間か、Lagrange 平面上の二次元トーラスを位数 $2,3,4,6$ の回転で割った錐点のある球面である。後者で [短い整三次類稿定理18.1](../papers/sections/all-scales.tex) の $r=1$ の変形点を使い $b_3>2$ なら、$\lambda_1\le C\sqrt V/r_i^2\to0$、$\lambda_2\ge c$ となり、最短元の $(2,1)$ 成分は $O(\lambda_1^{1+1/128})$ である。ここで $r$ は変形点選択のパラメータであり、$r_i$ は距離の尺度である。

**一形式の固有値を使わない数値条件。** 下記の区間への収束、変形点と $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i\to0$ の下で、[枠の展開稿定理32.2](../papers/sections/interval-numeric.tex) は、整三次類の第一極小値を $\lambda_i$ として $\min\{D_i^{3/5}\lambda_i,D_i^{6/5}/d_i\}\to0$ を示す。[命題28.2](../papers/sections/rotation-on-lattices.tex) は固定点を避けて一点とその回転像を結べれば、その回転が後の全ての格子を保つことを示す。[命題30.1](../papers/sections/transfer-over-loops.tex) は原始閉路を使って一方向を外した積分を元の多様体に戻す。[定理31.1](../papers/sections/third-after-plane.tex) では最初の因子が二次元または反射のない円周なら、初めの二方向が $L=\langle e,Je\rangle^\perp$ に入り、第三の方向は $Je$ である。回転の位数が $3,4,6$ なら最後の二つの長さは同程度である。

**区間の内部で見えるトーラス。** $r_i\ge u_i\ge s_i\ge t_i\ge v_i$ を、直径を除いた五つの [Xingying Li の長さ](https://hexagonmath.org/2612.03531v2) とする。$b_3$ 有界、$d_i\to\infty$、変形点の選択後の極限が閉区間なら、[枠の展開稿系19.2](../papers/sections/visible-orders.tex) により $r_iD_i^{6/5}\to\infty$ である。$s_i\asymp r_i$ なら $r_iD_i(c_i/d_i^{1/3})^{1/4}$ にも正の下界がある。[定理18.1](../papers/sections/first-factor.tex) は $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i\to0$ のとき、$s_i=o(r_i)$ を示す。選んだ中心で $r_i$ を単位にすると極限は直線と一次元または二次元の平坦トーラスの有限商の積である。[命題17.1](../papers/sections/interval-transfer.tex) は $Je$ が見えないことを二次類の自乗から示し、整三次類を調和射影で評価する。回転は位数 $1,2,3,4,6$ だけであり、[定理20.1](../papers/sections/finite-reduction.tex) はこの有限群を除いて枠を作る。[命題23.1](../papers/sections/oriented-linear-frame.tex) は回転の固定点を避ける帯で有限被覆を実現し、発散が一様に消える近似枠を得る。

**小さい曲率から商を得る。** [枠の展開稿定理1.1](../papers/sections/frame-setting.tex) は閉 Ricci 平坦多様体の列で各固定球上の曲率の $3/2$ 乗平均が零に近づくとき、近似列上の枠を仮定せずに、測度付き極限をユークリッド運動群の閉部分群による商として表す。[命題3.1](../papers/sections/tensor-gradient.tex) の三乗評価、[補題6.1](../papers/sections/compact-orbits.tex) の同時分布と [定理8.1](../papers/sections/horizontal-action.tex) の平行移動を使う。[系9.2](../papers/sections/frame-quotient.tex) により、Calabi–Yau 三次元多様体で直線が分裂すると残る回転は $SU(2)$ に入る。群の離散性と回転の有限性は仮定していない。[定理11.1](../papers/sections/recover-tensors.tex) と [命題12.1](../papers/sections/marked-gradients.tex) は回転の固定テンソルを近似列に戻し、直線の高さの調和近似の勾配と照合する。

## 辺の反射と長方形

**長方形の排除と区間への帰着。** [熱流と展開稿定理128.1](../papers/sections/exclude-rectangle.tex) は、$b_3$ 有界、$d_i\to\infty$ で [極限双対性稿系29.2](../papers/sections/one-phase.tex) の変形点を選び、$D_i^4c_i/d_i^{1/3}$ が有界と仮定すると、十分先で $b_3=4$、直径一の距離空間は閉区間に収束し、一形式の部分空間の第一固有値 $\tau_i$ は発散することを示す。[命題123.1](../papers/sections/change-the-height.tex) では辺の側と内点で高さを一致させ、[補題126.1](../papers/sections/simultaneous-value.tex) では二つの座標値を選ぶ。[定理127.1](../papers/sections/same-euler-number.tex) は下記の命題112.1と系120.1を同じ逆像に適用する。以下の長方形に対する必要条件はこの排除の中間段階である。閉区間への帰着の後、上記の枠の展開稿定理96.1でこの曲率の上界の下での反例列を排除する。

**直交する辺を通るときの符号。** [補題113.1](../papers/sections/change-of-angular-forms.tex) は四次元の共通の切り口で二つの角座標を比較する。[命題117.1](../papers/sections/fibers-over-path.tex) は $w_1$ が第一のとき、$e_1$ に沿う辺で反射する経路上でも二段の円周束を与える。[定理119.1](../papers/sections/sign-along-path.tex)、[系120.1](../papers/sections/normal-character-after-reflection.tex) で、内点からこの辺で反射して戻ると、$Je_1$ の指標の逆像に現れる符号付き Euler 数が零となる。第二の角が $Je_1$ のときは、二次元の逆像上の Kähler 形式の積分の消滅を仮定する。

**切り口で零にならない整数。** [命題104.1](../papers/sections/equivariant-circle.tex) で四座標に第三の円周を加え、[命題109.1](../papers/sections/fourth-fibration.tex) で半径の二乗和が $o(s^2)$ の球を除いて最後の円周束を作る。[命題110.1](../papers/sections/slice-of-five.tex) で接線座標を固定すると、四次元の帯で球の半径の和を $o(s)$ とできる。[定理111.1](../papers/sections/good-cut-of-strip.tex)、[命題112.1](../papers/sections/mixed-on-strip.tex) により、長方形が残るなら、最後の Euler 類を第三の円周で積分し、さらに $Je_1$ 方向の指標を掛けて積分した整数が零ではない。

**第三の長さで反射をほどく。** 長方形で残る配置では、[定理95.1](../papers/sections/one-normal.tex) が第一の長さ $r$ より大きい $\delta$ を使い、法線の調和関数の微分を第三の長さ $s$ まで評価する。[定理100.1](../papers/sections/full-angular-map.tex) は高さの異なる帯で第二の角がずれることを許し、計量と角座標を定める。[命題101.1](../papers/sections/lift-of-band.tex)、[命題103.1](../papers/sections/smooth-signed-projection.tex) で接線の長さ $o(\delta)$ の区間を除き、二重被覆上に四座標の滑らかな固有写像を作る。

**最後の円周から矛盾を得る十分条件。** 長方形で残る配置に対し、辺の接線座標を固定して [第86節](../papers/sections/four-dimensional-band.tex) の四次元の帯と [定理92.1](../papers/sections/obstruction-on-band.tex) の切り口があり、混合成分が消えると仮定する。[命題87.2](../papers/sections/extension-over-balls.tex) は第四の Euler 類が二倍で消えることを示す。[定理89.1](../papers/sections/two-slices.tex) は第三の円周に沿う積分を評価し、[命題91.1](../papers/sections/integral-on-slice.tex) が整周期を与える。これを使うと切り口から二つの周期を得て、変形点の選択と矛盾する。帯と切り口の構成および混合成分の消滅はこの十分条件に含まれない。

**長方形で残る四つの方向。** [熱流と展開稿定理85.2](../papers/sections/rectangle-third.tex) は、下記の系37.2の仮定で長方形が現れるなら、最初の二方向 $n_1=Je_1,w_1$ の後、第三の方向は $n_2=Je_2$ で、第四の $w_2=Jw_1$ は第三より小さい位数の長さで現れることを示す。第三の段に $w_2$ があれば、[命題82.1](../papers/sections/thin-realization.tex) で円周の障害の消滅を滑らかな写像に移し、[命題84.2](../papers/sections/mean-primitive.tex) で貼り合わせると独立な二つの整三次類がともに短くなり、変形点の選択と矛盾する。

**反射する辺での第三の円周。** 長方形の最初の二方向が $n_1=Je_1,w_1$ で、第三の段に $w_2=Jw_1$ があるとする。[熱流と展開稿定理79.2](../papers/sections/overlapping-strips.tex) は、辺の接線座標を例外の外に固定すると、第一の長さに相当する高さで、最初の二方向のトーラス上の $w_2$ の円周の障害が消えることを示す。[定理70.1](../papers/sections/no-extra-branch.tex) で写像の枝を制限し、[定理78.1](../papers/sections/small-links.tex) では同時反転の四つの不動点のまわりの球面で整数を計算する。

**第三の長さまでの符号付き座標。** [熱流と展開稿定理64.1](../papers/sections/odd-gradients.tex) は下記の長方形で、残る辺の接線を $e$ とし、$Je$ が小さい二つの長さの段で現れる場合に、法線やトーラスの座標の微分を第三の長さまで一乗平均で比較する。接線座標で除く区間は[命題60.1](../papers/sections/defect-potential.tex) により長さの和が第二の長さより小さい位数である。[命題67.1](../papers/sections/paired-values.tex) では、座標値も同時反転を除いて測度収束の意味で平坦な積からの射影に近づく。

**長方形の最初の二方向。** [熱流と展開稿定理57.1、系57.2](../papers/sections/rectangle-pair.tex) は下記の系37.2の条件で、長方形ならば垂直な最初の二方向が、水平面の $J$ 倍のうち一辺に対応する直線と、残る垂直な複素直線の中の一直線であり、第三の長さが第二の長さより小さい位数になることを示す。特に $\lambda_1=o(D_i^{-1})$、変形空間の積分比は $R(S_i)/D_i^2\to\infty$ となる。従って **$D_i^4 c_i/d_i^{1/3}$ と $R(S_i)/D_i^2$ がともに有界ならば、選択後の直径一の極限には閉区間だけが残る**。各量の有界性を第三 Betti 数から得たわけではない。

**反射をほどく二重被覆。** [熱流と展開稿定理42.1、系42.2](../papers/sections/edge-cover.tex) は、下記の長方形の辺の接線 $e$ に対し、$Je$ の属する段の長さが垂直な四方向のうち第二の長さ以上なら、反射する経路の近傍に法線の符号を選ぶ二重被覆を作る。[定理44.1](../papers/sections/unfolded-balls.tex) は第一と第二の長さの間の任意の長さに対し、被覆上の拡大の各成分を、対合で割る前の平坦な積と同定する。被覆は近似列の開集合上にある。

**三角形の排除。** [熱流と展開稿定理37.1、系37.2–3](../papers/sections/edge-triangles.tex) は $b_3$ 有界、$d_i\to\infty$ とし、[極限双対性稿系29.2](../papers/sections/one-phase.tex) の変形選択後に $D_i^4 c_i/d_i^{1/3}$ が有界ならば、十分先で $b_3=4$、直径一の極限を**閉区間または平坦な長方形**に限定する。[定理35.1](../papers/sections/visible-translation.tex) と[定理36.1](../papers/sections/edge-half-period.tex) は辺の接線 $e$ の複素方向 $Je$ への直交射影が、その方向の属する段の格子を保つことを導く。二つの射影の反復で、辺は平行または直交となる。このうち長方形は上記の定理127.1で排除する。

**非崩壊の長さでの固定点の排除。** [熱流と展開稿定理24.1](../papers/sections/half-energy.tex) は、六次元の非崩壊 Ricci 平坦多様体が $\mathbb R^2\times(\mathbb R^4/\{\pm1\})$ に近い球で曲率の二乗積分に正の下界を与える。[定理25.1](../papers/sections/free-edge.tex) は、下記の経路上の拡大で平行移動部分群が離散ならば、残る対合が自由に作用し、辺の単位接線 $e$ に対する $Je$ の方向の直交直和因子で半周期の移動を伴うことを示す。

**経路上での平行移動部分群の一致。** [熱流と展開稿定理20.1](../papers/sections/edge-translations.tex) は、下記の経路上のどの点をどの倍率で拡大しても、始点を同じ倍率で拡大したときと、符号を区別した平行移動部分群が一致することを示す。球の体積比の極限は $1/2$ 以上 $1$ 以下である。[定理15.1](../papers/sections/lifted-trace.tex) で対合で割る前の熱核の対角を取り出し、[命題16.1](../papers/sections/heat-ball.tex) の局所評価を測地線に沿って足す。対合の平行移動成分と固定点の有無は残る。

**辺で反射する経路の全ての拡大。** 新しい[熱流と展開稿](../papers/signed-development.tex) は閉 Ricci 平坦多様体で、局所的な枠が決まった方向の同時反転を除いて定まり、切断を含む微分の四乗積分と曲率の二乗積分が各固定球で消えるとき、極限を平坦なトーラスとユークリッド空間の積、またはその一つのアフィン対合による商と同定する（定理1.1）。[定理12.1](../papers/sections/edge-collision.tex) は下記の二次元極限の辺で反射する経路を測地線で近似し、どの点をどの縮尺で拡大してもこの分類が使えることを示す。各拡大で現れる群は上記の定理で比較する。

## 鏡と内点の錐角

**平坦な円板の内点の錐点を排除。** [鏡と格子稿定理47.1、系47.2](../papers/sections/no-interior-cone.tex) は $b_3$ 有界、$d_i\to\infty$ とし、[極限双対性稿系29.2](../papers/sections/one-phase.tex) の変形点で $D_i^4 c_i/d_i^{1/3}$ が有界なら、十分先で $b_3=4$、直径一の集積極限は閉区間、長方形、角が $(\pi/2,\pi/3,\pi/6),(\pi/2,\pi/4,\pi/4),(\pi/3,\pi/3,\pi/3)$ のいずれかの三角形に限る。[命題41.1](../papers/sections/euler-sweep.tex) は整数係数の相対二次鎖を正則な部分で動かす。[命題46.1](../papers/sections/small-variation.tex) で、半回転により符号を変える積分の変化の総和を零に近づける。以下の半回転に関する必要条件は、この矛盾を導く途中で使う。

**最後の二つの円周束。** [鏡と格子稿定理33.1](../papers/sections/mixed-euler.tex) は内点に半回転があるとき、適切な水平二座標の逆像を二つの主円周束の合成として記述し、後の束の Euler 類が最初の二次元トーラスから来ることを示す。先の Euler 数を $p$ とする。[定理36.1](../papers/sections/torsion-period.tex) により、始点で $p=0$ なら最後の Euler 数は非零、$p\ne0$ なら曲率の原始形式の第三の円周に沿う長さ当たりの積分は平均の絶対値が発散する。捩れを消すための整数倍は $|p|s\le C r u$ で処理できる。

**半回転で残る四つの方向。** [鏡と格子稿定理23.1](../papers/sections/isotropic-pair.tex) により、内点に錐点があれば最初の二方向の次は水平面の $J$ 倍の中の直線、最後は垂直な複素直線の中の直線である。第三と第四の長さの比は発散する。[第26–27節](../papers/sections/volume-average.tex) で閉じていない二形式による平均と外微分の差を抑え、第三の指標の整数の障害が零なら整三次類を作る。[系29.1](../papers/sections/third-direction.tex) は第二極小値に正の下界を与える。

**内点の錐角は半回転のみ。** [鏡と格子稿定理22.1](../papers/sections/halfturn-cones.tex) は下記の平坦な円板で、内点に錐点があればその角は $\pi$、最初の二方向は水平面の $J$ 倍と残る垂直な複素直線に一本ずつ入ることを示す。従って錐点一つと境界の直角二つ、または錐点二つで境界に角がない場合だけが残る。系22.2によりこのとき $\lambda_1=o(D^{-1})$、$R(S)/D^2\to\infty$。[第17–21節](../papers/sections/second-base.tex) で第二のトーラスの指標を運ぶときの整数のずれを、第一の Euler 数の厳密な消滅で処理する。

**内点の錐点と Euler 数。** [鏡と格子稿定理16.1](../papers/sections/rotating-euler.tex) は下記の二次元の円板で、最初のトーラスが水平面の $J$ 倍を含むなら内点の錐点を排除する。[補題11.1](../papers/sections/signed-euler.tex) で向き付き三次元多様体から符号付き Euler 数を読み、[定理13.1](../papers/sections/thin-defects.tex) と [命題14.2](../papers/sections/travel-levels.tex) で三座標の正則な逆像を平坦部分の閉路に沿って比較する。短い整三次類稿定理37.1の非消滅が回転と両立しない。系16.2では内点の錐角が $\pi$ と異なるなら、最初と最後の段は垂直な複素直線の中の円周、間の段は二次元に限られる。

**鏡の反射と格子。** 下記の曲率の二乗平均が有界な場合、[鏡と格子稿定理9.1](../papers/sections/reflected-lattices.tex) は平坦な境界での反射が各尺度の垂直格子を保つことを示す。Xingying Li 第18節、極限双対性稿第75–94節に加え、[定理1.1](../papers/mirror-lattice.tex) の接束と関数の熱流の交換子を用いる。[定理10.1、系10.2](../papers/sections/integer-triangles.tex) により二次元極限は平坦トーラスの有限等長群による商となる。境界の角は $\pi/2,\pi/3,\pi/4,\pi/6$ のいずれか。三角形なら角の比は $1:2:3,\ 1:1:2,\ 1:1:1$。さらに $d_i\to\infty$ なら [主稿命題22.4](../papers/sections/low-sections.tex) から十分先で $b_3=4$ となる。これらの極限の存在も排除も示していない。

## 本質次元二と曲率

**閉区間と平坦な閉円板への帰着。** $b_3$ 有界、$d_i\to\infty$ で下記の系29.2の変形を選ぶ。[極限双対性稿定理95.1](../papers/sections/flat-disc.tex) は $D_i^4 c_i/d_i^{1/3}$ が有界なら直径一の集積極限を閉区間と平坦な閉円板に限る。円板の内点に錐点がなければ鈍角のない三角形か長方形。内点の錐点がある場合は同定理の四通りの角度の組に限られる。[第90–92節](../papers/sections/surface-metric.tex) では Lytchak–Stadler の二次元の定理、二重化と平行枠を用い、[定理93.2](../papers/sections/surface-angles.tex) で調和関数の三階微分から角度を抑える。[命題94.1](../papers/sections/interior-rotation.tex) で平坦な内点の垂直格子が平行になり、内点の錐角は $\pi,2\pi/3,\pi/2,\pi/3$ に限られる。一般の境界反射の整数性は用いていない。

**二次元極限の三次形式の消滅。** [極限双対性稿定理89.1](../papers/sections/cubic-vanishing.tex) は定理82.1の仮定の下で、垂直方向の接続の作用と六次元の曲率の弱極限が消え、極限の熱試験に Bochner 公式が等号で成り立つことを示す。[第83–84節](../papers/sections/abelian-ideal.tex) で垂直に三次元可換イデアルをとり、その $J$ による像に跡のない対称三次形式を得る。[定理85.2](../papers/sections/projector-commutation.tex) は水平射影を含むテンソルで微分を交換する。[第86–88節](../papers/sections/tangent-divergence.tex) で二つの射影から作る発散と半平面の流束により三次形式を試験に使えることを示す。曲率の二乗平均自体の消滅は含まない。

**半平面を含む密度一定性。** [極限双対性稿定理82.1](../papers/sections/surface-capacity.tex) により、直径一での曲率の二乗平均が有界で本質次元二なら、極限は測度を定数倍して非崩壊 $\mathrm{RCD}(0,2)$ 空間である。下記の Xingying Li の結果と第75–78節を使い、変形点の選択、第三 Betti 数の上界、鏡のないことを使わない。[補題79.1](../papers/sections/tensor-defect.tex) で Hessian を含む部分積分の誤差を勾配で評価し、[命題80.2](../papers/sections/normal-projector.tex) で法線方向の二階微分から水平射影を近似する。[定理81.2](../papers/sections/normal-trace.tex) は法線成分を検出できない点の集合の Hausdorff 次元が高々零であることを示す。

**本質次元二での密度。** 直径一の曲率の $3/2$ 乗平均が有界とする。[極限双対性稿命題75.1](../papers/sections/surface-nilpotence.tex) は Xingying Li の平坦商の熱核の変分を四つの垂直の長さに適用して垂直の括弧の冪零性を得る。[定理76.1](../papers/sections/surface-divergence.tex) は $h=\nabla\log w$ に対して二つの熱勾配が独立な所で $\operatorname{div}_m h=-2|h|^2$ を示す。[定理77.1](../papers/sections/surface-density.tex) により極限の密度 $w$ は連続である。[命題78.1と系78.2](../papers/sections/surface-mirror.tex) により、密度が正の点で接錐が半平面にならなければ密度は一定である。変形点の選択は不要。

## 本質次元三と曲率

**本質次元三での曲率の発散。** $b_3$ 有界、$d_i\to\infty$ とし、下記の系29.2で変形を選ぶ。[極限双対性稿定理74.3](../papers/sections/curvature-obstruction.tex) は、本質次元三なら直径一の計量の曲率の $3/2$ 乗平均が無限大に発散することを示す。従って $D_i^4c_i/d_i^{1/3}\to\infty$ であり、$d_i=o(D_i^{12}c_i^3)$ となる。小球の条件は使わない。下記の Xingying Li の外部入力を用いる。[定理70.1](../papers/sections/critical-curvature.tex) は閉 Ricci 平坦多様体で熱流の二階・三階微分を評価する。[命題71.2](../papers/sections/weak-connection.tex) で極限の六次元の接続の曲率を求め、[補題72.1](../papers/sections/one-rotation.tex) で垂直の二方向について曲率が消えるときの回転を決定する。[定理73.1](../papers/sections/planar-energy.tex) で密度の任意の正の冪を掛けた接続の二乗積分を抑え、二つの角座標の尺度における発散の計算に使う。

**第二 Chern 数と熱流の集中。** 下記の本質次元三で系55.2の小球の条件を仮定する。第一の角座標で作る整四次類と原始偏極の交叉数を $n_i>0$、$c_i=H_i c_2(X_i)$ とする。[極限双対性稿定理69.1と系69.2](../papers/sections/fifth-chern.tex) は $c_i/n_i\ge t_i^{-1}\exp(a/t_i)$ と $d_i\gtrsim n_i^3D_i^{12}/(\log(2+c_i/n_i))^3$ を得る。特に $c_i$ が有界ならばこの場合を排除する。[第66節](../papers/sections/motion-curvature.tex) は曲率を用いて誤差の和を打ち切り、[第67節](../papers/sections/local-choices.tex) は端点を共有する区間だけを同時に調整する。[定理68.1と系68.2](../papers/sections/hessian-peaks.tex) は互いに素な半径 $Rt_i$ の球が少なくとも定数倍の $t_i^{-2}$ 個あり、各球で固定時間の熱流の Hessian が $\exp(\eta/t_i)$ を超える部分に二乗積分が必要になることを示す。$R,a,\eta$ は固定した正の定数である。

**二つの長さの比と原始次数。** 下記の本質次元三で系55.2の小球の条件を仮定する。[極限双対性稿定理65.1](../papers/sections/fifth-separation.tex) は $t_i=\ell_{i,4}$、$s_i=\ell_{i,5}$ に対し、ある $c>0$ について

$$
s_i\le t_i e^{-c/t_i},\qquad t_i\gtrsim(\log D_i)^{-1},\qquad
d_i\gtrsim D_i^{12}(\log D_i)^{-3}
$$

を与える。定数は列に依存してよい。反例候補を制約する条件付き下界である。[補題59.1](../papers/sections/random-motion.tex) は移動する点に出会う確率から全尺度を足した誤差を評価する。[第60–62節](../papers/sections/uniform-motion.tex) では $t_i\log(t_i/s_i)\to0$ の下で第一の円周を保って角座標を運び、[第63–64節](../papers/sections/motion-sums.tex) で積分と整数の補正を管理する。これで定理57.2の二つの周期を同時に整三次類で捉えると、[短い整三次類稿系18.2](../papers/sections/all-scales.tex) に反する。外部入力は下記のものを用いる。

**第五の長さで得られる二つの周期。** 下記の設定で $A=\mathbb R\nu$ とする。[極限双対性稿命題56.2](../papers/sections/second-angular-data.tex) は、$s_i=\ell_{i,5}$ で拡大すると前の円周が実直線となり、新しいトーラスが垂直な複素直線に入ることを示す。[Xingying Li 第9–10、18、20節](https://hexagonmath.org/2612.03531v2) の標識を付けた商、熱核、指標の変分を二つの尺度で用いる。[定理57.2](../papers/sections/fifth-periods.tex) は $\ell_{i,6}\asymp s_i$ の場合、または下記の系55.2の小球の条件で、極限上の指標の辺積分から実一次独立な二つの複素数を与える。[命題58.1と系58.2](../papers/sections/angle-corrections.tex) は、これらの数を長さ $O(\sqrt{V_i}/s_i)$ の整三次類の周期と比較する際に、第一の角座標の整数倍のずれを交叉数で補正できることを示す。移動は上記の対数条件の下で構成できる。

**小球の質量から角方向を決める。** [極限双対性稿系55.2](../papers/sections/fast-density-set.tex) は、下記の本質次元三で、Hausdorff 次元 $3/2$ 以下の集合の外で $\liminf_{s\downarrow0}\log m(B_s(x))/\log s=3$ なら、最初のトーラスが一次元で $A=\mathbb R\nu$、$d_i/D_i^6\to\infty$ となることを示す。密度に正の下界を仮定しない。一般にこれらの角方向の結論が成り立たなければ、一様な $\epsilon>0$ について全ての十分小さい半径で $m(B_s(x))\le s^{3+\epsilon}$、$\sup_{B_s(x)}w_*\le s^\epsilon$ となる点の集合の次元が $3/2$ を超える。[補題52.1](../papers/sections/record-scales.tex) と [定理53.1](../papers/sections/entropy-gap.tex) は尺度を選んで熱エントロピーの変化と測度の集中を同時に抑える。[命題54.1](../papers/sections/angular-cubic-integrability.tex) は $r=1$ で $Qw^{-1/3}$、$r=2$ で $Q$ の三乗未満の可積分性を与える。外部入力は下記のものと同じである。

**最初の角方向と原始偏極の交叉数。** 下記の変形点で本質次元が三とする。直径一での第四、第五の長さを $t_i=\ell_{i,4},\ell_{i,5}$ とする。[極限双対性稿命題47.1](../papers/sections/complex-angular-plane.tex) は最初のトーラスの次元 $r$ を一または二に限る。[命題48.1](../papers/sections/integral-angle.tex) は角座標で作る整四次類と原始偏極の交叉数に $6D_i^4t_i/d_i^{1/3}$ を掛けた極限を求める。極限の線型形式 $j$ が非零ならば $d_i\gtrsim D_i^{12}t_i^3$、$d_i/D_i^6\to\infty$ となる。特に $r=2$ ならばこの二式が成り立つ。[定理51.1](../papers/sections/planar-rank.tex) は極限密度に正の下界があれば $r=1$、$\ell_{i,5}=o(t_i)$ で、最初の方向は水平の複素直線に直交する水平ベクトルを $J$ で移した直線となり、同じ二式が成り立つことを示す。[指標の微分](../papers/sections/complex-character.tex) と [平面に射影した二つの試験](../papers/sections/planar-test.tex) を用いる。下記の外部入力に加えて [Xingying Li 第22–23節](https://hexagonmath.org/2612.03531v2) の跡・発散の議論を使う。

**本質次元三では水平三平面が複素直線を含む。** $b_3$ 有界で [短い整三次類稿系18.2](../papers/sections/all-scales.tex) の変形点を選び、$b_3=2$ の場合はそのまま扱う。[極限双対性稿定理46.1](../papers/sections/horizontal-zero.tex) は直径一での測度付き極限の本質次元が三なら、正則三形式の水平成分 $C$ がほとんど至る所で零になることを示す。第一極小値の下界を要しない。[Xingying Li 第9、11、14.2、18、20節](https://hexagonmath.org/2612.03531v2) の測度、枠、角座標の構成と変分を外部入力とする。同氏の (20.1) や定理20.1は仮定しない。外部入力の全証明は未検証。

仮に $C$ が非零なら、[定理30.1](../papers/sections/volume-three.tex) で向きと密度の下界を得る。半空間の排除と [定理32.1](../papers/sections/cutoff-three.tex) で枠を切り、[命題34.1](../papers/sections/angular-phase.tex) で角座標の周期の一成分を消す。[定理37.1](../papers/sections/period-euler.tex) で最初のトーラスの次元を二に限り、[定理39.2](../papers/sections/weighted-euler.tex) で水平三平面が Lagrange 平面で極限密度が一定となる。[系40.2](../papers/sections/lagrangian-three.tex) の積の可積分性の障害と次の定理が矛盾する。

**方向微分からの指数可積分性。** [極限双対性稿定理41.1](../papers/sections/directional-bmo.tex) はコンパクトな非崩壊 $\mathrm{RCD}(0,n)$ 空間上で、$F\in L^2$ の $\nabla f$ 方向の弱微分の二乗積分が $\int((\Delta f)^2-|\mathrm{Hess}\,f|^2)$ の定数倍以下なら、全ての有限な $p>0$ で $\exp(p|F|)$ が可積分となることを示す。弱微分は試験関数を掛けた形で仮定する。[動径関数](../papers/sections/radial-deficit.tex) の全微分の式、[球平均の変化と振動](../papers/sections/scale-oscillation.tex)、[体積比が小さい中心の近傍](../papers/sections/density-porosity.tex)、[指数積分](../papers/sections/all-moments.tex) の順に証明する。

## 測度付き極限と双対性

**変形点を選んだ後に残るのは本質次元一、二、三。** $d=H^3$ とし、$H/d^{1/3}$ の Ricci 平坦計量の直径を $D$ とする。$d\to\infty$ なら $D\to\infty$ である。[極限双対性稿定理29.1](../papers/sections/one-phase.tex) は直径一での測度付き極限の本質次元が四なら、長さ $O(D^{-3})$ の二つの整三次類で単位正則三形式に関する周期の面積が $c_0D^{-6}$ 以上となるものを与える。極限の向き付けと $\mathcal H^4$ への曲率条件は不要。$b_3$ 有界で [短い整三次類稿系18.2](../papers/sections/all-scales.tex) の点を選ぶと矛盾する。$b_3=2$ なら選択も不要。[極限双対性稿系29.2](../papers/sections/one-phase.tex) は五次元の排除と合わせて残る本質次元を三以下にする。積分比の上界を要しない。四次元で [Xingying Li 定理11.1–11.2、補題11.7、命題11.8](https://hexagonmath.org/2612.03531v2) の結果を使う。プレプリントの全証明は未検証。

**熱流による勾配の階数。** [極限双対性稿定理19.1](../papers/sections/heat-distance.tex) は非負 Ricci 曲率の極限で、本質次元 $n$ に対し $m(B_s)\le Cs^n$ とすると、$s\lambda(B_s(x))/m(B_s(x))\to0$ が $\lambda$ に関してほとんど至る所で成立する任意の有限測度 $\lambda$ について、熱流にかけた距離関数の勾配が $n$ 方向を張ることを示す。[定理24.1](../papers/sections/frame-cutoff.tex) は本質次元四で [Xingying Li 定理11.1–11.2と命題11.8](https://hexagonmath.org/2612.03531v2) を使い、枠がとれない部分を除く切断関数の微分を、密度 $w$ について $L^1(w\,dm)$ で小さくする。

**四次元での二つの周期。** 極限測度が有界な密度をもち、同じ距離に $\mathcal H^4$ を入れると非崩壊 $\mathrm{RCD}(K,4)$ 空間になると仮定する。[極限双対性稿定理17.1](../papers/sections/weighted-four.tex) と [命題18.1](../papers/sections/limiting-periods.tex) は、向き付けの仮定なしで、長さ $O(D^{-3})$ の二つの整三次類で単位正則三形式の周期の張る面積が $cD^{-6}$ 以上になるものを与える。従って $b_3$ 有界で [短い整三次類稿系18.2](../papers/sections/all-scales.tex) の点を選べば矛盾する。$b_3=2$ のときは変形を要しない。密度の上界には [Xingying Li 定理11.1](https://hexagonmath.org/2612.03531v2) も使える。

**五次元極限の排除。** [極限双対性稿定理14.1](../papers/sections/five-dimensional-limit.tex) は [Xingying Li の定理14.1と第15.4–15.6節](https://hexagonmath.org/2612.03531v2) の極限構造を用い、直径一での極限の本質次元が五となることを排除する。第三 Betti 数、整三次類の長さや変形点に条件を置かない。有限群の商上の二次類を試験に使い、特異な円周に沿って平行二形式を近似する。外部入力の証明全体は未検証。

**四次元極限の排除。** [極限双対性稿定理10.1](../papers/sections/oriented-four.tex) は体積 $1/6$ の Ricci 平坦計量の直径 $D$ が発散するとき、直径一での測度付き極限が、測度の定数倍を除いて向き付け可能な非崩壊 $\mathrm{RCD}(K,4)$ 空間にはならないことを示す。第三 Betti 数を仮定しない。[命題11.1](../papers/sections/volume-trace.tex) は本質次元四なら水平四平面が複素平面でない部分が正の測度をもつことを示す。[Xingying Li 定理17.1(1)](https://hexagonmath.org/2612.03531v2) を外部入力とすると、整三次類の第一極小値はこの場合 $O(D^{-3})$ である。本質次元五での同じ上界は同氏の定理15.1である。

**極限での双対性。** [独立稿定理1.1](../papers/limit-duality.tex) は境界がなく向き付けられた非崩壊 $\mathrm{RCD}(K,n)$ 空間で、コンパクト台の $n-1$ 次実 Čech コホモロジーが一次の実特異ホモロジーと同型であることを示す。拡大極限に使うのは、非負曲率下界とユークリッド体積増大があればこの群が零になることである。[定理5.1](../papers/sections/uniform-cochains.tex) は一つのコンパクト空間の全ての小球で原始コチェインの台と係数を抑える。実四次元で三角形に沿って三次のコサイクルを消すための結果である。

## 普遍被覆と収縮

**普遍被覆に必要な小収縮。** [普遍被覆稿定理1.11](../papers/cover-cubic.tex) により、原始次数 $d=H^3$ が発散する列では、十分先で普遍被覆 $Y$ の Picard 数が一であるか、$Y$ に相対 Picard 数一の射影的双有理収縮が存在し、その全てが小収縮である。Picard 数二では [系27.2](../papers/sections/exposed-nef.tex) により nef 錐の両端が有理である。これは可動錐の両端の有理性を意味しない。

[定理28.1](../papers/sections/bounded-marked-volume.tex) は、$Y$ から滑らかな射影的変形と双有理写像の有限列で到達できる模型に、体積が一様に有界な big 整因子があれば、$\rho(Y)=2$ の場合に $d$ を抑える。任意の階数ではその同値関係で $Y$ の同値類は有限個になる。さらに非常に一般の変形での有効錐予想を仮定すれば $d$ も有界になる。[Xingying Li 定理 A](https://hexagonmath.org/2612.03531v2) の証明全体は未検証であり、この最後の含意は条件付きとして扱う。

**普遍被覆に因子収縮がある場合の有界性。** [普遍被覆稿定理1.10](../papers/cover-cubic.tex) は、普遍被覆 $Y$ に相対 Picard 数一の射影的双有理な因子収縮があるような $X$ 全体が射影的に有界であることを示す。$b_3(X)$ や $\rho(Y)$ の上界は仮定しない。単連結で Picard 数一の場合はこの仮定を満たさず、主問題は残る。

[第14–22節](../papers/sections/four-exceptional-divisors.tex) で残る三つの例外因子を巡回する場合には、[第23節](../papers/sections/nef-boundary-chern.tex) で不変な原始豊富類 $A$ と第二 Chern 類との積を抑える。[定理24.1](../papers/sections/movable-boundary-volume.tex) は固定素因子と体積零の整可動類の次数の下限から、可動錐の境界の体積を上から抑える。[第25節](../papers/sections/cyclic-hessian.tex) の Hessian の符号で下限を与え、[第26節](../papers/sections/cyclic-bound.tex) は一般ファイバーに直交する超平面への線分を使って二つの正の交点数の比を抑える。最後に混合三重積から作った正整数で $A^3$ を抑える。

[同稿定理23.1](../papers/sections/nef-boundary-chern.tex) は、$Y$ 上に零でない実 nef 類があり、三乗が零であるか、交点数が零の整有理曲線が無限本あれば、$b_3(X)\ne4$ のときに $d$ を抑える。Xu [定理12.1](https://arxiv.org/abs/2611.30618v3) の一点での分離を不変な偏極と境界の間で使う。

[同稿定理20.1](../papers/sections/contracted-center.tex) は標準束が自明な滑らかな射影三次元多様体 $V$ 上で、素因子 $E$ を曲線 $C$ に写す相対 Picard 数一の射影的双有理収縮に対し
$$
        7p_a(C)-10 \le -E^3\le 18+\tfrac72 c_2(V)E
$$
を与える。中心曲線が特異な場合も、[第18節](../papers/sections/curve-trace.tex) のトレース双対と [第19節](../papers/sections/transverse-determinants.tex) の二階・三階微分で [判別式の次数](../papers/sections/center-discriminant.tex) を評価する。[第22節](../papers/sections/four-exceptional-divisors.tex) は交点数が等しい場合に混合三重積を絶対定数で抑え、四つの例外因子の和から階数の上界を得る。Xu の Betti 数の有界性を用いない。

**収縮される素因子の軌道。** [普遍被覆稿定理1.6](../papers/cover-cubic.tex) では、普遍被覆 $Y$ 上に相対 Picard 数一の射影的双有理収縮があり、例外素因子 $E$ の像が曲線 $C$ であるとする。被覆変換による $E$ の相異なる像は $H^2(Y,\mathbb R)$ の基底をなし、互いに交わる。一般ファイバーの一成分 $F$ と $E$ 以外の像の交点数は、[第14節](../papers/sections/exceptional-orbit.tex) により全て等しいか、三つの像が巡回する。[第15節](../papers/sections/exceptional-simplex.tex) と [第17節](../papers/sections/center-normalization.tex) は、全て等しく $b_3(X)\ne4$ なら、正規化による種数の低下 $p_a(C)-g(C^\nu)$ の上界だけから $d$ を抑える。特に中心が滑らかな場合を含む。[第16節](../papers/sections/exceptional-cycle.tex) は巡回して二つの交点数が異なり一方が零なら $A^3\le243$ を与える。

**軌道に二つの像を持つ例外因子。** [普遍被覆稿定理1.5](../papers/cover-cubic.tex) は、普遍被覆に相対 Picard 数一の射影的双有理収縮があり、収縮する素因子の被覆変換による軌道の長さが二なら、$b_3$ に条件を置かず $d$ の有界性を与える。特に普遍被覆の Picard 数が二で因子収縮がある場合を含む。[第13節](../papers/sections/orbit-contraction.tex) で中間の二重被覆の Picard 数が二であると分かる。[第11節](../papers/sections/two-exceptional-divisors.tex) はこの階数で $E+E'\equiv nA$ と書き、交点数の整数性から $-E^3>\sqrt{2n^3 A^3}/3$ を得る。小さい整 nef 類がなければ Xu の行列式を使い、あれば [第12節](../papers/sections/small-nef-image.tex) で収縮先を有界な族に入れる。特異曲線の滑らかさは仮定しない。

**基本群の位数の絶対上界。** $d=H^3$、$c=Hc_2(X)$、$q=|\pi_1(X)|$ とする。[普遍被覆稿の定理1.4](../papers/cover-cubic.tex) で

$$
 0< q^{2/3}c/d^{1/3}\le 6\cdot10^{10},\qquad
 b_3(X)\ne4\ \Longrightarrow\ q<5\cdot10^{17}
$$

を得る。$b_3(X)$ と普遍被覆の Picard 数の上界を使わない。被覆変換で不変な原始豊富類 $A$ に対し、[第7節](../papers/sections/equivariant-seshadri.tex) は一般点から二本の曲線で届く部分を積空間の因子で捉え、非常に一般の点で $\varepsilon(A)\ge((A^3)^{1/3}-1)/2$ を示す。[第8節](../papers/sections/equivariant-chern.tex) は Xu の行列式の高重複度集合を被覆変換で移して共通部分を取り、[第9節](../papers/sections/fundamental-order.tex) では主稿命題22.4を商に使う。$b_3=4$ での $q$ の絶対上界と、単連結の場合を含む $d$ の上界は残る。

[普遍被覆稿定理10.1](../papers/sections/cover-diameter.tex) は $b_3=4$ も含めて $d\to\infty$ なら $D^6/q\to\infty$ を与える。$D$ は体積 $1/6$ の Ricci 平坦計量の直径である。[同稿系9.2](../papers/sections/fundamental-order.tex) により、下記の全変形先での本質次元二という仮定の下で $b_3\ne4$ なら、閉円板だけが残る。

## 位相曲面と直線束

**本質次元二が全変形先で続く場合。** $h^{2,1}>0$ で短い整三次類稿第1節の族の列をとる。変形点を任意に選んだ部分列の直径一の測度付き集積極限が全て本質次元二なら、基本群の各元の位数が一様有界のとき、極限は**閉円板と同相**である。[定理100.1](../papers/sections/disc-limit.tex) は球面なら基本群に位数が発散する巡回商、実射影平面なら位数が発散する二面体商が必要だと示す。[定理99.1](../papers/sections/hopf-covers.tex) で一形式の固有値の下界を次数を抑えた有限被覆にも移し、[定理98.1](../papers/sections/limiting-line-bundles.tex) の直線束の持ち上げを使う。[定理101.2](../papers/sections/local-surface-degree.tex) と [命題102.1](../papers/sections/torsion-hopf.tex) は球面への写像の Hopf 不変量の消滅により巡回商の位数に整除条件を与える。閉円板への収束自体は排除できていない。

**位相曲面への崩壊。** [短い整三次類稿定理93.1](../papers/sections/topological-surface.tex) は直径一の極限の本質次元が二なら、その位相を球面、実射影平面、閉円板に限る。曲面の滑らかさを仮定しない。直径一で一形式の第一固有値 $\sigma_1$ が零に近づくなら球面であり、[定理95.2](../papers/sections/hopf-period.tex) は球面への写像の Hopf 不変量で非零の有理三次類を与える。その Hodge ノルムも周期の絶対値も $D^{-3}/\sqrt{\sigma_1}$ と同じ大きさになる。[定理96.1](../papers/sections/hopf-deformation.tex) では $h^{2,1}>0$ の第1節の族の列で、全ての変形先の測度付き集積極限が本質次元二なら $\sigma_1$ に変形全体で一様な正の下界がつく。これらには $b_3$ の上界は要らない。異なる次元の極限の共存は排除していない。

**第二 Chern 数を使った崩壊の制限。** $d=H^3,\ c=Hc_2(X),\ N=\log(2+c)$ とし、$H/d^{1/3}$ の Ricci 平坦計量の直径を $D$、第三コホモロジーの Hodge ノルムの第一極小値を $\lambda_1$ とする。$b_3$ 有界、$D\to\infty$ で直径一の測度付き極限をとる。[短い整三次類稿定理91.2](../papers/sections/surface-chern.tex) は本質次元二、$\liminf D\lambda_1>0$ ならば $d\ge C D^{12}\min\{\lambda_1^6,N^{-3}\}$ を示す。$\liminf\lambda_1>0$ なら $c\to\infty$ も従う。[第88–89節](../papers/sections/fourth-frame.tex) の枠の微分の四乗積分を使う。さらに [定理90.2](../papers/sections/last-curvature.tex) で、剛性的または定理18.1で選んだ点で最後の円周束が必要になる範囲を $d=o(D^{12}/(\log D)^3)$ まで広げる。

[系92.2](../papers/sections/interval-chern.tex) によれば、$b_3=4$ で $c$ と下記の $R(S)$ がともに有界なら、$d\to\infty$ の列で定理18.1の点を選ぶと、コンパクトな Riemann 軌道体への収束は閉区間の場合に限られ、下記の $\tau$ が発散する。一般の極限を軌道体とする仮定は証明されていない。

## 変形空間の境界

**滑らかな特異曲線に沿う境界定理。** [境界稿定理58.1](../papers/sections/lci-boundary.tex) は下記の有限距離の各境界で、特異集合の一次元の連結成分が滑らかで、周囲が局所完全交叉、一般の横断型が $A_1$ のときに適用できる。各孤立点では選んだ局所の平滑化成分の接錐が各成分の一般点で被約とする。孤立した局所完全交叉とトーリック特異点を含む。このとき正規化の微分は一般点で単射であり、$R(S)$ に $b_3$ だけによる上界がつく。$H^3$ の上界は未解決である。

[第50節](../papers/sections/embedding-jump.tex) の横断二次形式の行列式の零因子を $D_C$、一次微分の余核の捩れの長さからなる因子を $R_C$ とする。$\deg(D_C+2R_C)$ は有理曲線で二から四、楕円曲線で一に限られ、他の種数はない。超曲面では [定理48.1](../papers/sections/global-linear-coordinates.tex) で二次の障害に現れる一次式の独立性を示す。$R_C=p$ で次数二の有理曲線では、[第51–57節](../papers/sections/jump-equations.tex) で二式の完全交叉を調べ、例外曲面の交わりと頂点からの一形式、およびアフィン二次曲面の球面から作る周期を使う。

**二次形式の行列式の重根。** [境界稿定理41.1](../papers/sections/quadratic-count.tex) は下記の境界で、特異曲線が滑らかで互いに交わらず、周囲は超曲面、一般の横断型は $A_1$ とする。各曲線 $C$ 上の横断二次形式の行列式の零因子を $D_C$ とすると、重複度を含めても $(g_C,\deg D_C)$ は $(0,2),(0,3),(0,4),(1,1)$ に限られる。二重零点では [定理40.1](../papers/sections/double-conic-forms.tex) で曲線のブローアップを使って対数一形式の一次直像の長さを計算する。

[系43.2](../papers/sections/double-root-period.tex) により、$\epsilon_1>0$ なら $D_C=2p$ で $b_2(F_C)=1$ となる有理曲線がある。該当する曲線は全て $p$ で $xy+z^2(u^2+z^k)=0$、$k=1,2$ の型となるか、一本だけで $p$ での二次形式の階数が一である。[定理44.1](../papers/sections/second-discriminant.tex) はいずれの場合にも曲線上の留数定理から、接錐が満たす二次式を与える。

**孤立点と特異曲線が併存する場合。** [境界稿定理32.1](../papers/sections/mixed-equations.tex) は特異集合の一次元の連結成分の和 $\Sigma_1$ に対し、下記の一形式の余核と平滑化部分を添字 $1$ で表して
$$\epsilon_1=h^0(\mathcal Q_1)-b_2(F_1)+b_2(\Sigma_1)\ge0$$
を示す。曲線の周期の方程式を課しても、孤立点で選んだ局所の平滑化成分の接空間の任意の極限に大域変形は横断的である。[定理37.1](../papers/sections/generic-curve-directions.tex) ではさらに、曲線の一般点で変形を指定できる。境界の一般点でこの自由度は $1+\epsilon_1$ 以下となる。

[境界稿定理35.2](../papers/sections/mixed-boundary.tex) により、$\epsilon_1=0$ で孤立点における局所の各接錐がその各成分の一般点で被約なら正規化の微分の消滅位数 $J_E$ は零である。特に孤立した局所完全交叉とトーリックな特異点に加えて、曲線に沿って $xy+z^2=0$ と $xy+uz^2=0$ の二つの局所方程式を許せる。[定理34.2](../papers/sections/transverse-conics.tex) によれば、この場合、後者の点の数は有理曲線で二、三、四、楕円曲線で一に限られ、高い種数は起こらない。[定理36.1](../papers/sections/three-sphere.tex) により二点型があれば四点型も楕円曲線も現れない。これらは必要条件である。

**曲線を含む特異集合と周期の方程式。** [境界稿定理29.1](../papers/sections/link-equations.tex) では、標準特異点をもつ射影的な Calabi–Yau 三次元多様体 $Z$ の被約な平滑化の枝 $B$ を扱う。平滑ファイバー $X$ は $b_2(X)=1$ とし、$n=h^{2,1}(X)$、$F$ は特異集合 $\Sigma$ の近くの平滑化部分、$e_\Sigma$ は特異曲線の既約成分数とする。リンクの二次類から、$T_0 B$ で消える $b_2(F)-e_\Sigma$ 本の独立な一次式を得る。特に局所完全交叉なら
$$0\le\dim T_0B-n\le h^1(Z,\mathcal T^1_Z)-b_2(F)+e_\Sigma.$$
一般には $h^1$ を [命題27.1](../papers/sections/nonisolated-tangent.tex) の一形式の余核の大域切断の次元に置き換える。

[境界稿定理31.2](../papers/sections/two-drops.tex) では局所完全交叉で孤立しない各特異点の方程式が $xy+z^2=0$ または $xy+uz^2=0$ なら、上式の右辺が零になり、$B$ は滑らかである。特に有理曲線上の二点で階数が下がる場合、$h^1$ に一ずつ寄与するが、平滑化部分に余分な二次類が一つずつ現れる。従って下記の積分比の上界にはこのような特異曲線も許せる。

**境界の特異曲線。** [境界稿定理21.1](../papers/sections/transverse-surfaces.tex) は下記の有限距離の境界の一般点で、横断切片の平滑化の二次コホモロジーを使う。特異曲線の各既約成分の正規化の種数は二以下である。種数二のものは高々一つで、その場合、一般の横断型は $A_1$ であり、二次コホモロジーの符号の局所系は正規化全体に延びて非自明である。

さらに [境界稿系25.2](../papers/sections/elliptic-curve-filling.tex) により、一次元の各連結成分には、曲線と Du Val 曲面特異点の積と局所的に書けない点がある。全ての点で積なら、曲線の種数を $g_C$、横断型の階数と Coxeter 数を $r,h$ として [定理23.1](../papers/sections/curve-filling.tex) でこの部分の平滑化の第三 Betti 数が $r(h+1)(2g_C-2)$ になる。残る種数一を横断切片の周期の最初の非零項で排除する。特別な点のある曲線に同じ次数公式を適用することはできない。

**局所の平滑化から大域の重複度へ。** [境界稿定理16.1](../papers/sections/log-link-transversality.tex) では標準特異点をもつ射影的な Calabi–Yau 三次元多様体 $Z$ の $b_2=1$ の平滑化を扱う。特異点は孤立とし、各点で局所の平滑化成分 $C_p$ を選ぶ。それぞれの滑らかな点から原点へ向かう接空間の極限を独立に選んでも、直和と大域の一次変形の像は局所の一次変形空間全体を張る。[定理17.1](../papers/sections/smoothing-transverse.tex) と [定理18.2](../papers/sections/branch-multiplicity.tex) で、対応する大域の被約な解析的既約成分 $B$ について
$$\dim T_0B-\dim B\le\sum_p(\dim T_0 C_p-\dim C_p),\qquad
   \operatorname{mult}_0 B\le\prod_p\operatorname{mult}_0 C_p.$$
特に選んだ局所の枝が滑らかなら大域の枝も滑らかである。

下記の有限距離の境界の一般点では、正規化の微分の消滅位数 $J_E$ に対し $\operatorname{mult}_0 B=1+J_E$。[定理20.1–20.3](../papers/sections/fixed-local-planes.tex) では各 $C_p$ の接錐の台は線型空間の合併になる。各接錐がその各成分の一般点で被約なら $J_E=0$ となり、積分比 $R(S)$ の一様上界を得る。接錐の重複を一般に除くことと、曲線上の特異点の場合が残る。

**境界で残る三次類は高々二次元。** [境界稿定理12.3](../papers/sections/exterior-three.tex) では、下記の有限距離での一般の中心ファイバーを考える。平滑化部分の三次交叉形式の階数を $w_F$、共通の境界への三次類の制限像の共通部分の次元を $s$ とすると $w_F+2s\le2$。特異点が曲線上にあってもよい。

孤立特異点のとき、[定理13.1](../papers/sections/branch-tangent.tex) と [定理14.1](../papers/sections/smoothing-one-forms.tex) は、$b_2(X)=1$ の平滑化を含む被約な解析的既約成分 $B$ に対して
$$0\le\dim T_0B-\dim B
 \le\sum_p b^{1,1}(Z,p)-w_F/2\le\sum_p b^{1,1}(\mathcal Z,p)$$
を与える。$b^{1,1}$ は Du Bois 不変量、$\mathcal Z$ は選んだ一変数平滑化の全空間。いずれかの上界が零ならば枝は滑らかであり、下記の積分比の評価に使える。

**孤立特異点の平滑化。** [境界稿定理11.1](../papers/sections/isolated-branches.tex) は、中心が標準特異点をもつ射影的な Calabi–Yau 三次元多様体で、全特異点が孤立し、個々の点で局所完全交叉または解析的にトーリックであると仮定する。$b_2=1$ の平滑化を含む変形空間の被約な解析的既約成分は滑らかである。[補題8.2](../papers/sections/link-transversality.tex) でリンク上の三次類を外側と平滑化部分から来る類に分け、[第9–10節](../papers/sections/toric-filling.tex) で体積形式の周期を使って局所の枝と大域変形の横断性を示す。異なる枝が交わる場合も扱える。

**変形空間の境界と短い整三次類。** [境界の独立稿](../papers/boundary-periods.tex) の定理1.1は $n=h^{2,1}>0$ で、一般点で Kodaira–Spencer 写像が同型の代数族を扱う。族の同型類で割った基底で、最上段の Hodge 線束の延長と正の交点数をもち有限距離にある境界成分をとる。一般の中心ファイバーを標準特異点をもつモデルに替え、埋め込みの変形から射影変換を除いた切片の一つの枝をとる。各成分でこの枝の正規化写像の微分が境界の一般点で単射ならば、Hodge 計量の Weil–Petersson 計量に関する跡の平均 $R(S)$ を **第三 Betti 数だけで抑えられる**。従ってある変形点で整三次類の第一極小値 $\lambda_1$ にも一様な正の下界がつく。

[定理2.2](../papers/sections/regular-kodaira.tex) は正則部分での一次変形を射影計量の調和代表から検出する。[定理6.2](../papers/sections/branch-differential.tex) で対数 Kodaira–Spencer 行列式の位数を、正規化の微分の消滅位数と分岐指数で評価する。各中心が滑らかか、上記の定理11.1の仮定を満たせばこの条件が成り立つ。一般の枝でこの条件が成り立つかどうかと、$R(S)$ が有界な場合に $d$ の上界を得ることが残る。

## 閉区間と一形式

**区間と直径の対数。** $D$ を体積 $1/6$ での直径、$\lambda_1$ を整三次類の第一極小値とする。下記の閉区間の場合で $D\to\infty$、$\tau$ が有界なら [定理85.1](../papers/sections/interval-log.tex) と [定理86.2](../papers/sections/one-period.tex) により
$$d=O\left(\frac{D^{12}}{(\log D)^6}\right)\quad\Longrightarrow\quad
  \lambda_1=O\left(\frac{\log D}{D^3}\right),$$
$$d=O\left(\frac{D^{12}}{(\log D)^{9/2}}\right)\quad\Longrightarrow\quad
  (\log D)^{1/4}\lambda_1\to0.$$
$b_3\ge4$ なら前者で族の積分比 $R(S)$ に $cD^6/(\log D)^2$ の下界がつき、後者でも $R(S)/\sqrt{\log D}\to\infty$ となる。各半径で別々に誤差の最大値を使うと、誤差の和が半減の回数に比例する。[第83節](../papers/sections/direction-slice.tex) は一形式の成分の絶対値の平均と異なる中心での球の重なりを使い、この回数の平方根で抑える。[第84節](../papers/sections/interval-angle.tex) で二つの円周の上の次の角度を貼り合わせると、整二次類の自乗か二つの整三次類の周期から矛盾が出る。第86節は二組のうち一組だけに貼り合わせを適用する。

**一形式の固有値と区間への収束。** 直径一での一形式の Hodge Laplacian の固有値を実重複度込みで $\sigma_j$ とする。[定理77.1](../papers/sections/one-spectrum.tex) は $\sigma_3$ に絶対的な正の下界を与える。[定理78.1](../papers/sections/mirror-spectrum.tex) は Picard 数一で鏡をもつ軌道曲面への収束ならば $\liminf\sigma_1>0$ とする。鏡の上での密度の下界も第三 Betti 数の上界も使わない。

関数の勾配とその $J$ 倍全てに直交する部分の第一固有値を $\tau$ とする。$b_3$ が有界で、剛性的ならそのまま、それ以外なら [定理18.1](../papers/sections/all-scales.tex) の $r=1$ の点を選ぶ。直径一で閉区間に収束すれば、[定理81.1](../papers/sections/interval-directions.tex) から
$$\min\{\tau^{-1},\ D^{3/5}\lambda_1,\ D^{6/5}/d\}\to0.$$
$D$ は体積 $1/6$ での直径、$\lambda_1$ は整三次類の第一極小値である。$\tau$ が有界なら [定理79.1](../papers/sections/interval-frame.tex) で五つの縮む方向が得られる。[命題80.1](../papers/sections/interval-flag.tex) で先に現れるトーラスの一方向を除いて整類を作ると、第三の方向は区間の接方向の $J$ 倍に限られる。$\tau$ の発散も、この配置での原始次数の発散も排除できていない。

## 正則部分と軌道体

**直径一での軌道体の極限。** $b_3$ は有界、剛性的な場合はそのまま、それ以外は [定理18.1](../papers/sections/all-scales.tex) の $r=1$ の点を選ぶ。原始次数が発散すれば、[系76.2](../papers/sections/surface-orbifold.tex) により直径一での集積極限がコンパクトな Riemann 軌道体ならば **閉区間か鏡映による境界をもつ実二次元の軌道体** である。直径の発散に Dai–Liu 系1.9を使う。一般の極限が有限群の商で局所的に記述されるかどうか、また上の二つの可能性を排除できるかは未解決である。

[命題70.1](../papers/sections/character-test.tex) は一方の極限での平行移動を他方の指標で測り、[命題71.2](../papers/sections/small-harmonic.tex) は格子の変化を特異集合までの距離の $1/4$ 乗で評価する。[定理72.1](../papers/sections/lattice-extension.tex) で鏡がない場合の格子の延長を得る。実二次元では二つの周期がすぐには得られない場合を [定理73.1](../papers/sections/surface-flat.tex) で平坦トーラスの有限商に帰着し、[第74節](../papers/sections/flat-cylinder.tex) と [命題75.1](../papers/sections/transverse-period.tex) で閉測地線の近くに第二の整三次類を作る。鏡のないコンパクトな軌道曲面に収束すれば、変形点の選択によらず [定理76.1](../papers/sections/surface-orbifold.tex) により $D^{3/2}\lambda_1\to0$、$\lambda_2\to0$ と二つの短い類の周期が張る面積の下界を得る。

**正則部分の閉路と整三次類。** 直径一の極限の滑らかな三次元の開集合で、正則三次形式の水平成分が非零とする。[定理64.1](../papers/sections/harmonic-dual.tex) は最初のトーラスの双対格子から重み付き調和一形式を作る。[第65節](../papers/sections/loop-tube.tex) と [定理66.1](../papers/sections/loop-integrals.tex) は閉路積分が非零なら、$b_3$ 有界の下で長さ $O(D^{-3}/r)$ の整三次類を与える。$r$ は直径一で最初のトーラスが現れる尺度。[定理67.1](../papers/sections/period-vanishing.tex) は剛性的な場合、または定理18.1で変形を選んだ場合に、一周して元に戻る切断の閉路積分が零になることを示す。

[第68節](../papers/sections/monodromy-growth.tex) はコンパクトな Riemann 軌道体の正則部分で、商をとる前の正規球に延びる局所系のモノドロミー群が多項式増大であることを示す。[系69.3](../papers/sections/compact-forms.tex) は **最初の格子が正規球に同じ階数の連続な格子として延びる** という仮定の下で、上の変形の条件なら実三次元の軌道体を排除し、鏡のない二次元の軌道体で最初のトーラスを円周に限る。必要な延長は上の定理72.1で示す。

**滑らかな閉極限を全次元で除く変形。** [定理63.1](../papers/sections/closed-three.tex) は、直径を一に直した Ricci 平坦計量の滑らかな閉三次元多様体への収束を排除する。ここでは変形を選ぶ必要も第三 Betti 数の上界もない。$b_3$ が有界で、剛性的な場合はそのまま、それ以外では [定理18.1](../papers/sections/all-scales.tex) の $r=1$ の変形点を選べば、原始次数が発散する列の直径一での集積極限は **どの次元でも滑らかな閉多様体にならない**。[系63.2](../papers/sections/closed-three.tex) の次数への帰着は Dai–Liu 系1.9を用いる。境界や特異点の現れる場合が残る。

[命題60.1](../papers/sections/controlled-centres.tex) では調和座標の Hessian の平均を使い、例外集合の外でトーラスと球の体積を一様に比較する。[命題61.1](../papers/sections/angle-connection.tex) では、角座標の微分を貼り合わせた一形式の外微分を底からの引き戻しにする。三次元では正則三次形式の位相を選び、[定理62.2](../papers/sections/dual-closed.tex) により最初のトーラスの双対格子から零点のない閉一形式を作る。閉極限の基本群は有限なので、コンパクトな普遍被覆に移ると原始関数の最大点で矛盾する。

**滑らかな閉曲面への収束。** $b_3$ が有界で直径一の測度付き極限が滑らかな閉曲面なら、[定理59.1](../papers/sections/surface-periods.tex) は体積 $1/6$ の計量の直径 $D$ と整三次格子の第一・第二極小値について
$$ D\to\infty,\qquad D^{3/2}\lambda_1\to0,\qquad D\lambda_2\to0,\qquad D^3\lambda_1\lambda_2\to0 $$
を与える。さらに二つの整三次類について、周期が張る面積にノルムの積の正の定数倍の下界を得る。従って [系59.2](../papers/sections/surface-periods.tex) により、剛性的な場合、または [定理18.1](../papers/sections/all-scales.tex) で $r=1$ の点を選んだ場合には、この収束は起こらない。原始次数と直径の間の不等式や、滑らかなトーラス束の存在は仮定しない。

[第55節](../papers/sections/surface-centres.tex) と [第56節](../papers/sections/lattice-limits.tex) では、異なる中心で見えるトーラスの尺度を比較する。[定理57.1](../papers/sections/surface-lattice.tex) は各段の周期格子を底の滑らかな部分に連続に延ばし、[定理58.1](../papers/sections/period-transport.tex) は最初の格子の双対に対する正規化した周期の局所一定性を与える。球面の接束に至る所で非零の切断がないことを使って、最初のトーラスが円周であることと、第二のトーラスまでで二つの独立な周期が得られることを示す。

**有限群の商特異点をもつ極限。** $b_3$ が有界で原始次数が発散する列の Ricci 平坦計量を直径一に直す。[系53.2](../papers/sections/orbifold-products.tex) により、測度付き集積極限がコンパクトな Riemann 軌道体なら、区間、実二次元の軌道体、向き付け可能な実三次元の軌道体のいずれかである。四次元は [定理53.1](../papers/sections/orbifold-products.tex)、五次元は [定理54.1](../papers/sections/five-rigidity.tex) が排除する。この二つの排除には直径の発散も Betti 数の上界も不要である。

三次元の軌道体では [定理51.1](../papers/sections/orbifold-three.tex) により鏡映による境界はなく、正則点の小球の整類の周期は滑らかな閉極限と同じ漸近式を満たす。この非零性を第64–72節で使う。一般の極限が軌道体になるかどうかは分かっていない。

**全ての中心での球。** 各点 $x$ の半径 $r$ の閉球を半径一に直し、実 $m$ 次元のユークリッド単位閉球との中心付き Gromov–Hausdorff 距離を測る。中心についての上限を $e_m(X,r)$ とする。[定理48.1](../papers/sections/common-radius.tex) は Picard 数一で、任意の Ricci 平坦 Kähler 計量と任意の $r>0$ に対して $e_1,e_4,e_5$ に絶対的な正の下界を与える。$e_3\to0$ ならば球から得る共通の整三次類 $v$ は非零で、
$$ |Q(v,\Omega)|\sim\frac{\sqrt V}{\sqrt8\,\omega_3 r^3}\inf_x\mu(B(x,r)). $$
$V$ は全体積、$\mu$ は確率測度、$\omega_3=4\pi/3$、$\Omega$ は Hodge ノルム一の正則三次形式である。

さらに [定理45.1](../papers/sections/uniform-balls.tex) は異なる半径での整類を比較する。[定理48.4](../papers/sections/common-radius.tex) は $h^{2,1}>0$ で一般点の Kodaira–Spencer 写像が同型の準射影的な族において、一つの変形点を選び、**全ての半径で同時に** $e_3$ にも絶対的な正の下界を与える。共通の半径を直径の発散から作ることと、球が二次元に近い場合が残る。

## トーラスの長さと周期

**直径と次数の必要条件。** $b_3$ を有界とし、体積 $1/6$ の Ricci 平坦計量の直径 $D$ が発散するとする。直径を一にした測度付き極限の本質次元が二なら、$H^3(X,\mathbb Z)$ の第一極小値 $\lambda_1$ について、[定理34.1](../papers/sections/diameter-power.tex) は変形の選択によらず
$$ d=o(D^6)\quad\Longrightarrow\quad D\lambda_1\longrightarrow0 $$
を与える。剛性的な $b_3=2$ の場合、または $b_3\ge4$ で [定理18.1](../papers/sections/all-scales.tex) の $r=1$ の点を選ぶ場合には
$$ \min\{D^6/d,\,D\lambda_1\}\longrightarrow0 . $$
従ってこの選択の下では $d=O(D^6)$ でも $D\lambda_1\to0$。さらに $b_3\ge4$ なら二つの計量の積分比について $R(S)/D^2\to\infty$ が必要になる。逆に第一極小値がその上限の一定割合以上の点で $R(S)$ が有界なら、[系87.3](../papers/sections/surface-log.tex) により $d\ge cD^{12}/(\log D)^3$ が必要である。いずれも $d$ の上界を与えるものではない。

[系28.3](../papers/sections/last-product.tex) により、本質次元二で $D\lambda_1$ に正の下界がある場合、面積が $o(D^{-1})$ で Kähler 角が一様に零に近づくシンプレクティックな実二次元トーラスが存在する。[定理29.1](../papers/sections/plateau-class.tex) はその双対を拡大の途中の四次元の球から得る整類と同定する。複素曲線であることは示していない。[第30節](../papers/sections/symplectic-average.tex) では二つの大きい円周を含む底への固有写像に局所条件を課し、閉二形式で円周座標の差を平均して小さいトーラスの周期を取り出す。

**最後の円周のねじれ。** [定理38.2](../papers/sections/circle-powers.tex) では、本質次元二で $b_3=2$ または定理18.1の $r=1$ の点を使い、$D\lambda_1$ に正の下界を課す。$d=o(D^8)$ なら、[命題35.1](../papers/sections/bounded-frame.tex) で選ぶ中心では四つの円周が順に異なる尺度で現れる。初めの二つの半径 $r\ge u$ は $u/r\le C d/D^8$ を満たす。小さい正方形と三次元トーラスの積の上で [最後の円周束](../papers/sections/final-circle.tex) を作ると、[Euler 数](../papers/sections/circle-euler.tex) は第一・第三方向の上で非零、第二・第三方向の上で零になる。最初に二方向が同じ尺度で現れる場合は $d\ge cD^8$ が必要になる。

**異なる尺度での崩壊。** [短い整三次類稿第22節](../papers/sections/flat-frames.tex) と [第23節](../papers/sections/torus-scales.tex) では、$b_3$ が有界で $d=H^3$ が発散する列を調べる。直径を一にした Ricci 平坦計量の測度付き極限が本質次元 $2\le k\le5$ なら、ほとんど全ての点の近くで中心と半径を選ぶと、それより十分小さい任意の尺度での集積極限が $\mathbb R^q\times T^l$ になる。$T^l$ は平坦トーラスで $k\le q\le q+l\le6$。

$k=2$ なら変形を選び、$q=2$ で四つの方向が同じ尺度で現れる $l=4$ を排除できる。剛性的な $b_3=2$ も含む。球の半径を二倍にした体積比が $2^{5/2}$ となる尺度では $1\le l\le3$ であり、体積比が $2^{11/2}$ となるさらに小さい尺度が必要である。証明では、調和三形式の正規直交基底の二乗和の積分が $b_3$ になることを使い、体積の小さい球上で作る整三次類の Hodge ノルムを評価する。

[第24節](../papers/sections/frame-transport.tex) と [定理25.1](../papers/sections/second-torus.tex) では、初めに円周が一つだけ現れる場合に、閉路に沿う小球で次のトーラスの円周座標を貼り合わせる。二つの尺度から作った整三次類の周期の主項は同じ実直線に入り、二番目に現れるトーラスの次元は高々二である。従って少なくとも三つの異なる尺度が必要になる。[定理33.1](../papers/sections/two-large-circles.tex) は、初めの二方向の後で尺度が変わり、残る二平面がシンプレクティックで、尺度の比に条件 (160) を課した場合に、三つ目の方向の周期を作る。

**境界と特異点。** [定理39.1](../papers/sections/three-lines.tex) は三次元ユークリッド空間が距離を保って入る拡大極限を平坦な商に限り、四次元以上の半空間を排除する。[第40節](../papers/sections/interior-forms.tex) と [定理41.1](../papers/sections/boundary.tex) により、空でない境界をもつ滑らかなコンパクト Riemann 多様体が極限なら実次元は一か二に限られる。これには直径の発散も $b_3$ の上界も不要である。

[命題42.1](../papers/sections/measured-coordinates.tex) と [定理43.1](../papers/sections/algebraic-products.tex) は、極限がコンパクト多様体に双 Lipschitz 同相で、補助計量の体積に関する密度が $L^3$ に入る場合に、四次元と五次元を除く。極限計量の滑らかさは要しない。[定理44.1](../papers/sections/singular-extrema.tex) は三次元で密度が $L^p$、$p>3$ に入る場合に、境界があるか、向き付け不可能か、定理20.1の球の整類が有理係数で消えるなら、内部の少なくとも一点で非ユークリッド的な拡大極限が必要であることを示す。

**滑らかな閉極限の周期の計算。** [短い整三次類稿第21節](../papers/sections/smooth-limit.tex) では、直径一の極限が滑らかな閉三次元多様体であると仮定して、向きの類の引き戻し $v_i$ について $D_i^3 |Q(v_i,\Omega_i)|\to\min_Y\rho/\sqrt{48}>0$ を得る。ここで $\rho$ は極限確率測度の密度。この非零性を第63節の背理法に使う。

**三次元の極限での必要条件。** [短い整三次類稿第20節](../papers/sections/regular-balls.tex) では、$h^{2,1}>0$ で各変形型の全変形方向を含む代数族を一つずつ選ぶ。$d=H^3$ の発散する列で、変形点を任意に選び直径を一に直した全ての測度付き集積極限が本質次元三だとする。本質次元はほとんど全ての点のユークリッド接錐の次元である。十分ユークリッド空間に近い小球から整三次類を作ると、半径に正の下界を固定したとき、十分先では全変形点でこの類が有理係数で零になる。従って正則点での三つの近似座標の勾配は複素直線を含む配置に近づく。ファイバーを与える写像や積計量との比較は用いない。本質次元の異なる極限が共存する場合は残る。

**実三次元の底で一本の類を使う場合。** [短い整三次類稿第19節](../papers/sections/fiber-class.tex) では、直径を一にした非負 Ricci 曲率の多様体で、離れた二つの開集合から実三次元の球への固有全射を比べる。ファイバーの連結性と式 (81) の距離比較を仮定する。どちらか一方のファイバーの直径が一様に十分小さければ、底のコンパクトな台をもつ最高次の整類を引き戻して零延長した二つの類は、符号を除いて一致する。ファイバーの同相型を指定する必要はない。

$h^{2,1}>0$ なら、この類が有理係数で非零となる上記の崩壊を一つの変形点で一斉に排除できる。したがって、各変形型で選んだ全変形方向を含む代数族について、直径の発散するどの列でも部分列上でこのような崩壊があれば、$H^3$ は有界である。Colding–Naber の極限測地線の定理と Dai–Liu の系1.9を使う。直径発散からこの仮定を得る問題が残る。以下の二本の周期を使う場合とは変形点の選択が異なる。

## 変形点と整三次類

**全ての長さでの周期の面積。** [短い整三次類稿第18節](../papers/sections/all-scales.tex) では $g=b_3/2\ge2$ とし、全変形方向を含む次元 $g-1$ の代数族を考える。ある一点で、三次の自由整格子の全ての $u,v$ が同時に
$$ \left|\operatorname{Im}\left(Q(u,\Omega)\overline{Q(v,\Omega)}\right)\right|
       \le C_g\|u\wedge v\|^{1+1/256} $$
を満たす。$Q$ は交叉形式、$\Omega$ は単位正則三次形式で、長さと余体積は Hodge 計量で測る。同じ点で第一極小値は族での上限の正の定数倍以上である。全ての階数の原始部分格子に重みを付け、接空間の部分空間での Levi 形式の跡を使う。

**直径に比例する尺度での十分条件。** [短い整三次類稿の系17.7](../papers/sections/circle.tex) は $b_3$ を固定し、各変形型の全変形方向を含む代数族を一つずつ選ぶ。体積 $1/6$ の Ricci 平坦計量の直径が発散するどの列でも、部分列上で直径に比例する尺度に次のいずれかの積領域があれば $H^3$ は有界である。計量を積と一様に比較できることを仮定する。

- 開区間上で、[第16節](../papers/sections/interval.tex) の五次元の冪零多様体の有限アフィン商がつぶれる。
- 開区間上で、[第17節](../papers/sections/circle.tex) の四次元多様体上の円周束がつぶれる。例えば四次元の部分が Ricci 平坦 Kähler 計量をもつ K3 曲面で、円の長さと K3 曲面の直径が零に近づき、接続の曲率の上限とその直径の積が有界な場合を含む。
- 実二次元の球上で、四次元トーラス、または交換子代数が一次元で Kähler 類の制限が零の冪零多様体がつぶれる。

剛性的な $b_3=2$ も含む。一様な比較のもとでの二つの独立な周期の構成と Dai–Liu の系1.9を使う。[系18.8–18.9](../papers/sections/all-scales.tex) により、比較定数と尺度の比例定数は部分列を選んだ後でよい。例えば円周束では、選んだ変形点で元の計量による領域の体積は、尺度を変えた後の円の長さの $1/256$ 乗の定数倍以下になる。**直径の発散からこの仮定を導く問題は未解決**である。

**小さい冪零ファイバーから得る整三次類。** [短い整三次類稿第14節](../papers/sections/nil-coframe.tex) と [第15節](../papers/sections/nil-periods.tex) は、体積 $1/6$ の Ricci 平坦計量を定数倍すると、実二次元の単位球と左不変計量をもつ冪零多様体の有限アフィン商との積に一様に比較できる領域 $U$ を扱う。有限被覆上での直径が十分小さければ、線型部分は自明である。ファイバーの直径を $l$、交換子代数の次元を $t$ とすると、ある非零の整三次類 $v$ で
$$ \|v\|^2\le C l^{2+t(t+1)/2},\qquad
       \|v^{30}\|/\|v\|\ge c\sqrt{\mathrm{Vol}(U)} . $$
体積は元の計量で測る。$b_3=2$ も許す。こうした領域が直径発散時に必ず存在するかは未解決である。

**全ての $g=b_3/2\ge2$ での積分評価。** [短い整三次類稿第12節](../papers/sections/scales.tex) は、全変形方向を含む次元 $h^{2,1}$ の代数族で $\sup_S\lambda_1\ge c_g R(S)^{-1/2}$ を示す。$\lambda_i$ は三次の自由整格子の Hodge ノルムの逐次極小値、$R(S)$ は Hodge 計量の Weil–Petersson 計量に関する跡の平均。第一極小値が全点で小さければ、高次の極小値の一つが指定範囲にある部分の積分だけで評価できる。[第11節](../papers/sections/two-minima.tex) は $b_3=4$ でこの積分に点ごとの $\lambda_1^2$ を掛けられることも示す。この局所化した積分の上界は未解決である。

**同じ変形での極小値の同時指定。** [第13節](../papers/sections/prescribed.tex) は各点に長さ $e$ 以下で $(3,0)$ 成分の比が一定以上の非零整三次類がある場合を扱う。$0<r_2\le\cdots\le r_g\le1$ で $e/r_2$ が十分小さければ、ある点で $\lambda_i$ は $r_i$ の定数倍の範囲に全て同時に入り、最短直線は $(3,0)+(0,3)$ に近い。同じ点の全接方向で Hodge 計量は Weil–Petersson 計量の $(r_2/e)^2$ 倍の正の定数倍以上になる。系13.2は底が実二次元と三次元のトーラス積崩壊の両方を許した場合の必要条件を与える。

**変形で除ける崩壊。** [短い整三次類稿第10節](../papers/sections/period-weights.tex) では $g=b_3/2\ge2$、$\tau>0$ に対し、長さ $e(g,\tau)>0$ 以下の全ての整三次類が張る実空間 $E$ を扱う。変形を選んで、$E$ 全体が実一次元以下で $(3,0)+(0,3)$ 成分に近いか、$E$ 全体で $(3,0)$ 成分の比が $\tau$ 未満となるようにできる。後者の次元にも制限があり、$b_3\le12$ ならどちらの場合も $\dim E\le1$。これで底が実二次元で体積に正の下界をもつ [第7節](../papers/sections/collapse.tex) のトーラス積崩壊を、その変形上で排除できる。直径発散からの積領域の構成と、短い類が一本しかない場合が残る。

## 小さい倍数と第二 Chern 数

**第三 Betti 数と第二 Chern 数からの評価。** [主稿第22節](../papers/sections/low-sections.tex) で $d=H^3$、$c=Hc_2(X)$ とすると
$$ d\ge8000,\quad b_3\ne4 \quad\Longrightarrow\quad
     d\le\max\left\{\frac c2,\frac{81c^3}{2(4-b_3)^2}+\frac{64}{243}\right\} . $$
また、一次元閉部分スキーム $Z$ で $b=HZ$、$p_a(Z)\ge2$ なら、$d\ge8000$ の下で $6d<49b^3-5b^2$ を得る。非常に一般の $G\in|2H|$ で $\mathrm{Pic}(G)$ を捩れで割った群が $H|_G$ で生成されることを使う。$d\ge25000$ で $|H|$ が自由なら $|H|$ 自身で同じ結論が得られ、両方の上界がさらに改善する。**$c$ の上界を $b_3$ から得る問題と $b_3=4$ の場合が残る。**

**次数が大きいときの小さい倍数。** [主稿第21節](../papers/sections/primitive-clusters.tex) では $d=H^3\ge8000$ なら **$|H|$ の一般元は滑らか、$|2H|$ は基点自由、$3H$ は非常に豊富** であることを示す。より一般に、$k\ge1$ で $kH$ が長さ $k$ 以下の零次元部分スキームを分離しないのは、$HE=p_a(E)=1$ の整曲線 $E$ 上の $kH$ に線形同値な有効 Cartier 因子である場合に限り、その場合は必ず失敗する。該当する $E$ は有限本で相異なるものは交わらない。乗数イデアル、曲線の分離定理、主稿第15節を組み合わせる。

**二倍の偏極での帰着。** [Hodge 軌跡稿第16節](../papers/sections/double-surface.tex) では、滑らかな $S\in|2H|$ 上に $D\in\mathrm{Pic}(S)$ があれば
$$ a=DH>0,\quad D^2+2a>0\quad\Longrightarrow\quad d=H^3\le\max\{2^{78},10a^3\} . $$
$D$ の有効性は不要。証明では普遍拡大を二つの安定な商に分け、[主稿第20節](../papers/sections/primitive-sections.tex) の点の同時分離から、小さい $D$ を曲線の差で表す。大きい $d$ に対して滑らかな曲面は取れる。条件を満たし $a$ が $b_3$ で抑えられるような $D$ をもつ曲面の存在は未解決である。

## 曲面上の類と曲線の種数

**原始曲面一つを使う評価。** [主稿第19節](../papers/sections/primitive-extension.tex) で $S\equiv H$ は有効因子、$D$ は $S$ 上の Cartier 因子とする。$E=2D-S|_S$ とおくと
$$ H^3\le\max\{-6E^2,22|EH|+2112\} . $$
$S$ は特異でもよい。$EH=0$ かつ $d=H^3>1$ なら $-E^2\ge d/3-8(6d)^{2/5}$。曲面そのものの存在は Riemann–Roch から従う。$b_3$ から一つの $E$ の交点数を抑えるところが未解決である。証明には第一 Chern 類が原始的な拡大の安定性と主稿定理18.1を使う。

**一つの曲面上の直交類による帰着。** [Hodge 軌跡稿第15節](../papers/sections/parity.tex) では $d=H^3$、$n\ge8192$ とする。滑らかな $S\in|nH|$ 上で整 Hodge 類を $H$ の直交補に射影し、得られる格子 $\Lambda_S$ に交点形式の負号をつける。初めから直交する類 $D$ をとり、$D+2\Lambda_S$ の中で $\pm D$ 以外の二乗長が $-D^2+1$ 以上であることを求める。曲面とこのような類を動かし $-D^2>0$ の最小値を $\tau_n$ とすると
$$ d\le2048\tau_n^2/n^3,\qquad \lim_{n\to\infty}\tau_n^2/n^3=d . $$
従って各 $X$ で **一つの** $n$ と一つの $D$ について $-D^2/n^{3/2}$ を $b_3$ だけで抑えれば十分である。その構成が未解決である。$n\ge2^{26}d$ なら最小値を与える類は互いに交わらない同次数の二つの連結被約曲線の差となる。

**任意の重複度の曲線による帰着。** [主稿第15節](../papers/sections/frobenius-genus.tex) では、一次元閉部分スキーム $Z\subset X$ で $b=HZ$、$d=H^3$、$\gamma=p_a(Z)-1$ とおき、
$$ \gamma\ll (b/d^{1/3})^{3/2}+b^2/d,\qquad
   \gamma\ge1 \ \Longrightarrow\ d<225b^3/14 $$
を示す。重複度も次数に含め、非被約構造、複数の成分、埋め込まれた点を許す。生成点で局所完全交差なら $\gamma\ge1$ から $d\le10b^3$ を得る。$b\le d$ かつ $\gamma\ge1$ なら任意の $Z$ で $d<26b^3/\gamma^2$。一般曲面上の点の分離と正標数での Frobenius の反復を使う。従って $b_3$ から算術種数二以上の $Z$ 一つの次数を抑えればよい。

**曲面上の交点数でも使える評価。** [Hodge 軌跡稿第13節](../papers/sections/affine.tex) の系13.3では、$n\ge8192$、滑らかな $S\in|nH|$、$D\in\mathrm{Pic}(S)$ に対し
$$ a=DH>0,\quad \Gamma=(D^2+na)/2>0\quad\Longrightarrow\quad d\le10a^3 . $$
$a\le d$ なら $d<16a^3/\Gamma^2$ となる。$D$ の有効性は不要。特に $n=8192$ でもよい。このような $D$ の最小次数を Betti 数から抑える問題が残る。

## Chern 指標と Hodge 軌跡

**階数に依存しない Chern 指標の上界。** [主稿第17節](../papers/sections/weighted-restriction.tex) は滑らかな射影曲面で、捩れなし層の整曲線の正規化への制限を扱う。[第18節](../papers/sections/frobenius-chern.tex) では $X$ 上の傾き半安定な捩れなし層 $V$ について、$c_1(V)\equiv\operatorname{rk}(V)\lambda H$、$z_i=[e^{-\lambda H}\operatorname{ch}V]_i$、$K=-Hz_2/d^{1/3}$ として
$$ \int_X z_3\le(13/2)K^{3/2}+2K^2/d^{1/3} $$
を示す。反射的なら左辺に絶対値を付けられ、$K\le d^{2/3}$ なら右辺の第二項は不要である。特に $c=Hc_2(X)$ について
$$ b_3\ne4 \quad\Longrightarrow\quad d\le\max\{1,c,144c^3/(4-b_3)^2\}. $$
[第13節](../papers/sections/all-restrictions.tex) では $c/d^{1/3}\le10^{-12}$ なら $b_3=4$ で、全曲線上で余接束の傾きを抑える。従って $c$ が有界で $d\to\infty$ なら有理曲線の $H$ 次数は少なくとも $\sqrt d$ の正の定数倍となる。$b_3$ による $c$ の上界は得られていない。

**交点数だけによる帰着。** [Hodge 軌跡稿第14節](../papers/sections/spectrum.tex) では滑らかな $S\in |nH|$ と整 Hodge 類 $D$ を動かす。$L=H|_S$ とし、$DL=0$ で $N=-D^2>0$ の $2n$ での剰余が $[4n/3,3n/2]$ に入る最小の $N$ を $s_n$ とする。定理14.1は
$$ H^3\le\lim_{n\to\infty}s_n^2/n^3\le 4H^3/3 $$
を与え、$H^3>6$ なら左は等号。従って各 $X$ で任意に大きい $n$ に対し $s_n\le F(b_3)n^{3/2}$ を示せれば $H^3\le F(b_3)^2$ となる。この一様上界が未解決である。Hodge 軌跡の次元や曲面の Picard 数を指定する必要はない。

**直交する最短類による帰着。** [同第12節](../papers/sections/orthogonal.tex) では整 Hodge 類を $L$ の直交補に射影する。射影格子で最短の非零ベクトルのうち、射影前から $L$ に直交するものの二乗長の最小値を、滑らかな $S$ も動かして $\lambda_n$ とする。$n\ge8192$ が 8 の倍数なら
$$ n^2H^3/4096 < \lambda_n \le (n-8)(n-n/8)H^3 . $$
この最小化では Hodge 軌跡の次元を問わない。$n=8192$ に固定して $\lambda_n$ を $b_3$ で抑えることが残る。

**実パラメータによる帰着。** [同第9節](../papers/sections/pencil.tex) では $S\in|136H|$ に固定する。偏極変形を許し、線形系内の局所次元が $(b_3-2)/2$ 以下の解も採用する。$\sqrt2-1$ から残る有限個の有理例外と区間の両端までの距離を $R_\theta$ とすれば $(516256/3)H^3\le b_3+4/R_\theta$。$R_\theta$ に $b_3$ だけで決まる正の下界を与える問題も残る。

## 補助結果と文献への入口

### 代数的な帰着

- [主稿](../papers/cy3-boundedness.tex) 第1–7節で $x=H/d^{1/3}$ として $xC$ から整曲線の算術種数を評価し、種数二以上の整曲線の最小次数を抑える問題に帰着する。付録は Xu 第7–8節の対称微分の議論のうち必要な構成を再証明する。第8節は $xZ\le 1/19660800$ の下で非被約でも局所平面、または局所完全交差で双対化層が nef なら $p_a(Z)\le1$ を示す。定理8.4は滑らかな有理曲線上の五重までの構造を爆発で扱う。第11節はこの部分に依存しない。

- [主稿第9節](../papers/sections/all-genera.tex) は任意の一次元閉部分スキームについて $b=HZ$ として $p_a(Z)-1\le b^2/(2d)+b/2+\min\{6b,96d\}$ を与える。特に $S\in|nH|$ が滑らかなら、$S$ 上の有効因子 $Z$ について $-Z^2\ge(n-13-b/d)b$ となる。安定性に関する予想も三次元の導来圏の不等式も使わない。

- [主稿第11節](../papers/sections/universal-genus.tex) の定理11.1は $x=H/d^{1/3}$ として、任意の一次元閉部分スキーム $Z$ について $xZ\le1/24$ なら $p_a(Z)\le1$ を示す。双対化層の切断で作る拡大束の対称冪を使う。多重構造の局所形に制限はない。従って $b_3$ の上界から種数二以上の任意の構造一つの次数を抑えれば十分である。[多重構造ノート](thickenings.md) 参照。

- [主稿第12節](../papers/sections/small-discriminant.tex) では非常に一般の $G\in|8H|$ 上の全曲線に対し、判別式の小さい半安定束の制限の平均傾きからのずれを階数によらず評価し、第三 Chern 数の不等式を示す。ここでの証明は標数零での対称冪を使う。[第13節](../papers/sections/all-restrictions.tex) は固定階数、$c_1(V)\equiv0$、$x c_2(V)$ が十分小さい半安定束について、全ての曲線の正規化で傾きの二乗和の平方根を $O_R(\sqrt{x c_2(V)}\,xB)$ とする。特に $c$ が有界で $d\to\infty$ なら $b_3=4$ であり、$H$ 次数が $o(\sqrt d)$ の有理曲線はない。

- [主稿第14節](../papers/sections/normalized-schemes.tex) は $U=xZ$、最大重複度 $m$ に対し $p_a(Z)-1\ll m^2U^2$ を与える。$m_0$ を $xB\le1/153600$ の有理成分の最大重複度（該当なしなら一）とすれば $p_a(Z)-1\ll m_0^2 U^3$。$x c_2(X)\le10^{-12}$ なら任意の一次元閉部分スキームで $m_0=1$。

- [Hodge 軌跡稿第10–13節](../papers/sections/orthogonal.tex) は全整数 $n\ge8192$ で $\Delta\le n^2d/4096$ の類を、次数を中央に移してから捩れを除き二つの有効因子の差として一意的に表す（定理11.1の次数範囲）。[曲線への制限](../papers/sections/curve-sections.tex)・[積の持ち上げ](../papers/sections/signed.tex)・主稿第9節を用いる。8 の倍数では直交する最短類について $n^2d/4096<\lambda_n\le(n-8)(n-n/8)d$。[第13節](../papers/sections/affine.tex) は $DL=a$ 固定での最小値の一次式と、$n\ge8192$、$a>0$、$\Gamma=(D^2+na)/2>0$ から $d\le10a^3$ を与える。$a\le d$ なら $d<16a^3/\Gamma^2$。$a\le d$、$\Gamma\ge-n/4$ で $n\ge16a^{3/2}/\sqrt d+32$ なら、捩れを除き被約曲線で表せる。[主稿第16節](../papers/sections/one-layer.tex) は一成分の厚みを取り替えて重複による種数の減少を測る。

- [普遍被覆稿](../papers/cover-cubic.tex) は、$d$ の有界性と普遍被覆の整三次形式の同型類の有限性を同値にする。どの連結有限エタール被覆上でも整 nef 類は半豊富であり、普遍被覆の II 型収縮は存在しない。普遍被覆またはその変形にファイブレーションがあれば Engel–Filipazzi–Greer–Mauri–Svaldi の系8.3を適用できる。第5節では別の滑らかな双有理模型の豊富類を戻したときの三乗の減少で三重積全体を評価する。さらに第6節は被覆の階数が二なら変形と双有理写像の列でファイブレーションに至る場合まで扱う。[外部入力と検証](cover.md) 参照。単連結で階数一のとき三次形式への帰着は自明になる。

### 退化と整周期

- [短い整三次類の独立稿](../papers/short-classes.tex) は $n=h^{2,1}>0$、一般点で Kodaira–Spencer 写像が同型の準射影的基底 $S$ で、$H^3$ の第一極小値 $\lambda\le\epsilon$ の点の Weil–Petersson 体積比が $(n+1)R(S)\epsilon^{1/18}$ 以下であることを示す。$R(S)$ は Hodge 計量の跡の平均。[第5節](../papers/sections/ramification.tex) はユニポテント化の分岐指数で割った対数 Kodaira–Spencer 行列式の消滅位数が一を超える境界成分に問題を絞る。交点数が正でユニポテント部分が非自明なら、寄与するのはその対数の階数が一の場合だけ。[第7節](../papers/sections/collapse.tex) は階数一の多様体において、底が実一次元のトーラス積崩壊を排除し、二次元なら独立な二つの整三次類のノルムの積を評価する。原始次数への応用は系6.1の二条件と Dai–Liu [2612.26793v2](https://arxiv.org/abs/2612.26793v2) 系1.9に依存する。

- [短い整三次類稿第26節](../papers/sections/torus-flag.tex) は一度現れたトーラス方向がさらに小さい尺度では実直線に移ることを示し、調和座標の Gram 行列を中心で正規化して、各尺度のトーラスの体積を元の尺度に戻した積を評価する。[定理27.1](../papers/sections/flag-periods.tex) は $b_3$ 有界、直径 $D$ 発散、本質次元二のとき $\min\{D^3/d,D\lambda_1\}\to0$ を示す。変形は不要。従って $d=O(D^3)$、$b_3\ge4$ で各族の $\lambda_1$ の上限の一定割合以上の点を選んでいれば、定理12.1から $R(S)/D^2\to\infty$ が必要。

- [短い整三次類稿第31節](../papers/sections/one-form-decay.tex) は閉一形式の微分の評価を小さい尺度へ移す。[第32節](../papers/sections/two-coordinate-slice.tex) は二つの調和座標の値を選んで逆像の付近での全ての拡大を比較する。[定理33.1](../papers/sections/two-large-circles.tex) は尺度の条件 (160) の下で第30節の固有写像を作る。[定理34.1](../papers/sections/diameter-power.tex) は第27節の設定で $d=o(D^6)$ なら $D\lambda_1\to0$ を示す。$b_3=2$ または定理18.1の $r=1$ の点なら $d=O(D^6)$ でもよい。系34.3の次数の評価は下界であり、上界は依然未解決。

### 証明中の参照先

- **熱流と展開**　[被覆での符号と指標の微分](../papers/sections/cover-alignment.tex)、[トーラスを逆像にもつ場合の指標の変更](../papers/sections/torus-shear.tex)、[二つの反射と第二の指標の符号](../papers/sections/second-reflection.tex)、[測地線に近い中心での平行移動と体積](../papers/sections/near-the-path.tex)、[調和関数の二乗積分の増大度](../papers/sections/quadratic-growth.tex)、[測地線に沿う対角の平均の比較](../papers/sections/moving-average.tex)、[平行移動の作用](../papers/sections/translation-action.tex)。
- **鏡と格子**　[四次元の逆像と二つの整数](../papers/sections/two-circle-stages.tex)、[二次元トーラスの中で消える閉路](../papers/sections/central-extension.tex)、[二次元トーラスに沿う小さい原始形式](../papers/sections/small-primitive.tex)、[半回転での第三の障害の変換](../papers/sections/third-transfer.tex)、[最初の指標の値の消滅](../papers/sections/second-kahler.tex)、[第二の指標の Euler 数の不変性](../papers/sections/second-invariance.tex)。
- **極限双対性**　[半平面の点までの局所等長座標](../papers/sections/mirror-parallel.tex)、[三次形式を試験テンソルで近似する](../papers/sections/cubic-approximation.tex)、[分点における角座標の接続](../papers/sections/angular-joints.tex)、[符号を固定した増分の微分](../papers/sections/oriented-increments.tex)、[もう一つの実成分と密度の微分](../papers/sections/weighted-differential.tex)、[中点での誤差と始点での微分](../papers/sections/midpoint-control.tex)、[向きの符号と原始関数の定数項](../papers/sections/signed-potential.tex)、[有限群の商での二形式の試験](../papers/sections/quotient-forms.tex)、[特異な円周に沿う帯での原始形式](../papers/sections/circular-band.tex)、[三角形に対応する形式](../papers/sections/triangle-dual.tex)、[二次の積と余次元一の原始関数](../papers/sections/weak-duals.tex)、[無限遠体積比の上限](../papers/sections/maximal-density.tex)。
- **主稿と Hodge 軌跡**　[共通の滑らかな曲面に載る曲線の種数と交点](../papers/sections/weighted-genus.tex)。
- **短い整三次類**　[積分比によらない評価](../papers/sections/angles.tex)、[消滅周期のある境界への帰納](../papers/sections/quotient.tex)、[同じ半径の球から作る滑らかな多様体](../papers/sections/reconstruction.tex)、[再構成した多様体上の閉形式](../papers/sections/smooth-current.tex)、[有限群の商の近くでの極限測度](../papers/sections/orbifold-density.tex)、[滑らかな部分での微分の積分評価](../papers/sections/form-energy.tex)、[軌道体の閉形式と整コサイクル](../papers/sections/orbifold-pullback.tex)、[二方向を同時に残すための座標](../papers/sections/two-directions.tex)。
- **変形の境界**　[上界に寄与しうる素因子でのモデル](../papers/sections/canonical-divisor.tex)。
