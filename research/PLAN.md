# Calabi–Yau 三次元多様体の有界性　研究方針

2027-01-02　v22.4　[再生成方法と資料一覧](../README.md) ｜ [作業指示](../AGENTS.md)

## 本研究の方針

**最優先目標。** 滑らかな複素射影 strict CY3 で $\rho=1$ とする。$H$ は捩れを除いた Picard 群の正の生成元。各 $B$ に対し $b_3\le B$ から $d=H^3\le D(B)$ を示す。原始偏極を固定しない。一般の場合は未解決である。Xu [2611.30618v3](https://arxiv.org/abs/2611.30618v3) 系1.2 の Betti 数の有界性を採ればこの目標は階数一全体の有界性に相当する。以下の帰着にその系は用いない。

### 現在の到達点

1. **曲線と曲面。** [主稿第22節](../papers/sections/low-sections.tex) は $d\ge8000$ とし、$b_3\ne4$ のとき $c=Hc_2(X)$ の三次式で $d$ を評価する。全ての $b_3$ で、算術種数二以上の一次元閉部分スキーム $Z$ には $6d<49(HZ)^3-5(HZ)^2$。[Hodge 軌跡稿第15節](../papers/sections/parity.tex) では $n\ge8192$、滑らかな $S\in|nH|$ 上で直交類の二倍を法とする最小性を課して、正の二乗長の最小値 $\tau_n$ により $d\le2048\tau_n^2/n^3$。
2. **普遍被覆。** [普遍被覆稿](../papers/cover-cubic.tex) により、被覆上の整三次形式の同型類の有限性と原始次数の有界性は同値である。被覆に相対 Picard 数一の因子収縮があれば $d$ は絶対有界である。$d$ が発散する列では、被覆の Picard 数が一を超えれば小収縮が必要になる。
3. **変形と曲率。** $D$ を $H/d^{1/3}$ の Ricci 平坦計量の直径とする。$d\to\infty$ なら Dai–Liu [系1.9](https://arxiv.org/abs/2612.26793v2) により $D\to\infty$。[短い整三次類稿定理18.1](../papers/sections/all-scales.tex) による変形点で [極限双対性稿系29.2](../papers/sections/one-phase.tex) を使うと、直径一の本質次元は三以下になり、下記の第7項でさらに二以下になる。変形空間の積分比 $R(S)$ の制御は [境界稿定理58.1](../papers/sections/lci-boundary.tex) などの仮定の下で得た。
4. **曲率の二乗平均の発散。** 上記の変形点では [枠の展開稿定理98.1](../papers/sections/diameter-curvature.tex) で $D_i^4 c_i/d_i^{1/3}\to\infty$、従って $d_i=o(D_i^{12}c_i^3)$ である。$b_3=4$ も含む。証明は [熱流と展開稿定理128.1](../papers/sections/exclude-rectangle.tex) による閉区間への帰着と、[枠の展開稿定理96.1](../papers/sections/interval-contradiction.tex) による $r_i^3\int|\mathrm{Rm}|^{3/2}d\mu_i$ の正の下界を使う。[同稿定理120.1](../papers/sections/interval-many-balls.tex) は局所化して $r_i^{14/5}\int|\mathrm{Rm}|^{7/5}d\mu_i$ にも正の下界を示す。$r_i$ は区間の場合に直径を除く最大の長さである。[同稿定理1.1](../papers/sections/frame-setting.tex) の熱流による商の構成と [定理45.1](../papers/sections/twist-diagonal.tex) の接続を変えた熱核の跡を使い、[命題95.1](../papers/sections/fourth-angles.tex) で長い閉路の上の周期を得る。
5. **曲率の $7/5$ 乗平均の発散。** [テンソルの近似稿定理82.1](../papers/sections/seven-fifths-divergence.tex) は同じ変形点で直径一の $\int|\mathrm{Rm}|^{7/5}d\mu_i\to\infty$ を示す。[同稿定理63.1](../papers/sections/surface-seven-fifths.tex) は二次元の極限で密度一定性と平坦性を示し、[反射の流束](../papers/sections/surface-flux-low.tex)、[三つの閉二形式の台](../papers/sections/surface-first-mark.tex)、[第二の指標が反転する閉路](../papers/sections/surface-low-graph.tex) で円板を排除する。 [定理88.1](../papers/sections/covering-volume-divergence.tex) は球の普遍被覆での体積比が一様に小さくなる領域を与え、[命題89.1](../papers/sections/covering-rank-criterion.tex) は短い閉路の群の階数の低下を示す。[曲率の拡大極限稿定理27.1](../papers/sections/isolated-quotient-limit.tex) は Picard 数一なら局所の正規被覆が非崩壊のとき非自明な孤立平坦商への収束を除く。[同稿定理28.1](../papers/sections/local-cover-energy.tex) はこの被覆で曲率の二乗積分が小さいときの正則性を示す。
6. **閉区間以外での第一極小値。** 三次コホモロジーの Hodge ノルムの第一極小値を $\lambda_1$ とする。[極限双対性稿定理100.1と系100.3](../papers/sections/fourth-minimum.tex) は、指定した点で $d=O(D^6)$ かつ $\liminf D\lambda_1>0$ ならば極限が閉区間であることを示す。[同稿定理105.1](../papers/sections/diameter-branches.tex) は閉区間以外で $d=o(D^{12}/\log^3(2+c))$ ならば $\lambda_1=o(D^{-1}+d^{1/6}/D^2)$ を与える。三次元では [円筒上の写像](../papers/sections/cylinder-characters.tex) と [第五の長さの周期](../papers/sections/fifth-spacing.tex)、二次元では [短い整三次類稿第91節](../papers/sections/surface-chern.tex) を使う。
7. **本質次元三の除外。** [トーラスの変化稿定理91.1](../papers/sections/excluding-three-dimensional-limits.tex) は、指定した変形点で外部入力の下に極限の本質次元を一、二に絞る。三を仮定し、[極限双対性稿定理168.1](../papers/sections/exclude-tilted-circle.tex) で第一の円周の方向を決定する。[曲率の拡大極限稿定理81.1](../papers/sections/classification-at-the-first-radius.tex) で二つの調和座標の等位面に沿う極限を分類する。[トーラスの変化稿定理40.1](../papers/sections/a-fixed-pair-of-integral-characters.tex) で最後の二つの長さが近い場合も格子を評価し、[同稿定理71.1](../papers/sections/a-single-character-all-around-the-circle.tex) で第五の長さの指標を第一の円周に沿ってつなぐ。[定理100.1](../papers/sections/closing-the-collection-of-integral-motions.tex) で得る二つの整三次類の周期の面積が変形点での上界と矛盾する。Xingying Li の第9、18–23節など引用した結果に依存する。
8. **本質次元二では閉円板。** [曲面の指標稿定理1.1、1.5と系1.6](../papers/sections/surface-characters-setting.tex) により、選んだ変形点で極限は閉区間または閉円板と同相な本質次元二の空間である。曲率の積分上界を仮定しない。[定理53.1](../papers/sections/the-subharmonic-logarithm-in-isothermal-coordinates.tex) は等温座標の勾配の二乗長を密度で割った商の対数の劣調和性を与える。[定理57.1](../papers/sections/excluding-closed-surfaces-as-collapsed-limits.tex) は正の発散で閉曲面を除く。[命題58.1](../papers/sections/a-boundary-distribution-for-the-four-fields.tex) により円板の境界に正の流束が残る。[定理1.7–1.10](../papers/sections/surface-characters-setting.tex) の内点の接錐と密度の評価、境界での円周平均を使う。[定理1.11、1.12](../papers/sections/surface-characters-setting.tex) は共形座標に関してほとんど全ての境界点で、全ての尺度の列について距離の極限が閉半平面となり、いずれの測度付き極限でも密度は法線方向だけの関数で三乗が凹となることを示す。[定理1.13](../papers/sections/surface-characters-setting.tex) で境界の等温座標の垂線上の密度の極限と、接線方向の対数微分の可積分性を得る。[定理1.14](../papers/sections/surface-characters-setting.tex) は密度に三分の一乗の下界を与え、$m(B_R)/R^{7/3}$ が有限の極限をもつ点でも測度付き接空間を決める。[定理1.15](../papers/sections/surface-characters-setting.tex) により、境界へ向かう格子は上三角行列を施せば階数を保って収束し、ポテンシャルには有限な極限がある。[定理1.16](../papers/sections/surface-characters-setting.tex) は第一のトーラスが水平面の $J$ 倍を含むときに重みつきの境界積分と、小さい勾配への集中の条件を与える。[定理1.17](../papers/sections/surface-characters-setting.tex) は同じ場合に、境界値の第一成分が負となるか、座標が距離の二乗より速く小さくなる点が正の次元だけあることを示す。[定理1.18](../papers/sections/surface-characters-setting.tex) は後者の次数を、接空間が扇形に限られる点で面積比により計算し、狭い扇形が現れる尺度と点集合の次元を比較する。[定理1.19](../papers/sections/surface-characters-setting.tex) は場の長さと密度の球平均を比較し、この集中が起きるなら扇形以外の距離の接空間をもつ点だけでも $(7-\sqrt3)/8$ 次元以上必要であることを示す。

[結果索引](results.md) に各稿の数値評価と証明箇所を、[整構造ノート](rank-one.md) に点検と障害を記す。階数一般については [nef 類の稿](../papers/nef-classes.tex)、Li I・II の初版については [検証資料](li-review.tex) を参照。外部結果への依存は [原稿一覧](../README.md) と各稿に示す。

以上は各稿に論証を記した段階である。幾何学的推論の点検、[有限計算の確認](../README.md)、外部定理の使用は区別する。形式証明、査読、新規性の確定は未了。

### 次に着手すること

1. **単連結の場合の直交類。** $b_3\le B$ で各 $X$ について一つの $n\ge8192$ で $\tau_n\le F(B)n^{3/2}$ を得る。大きな $n$ での曲線の実現だけでは、最小次数に既に $\sqrt d$ を含む。別の十分条件は $s_n\le F(B)n^{3/2}$ が各 $X$ で任意に大きい $n$ に対して成り立つこと。使えるのは剰余区間内の一点でよい。固定した $n$ での余有限性は高さの閾値の上界を与えない。$b_3=2$ では曲面だけを動かす。固定した切断次数での別経路は $\lambda_{8192}$ と [第9節](../papers/sections/pencil.tex) の $R_\theta$ である。
2. **低次数の部分スキームの構成。** $d$ が発散する列で、$\chi(\mathcal O_Z)<0$ かつ $HZ=o(d^{1/3})$ の一次元閉部分スキームを探す。最小の種数一の台だけを厚くしても負にはならない（系11.10）。固定した $n=8192$ での系13.3は、交点数二つと符号条件での代替になる。主稿定理19.1では曲面の次数を一に固定できる。次は $|H|$ の滑らかな曲面上で小さい類が曲線の差になる条件を調べる。さらに三次元内の曲線を厚くした基本変換により、一般曲面に含まれない曲線での傾きを調べる。
3. **普遍被覆での除外範囲。** 被覆が階数三以上のとき、ファイブレーションを持つ双有理模型の有界次数の偏極を戻したとき、三乗の負の発散を排除する。[整構造ノート](rank-one.md) 第6節の不変な半直線と第二 Chern 類を使い、変換された偏極の第二 Chern 数の上界を調べる。普遍被覆自体に相対 Picard 数一の因子収縮がある場合は解決した。小収縮を経て初めて因子収縮が現れる場合、どこまで同じ方法が使えるか調べる。階数二では両端が小収縮になる場合に、フロップの前後の三乗と第二 Chern 数を比較する。
4. **変形の境界。** [境界稿第6節](../papers/sections/branch-differential.tex) で $1+J_E\le l$ を確かめる。孤立特異点では第20節の $\delta_p=0$ のとき局所の枝が余次元一で正則か、$\delta_p=1$ のとき接錐の線型成分に重複がありうるかを調べる。特異曲線については一般の横断型が $A_1$ 以外の場合や曲線同士の交点で、局所の平滑化方向の数とリンクの周期を調べる。正規化の微分の消滅を許すなら、式 (2) の重み付き和を第三 Betti 数で抑える。
5. **計量からの別経路。** [曲面の指標稿定理227.1](../papers/sections/a-necessary-tangent-other-than-a-sector.tex) に残る扇形以外の接空間を、場の長さと密度の球平均、距離関数による比較で調べる。ポテンシャルの境界値と指標の反転、閉区間の両端に至るまでの格子の変化と周期も調べる。
6. **階数一般の稿の公表準備。** [nef ノート](nef.md) に沿い、極端半直線の次数評価、nef でない集合の閉性、解析的な鎖からの移行、Lutz との関係を重点的に再検査する。

## 共通の研究・保存原則と許可

- 数学的重要性、新規性、理解、応用、正確性、実現可能性を総合して目標を選び、方針を変える場合は現在の理由と残る問題を記す。証明、条件付き、未解決、予想、計算を区別し、証明の所在、依存、読解による検証、機械検証を区別する。誤りがあれば依存する主張も更新する。
- 一次文献を確認し、既知の結果と今回の貢献を序論で区別する。公表用原稿は原則日本語 LuaLaTeX、証明と必要な引用を含める。ノートには原稿外の着想、障害、比較、反例、再取得しにくい情報だけを整理する。
- 方針・ノート・論文・再現資産を日付・版の付いた軽量な現行一式に保つ。過去の記録、旧版、キャッシュ、中間生成物、外部 PDF の集積を入れない。必要な証明や再現資産は保持する。作業の区切りに整合性、組版と必要な計算を点検する。
- GitHub 移行前は PDF を含む一式を承諾なしに Library に保存してよい。指定による移行時には内容を検証し、対象 repo の main を正本とする。以前の Library ファイルの削除には別途明示の指示が必要である。
- GitHub 管理後は対象の AGENTS.md に運用を明記し、主原稿を papers/cy3-boundedness.tex に置く。通常コミットと main への push は承諾不要。長時間作業は15〜30分を目安に保存する。他者の変更を保ち、force push、Actions の追加・起動を行わない。PDF の追跡、定常的な ZIP 作成・Library 二重保存は避ける。push 障害時の緊急保存または個別の指示には従う。
- 研究の入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時に該当項目と対象側の方針・AGENTS.md を確認する。GitHub 管理時は対象側を先に保存し、実質的な進展・訂正、確実性、未解決点、次の課題、依存、再開先と確認日を hub に反映する。対象の保存、hub、組版、検証、Library の成否を個別に扱う。
