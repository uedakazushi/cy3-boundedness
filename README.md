# Calabi–Yau 三次元多様体の有界性

2026-12-31　研究一式 v4.2　[研究方針](research/PLAN.md) から再開する。正本はこのリポジトリの `main`。

複素数体上の滑らかな連結射影三次元多様体で $K_X\simeq\mathcal O_X$、$H^1(\mathcal O_X)=H^2(\mathcal O_X)=0$ を仮定する。主問題は **Picard 数が一のとき、$b_3$ の上界から原始豊富類 $H$ の次数 $H^3$ の上界を導けるか**。一般の場合は未解決である。単連結性を必要とする主張には個別に明記する。

単連結の場合の現在の帰着は [Hodge 軌跡稿第9節](papers/sections/pencil.tex) にある。$S\in|136H|$ に固定し、実パラメータで横断的な Hodge 類が得られない有限個の有理数を調べる。特に $1/m$ が例外でなければ $DL=1$、$-D^2=2m$ となる。偏極変形を許し、線形系内の局所次元が $(b_3-2)/2$ 以下の解も採用する。$\sqrt2-1$ から残る例外と区間の両端までの距離を $R_\theta$ とすれば $(516256/3)H^3\le b_3+4/R_\theta$。$R_\theta$ に $b_3$ だけで決まる正の下界を与えることが残る。

## 原稿と検証資料

| 資料 | 内容 |
| --- | --- |
| [主稿](papers/cy3-boundedness.tex) | 正規化次数からの算術種数評価、低次数曲線の配置と多重構造。滑らかな有理曲線上の重複度五までを含む。第9節はすべての一次元閉部分スキームに対し $b=HZ$、$d=H^3$ として $p_a(Z)-1\le b^2/(2d)+b/2+\min\{6b,96d\}$ を示す。付録で Xu の対称微分の構成を階数一で証明する。 |
| [普遍被覆と整三次形式](papers/cover-cubic.tex) | 被覆上の三重積から商の原始次数と基本群の位数を評価する。被覆上の半豊富性、II 型収縮の除外、三重積の変化、被覆が階数二のときの変形と双有理写像を扱う。 |
| [曲面の Hodge 軌跡](papers/hodge-loci.tex) | 次数一の類の自己交点数と Hodge 軌跡の局所次元から原始次数を復元する漸近公式。局所計数、一様横断性、次数一の高さの評価。 |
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

最初のコマンドが全5文書を、後の二つは指定した文書だけを組版する。PDF と SyncTeX は `build/` に出力する。VS Code ではリポジトリ直下を開き、LaTeX Workshop の既定レシピを使う。本文の文献表はソースに含めてある。

Python 3.10 以上と SymPy を使用し、最適化オプションを付けずに実行する。

```sh
python3 research/check.py
python3 research/check_cover.py
python3 research/check_li.py
```

順に主稿・Hodge 軌跡稿の補助計算（全次数の種数評価の差分と残余、Wronskian、Pell 解、双曲基底の復元を含む）、整三次形式7例の恒等式・降下の等号例・三重積の展開、Li I・II の多項式計算と有限列挙を検算する。幾何学的証明の形式検証は含まない。

### Li 検証資料の対象版

頁と行番号を照合するための配布ソースの SHA-256 を示す。別版では定理番号と仮定も照合する。

- I の `reducible_cup_cubics_secant_1226.tex` は `c2682ae4b55c600aea5ec07a318a86aae1eedc7591ee03c6595daaa6d9b5b24b`。
- II の `cy3_cubic_descent_simply_connected.tex` は `640c6a5d1cde1a908aa65c78b7b2086c8ba4421141411f9f587ff284e877c9c9`。
