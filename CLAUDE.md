# mdspace パッケージ開発ルール

## 概要

MDS (多次元尺度構成法) の各種アルゴリズム実装 + Shiny GUI パッケージ。
科研費プロジェクト 24K06481 の成果物。CRAN公開を目指す。

### 現在の状態（2026-12-20更新）

- **[`prefmap_mds()`](https://kosugitti.github.io/mdspace/reference/prefmap_mds.md)
  を実装・テスト済み(12/20・未 push)**: Carroll (1972) の段階 IV〜I を
  `model = "vector"/"circle"/"ellipse"/"general"/"all"`(all
  は人ごとの段階の F
  検定)。計量版(最小二乗)だけ・非計量版は入れない(先生)。vector
  の単位ベクトル＝方向余弦 cosθ で属性の当てはめ(pairsim
  の用途)も兼ねる。重みの符号は縛らず理想点・反理想点・鞍点を記録。general
  は対象の数が母数＋1 に足りなければ止める。`conf`・`ratings` の受け方は
  contour_mds と同じ(`.contour_ratings()`
  を共用)。次=原典のページの確認，事例(pairsim・不気味の谷)
- **版 0.3.0(タグ v0.3.0・push 済み)＝A7 の論文(行動計量学へ 12/4
  投稿)が参照する版**。次のセッションからはパッケージ開発に戻り，次のモデルの実装に入る(どれからかは先生と決める)
- 設計の正本は `develop/設計メモ_20261107.md`(既存 R
  でできること・骨組み・工程・nASYMS・asymmetry・GSTATIS・千野版との照合・欠測の決定)。二相三元の円モデルは
  `develop/設計メモ_二相三元円モデル_20261117.md`，フォンミーゼスモデルは
  `develop/設計メモ_フォンミーゼスモデル_20261118.md`，楕円モデルは
  `develop/設計メモ_楕円モデル_20261119.md`
- 決定: 古典的MDS・Kruskal は**先生が自分で書く**(勉強のため・Claude
  は作らない)，楕円は1関数
  [`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md)
  で引数切り替え，**二相三元の円モデルは
  [`circle_mds()`](https://kosugitti.github.io/mdspace/reference/circle_mds.md)
  に統合**(行列のリストを渡す)，CRAN
  は非対称系がそろってから検討，スライドベクトル・ASYMSCAL(Young 型)は
  asymmetry
  を包む。**フォンミーゼスモデルはベイズ(Stan)版が本命，パッケージには
  Stan を入れず base R の事後モード(MAP)で入れる**。テキスト用に RTMB
  版のコードも develop/ に置く
- **実装済み**:
  [`hfm_mds()`](https://kosugitti.github.io/mdspace/reference/hfm_mds.md)，[`gstatis_mds()`](https://kosugitti.github.io/mdspace/reference/gstatis_mds.md)，[`as_proximity()`](https://kosugitti.github.io/mdspace/reference/as_proximity.md)・[`asym_decomp()`](https://kosugitti.github.io/mdspace/reference/asym_decomp.md)・[`missing_pattern()`](https://kosugitti.github.io/mdspace/reference/missing_pattern.md)，欠測
  `missing = "impute"`(MINERS
  法)，[`circle_mds()`](https://kosugitti.github.io/mdspace/reference/circle_mds.md)(一相二元＝Okada
  & Imaizumi 1987・二相三元＝1997・nASYMS
  と照合済み)。**[`vonmises_mds()`](https://kosugitti.github.io/mdspace/reference/vonmises_mds.md)(荘島
  2011/2012 の AMISESCAL・2次元)を実装・テスト済み**: Stan
  版と同じ対数事後密度・座標の事前分布は重心からのずれ・識別はコレスキー型の足場(点1を原点・点2を第1軸・点3を上半面)で推定後に重心へ移し主軸に回す・omega
  = “free”/“fixed”・hessian で近似
  SE。**[`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md)(Okada
  1990)の Model II(楕円)・III(円)を実装・テスト済み**: alpha・beta
  で6つの下位モデル，stress
  式2，次元は座標の分散の大きい順(回転しない)，半軸を回す向きの確かめ(書籍表4.6)。**楕円の形は
  stress
  ではほとんど決まらない**(縛らないと細長く大きな楕円へ流れ，書籍表4.4
  の解も極小でない)＝原典どおり既定では縛らず警告，`kappa`・`axis_max`
  で任意に上限。**Model I は制約の出典(Okada & Imaizumi
  1984)が無いと横山先生から返事。II・III
  の親にあたる一般形で，そのままでは推定できない＝放置(先生 11/20)**
- 照合: 千野版は `develop/20261107_chino_check.R`。円モデルは
  `tests/testthat/fixtures/`(書籍表1.19・1.14 と nASYMS
  の実出力)。フォンミーゼスは Stan
  版(`develop/vonmises_mds.stan`)と目的関数が一致(`develop/20261118_vonmises_map_check.R`)。荘島先生のソフトは
  Windows 専用で照合できない
- **楕円モデルのベイズ版(順位尤度)を develop/
  で設計・試行**(`develop/ellipse_rank.stan`。設計と経緯の正本は TeX
  ノート
  `~/Dropbox/02_研究/mdspace/research_notes/20261121_OIモデルの確率モデル化/`):
  順序プロビット(閾値
  K-1・タイは一次)，楕円＝大きさ＋形の非中心化の階層の事前分布，平方和 N
  で正規化し sigma 推定，μ
  の符号は縛らない。職業データでは円モデルが最良(周辺尤度)
- **円モデルの順位尤度版を base R の MAP で解く `circle_rank_map()` を
  develop/ に試作**(`develop/circle_rank_map.R`・Stan は
  `develop/circle_rank.stan`): 半径は差だけの母数(報告は最小を
  0)，解析的な勾配の BFGS・Torgerson 解＋乱数の布置。布置・半径は MCMC
  とほぼ同じ。**sigma は同時の MAP で小さめに出る**(N=12 で MCMC の約
  0.8 倍，N=50 で約 0.95 倍＝母数あたりの情報の不足)。ラプラスで sigma
  だけ置き直すのはいびつで半径も膨らむ＝**既定は全部 MAP**(先生 11/25)
- **S3 メソッドは全クラスに print・summary・plot がそろった**(テストは
  `tests/testthat/test-methods.R`): summary のモデルごとの表は
  `extra`(名前つきリスト)に入れ，共通の `print.summary.mdspace`
  が順に出す＝新しいモデルを足すときもこの形に合わせる。`mdspace_asym`
  だけは `mdspace` を継承しないので自前の
  `summary.mdspace_asym`。**二相三元の円モデルの plot は `source`
  でソースの楕円を描く**(`NULL` 共通の円・番号か名前・`"all"`
  重ね描き。軸の範囲は全ソースで固定。既定は共通の円のまま＝先生
  11/27)，`which = "weights"` でソースを非対称重み u の平面に描く
- **1 次元は推定しない**(先生 11/28・MDS は布置を平面以上に描く):
  `circle_rank_map()`・`ellipse_rank_map()` は `ndim` が 2
  以上でないと止まる(パッケージの `circle_mds`・`ellipse_mds` はまだ 1
  次元を許す)
- **どの行列にも観測のない対象・観測のないソースは止める**(先生 11/28):
  内部関数 `.stop_if_absent()`(`R/missing.R`)を
  `circle_mds`(一相二元・二相三元)・`ellipse_mds`・`vonmises_mds`
  の入口で呼ぶ。あるソースにだけいない対象は他のソースから決まるので止めない。テストは
  `test-missing.R`
- **楕円版の順位尤度の MAP `ellipse_rank_map()` を develop/
  に試作**(`develop/ellipse_rank_map.R`): `ellipse_rank_std.stan`
  と同じ対数事後密度を解析的な勾配の BFGS で。`model`
  で楕円・円・等面積・対称。Stan と lp 1e-6
  で一致，楕円・等面積では6例中5例で Stan
  の一つの出発点より高い山に届く＝楕円の形は山が多く出発点を増やすことが要る。ほぼ同じ高さで布置の違う山もある(`develop/20261128_ellipse_rank_map_check.R`)
- **等高線マップモデル
  [`contour_mds()`](https://kosugitti.github.io/mdspace/reference/contour_mds.md)
  を実装・テスト済み**(11/28): V(P) = Σ
  v_j/(1+d²)，布置はそのまま(`normalize = TRUE` で平均二乗距離 1)，IDW
  は入れない。ずれ(評定 − 高さ)を返し，plot
  は等高線図と誘因価曲面。**確率モデル化(ガウス過程・Moran の
  I・SAR)は研究プロジェクト A7
  に格上げ**(11/28・先生)＝設計メモ・文献メモ・試作のコードは
  `~/Dropbox/02_研究/等高線マップモデル/` へ移した。mdspace
  に残るのはパッケージ関数とテストだけ。**同時推定の
  [`contour_joint_mds()`](https://kosugitti.github.io/mdspace/reference/contour_joint_mds.md)
  を実装・テスト済み**(11/29・先生の形のモデル＝類似度は alpha + beta
  delta を平均とする階層・評価の共分散 sigma_xi² ΩΩ + sigma_eps²
  I・座標は平均二乗距離 1・sigma_xi = 0 の尤度比検定は混合
  chi2・評価の欠測はパタンごと・2 次元以上・A7 の
  `code/contour_abelson.R` と対数尤度が一致)。**人ごとの切片
  `intercept = TRUE`(sigma_kappa^2 11’)を足した(12/2・push 済み)**＝A7
  の論文(誘因価場モデル)はこの形
- **DYNASCAL
  [`dynascal_mds()`](https://kosugitti.github.io/mdspace/reference/dynascal_mds.md)
  を実装・テスト済み**(12/7・設計の正本は
  `develop/設計メモ_DYNASCAL_20261205.md`): 入力は布置のリスト(MDS
  は中で当てない)。原版 DYNASCAL.F を gfortran で動かして R
  版の各段が一致することを確かめた(`develop/dynascal_fortran/`・**原版のソースはリポジトリに入れない**・照合
  `develop/20261205_dynascal_check.R`)。原版の不具合 4
  つは直した形だけを R/ に入れ，原版どおりの再現(`.dyn_step2_compat`)は
  develop/ の照合用だけ。座標は全時点で共通の係数で RMS = 1
  に規格化し，内部で原版の枠(半径
  8)に写す。退化した特異点も結果に残す。不確かさや人ごとの違いは足さない(千野先生の方法として原版どおり・A7
  と組み合わせる確率版は今後の研究課題)。R/ は
  `dynascal_internal.R`(計算)・`dynascal_trajectory.R`(軌道
  RKM4RD)・`dynascal_mds.R`(本体と S3)。DESCRIPTION の Imports に
  splines を足した。push 済み(fd08595)。**検証(12/8・設計メモ 10〜13
  節・`develop/dynascal_validation/`)**:
  特異点は誤差に対して動きが十分に大きいときだけ読める(動きのないデータでも人数に比例した偽の点が出る)。ヘルプに読み方の注意を足した。動きのないデータとの比較は
  develop/ にとどめる(先生 12/8)。Newcomb は全週の同時推定で誤差
  50%→2〜4%
  にしても誤差だけの場と区別できない＝事例に向かない。次=本の第 11
  章の事例を選ぶ(別の実データ・人工の「読める例」と Newcomb
  の「読めない例」の対・千野 1984b の布置)。新しい関数の候補は
  prefmap_mds()→indscal_mds()(どれからかは先生が決める)
- 次: 楕円版の MAP の sigma の偏り(MCMC
  と比べる＝秘書セッションへ申し出る)・出発点の数・実データで当てはめ直し。Stan
  版の発散は adapt_delta 0.99 で消える(放置)。ordered_logistic 版。RTMB
  版
- 照合の基準: 岡太・今泉の公式 Shiny
  nASYMS(<https://nasyms.shinyapps.io/nASYMS/> ・マニュアルは
  `develop/references/nASYMS/`)と書籍 Okada & Imaizumi (2024)
  の表1.19・1.14

## コーディング規約

### 命名規則

- 関数名: snake_case
- MDS手法の関数: {手法名}\_mds()（例: classical_mds(), kruskal_mds()）
- S3クラス名: “mdspace\_{手法}”（例: “mdspace_classical”）
- 内部関数: .で始める（例: .majorize_step()）

### コードスタイル

- R/ 以下（パッケージ本体）: base R のみ。tidyverse 依存禁止
- develop/ 以下（開発用スクリプト）: tidyverse 使用可
- Rcpp は使わない（純R実装）

### 返り値の共通構造

全MDS関数は以下のスロットを持つS3オブジェクト（list）を返す: - \$conf:
布置行列（n x ndim） - \$stress: ストレス値 - \$call: 関数呼び出し -
\$niter: 反復回数（反復法の場合）

### S3メソッド

全クラスに print(), plot(), summary() を実装する。

### ドキュメント

- roxygen2 使用
- 各関数に @references を必ず記載

### テスト

- testthat 3rd edition
- smacof の結果との照合テストを含める

### Shiny

- golem 不使用。素の Shiny + モジュール化
- inst/shiny/ に配置。run_app() で起動
- 外部パッケージ連携（smacof, exametrika 等）は requireNamespace()
  で判定

## 実装予定モデル

### 基礎モデル（テキスト基礎編対応）

| 関数名 | モデル | 参考文献 | 状態 |
|----|----|----|----|
| classical_mds() | 古典的MDS（Torgerson法） | Torgerson (1952) | 未実装 |
| kruskal_mds() | 非計量MDS（Kruskal法） | Kruskal (1964) | 未実装 |
| indscal_mds() | 個人差MDS（INDSCAL） | Carroll & Chang (1970) | 未実装 |
| prefmap_mds() | 選好マッピング（PREFMAP・4段階＋属性の当てはめ cosθ・計量版） | Carroll (1972) | 実装済み(2026-12-20・設計は develop/設計メモ_PREFMAP_20261220.md) |
| dual_scaling() | 双対尺度法 / コレスポンデンス分析 | Nishisato (1980) / Benzécri (1973) | 未実装 |
| mca() | 多重対応分析 | Greenacre (1984) | 未実装 |
| som() | 自己組織化写像（SOM） | Kohonen (1982) | 未実装 |

### 発展モデル（テキスト発展編対応）

| 関数名 | モデル | 参考文献 | 状態 |
|----|----|----|----|
| hfm_mds() | エルミート形式モデル(Hermitian Form Model, HFM) | Chino & Shiraiwa (1993) | 実装済み(2026-11-07) |
| gstatis_mds() | GSTATIS(二相三元の HFM) | Chino, Grorud & Yoshino (1996) | 実装済み(2026-11-07) |
| dynascal_mds() | DYNASCAL(布置のリスト → 時点ごとのベクトル場・特異点・分離線) | Chino & Nakagawa (1990) | 実装済み(2026-12-07・原版の不具合を直した形・develop/ で原版と照合) |
| circle_mds() | 円モデル(radius-distance) | Okada & Imaizumi (1987) | 実装済み(2026-11-17・nASYMS と照合) |
| ellipse_mds() | 楕円モデル II・III(引数で切り替え・I は出典が無く実装しない) | Okada (1990) | 実装済み(2026-11-20・書籍表4.4 と照合) |
| circle_mds(list) | 二相三元の円モデル(行列のリストを渡す) | Okada & Imaizumi (1997) | 実装済み(2026-11-17・nASYMS と照合・縦横比の上限 kappa) |
| vonmises_mds() | フォンミーゼスモデル(AMISESCAL) | 荘島 (2011, 2012) | 実装済み(2026-11-18・base R の MAP・テストは 11/20。Stan 版は develop/) |
| contour_mds() | 等高線マップモデル | Abelson (1954-55); 小杉・藤原 (2004) | 実装済み(2026-11-28・千野版と照合) |
| contour_joint_mds() | 等高線マップモデルの同時推定(類似度と評価から布置と誘引価を周辺最尤法で・A7) | Abelson (1954-55); Messick & Abelson (1956); Self & Liang (1987) | 実装済み(2026-11-29・A7 の推定の関数と対数尤度が一致) |

### Shiny連携（外部パッケージ経由）

| パッケージ | 用途 | Shiny内で利用 |
|----|----|----|
| smacof | スライドベクトルモデル等、mdspaceで自作しないMDS手法 | オプション |
| exametrika | Biclustering | オプション |
| igraph | ネットワーク分析・可視化 | オプション |
| kohonen | SOM（参照実装との比較用） | オプション |

※ 今後追加の可能性あり ※
双対尺度法とコレスポンデンス分析は数学的に同等（表現形が異なる）

## 参考文献・リソースメモ

### 千野の非対称MDSコード（develop/に格納済み、2026-03-08）

`~/Dropbox/Labo/Archive：研究会資料/CognitiveMiser/KAKEN24730510/R/`
からコピー:

| ファイル | 内容 |
|----|----|
| hfm.R | HFM（Hermitian Form Model）— エルミート形式による非対称性分解。固有値分解ベース |
| hfm.plot.R | HFMの布置プロット |
| gstatis.R | GSTATIS（一般化STATIS） |
| Abelson.map.R | Abelsonのマップ |
| rotConf.R | 布置の回転 |
| power.R | べき乗関連ユーティリティ |

### 岡太・今泉の円モデル・楕円モデル

#### 主要文献

- **円モデル（radius-distance model）初出**: Okada, A. & Imaizumi, T.
  (1987). Nonmetric multidimensional scaling of asymmetric proximities.
  *Behaviormetrika*, 14(21), 81-96. DOI: 10.2333/bhmk.14.21_81 —
  **PDF所持**
- **楕円モデル（ellipse-distance model）初出**: Okada, A. (1988).
  Asymmetric multidimensional scaling of car switching data. In Gaul &
  Schader (Eds.), *Data, Expert Knowledge and Decisions*, pp.279-290.
  Springer. — Springer有料
- **楕円モデル一般化**: Okada, A. (1990). A generalization of asymmetric
  multidimensional scaling. In Schader & Gaul (Eds.), *Knowledge, Data
  and Computer-Assisted Decisions*, NATO ASI Series vol.61, pp.127-138,
  Springer. —
  **スキャン所持**(岡太先生から拝借・`develop/references/Okada_1990_generalization_scan.pdf`)
- **書籍（包括的）**: Okada, A. & Imaizumi, T. (2024). *Applied
  Multidimensional Scaling of Asymmetric Relationships*. Springer,
  Behaviormetrics vol.19, 193pp. — **所持**

#### モデルの数式（判明分）

**円モデル（Okada & Imaizumi, 1987）**: - 各対象 i に座標
x_i（p次元）と半径 r_i \>= 0 を割り当てる - 非対称距離: g_jk = d_jk -
r_j + r_k（d_jk = \|\|x_j - x_k\|\| ユークリッド距離） - g_jk ≠ g_kj
なので非対称を表現 - 目的関数: STRESS最小化（非計量: 単調変換つき） -
MAXSCAL（Takane, 1981）ベースのアルゴリズム（ASYMMAXSCAL-OI）

**楕円モデル（Okada, 1988 / 1990）**: - 円モデルのスカラー半径 r_i
を次元ごとの半軸 a_ik に一般化 -
各対象を「点＋楕円（超楕円体）」で表現 -
半軸の長さが次元ごとの非対称性（支配性・魅力度）を表す - ellipse1/2/3
の区別の詳細は書籍（Okada & Imaizumi, 2024）を参照のこと

### 等高線マップモデル（Contour Map Model）

#### 文献

- **原著**: Abelson, R.P. (1954-55). A technique and a model for
  multi-dimensional attitude scaling. *Public Opinion Quarterly*, 18(4),
  405-418. <doi:10.1086/266533>
- **応用論文**: 小杉考司・藤原武弘 (2004).
  等高線マッピングによる態度布置モデル. *行動計量学*, 31(1), 17-24. —
  **PDF所持**（`~/Dropbox/Labo/MyLibrary/MyArticles/2004等高線.pdf`）

#### モデルの数式

MDS布置上の任意の座標 P における誘因価（valence）:

V(P) = Σ\_{j=1}^{n} V(j) / (1 + d²\_{Pj})

- V(j): 対象 j に対する評価値（好意度等）
- d\_{Pj}: 座標 P と対象 j の MDS 布置上のユークリッド距離
- 電位のメタファー: 力の伝播は距離に反比例

#### 特徴

- MDS布置（類似性の認知的成分）に好意度（感情的成分）を重ねて等高線地図として表現
- PREFMAPと異なり、好意度を距離ではなく力場の強度として表現 →
  当てはまりが良い
- 等高線の勾配が心理的緊張の指標、複数の丘は態度の非統合を示す
- 3次元曲面（誘因価曲面）としても可視化可能
- 入力: (1) MDS布置（類似性データから）、(2) 各個人の各対象への評定値

#### その他の関連Behaviormetrika論文（応用論文）

- Okada & Imaizumi (2012). Asymmetric MDS of brand switching among
  margarine brands. *Behaviormetrika*, 39(1), 111-. — SVDベースの応用
- Okada (2012). A brief survey of asymmetric MDS and some open problems.
  *Behaviormetrika*, 39(1), 127-. — サーベイ、円・楕円含む概観
- Okada & Imaizumi (2016). Asymmetric MDS of N-mode M-way categorical
  data using a log-linear model. *Behaviormetrika*, 43(1), 103-.

#### J-STAGE公開の大会抄録（develop/にPDF保存済み）

- 岡太 (2018) 対称関係から非対称関係へ（招待講演）
- 岡太・今泉 (2018) 単相2元非対称MDS比較（距離モデルの比較）
- 今泉・岡太 (2018) Imaizumi slide vector model
- 岡太・今泉 (2006) 非対称MDS外部分析（行動計量学 33(2)）
- 岡太・今泉 (2021) 非対称性の評価 I / II
- 岡太・今泉 (2023) Two-mode three-way I / II

## ディレクトリ構成

- R/: パッケージ関数（base R のみ）
- inst/shiny/: Shiny アプリ本体
- inst/shiny/modules/: Shiny モジュール（mod\_\*.R）
- tests/testthat/: テスト
- develop/: 開発用スクリプト（tidyverse 可）
- man/: roxygen2 生成ドキュメント
