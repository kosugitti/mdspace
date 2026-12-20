# WORKLOG

## 2026-04-14

### やったこと

- Okada & Imaizumi (1987) “Nonmetric MDS of Asymmetric Proximities”
  (bhmk.14.21_81.pdf) を日本語翻訳し、lualatex
  でコンパイル（~/Desktop/bhmk_14_21_81_ja.tex / .pdf）
- `develop/2026MMDSchap8.R`: SMACOF
  アルゴリズムの実装（テキスト第8章に準拠）
  - B(Z) 行列の計算関数 `BZ()` を実装
  - V 行列の構成（式 8.17-8.18 の A 行列による累積）
  - ストレス関数 `sigma_function()` を実装（η²_δ + η²(X) - 2ρ の分解）
  - Guttman 変換による反復ループ（while + 収束判定 + 最大反復数）
  - テキスト Table 8.4 の結果（35反復で σ_r = 0.0174
    に収束）と一致を確認
- 実装中に発見・修正したバグ:
  - V 行列: ループ範囲 `j in 2:4` → `j in (i+1):n`、`V[i,j]` だけでなく
    `V <- V + W[i,j] * A` で行列全体を加算
  - ストレス計算: `sum(Delta^2)` →
    `sum(Delta[upper.tri(Delta)]^2)`（上三角のみ）
  - ρ の計算: `trace(B)` → `sum(diag(t(Z) %*% B %*% Z))`
  - ループ内で `sigma_old` の更新漏れ
  - `sigma_function` 内のグローバル変数参照 → 引数 `D` に統一

### 次回への引き継ぎ

- `classical_mds()` の実装（ダブルセンタリング + 固有値分解）→ SMACOF
  の初期値生成に必要
- `develop/2026MMDSchap8.R` をベースに `R/kruskal_mds.R`
  としてパッケージ関数化
  - S3 クラス `mdspace_kruskal` の設計（\$conf, \$stress, \$call,
    \$niter）
  - print/plot/summary メソッド
  - smacof パッケージとの照合テスト
- 実装順序: classical_mds() → kruskal_mds() → indscal_mds() → …

## 2026-11-07(土・午前)

- 設計: `develop/設計メモ_20261107.md`。既存 R(smacof・asymmetry 2.0.7
  など)でできることと自作するものの切り分け，工程(週末1コマずつ・非対称系から)，nASYMS(岡太・今泉の公式
  Shiny)のマニュアルの読み取り
- 決定(先生): 古典的MDS・Kruskal
  は先生が自分で書く／楕円は1関数で引数切り替え／CRAN
  は非対称系がそろってから検討／GSTATIS
  を工程に入れる／スライドベクトル・ASYMSCAL は asymmetry を包む
- 実装:
  [`hfm_mds()`](https://kosugitti.github.io/mdspace/reference/hfm_mds.md)(回転は
  std・varimax・none)・共通の骨組み・[`as_proximity()`](https://kosugitti.github.io/mdspace/reference/as_proximity.md)・[`asym_decomp()`](https://kosugitti.github.io/mdspace/reference/asym_decomp.md)。テスト
  24 件が通過。コミット 3f1e659(push はしていない)
- 2001年の VB 版
  GSTATIS(`Labo/Study：バックアップ/Chikage/非対称ＭＤＳスペシャル/GSTATIS.bas`)を発見。標準型の回転の向きが逆の疑い(設計メモ
  6)
- 確認用スクリプト `develop/20261107.R`(4x4
  の例・2019年版との一致・回転の比較・studentmigration・socioKG)
- DESCRIPTION の ORCID を
  0000-0001-5816-0099(先生の正しい番号)に訂正してコミット
- 次: 先生が `develop/20261107.R` で確かめる→
  GSTATIS([`gstatis_mds()`](https://kosugitti.github.io/mdspace/reference/gstatis_mds.md))か円モデル

## 2026-11-07(土・午前の続き)

- HFM の適合指標を Stress から Unexplained SS(1 −
  累積GOF)に変更(先生の指示)
- [`gstatis_mds()`](https://kosugitti.github.io/mdspace/reference/gstatis_mds.md)
  を実装し，千野先生の FORTRAN 版の出力(1999-12-30
  のメール・`Labo/Study：バックアップ/修士論文/Gstatis/GSTATISのoutput.txt`)と照合。出力は縦長の
  CSV 8本にした(`develop/references/chino1999_gstatis/`・git
  管理外)。入力 19 行列は socioKG と完全一致
- 原論文 Chino, Grorud & Yoshino「A revised version of GSTATIS」(BSJ
  抄録 pp.409-412)を発見し，第3段を改訂版(行ベクトルの射影
  Ψ^{-1/2}O\*h・負の固有値は i 倍)に合わせて直した。重みは GRV
  の固有ベクトルそのもの
- 照合の結果は全段一致(RV・妥協の固有値・軌跡 582 値・Lp ノルム 2,340
  値・距離)。`develop/20261107_chino_check.R`。未特定は欠測の埋め方だけ(設計メモ
  6)
- コミット 9c3d113〜3f47502(push は 9c3d113 以降まだ)
- 次: 欠測の扱い(千野版の再現か，mdspace
  独自の補完か)を先生と決める→円モデル
- 欠測の扱いを実装(先生の決定=案 B の
  b1・④はデータ不備としてエラー)。[`missing_pattern()`](https://kosugitti.github.io/mdspace/reference/missing_pattern.md)，[`hfm_mds()`](https://kosugitti.github.io/mdspace/reference/hfm_mds.md)・[`gstatis_mds()`](https://kosugitti.github.io/mdspace/reference/gstatis_mds.md)
  の `missing = "impute"`(片側は転置・対角と両側は MINERS 法)。テスト 66
  件通過。確認用スクリプト 9 節。F ゼミ
  July(片側だけ)は千野版と固有値が一致
- 先生の判断: socioKG は ④(その時点にいない人)が多く GSTATIS
  の事例には向かない＝合うデータを探す(全時点そろった二相三元の非対称データ)。データ探しは
  MDS 本の `データ候補一覧.md` とあわせて
- 千野先生の論文の在庫を確認: Chino & Harshman (1996) の refactoring
  法が欠測処理の原典と判明(MINERS
  法の出典として追記)。DYNASCAL・ASYMSCAL・GIPSCAL・HCM・Chino &
  Shiraiwa (1993)
  は手元に無い→裏で収集中(届いたら翻訳して読むべきリストへ)。`文献ライブラリ/chinonda・b・c.pdf`
  は名前の付け違いで千野先生の論文ではない

## 2026-11-11 申し送り(秘書セッション経由・未検証)

論文ラジオの台本づくり(D11)の途中で，`R/missing.R`
の欠測補完に原典と食い違う点が2つ見つかった(newton-dd
セッションがコードを読んだだけ・実行はしていない)。担当セッションで確かめること。 1.
初期値:
原典では「非零要素の平均」なのに，実装はゼロも含めた平均にしているように見える
2. `impute_ndim`
を対象の数にすると，1回目で変化がゼロになり「収束」と判定されそう
ソースの変更は先生の承認を得てから。

## 2026-11-17

### 11/11 申し送り(欠測補完の疑い2点)の確認＝2点とも実在(ソースは未変更・直し方は先生の承認待ち)

- 確認スクリプト
  `develop/20261117_missing_check.R`(真のランク1の6対象・対角と1組を欠測／ゼロを含む5対象)
- 疑い2(`impute_ndim` = n): **実在**。p = n
  だと再構成が今の行列そのものになり，1回目で変化0→`converged = TRUE`
  のまま補完値は初期値と完全に同じ(差 5e-15)。p = n-1
  も3回で「収束」し誤差が大きい(4.9)。真のランク1に p = 2 を当てても誤差
  4.9(対角が識別できない)＝p は小さく取る必要がある。既定は
  `impute_ndim = ndim`(既定2)なので，ふつうは起きないが ndim
  を大きくすると起きる
- 疑い1(初期値): **実在**。原典(要約版
  `mdspace-book/文献/翻訳/ChinoHarshman1996_refactoring_ja_summary.pdf`)は「第
  j 行と第 k 列の**非零要素**の平均」，実装は NA
  を除いただけでゼロも含む平均。ゼロの多い例で対角の初期値が 1.5 対 3.0
  ほど違う。収束後の差は p = 1, 2 で小さい(0.001〜0.005)が，p = 3 で
  0.56，p = 4 で 3.6
  と残る(不動点が複数あり初期値で結果が変わる)。この例は p ≤ 3
  で1000回でも収束しなかった
- 直し方の案(未実施):
  1.  `impute_ndim >= n`
      はエラーにする。1回目で収束したときは「補完値が初期値から動いていない」と警告する。文書に「p
      は真のランク程度に小さく」と書く
  2.  初期値を原典どおり非零の平均にする(行と列をまとめた平均は今のまま)。行・列がすべてゼロのときは観測値の平均へ戻す。引数
      `impute_init = c("nonzero", "observed")`
      で切り替えられるようにするかは先生の判断
  3.  テストを足す: p = n
      でエラー，ゼロを含む行列で初期値が非零平均になること

  - 注意: 反復のある補完は千野版との照合がまだない(F ゼミ July
    は片側だけの欠測で反復なし)

### circle_mds() の下準備(表1.19のテスト用データ化)

- `tests/testthat/fixtures/okada_imaizumi_2024_table1_19.csv`:
  10職業の類似度。書籍 PDF が Dropbox に見つからないため，nASYMS
  マニュアル7ページの Table 1(書籍表1.19の写し)から読み取った
- `tests/testthat/fixtures/nasyms_radius_occupation_2d.csv`: nASYMS
  円モデルの2次元解(布置と半径・マニュアル Figure 10)。S は1〜5次元で
  0.499/0.372/0.276/0.202/0.182(Figure 7)。出所は fixtures/README.md
- 照合 `develop/20261117_circle_fixture_check.R`: nASYMS の解から m_jk =
  d_jk − r_j + r_k を作ると Figure 10 の m(0.259, 0.06, 0.044)と
  m-hat(0.121)が再現でき，**S は Kruskal のストレス式2(分母は m
  の平均からの偏差平方和)・類似度に単調減少で 0.3718＝nASYMS の 0.372
  と一致**。読み取ったデータと損失関数の定義が確かめられた
- テストは全件通過(R/ は触っていない)

### 次

- (欠測補完は同日に修正済み・下記)
- circle_mds() 本体: 損失はストレス式2，初期布置は
  Torgerson(rational)で最大次元から1次元ずつ下ろす(マニュアル2.1.1)，半径の非負制約。まず
  nASYMS の S = 0.372(2次元)に届くかで照合する
- 書籍 Okada & Imaizumi (2024)
  の所在を先生に確かめる(紙の本なら表1.19の数値を一度見比べたい)。楕円モデルの原典
  Okada (1988, 1990) は手元にない
- (`.Rbuildignore` の develop は同日に対応済み)

### 欠測補完の修正(先生の承認を得て実施)

- `R/missing.R`: `impute_ndim >= n`
  をエラーに，初期値を「行と列の非零の観測値の平均(すべてゼロなら観測値の平均)」に，1回目で収束したら警告。引数
  `impute_init` は足さなかった(非零の平均だけ)
- `R/hfm_mds.R` の文書(初期値と `impute_ndim` は真のランク程度に小さく)→
  `man/hfm_mds.Rd` 再生成(roxygen2 8.1.1 で DESCRIPTION
  の版の記載も変わった)
- テスト3件を追加(p ≥ n
  でエラー・非零平均の初期値・1回目で止まると警告)。全件通過
- `.Rbuildignore` に `^develop$` を追加(先生の指示)
- 未コミット

### circle_mds() の実装(先生の指示で着手)

- 書籍: Okada, A., & Imaizumi, T. (2024). *Applied multidimensional
  scaling of asymmetric relationships* (Behaviormetrics 19). Springer
  Nature Singapore. DOI 10.1007/978-981-97-4872-3，ISBN
  978-981-97-4871-6(ハードカバー)。手元に PDF
  なし＝先生が研究室の棚を確かめる→なければ取り寄せ。楕円 I〜III
  の確認はこの本待ち
- `R/circle_mds.R`: 目的関数は Okada & Imaizumi (1987) 式(3-1)＝m_jk =
  d_jk − r_j + r_k
  に対するストレス式2(単調回帰は第1の方法)。勾配は解析的に書き数値微分と一致(差
  1e-10)，最小化は stats::optim の
  BFGS(原典は最急降下法)。初期値は対称部に
  Torgerson(stats::cmdscale・先生の classical_mds()
  とは別)，半径は歪対称部の最小二乗解。ndim_max
  から主軸で1次元ずつ下ろす。nstart で乱数の初期値も試せる。正規化は
  nASYMS に合わせて重心0・座標の二乗和
  n・最小半径0。print・summary・plot(円を描く)つき
- 照合(当初はマニュアルの画面の数値だけ。下の「nASYMS
  を実行」で実出力に差し替え): 5〜1次元の S が
  0.1777/0.2009/0.2742/0.3716/0.4988
- 気づき: 乱数の初期値20本では 0.3647 と nASYMS
  より良い局所解が出た(書籍 4.1.1 が複数の初期値を使う理由)。書籍の表の
  S と比べたい
- テスト `tests/testthat/test-circle.R`(19件)。全体で全件通過
- 次: 書籍が届いたら(または棚にあれば)表の S
  と解を照合，楕円モデル([`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md))へ。未コミット

### nASYMS を実際に実行して照合(先生の指示でブラウザ操作)

- 表1.19を `develop/references/nASYMS/data_occupation_NA.xlsx` にして
  nASYMS(円モデル)へ読み込み，マニュアルと同じ設定で解析。S =
  0.499/0.372/0.276/0.202/0.183(5次元はマニュアルの 0.182 と3桁目が違う)
- 1〜5次元の布置と半径を画面の表から取得→
  `tests/testthat/fixtures/nasyms_radius_occupation_all.csv`(2d
  だけの旧ファイルは削除)。m・m-hat
  の表は布置から計算できるので取っていない
- nASYMS の解から計算した S は nASYMS
  の表示と全次元で一致＝目的関数の定義が同じ。circle_mds の S は全次元で
  nASYMS 以下。布置は1・2・4次元で 0.025 以内，3・5次元は 0.15・0.27
  違う(こちらの S が小さい別の局所解)
- **訂正(同日)**: 3・5次元は「別の局所解」ではなかった。nASYMS
  の解を初期値にして最小化を続けると，全次元で circle_mds と同じ解・同じ
  S に着く(動く量＝表の差そのもの)。nASYMS
  の解は勾配が0になっておらず(\|grad\|
  0.009〜0.064)，反復200回などで止まった途中の解。布置の差はこれで説明できる
- テストを全次元の照合に書き換え。全件通過。未コミット
- nASYMS を反復上限 200・1000・5000 で再実行(ブラウザ・入力値 5000
  が効いていることも確認): S も2次元の布置も3桁まで全く同じで，どれも
  “Converged”。上限ではなく nASYMS 自身の収束判定で止まっている
- 2次元で: nASYMS 解 S=0.371834(\|grad\| 0.017)，circle_mds 解
  S=0.371557(\|grad\| 6e-6)。nASYMS 解から始めて，微分を使わない
  Nelder-Mead で 0.371579，nlminb(PORT)で 0.371557＝勾配の式に頼らずとも
  nASYMS 解より下がり，circle_mds と同じ値に着く。circle_mds
  のほうが真の最小に近い
- アルゴリズムの選択肢の検討(未実施): 今の
  BFGS＋解析勾配で局所的な詰めは十分。課題は局所解(乱数20本で
  0.3647)＝多初期値を既定にするか。別案は SMACOF 型の優関数法(X と r
  の交互最小化)で，単調に下がる保証はあるが遅い。先生の判断待ち
- 先生の判断で**乱数の初期値10本を既定に**: 引数 `nstart` を
  `nrandom = 10`(合理的初期値に足す本数)に変更，`seed = 1`
  を既定にし呼び出し側の乱数の状態は戻す。返り値に `best_start`，print
  に初期値の内訳。テスト1件追加・全件通過。確認用スクリプトも更新
- 結果(表1.19): 最良の S は 1次元 0.494(合理的 0.499)，2次元
  0.365(0.372)，3次元 0.274，4次元 0.201，5次元
  0.178(3〜5次元は合理的初期値とほぼ同じ)。2次元の11本の S は
  0.3647×4，0.3716×2，0.3942，0.3973×3，0.7555＝谷は4つほど
- 次: 2次元の 0.3647 の解と 0.3716
  の解(nASYMS・書籍の初期値の解)で，布置の解釈がどう違うかを見る。書籍の表の
  S が 0.365 か 0.372 かを確かめる(本が届いたら)

### パラメタリカバリ(先生の指示)

- `develop/20261117_circle_recovery.R`: n = 5・10・20 × p =
  2・3・5・10(p \< n のみ・9条件)× 誤差なし/あり(m の SD の 10%)×
  20回。真の座標は標準正規，半径は U(0, 距離の中央値×0.3)。結果は
  `develop/sim_results/20261117_circle_recovery*.csv`
- 準備中に `.circle_init` の不具合を2つ直した: 正の固有値が p
  個に足りないと布置の行列が壊れる／補う次元に中心化の定数ベクトルを選んで動かない。テスト1件追加
- 結果: **局所解は 360 回中 0**(推定の S が真の布置の S
  を上回った回なし)。合理的初期値だけだと 3回(n=10・p=5
  で2回，n=20・p=10 で1回)局所解＝乱数10本で全部救えた
- 回復: n = 10・20 は良好(座標の RMSE の中央値 0.001〜0.05，半径の相関
  0.99 以上)。**n = 5 は S = 0 になるのに座標がずれる**(RMSE
  0.07〜0.13・最大
  0.8)＝局所解ではなく，セルが20個しかなく非計量では布置が一意に決まらない(識別の問題)。n
  = 10・p = 3 でも1回(RMSE 0.19・S = 0)
- 所要時間: 1回(11本)あたり n=5 で 0.2 秒，n=20・p=10 で 7 秒

### 続き(コミット a479d05 のあと)

- 書籍 Okada & Imaizumi (2024)
  は研究室になかった→先生が購入済み。O&I (1997) は Journal of
  Classification 14, 195-224＝SpringerLink(大学の契約)か ILL で入手
- circle_mds
  のヘルプに「対象が少ないと解が一意に決まらない」注意(シミュレーションの結果)を追記。対角以外の欠測(片側・両側)のテストを追加。全件通過
- `develop/20261117_circle_two_solutions.R`＋図
  `develop/sim_results/20261117_circle_two_solutions.png`: 2次元の S =
  0.3716(合理的初期値・nASYMS の谷)と
  0.3647(11本の最良)を回転をそろえて比較。**違いは Classical と Managers
  の上下が入れ替わる所だけ**(Classical の D2 −0.86→−0.40，Managers
  −0.34→−0.72)。他の8職業の位置はほぼ同じ。半径は最良の解で全体に
  0.02〜0.09 小さく，大きさの順は Managers と Proprietors
  が入れ替わるだけ
- 次: 書籍が届いたら表1.19の解(S
  と布置)がどちらの谷かを確認→楕円モデル。O&I (1997)
  が届いたら二相三元の円モデル(nASYMS マニュアル 2.3
  節に表1.14の例あり＝テスト用データの準備は先にできる)
- **O&I (1997) 入手**(先生が SpringerLink
  から)。`develop/references/Okada_Imaizumi_1997_JClass14_two_mode_three_way.pdf`(git
  管理外)へ移し，Claude_in
  は空に。テキスト層あり(ただし式は崩れている＝式は画像で読み直すこと)
  - ざっと読んだ要点: 共通の布置(点＋円)に，ソース i ごとの対称重み
    w_i(布置全体を伸縮・d_jki = w_i d_jk)と非対称重み
    u_it(次元ごとに半径を伸縮→ソース i では円が楕円になる)。m_jki =
    d_jki − v_jki r_j + v_kji r_k(v
    は楕円の向きによる係数・式2.4〜2.5)。S はソースごとのストレス式2 S_i
    をまとめたもの(式3.1・形は要確認)。最急降下法で r→X→正規化(w
    を導出)→U→正規化の順に更新(3.1節)。例は 1955〜1985
    年の8職業の世代間移動
  - 次: 式2.4・2.5・3.1 と勾配を画像で読む→nASYMS マニュアル 2.3
    節の表1.14でテスト用データ→実装
- 優先度高の2冊(Okada 1988・1990)は先生の側で入手できず→楕円 I〜III
  は購入した書籍で確かめる。届くまでは nASYMS
  の楕円モデルの出力を照合の基準にする
- O&I (1997) の pp. 202-212 を画像で読み，式と手順を
  `develop/設計メモ_二相三元円モデル_20261117.md`
  に書き起こした(モデル・S・初期値(加算定数つき
  Torgerson)・半径は最小二乗で更新・収束基準 S≤1e-5 か \|ΔS\|≤1e-8・勾配
  3.10〜3.19・一相二元の楕円への手がかり)。気づき: circle_mds
  の初期布置にも Torgerson の加算定数を入れる価値あり
- 表1.14(10か国・2ソース)をテスト用データに(`fixtures/okada_imaizumi_2024_table1_14.csv`)。nASYMS
  の二相三元で解析し S(1〜5次元:
  0.579/0.540/0.473/0.431/0.400)・重み・2/4/5次元の共通布置を fixtures
  へ。1・3次元の布置と3次元の重みは取りそこね(次回取り直す)
- **circle_mds の初期布置に加算定数を入れた**(先生の指示):
  `stats::cmdscale(add = TRUE)`＝Cailliez (1983)
  の定数(非対角に足すとユークリッドになる最小の定数)。O&I (1997) は
  Torgerson (1952) の加算定数と書くが，現代の厳密解の Cailliez
  を採用(ヘルプに明記)。比較 `develop/20261117_circle_additive_check.R`:
  合理的初期値だけでの局所解が 360 回中 3回→0回。職業データの2〜5次元は
  S が同じ(1次元を直接解いた場合のみ 0.5130→0.5140)。テスト全件通過
- nASYMS の二相三元を再実行して取り直し:
  3次元の布置と重みを取得(2〜5次元そろった)。**1次元の共通布置は nASYMS
  の画面がエラーで表示されない**(アプリの不具合)。2回の実行で
  S・2次元の解は完全に一致
- **O&I (1997) の式の書き起こしを nASYMS で確認**: m_jki = w_i d_jk −
  v_jki(r_j − r_k)，v_jki = w_i d_jk / √Σ_t((x_jt − x_kt)/u_it)²
  で2次元の解から計算した m が nASYMS の m と 0.001
  以内で一致(11セル)。実装の土台ができた
- **二相三元の円モデルの試作**
  `develop/20261117_twomode_circle_proto.R`(w_i は母数にせず X・r・U を
  BFGS で同時最小化)
  - 勾配は数値微分と 2e-10 で一致。nASYMS の2〜5次元の解から計算した S
    が nASYMS の表示と一致(w_i を 1 にしても S
    は変わらない＝目的関数の理解は正しい)
  - ただし最小化すると S は nASYMS より下がる(2次元 0.506 vs
    0.540，5次元 0.363 vs 0.400)が，**中身は退化解**:
    半径が数千〜1万に発散し，非対称重み u_i2 が 0
    に潰れる(楕円が線分になる)。v·r は U×c・r/c
    で不変なので，その尾根を伝って楕円をつぶす方向に S が下がる
  - nASYMS は r
    を最小二乗で更新し反復も早く止まるので，退化の手前で止まっていると思われる
  - **次に決めること(先生)**: 退化を止める制約。案=(a) 各ソースの u
    の幾何平均を 1 に固定し，縦横比 u_it/u_is に上限を置く (b)
    罰則項 (c) 原典どおり r の最小二乗更新＋早めの停止で nASYMS
    に合わせる。関数名も未定
- **方針 (a) の試作**(同じスクリプトの `fit_tm_con()`): u_it = exp(b_it
  − mean b)(全体の幾何平均 1)，b_it ∈ [−L,
  L](https://kosugitti.github.io/mdspace/%E7%B8%A6%E6%A8%AA%E6%AF%94%20%E2%89%A4%20%CE%BA)を
  L-BFGS-B で。結果(表1.14)
  - 半径の発散は止まった(最大 1〜4)。収束もする
  - **しかし縦横比の上限に全次元で張り付く**: κ=10 で S =
    0.510/0.461/0.410/0.371(2〜5次元)，κ=100 で
    0.507/0.459/0.408/0.363。nASYMS は
    0.540/0.473/0.431/0.400＝データが楕円をつぶす方向を望んでおり，S は
    κ しだいで決まってしまう
  - 参考: 各ソースで円に固定(縦横比 1・ソースごとの大きさだけ自由)だと
    0.532/0.480/0.436/0.402
  - nASYMS の2次元解は勾配が 0 でない(\|grad r\| 0.038・\|grad U\|
    0.004)＝これも途中止まり
  - 次:
    退化がこのデータ(10対象×2ソースと少ない)に固有か，モデルの構造かを，真の楕円(縦横比
    1〜3 程度)からデータを作るパラメタリカバリで確かめる。その結果で κ
    の既定値か罰則かを決める
- **二相三元のパラメタリカバリ**
  `develop/20261117_twomode_recovery.R`(結果
  `develop/sim_results/20261117_twomode_recovery*.csv`)。真が
  普通の楕円(縦横比1〜3)／潰れがちな楕円(5〜8)／円(1) × n = 10・20 ×
  ソース 2・4 × 誤差 0・10% × 10回，2次元，κ = 10，合理的初期値＋乱数3本
  - 制約の作り方を直した: 当初は b
    に箱型の上下限をかけたため，ソース同士の大きさの比まで κ
    以下に縛っていた(潰れがちで局所解のように見えた6回はすべてこれ)。b_it
    = c_i + e_it とし，ソースの大きさ c_i は自由・ソースの中の形 e_it
    だけを \[−L, L\] に
  - 結果(直した版): **局所解 240 回中 0**。縦横比は 3
    シナリオとも回復(誤差なしで対数誤差の中央値
    0.002〜0.09)，長軸の向きもほぼ全部正しい。半径の相関 0.98
    以上。**真が円なら推定の縦横比も 1.00〜1.27 で，楕円につぶれない**
  - 布置は回転をそろえれば誤差
    0.0002〜0.02(真が円のときは回転が決まらないので，次元をそろえるだけの誤差は
    0.1〜0.4 と大きく見える＝正常)
  - 誤差 10%・n = 10 では縦横比がやや大きめに出る(潰れがち 6.4→7.3，円
    1→1.2)
  - **結論: モデルそのものが楕円を潰す構造ではない**。表1.14
    で上限に張り付くのは，データ(10か国×2ソース・モデルに合わない部分)の性質と考えられる
- **二相三元の円モデルを実装**(先生の判断で
  [`circle_mds()`](https://kosugitti.github.io/mdspace/reference/circle_mds.md)
  に統合＝行列のリストを渡すと二相三元)。`R/circle3.R`(内部関数)＋`R/circle_mds.R`
  の分岐・引数 `kappa = 10`・ヘルプ・print(ソースごとの S，重み
  w・u，縦横比)
  - 方針 (a): U の全体の幾何平均 1，ソースの中の縦横比 ≤
    kappa(L-BFGS-B)。上限に達したら警告。w_i は S
    に効かないので最後に原典 3.7 の正規化(Σ(m − m̄)² = n)で決める＝nASYMS
    の w と2〜5次元で一致(丸めの範囲)
  - 次元の下ろし方: 最大次元の加算定数つき Torgerson から，寄与(x
    の二乗和＋形 e の二乗和)の小さい次元を落とす
  - 表1.14: 2次元 S = 0.5195(nASYMS 0.540・縦横比 1.11 と 2.56
    で上限に張り付かず)，合理的初期値の経路
    0.352/0.407/0.459/0.524(5〜2次元)
  - テスト `tests/testthat/test-circle3.R`(26件): nASYMS の S と w
    の再現・勾配・nASYMS 以下の
    S・真の楕円の回復・入力エラー。全体で全件通過
  - 次: 楕円の
    plot(ソースを指定して楕円を描く)，ソースが1つだけ欠測を含む場合のテスト，表1.14の解の解釈を書籍(到着待ち)と比べる
- 【セッションの終わり・2026-11-17】コミット 7c47b5b〜23be03d(main へ
  push 済み)。次回: 楕円モデル(書籍到着待ち・nASYMS
  の楕円の出力取りは先行可)，二相三元の楕円の
  plot，欠測ソースのテスト。読むべき論文リストに D28(O&I
  1997)を追加。Okada 1988・1990 は入手できず(書籍で代える)

## 2026-11-18

### フォンミーゼスモデル(AMISESCAL・荘島)に着手

- 資料: 荘島先生のサイト(<https://sh0j1ma.stars.ne.jp/ams/index.htm>
  ・ソフト「エイシメトリカ」は Windows 専用・ソース非公開)から 2011
  発表スライドと紹介スライド，先生が Claude_in に入れた 2012
  抄録・スライド(GfKl/JCS)と Sugino (2013) の応用例を
  `develop/references/shojima_amisescal/`
  へ。式はスライドの画像から読み取った
- 設計メモ
  `develop/設計メモ_フォンミーゼスモデル_20261118.md`(モデル・2011/2012
  のストレス・未確定点・試作の結果・識別の足場)
- optim 版の試作 `develop/20261118_vonmises_try.R`(関数は
  `develop/vonmises_functions.R`): pi_ij = c_i exp{kappa_i (cos(theta −
  mu_i) − 1)} に書き直し(c_i =
  山の高さ)，解析的勾配は数値微分と一致。**omega(c)自由だと千野データで退化**(kappa→0・c→1
  で点を遠ざけ一律に縮める)，**2012 の U は kappa→∞
  で発散**＝スライドの式のままでは使えない
- **Stan 版(本命)**
  `develop/vonmises_mds.stan`・`develop/20261118_vonmises_stan.R`: g ~
  normal(xi, sigma)，mu は unit_vector，識別は点1を原点＋残りを
  `cholesky_factor_cov[N-1, 2]`(出典 Stan Reference Manual “Cholesky
  factors of covariance
  matrices”。先生が階層的多次元展開法のとき清水さんに教わった方法。BayesRTMB
  にも CF_cov 型と rtmb_mdu(method = “MDS”)
  があるが識別の書き方はマニュアルに無い)。optimize 10本の最良を初期値に
  MCMC。シミュレーションで布置がそのまま真値と一致，千野データは Rhat
  1.01，事前分布(c ~ beta(2,4))で omega 自由でも退化しない
- 先生の判断: **パッケージは base R の MAP(案1)**，テキスト用に RTMB
  のコードもあってよい
- **`R/vonmises_mds.R` を実装**(未テスト扱い・testthat はまだ): Stan
  と同じ対数事後密度(ヤコビアンなし)を base R
  で，コレスキー型の縛り(`.vm_unpack`/`.vm_pack`)，解析的勾配，合理的初期値＋乱数10本，`hessian = TRUE`
  で mu・kappa・c の近似 SE，omega =
  “free”/“fixed”，print/summary/plot。devtools::document で NAMESPACE と
  man 2件を生成。既存テストは全件通過
- 先生の提案で**足場(点1を原点)は計算の足場に格下げ**:
  座標の事前分布を重心からのずれ x_i − x̄ ~ N(0, s_x²) に置き(R・Stan
  とも)，推定後に重心へ移して主軸に回す。MCMC
  は回転の縛りの体積要素として `target += log(Lx[1, 1])`
  を追加。足場を変えても R は目的関数が一致，Stan
  は事後平均の差がモンテカルロ誤差の範囲(`develop/20261118_vonmises_anchor_check.R`)
- R 版と Stan
  の事後モードは目的関数が一致し，差は局所解の違いだけ(`develop/20261118_vonmises_map_check.R`。千野データで
  omega 固定は Stan，自由は R が良い山)
- 書籍 Okada & Imaizumi (2024)
  が届いた。目次では3章がアルゴリズム・4章が事例＝**先生が 11/19
  に大学で3・4章をスキャン**(nASYMS マニュアルが初期布置で引く
  5.4.2・5.4.3・5.4.6 が5章なら 5.4 節も)
- 未コミット。`develop/vonmises_mds`(cmdstan
  のコンパイル済み実行ファイル)は追跡しないほうがよい(.gitignore
  は未変更)

### 次

- 書籍3・4章(＋5.4)のスキャンが届いたら: 楕円 I〜III
  の定義・次元の向きの一意性(3.1.2 p.92)→
  [`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md)
  の設計メモ，円モデルのアルゴリズムの答え合わせ，4章から照合の基準
- vonmises_mds:
  testthat(勾配・足場の不変性・誤差なしのリカバリ・類似度の反転・欠測)，初期値の本数の既定(局所解が多い)，例とヴィネット
- Stan 版: シミュレーションの発散(6%)の手当て，1〜7 評定の
  ordered_logistic(非計量)版，3〜4人の例をスライドの図と比べる
- RTMB 版(テキスト用)を develop/ に。清水さんの章・BayesRTMB
  のソースで識別の書き方を確かめてそろえる
- 未確定: 荘島 2012
  の「退化を防ぐ関数」の中身(事前分布で代替できているので急がない)

## 2026-11-19 書籍のスキャン受領

- 先生が Okada & Imaizumi (2024)
  の第3〜5章をスキャン(見開き57枚・約114頁・テキスト層なし)。`develop/references/Okada_Imaizumi_2024_book_ch3-5_scan.pdf`(git
  管理外)へ移し，Claude_in
  から外した。3章=一相二元(円・楕円・スライドベクトル・ASYMSCAL)と二相三元(円・楕円・ドリフトベクトル・INDSCAL
  型・より一般のモデル)，4章=応用例(職業の類似・国の印象 2013/2014
  など)，5章=ブランドスイッチ行列の再尺度化・退化・局所解・初期布置
- 次: 3.1.2 の楕円モデルと5章の初期布置を読んで ellipse_mds() を設計

## 2026-11-19〜20 ellipse_mds() の実装

- 書籍 3.1.2・4章・5.4
  を読み設計(`develop/設計メモ_楕円モデル_20261119.md`)。I〜III
  の分類は千野・岡太 (1996) §3.5 で確認(I = c(j,k,t)，II = c(j,t)
  楕円，III = c(j) 円)
- 先生の決定: I〜III
  をオプションで出す，次元は分散の大きい順，向きの確かめと nASYMS
  照合をする
- 照合: 書籍表4.4 の解で S = 0.3240
  を再現(`develop/20261119_ellipse_table44_check.R`)。表4.6
  の向きの確かめは傾向は合うが値はこちらが低い。nASYMS
  の楕円の出力は内部で矛盾(表示 0.358・計算し直すと
  0.558)＝書籍を基準にする
- 退化: 縛らないと細長く大きな楕円へ流れ S は 0.310 前後(本
  0.324)。表4.4
  の解から最小化し直しても同じ向きへ(0.3198)＝本の解は極小でない。縦横比
  kappa・大きさ axis_max の上限を入れても解は上限に張りつき S
  はほとんど変わらない(`develop/20261119_ellipse_degeneration.R`・設計メモ9節)
- 先生の決定: 変わらないなら原典どおり既定は縛らず，警告を出す(縦横比 10
  倍・大きさ 3
  を目安)。上限は任意の引数。罰則項でやるならベイズの形(尤度＋事前分布)を導出してから別に組む
- `R/ellipse_mds.R`・`tests/testthat/test-ellipse.R`(全体 176
  件通過)。d39f861 で push
- Model I: 制約の出典 Okada & Imaizumi (1984)
  は横山先生から「無い」と返事＝実装しない(指定するとエラー)
- Claude_in の Weeks & Bentler (1982) Psychometrika 47 を
  `develop/references/Weeks_Bentler_1982_Psychometrika47_restricted_asymmetric.pdf`
  へ(h = b d + k + c_i − c_j＝円モデル IIIB の先行形)
- 次: 楕円モデルのベイズ版の導出，vonmises の testthat，Stan 版の発散と
  ordered_logistic 版，RTMB 版，二相三元の plot。Weeks & Bentler を
  circle_mds() の参考文献に入れるかは未定

## 2026-11-20 vonmises_mds() のテスト

- `tests/testthat/test-vonmises.R`(49 件・全体 225 件通過):
  勾配(free/fixed・欠測あり)，回転・鏡映・平行移動で対数事後密度が不変，pack/unpack，誤差なしデータからの推定し直し(距離の相関
  \> 0.99・向きの誤差 \<
  10°)，正規化と返り値の整合，類似度の反転，欠測，hessian の
  SE，乱数の状態，入力の誤り，print/summary/plot。Stan との照合は
  cmdstan が要るので develop/ のスクリプトのまま
- Model I は一般形で推定できないので放置(先生)。他の出典として岡太・今泉
  (1988)「非対称多次元尺度法のプログラム(NAMS
  V1.1f)の使用法」立教大学社会学部紀要 29
  を見つけた(大学図書館にある)が，当面は見ない
- 次: 楕円モデルのベイズ版の導出(11/21 の予定)

## 2026-11-21 楕円モデルのベイズ版(順位尤度)の設計と試行

- 先生と一歩ずつ設計(記録は
  `02_研究/mdspace/research_notes/20261121_OIモデルの確率モデル化/` の
  TeX ノート・本文はプレーンなモデル，試して外したものは付録 A)
- 記法: データはローマ字，推定量はギリシア文字(d_jk 非類似度・tau
  座標・phi 半軸・delta・rho・mu・zeta 潜在・sigma・gamma 閾値)。半軸に
  lambda は使わない(固有値とぶつかる)
- 決定: データは非負の非類似度を順序尺度で扱う→順位尤度(Hoff 2007)。zeta
  ~ N(mu, sigma^2) を積分した順序プロビット(閾値 K-1
  個・タイは一次の扱い)。zeta を持つ形で最適化すると stress
  の分子になり布置が潰れる＝最適化は閾値の形で
- 楕円は log phi_jp = 大きさ nu_j(同じ面積の円の半径の対数) + 形
  psi_jp(和
  0・面積を保つ引き伸ばし)。どちらも非中心化の階層の事前分布＝対称 ⊂ 円
  ⊂ 楕円の入れ子を sigma_nu・sigma_psi で読む
- 識別: 平方和 N に正規化して sigma
  を推定，鏡映は軸ごとの基準の対象を「他の平均 +
  exp(v)」で正に組み込む(ヤコビアン
  +v)。回転は楕円が止める(コレスキー型は使わない)。円に近いと回転が戻るが
  MCMC の要約の問題なので対応しない(theta の書き直しは採らず)
- 試して外したもの: 対数のリンク(最小のセルの mu が 0
  へ吸い寄せられ全遷移が発散)，mu \> 0 を母数の空間で(事後分布の 98%
  が外・全発散)，中心化の事前分布(最適化で sigma_nu → 0 に潰れる)。mu \>
  0 は P(mu \< 0) の診断として残す
- 職業データ: MCMC・最適化・Pathfinder・ADVI の布置は相関
  0.96〜0.98，sigma_psi
  の事後分布は「大きさで説明」「形で説明」の二山。下位モデルの比較は LOO
  が崩れる(p_loo ≈ セル数)のでブリッジサンプリング: 円が最良，楕円
  -1.8，等面積の楕円 -2.8(Sales・Clerical が細長くつぶれ発散
  22%＝全体の非対称は大きさが担う量)，対称 -26.4
- Model I: 横山先生「文献なし」。一般形で推定できない＝放置。先生が
  11/21 の理事会で岡太先生に Okada (1990)(楕円モデルの原典)を依頼。1984
  は立教大学社会学部の Research Reports(紀要ではない)。NAMS
  の使用法は「応用社会学研究」29, 103-174(1988)＝週明けに ILL
- 書誌: myBiber.bib に 20 件追記・既存 7 件を修正(Kruskal の著者名・DOI
  等)。Psychometrika の PDF は
  `Labo/MyLibrary/Psychometrika`(巻号フォルダ・disk2〜4 に本体)から
  `~/Dropbox/PDFs/` へ
- 未コミット(意図的): develop/\*\_fit.rds(約 10MB)と Stan の実行ファイル
- 次: 他のデータで円・楕円モデルを当てはめて傾向をつかむ→R
  での最適化アルゴリズム

## 2026-11-23 Okada (1990) の全文を入手

- 先生が 11/21 の理事会で岡太先生に頼んだ Okada (1990) “A Generalization
  of Asymmetric Multidimensional Scaling”(Schader & Gaul (Eds.),
  Knowledge, Data and Computer-Assisted Decisions, NATO ASI Series F 61,
  pp.127-138,
  Springer)を，先生が借りてスキャン(見開き7枚・テキスト層なし)。`develop/references/Okada_1990_generalization_scan.pdf`(git
  管理外)へ置いた。本は先生が岡太先生へ返す
- Claude_in に残っていた 11/19 のスキャン(`20261119130105898.pdf`)は
  `develop/references/Okada_Imaizumi_2024_book_ch3-5_scan.pdf`
  と同一(cmp で一致)だったので Claude_in から消した
- CLAUDE.md の主要文献と設計メモ_楕円モデル 8節に所在を書いた
- 次: 本文で I〜III の区別(Model I
  の縛り方が載っているか)と2頁目の「類似度なら m
  と単調増加」の向きを確かめる
- (同日 夕方) 岡太先生の了承を得て，先生が本(NATO ASI Series F
  61)を岡太先生宅のポストへ返却した。スキャンは手元に残る

## 2026-11-23〜25 円モデルの順位尤度版: 半径の差・推定法の突き合わせ・base R の MAP・sigma の偏り

- 半径を OI と同じく差だけの母数に(`sum_to_zero_vector a_raw`・a = s_a
  a_raw・報告は r = a - min(a))。半径の水準と布置の尾根の相関
  -0.72〜-0.80 が 0.04〜0.35 に。回復と次元選びは不変(afcafcb)
- 発散の出どころ: 最小の閾値 g\[1\] の下の裾(タイのないデータでは段階 =
  セル)と，3 次元で使わない軸の Lx\[P,P\] → 0。adapt_delta 0.99 で 0
  件・推定は不変＝Stan だけの問題として放置(先生)
- MAP・Pathfinder・ADVI と MCMC: MAP は布置の相関 0.97〜1.00・半径 0.999
  以上で 100 倍以上速い。Pathfinder は劣り，ADVI は sigma を 2〜5
  倍に。MAP の s_a は無意味(a だけを見る)。1 次元は \|x_j - x_k\| の角で
  L-BFGS が止まる(未対応)
- 乱数の初期布置では約半数が局所解。2 次元は Torgerson 解からで 5
  データとも最良，3 次元は高さのほぼ同じ山が複数
- sigma の MAP は MCMC の 0.5〜0.8 倍:
  平均と最頻値の差でも閾値の数でもなく，同時の最大値と周辺事後分布の違い(Neyman–Scott・REML
  と同じ仕組み)。ラプラス近似で山が MCMC と一致
- develop/\*.rds を全部削除(629ef25・スクリプトから作り直せる)。Stan
  の実行ファイル 6 つも削除(.stan は残る)
- `develop/circle_rank_map.R`: `circle_rank_map()`(base R のみ)。Stan
  と同じ対数事後密度を解析的な勾配つき BFGS で最大化(Torgerson
  解＋乱数の布置 10 本)。Stan と lp は 5e-6・勾配は 4e-7
  で一致，同じ山なら距離 3e-4・半径 7e-5 の差，10 中 4
  例は乱数の初期値でより高い山を見つけた(`20261124_circle_rank_map_check.R`)
- sigma のラプラスの置き直し(`sigma = "laplace"`): sigma は 10 中 9 例で
  MCMC の平均と 0.02 以内。ただしその sigma
  で最大化し直すと半径が膨らむ(`20261124_circle_rank_laplace_check.R`)。近似の事後平均(INLA
  型)にしても半径は 10 中 8 例で MAP のほうが MCMC
  に近い(`20261124_circle_rank_inla_check.R`)
- 先生の決定: sigma だけラプラスはいびつ＝全部を同時の MAP
  でそろえる(A)。既定は `sigma = "map"`(651c4ee)，laplace は任意に残す
- N を増やすと MAP/MCMC の sigma の比は 1 へ: N=12 で 0.78，20 で
  0.87，30 で 0.91，50 で 0.93〜0.95。おおよそ 1 −
  母数/セル。閾値の数(10 段階か粗くしないか)はほとんど効かない。半径は全
  N で相関 1.00(`20261124_circle_rank_sigma_n.R`)。不安定なのは小さい N
  で sigma を決める情報が足りないこと
- `.cr_log_diff_pnorm` の NA の添え字を直した(直線探索で NaN
  になると止まっていた)
- 未コミット: この WORKLOG(11/23 の先生の 1 行を含む)
- 次: 1 次元の扱い，print/plot/summary，楕円版の R の
  MAP，実データでの当てはめ直し，TeX ノートに 11/23〜25
  の結果(半径の差・sigma の偏りと N)を書き足す。scaffold・recovery
  の台本は古い母数のままで動かない

## 2026-11-27 S3 メソッドの整備と二相三元の円モデルの plot

- 洗い出し: print・plot は全クラスにあった。抜けていたのは HFM・GSTATIS
  の
  summary(共通版を継承するだけで固有値・GOF・重みが出ない)，`mdspace_asym`
  の summary(`summary.default` が走る)，二相三元の円モデルの
  summary(重みが出ない)，HFM・GSTATIS・asym・共通クラスのメソッドのテスト。[`as_proximity()`](https://kosugitti.github.io/mdspace/reference/as_proximity.md)(属性つき行列)・[`missing_pattern()`](https://kosugitti.github.io/mdspace/reference/missing_pattern.md)(data.frame)はクラスを持たないので対象外
- `print.summary.mdspace` は共通の1本のまま，モデルごとの表を
  `extra`(名前つきリスト)で受けて順に出す形に(`.print_rounded()`・データフレームは数値の列だけ丸める)。円(一相二元)・楕円・フォンミーゼスの出力は変わらない
- 新設:
  `summary.mdspace_hfm`(固有値・GOF・説明されない割合)，`summary.mdspace_gstatis`(RV
  固有値・ソースの重み・第1妥協の固有値と
  GOF・各ソースと妥協の距離)，`summary.mdspace_asym` と
  `print.summary.mdspace_asym`(平方和と割合・対象ごとの K の行和と \|K\|
  の行和)。`summary.mdspace_circle`
  は二相三元のとき重み・縦横比・ソース別 S の表を足す。固有値の表は
  `.gof_table()`(HFM と GSTATIS で共用)
- [`plot.mdspace_circle()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_circle.md)
  に `source` を追加:
  `NULL`(既定・共通の円＝今までと同じ)，番号か名前(そのソースの楕円・半軸
  u_it
  r_j)，`"all"`(全ソースを色分けして重ね描き・凡例)。二相三元の軸の範囲は全ソースの楕円が入る大きさに固定(ソースを替えても枠が動かない＝`par(mfrow)`
  で並べて比べられる。関数の中では par を触らない)。1次元は u_i1 r_j
  の円，3次元以上は dims の2つの u。一相二元に source を渡すとエラー
- テスト
  `tests/testthat/test-methods.R`(全クラスに3メソッドがあること・各メソッドの出力と返り値・source
  の軸の範囲と誤りの指定・1次元と3次元)。全体 314 件通過
- 先生の決定(同日): 二相三元の `plot(fit)`
  の既定は共通の円のまま，`which = "weights"` も入れる
- `plot.mdspace_circle(which = "weights")` を追加: ソースを非対称重み u
  の平面の点として描き対角線を引く(対角線の上は円のまま・離れるほど細長い楕円＝INDSCAL
  の重み空間，[`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md)
  の `which = "semiaxis"`
  と同じ読み方)。二相三元の2次元以上だけ(1次元・一相二元はエラー)。テストを追加
- コミット c23081f・97cdd6d を先生の確認後に main へ push 済み
- 先生に未確認: `summary.mdspace_asym` の対象ごとの行和(K の行和と \|K\|
  の行和)は Claude の判断で入れた＝不要なら外す
- 次: 1 次元の扱い(circle_rank_map)，楕円版の R の
  MAP，実データで当てはめ直し，TeX ノートへの追記，欠測ソースのテスト

## 2026-11-28 1次元の扱い・欠測のテスト・楕円版の順位尤度の MAP

- 11/27 の未確認だった `summary.mdspace_asym` の対象ごとの行和(K
  の行和と \|K\| の行和)は，先生の判断で残す
- 先生の決定: MDS は布置を平面以上に描く方法なので，1
  次元はそもそも推定しない。`circle_rank_map()` に `ndim` は 2 以上 n −
  1 以下(足場に P+1 点)の確かめを入れた。パッケージの
  [`circle_mds()`](https://kosugitti.github.io/mdspace/reference/circle_mds.md)・[`ellipse_mds()`](https://kosugitti.github.io/mdspace/reference/ellipse_mds.md)
  は 1 次元を許したまま(触っていない)
- TeX
  ノート(`02_研究/mdspace/research_notes/20261121_OIモデルの確率モデル化/`):
  11/23〜25 の結果は 11/25 に書き込み済みだったので，1
  次元を推定しない決定だけを書き足し(推定法の突き合わせ・R での
  MAP・残る課題の3か所)，コンパイルし直した(20 頁)
- 欠測のテスト(`tests/testthat/test-missing.R` に4本):
  二相三元の円モデルで，セルの欠測(片側・両側)と，あるソースにだけいない対象は正しく動き，誤差のないデータで真の解を回復する(stress
  \< 1e-4・半径の相関 \> 0.99・欠けのない解と点間距離の相関 \> 0.999)
- 見つかった穴2つ(先生の判断で止める): (A) どの行列にも観測のない対象を
  `circle_mds`・`ellipse_mds`
  は黙って初期値のまま返していた(`vonmises_mds` は事前分布の中心
  0,0)。(B) 二相三元でソースがまるごと NA だと cmdscale
  の中で読めないエラー。共通の内部関数
  `.stop_if_absent()`(`R/missing.R`)を作り，`circle_mds`(一相二元・二相三元)・`ellipse_mds`・`vonmises_mds`
  の入口で呼ぶ。対象名・ソース名をエラーに出す。片側だけでも観測があれば止めない。全体
  329 件通過
- 楕円版の順位尤度の MAP `develop/ellipse_rank_map.R` の
  `ellipse_rank_map()`:
  `ellipse_rank_std.stan`(閾値を潜在変数の広がりで標準化)と同じ対数事後密度(定数込み・ヤコビアンなし)を，解析的な勾配の
  BFGS で最大化(Torgerson 解＋乱数の布置 10 本)。母数は Stan
  と同じ(基準の対象 = 他の平均 + exp(v) で鏡映を止める・回転しない)。形
  et(和が
  0)は正規直交基底の座標。`model = "ellipse"/"circle"/"equal_area"/"symmetric"`
  で下位モデル，使わない母数は推定せず事前密度の最大値を定数で足す。返り値は
  conf・semiaxis(半軸)・size(幾何平均)・sigma・cut・negative_mu(μ \< 0
  のセルの数)
- 照合
  `develop/20261128_ellipse_rank_map_check.R`(職業データ表1.19・模擬データ2つ
  × 下位モデル4つ・2次元): 勾配は数値微分と 1e-7。Stan
  の最大値の点での対数事後密度は楕円モデルで 1e-6 の差，下位モデルは最大
  5e-3(Stan が使わない母数を 0 の手前に残すためと推測・未確認)。R
  の最大値は12例すべてで Stan
  と同じか高い。楕円・等面積の楕円では6例中5例で Stan の一つの出発点より
  0.9〜24.6
  高い山＝楕円の形は確率版でも山が多い(職業の楕円では11本の最大値が
  -181.96〜-188.19 に散らばり，Torgerson
  解からの1本は最良でない)。職業の円・対称では高さの差 0.02〜0.2
  で点間距離の相関 0.96＝ほぼ同じ高さで布置の違う山がある。布置が 1e-4
  で一致したのは模擬データの一部だけ(当初「約半数」「同じ山なら
  1e-4」と報告したのは不正確だったので直した)。時間は 11 本で 0.3〜1.8
  秒
- コミット 05919aa・30782a0 を先生の指示で main へ push 済み。TeX
  ノートに「楕円モデルの R
  での事後確率最大値(11月28日の追記)」の節を足した(照合の表つき・21 頁)
- 次: 楕円版の MAP の sigma も小さめに出るか(MCMC
  と比べる＝重い計算は秘書セッションへ申し出る)，楕円版の初期値と出発点の本数，実データで当てはめ直し，ordered_logistic
  版，RTMB 版

## 2026-11-28(続き) 等高線マップモデル contour_mds()

- 先生の決定: 次は等高線マップモデル(Abelson 1954-55・小杉・藤原
  2004)。布置の尺度は渡されたまま(原典どおり)＋`normalize = TRUE`
  で重心からの平均二乗距離を 1 に，IDW は入れない(Abelson だけ)
- 設計メモ
  `develop/設計メモ_等高線マップモデル_20261128.md`。材料は論文(全8頁)，過去の研究フォルダ
  `~/Dropbox/Labo/Study：バックアップ/研究：等高線/`(2004 年の VB 版
  `ContourMapping/contourMap.frm`・`Rcode/abelson.R`・BSJ2012 の
  IDW・県と調査対象者ごとの布置 `ContourMapping/test/`・2013 年の
  `観光地データ.csv`)
- `R/contour_mds.R`:
  `contour_mds(conf, ratings, center = 0, normalize = FALSE)`。V(P) = Σ
  v_j / (1 + d²)。布置は行列か mdspace オブジェクト(2
  次元以上)，評定はベクトルか人 × 対象の行列(名前で対応・NA
  は和から外す)。返り値は
  ratings・height(対象の点の高さ)・discrepancy(評定 −
  高さ＝論文の表1)。格子は持たず plot・predict
  で都度計算。`predict.mdspace_contour`(任意の点の誘因価)，print・summary(1
  人なら評定・高さ・ずれの表，複数なら行列)・plot(`type = "contour"` で
  0 の線を太く，`"persp"` で評定を面の上は黒丸・下は白丸，3
  次元以上は重心を通る平面，grid の既定は 101/41)
- テスト `tests/testthat/test-contour.R`(式(1)の手計算・千野版
  `Abelson.map()`
  の格子と一致・回転と平行移動で不変・評定に線形・名前の対応・normalize・NA・3
  次元・メソッド)。全体通過
- わかったこと: 論文の表1の高さ(−2.85〜−3.48)は手元の
  `CL広島S4.csv`(調査対象者 C と同じ評定)からは式(1)でも 6
  次の多項式近似でも再現できない(論文は 3 県の INDSCAL
  共通空間で座標が違う)。曲面の近似 `regression.cpp`
  は中央にそろえた評定からさらに 3
  を引いているが，その版でも合わない。ずれ(評定 −
  高さ)は「ほかの対象から来る力の和」の符号を変えたもの
- 次: 実データ(第7章の観光地・2013 年データ)で試す，PREFMAP
  との当てはまりの比べ方

## 2026-11-28(続き2) 等高線マップの確率モデル化 → 研究プロジェクト A7 へ

- Moran の I・SAR(`develop/contour_spatial.R`)を野球データ(2004 年論文の
  29 人)で試し，2004 年論文の表1・図6・7 が広島の評定を −2
  にして計算されていたことを再現で確認(コミット c0c7b0e)
- 先生の方針でガウス過程版を本体に(`contour_gp.stan`)。文献調査 4
  方面(サブエージェント)。Abelson の原典の書名に “attitude”
  が抜けていたのを
  [`contour_mds()`](https://kosugitti.github.io/mdspace/reference/contour_mds.md)
  のヘルプ・CLAUDE.md で直した(c18544f)
- 先生の判断で研究プロジェクト
  A7「等高線マップモデルの確率モデル化」に格上げ(登録は秘書セッション)。設計メモ・文献メモ・試作のコード
  4 本を `~/Dropbox/02_研究/等高線マップモデル/`(メモは直下，コードは
  `code/`)へ移し，mdspace の develop/
  からは消した。移した台本は新しいフォルダから同じ結果が出ることを確かめた
- mdspace に残すもの:
  `R/contour_mds.R`・`tests/testthat/test-contour.R`・ヘルプ。以後の確率モデルの作業は
  A7 のフォルダで行う
- (同日夜)A7
  側で座標の同時推定(先生の形・相互の影響が誤差の共分散に入る)と仮想データでの回復まで進んだ。記録は
  `~/Dropbox/02_研究/等高線マップモデル/WORKLOG.md`。mdspace
  側の変更はない

## 2026-11-29 contour_joint_mds()(等高線マップモデルの同時推定)

- A7 の先生の形のモデル(類似度は alpha + beta delta
  を平均とする階層・評価の共分散 sigma_xi^2 ΩΩ + sigma_eps^2
  I・座標は平均二乗距離 1)を `R/contour_joint_mds.R` に実装。sigma_xi =
  0 の尤度比検定(混合 chi2)，評価の欠測はパタンごと，2 次元以上，plot
  は共通の場の等高線(contour_mds を呼ぶ)
- 解析的な勾配(`.cj_grad`)で推定とヘシアン。有限差分と照合するテストつき(全
  393 件通過)。A7 の推定のコードと対数尤度が一致
- コミット 2b07c76・03fce96(未 push)
- 次: 順序版(dissim_scale・rating_scale)と純 R の NUTS(A7 で作って Stan
  と照合してから入れる)。モデルの経緯と検証は
  A7(`~/Dropbox/02_研究/等高線マップモデル/`)

## 2026-12-02 contour_joint_mds() の人ごとの切片

- `intercept = TRUE` で評価の共分散を sigma_kappa^2 11’ + sigma_xi^2
  ΩΩ + sigma_eps^2 I に(A7
  の誘因価場モデル)。帰無モデルも切片を残す。テストを追加(contour-joint
  は全件通過)。コミット a3605bc・push 済み
- A7 の論文(誘因価場モデル・行動計量学)は考察まで書けた。記録は
  `~/Dropbox/02_研究/等高線マップモデル/WORKLOG.md`

## 2026-12-04 版 0.3.0(A7 の投稿で参照する版)

- DESCRIPTION の Version を 0.0.1 → 0.3.0 に上げ，コミット
  951255a・注釈つきタグ v0.3.0 を origin へ push(公開リポジトリ)
- A7(誘因価場モデル)を行動計量学へ投稿(BMSJ-S-26-00023
  の見込み)。論文の脚注は査読の匿名性のため「R
  パッケージとして整備・公開先は掲載時に示す」＝掲載時に mdspace 0.3.0
  と URL を書く
- 次:
  パッケージ開発に戻り，次のモデルの実装(どれから入るかは次のセッションで先生と決める＝候補は
  CLAUDE.md の「次」と実装予定の表)

## 2026-12-05〜06 DYNASCAL(千野・中川)の R 移植と原版との照合

- 原版 `DYNASCAL.F`(1990-08-13)を gfortran
  で動かせるようにした(`develop/dynascal_fortran/`:
  build.py・stubs.f・中間値を書き出す
  add_dumps.py・入力カードと人工データの
  make_input.R)。**原版のソースは公開リポジトリに入れない**(手順だけ)。照合の基準は倍精度ビルド
- 決定(先生): 散らばった点から格子への補間は案 A(原版の TRIPCK
  を移植)，splines は base R
  とみなす，原版の不具合は直す，**コミット・push
  する版は不具合を直した形で出す**(不具合を再現するコードは develop/
  の照合用だけ)
- `develop/dynascal_port.R`: 0a プロクラステス・0b 移動平均・1a
  時間のスプライン・1b
  TRIPCK(三角形分割・偏微分・エルミート補間・凸包の外の外挿)・1c
  テンソル積スプライン・2 特異点(原版の動きを再現する
  `.dyn_step2_compat`)
- `develop/20261205_dynascal_check.R`: らせん(7 時点)・Duffing(9
  時点)で段ごとに照合。0a〜1a 1e-14，1b は IDOM 全点一致で外挿が相対
  3e-10，1c も同程度，2
  は原版の平滑後の場を渡すと試行の回数・候補・回転数・代数和が全部一致(1e-13)。通しでは
  Duffing の時点 8 だけニュートン法の行き来で収束と発散が入れ替わる
- 原版の不具合 4 つ(ALGSUM
  が最初の鞍点で止まる・空の候補の組で古い解を使い回す・組の番号 LH
  を作業場所に上書き・円周の最後の区間が逆向きで DX(42)
  を読む)と，退化した特異点が 1
  つでもあると時点まるごと出ない点を設計メモ 7 節に記録
- コミット 4a929fc(develop/ のみ・未 push。ffa1959 も未 push)
- 次: 先生の判断待ち 2
  点(退化した特異点は「退化」と記して結果を出すか・データの座標のまま推定するか)→
  不具合を直した `.dyn_step2_fixed`→ 軌道(RKM4RD・鞍点からの分離線)→
  [`dynascal_mds()`](https://kosugitti.github.io/mdspace/reference/dynascal_mds.md)
  と S3 メソッド・テスト・roxygen。直した形ができてから push

## 2026-12-07 DYNASCAL: 直した版・規格化・パッケージ関数 dynascal_mds()

- 決定(先生):
  退化した特異点は「退化」と記して結果を出す／座標は全時点で共通の係数で
  RMS = 1 に規格化(原版は作図装置の紙の cm
  で推定していた)／入力は布置のリスト(MDS は中で当てない)／DYNASCAL
  は千野先生の方法として原版どおり(不確かさ・人ごとの違いは足さない。A7
  と組み合わせる確率版は今後の研究課題)
- develop/: `.dyn_step2_fixed`(不具合 1〜4
  を直し回転数は角度の足し上げ)・`.dyn_normalize`・`.dyn_fit`，確かめ
  `20261207_dynascal_fixed_check.R`(原版の場で同じ特異点・らせんのヤコビアンが真値・尺度によらない)，目で見るデモ
  `20261207_dynascal_demo.R`(らせん・Duffing・Newcomb の Year 2)
- Newcomb のデータは
  `Labo/Study：学会発表/日本心理学会/JPA2023TWS_NetworkModeling/Newcomb_Fraternity/`(newfrat01〜15
  = Year 2 の 15 週)。isoMDS の布置では論文の図 5〜7
  より特異点がずっと多く，論文の再現には当時の布置(Chino
  1984b)が要る(見つかっていない)
- 千野先生のフォルダの照合: DYNSYSM.F は一つ前の版(計算の違いは FNDCAN
  の 1 行だけ)，TOBTUNE.F は Tobler の格子補間で DYNASCAL
  から呼ばれない，Maple は勉強用で DYNASCAL の試験の方程式 2
  だけが関係(設計メモ 1 節)
- R/: `dynascal_internal.R`・`dynascal_trajectory.R`(原版
  TRAJEC・TRAJSS・RKM4RD)・`dynascal_mds.R`(本体・print・summary・plot)。DESCRIPTION
  の Imports に splines。テスト `test-dynascal.R`，test-methods
  のクラス一覧に追加。全 455 件通過・check_man も問題なし
- 先生に B
  スプラインの当て方(節点・基底・計画行列・微分・テンソル積)を説明した
- コミット fd08595 まで origin へ push
  済み(先生の了承・原版のソースが入っていないことを確認)
- 次: 実データでの事例(本の第 11
  章の候補＝都道府県間の人口移動など)，節点の数の感度の見せ方。A7
  と組み合わせたベクトル場の確率版は今後の研究課題(パッケージには入れない)

## 2026-12-08 DYNASCAL の検証(人工データ・動きのないデータ・実データ)と Newcomb の作り直し

- `develop/dynascal_validation/`: 人工データ 7
  系(吸い込み・鞍点・らせん・中心・Duffing・Van der Pol・分岐)× 誤差 ×
  人数 × 節点 × 10 反復の格子(`run_grid.R`・`analyze_grid.R`)，Newcomb
  の設定の感度，動きのないデータ(`run_null.R`)，世界銀行の開発指標 179
  か国(`worldbank.R`・生データは入れず `fetch_worldbank.sh`
  で取り直す)，動きのないデータとの比較(`null_compare.R`・`run_null_compare.R`)，Newcomb
  の同時推定(`newcomb_joint.R`・`run_newcomb_joint_null.R`)。記録の正本は設計メモ
  10〜13 節
- わかった:
  誤差なしなら特異点は戻る。誤差が数%で見落としと偽の点が出る(凸包の外・端の時点・人数が多いほど・分岐の近くで悪い。節点
  2 のほうが強い)。動きのないデータでも人数に比例した数(15・25・50
  人で約 4・6・9
  個/時点)の偽の点が出て指数の確かめも通る。動きのないデータと比べる時点ごとの確かめは効く(偽陽性なし)が，どの点が本物かは言えない
- Newcomb: 週ごとの isoMDS の布置は誤差約 50%。罰則つきの順序 SMACOF
  で全週を同時に解くと誤差 2〜4%(stress
  はほぼ同じ)になったが，動きのないデータと区別できない(0/15
  週)＝人ごとにばらばらの動きで，特異点を読む事例には向かない
- R/:
  [`dynascal_mds()`](https://kosugitti.github.io/mdspace/reference/dynascal_mds.md)
  のヘルプに「Reading the singular points」の節(db7ae18)
- 決定(先生): 動きのないデータとの比較は develop/
  の研究にとどめる(パッケージに入れない・不確かさにも踏み込まない)。世界銀行のデータはパッケージに入れない
- 計算は秘書の許可のもとで Newton(格子 16.8 分＝申し出の 6
  分を超えて途中で知らせなかった→以後は 14 分の見張りをつけた・比較 11.1
  分・Newcomb 4.4 分)
- コミット bab4b96 まで push 済み。8e47f6b(Newcomb の作り直し)は未 push
- 次: 本の第 11
  章の事例を選ぶ(別の実データを探す・人工データで「読める例」を作り
  Newcomb を「読めない例」と対にする・千野 1984b
  の布置を探す)。新しい関数の候補はお勧め順に
  prefmap_mds()(contour_mds() と並べられる)→
  indscal_mds()。どれからかは先生が決める

## 2026-12-20 prefmap_mds()(PREFMAP の外部分析と属性の当てはめ)

- 先生の決定: 設計案をすべて承認(段階 I
  まで入れ対象の不足は止める・非計量版は入れない・属性の当てはめ cosθ は
  model = “vector” に含める)。用途は pairsim(`Git/pairsim/`)とアイデア帳
  2026-12-19(不気味の谷)
- 設計メモ `develop/設計メモ_PREFMAP_20261220.md`
- `R/prefmap_mds.R`:
  `prefmap_mds(conf, ratings, model, direction, normalize)`。人ごとに最小二乗(NA
  の対象は外す)。二次の部分を対称行列 C にまとめ，停留点
  −C⁻¹b/2，距離の向きの重み(固有値)で
  ideal・anti-ideal・saddle・degenerate。general
  は回転(固有ベクトル)も。`model = "all"` は 4 段階と隣り合う段階の F
  検定(phase_test)。predict(model を選べる)・print・summary(extra
  に段階ごとの表と F 検定)・plot(vector は重相関 R
  に比例する矢印，理想点モデルは印と `person` でその人の等選好線)
- テスト `tests/testthat/test-prefmap.R`(lm と一致・smacof::biplotmds
  と一致(中心化した布置で)・理想点・重み・回転の回復・回転と平行移動・F
  を anova と照合・名前・NA・観測不足・3 次元・メソッド)と test-methods
  のクラス一覧。全 522 件通過・check_man 問題なし
- 未確認: Carroll (1972) は手元になく，出典のページと F
  検定の形は原典で確かめていない(ヘルプの @references
  は一般に知られた書誌で書いた)
- 未 push(先生の承認待ち)
- 次: 原典の確認，pairsim と組み合わせた事例，必要なら非計量版
