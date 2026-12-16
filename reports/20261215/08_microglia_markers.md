# 第8号　SMA群で増えた集団はミクログリアか。PCAとscVIの細胞・遺伝子を照合する

2026年12月16日 ｜ [第7号](07_cluster_exclusion.md)の続報 ｜ GSE208629、初回18・41を除いた4,087細胞

**PCA 11とscVI 3は、分裂中のミクログリアを多く含む。** 共通の176細胞中171細胞がミクログリアと骨髄系の両方のマーカー条件を満たし、145細胞はさらに細胞分裂関連遺伝子を2種類以上発現した。上位15遺伝子のうち14個が両手法で一致した。生後4日という発達段階と[同じデータの原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC9488758/)での分裂型ミクログリアの報告を踏まえると、現時点で検証できる仮説は「SMA群で分裂中のミクログリアの割合が高い」である。

**SMA由来の割合が最も高いscVI 1は別の候補である。** 541細胞中530細胞がSMA由来で、489細胞が両マーカー条件を満たした。一方、分裂関連の条件を満たしたのは1細胞だった。UMI数が少なく、Xistの検出率にも偏りがある。PCA 8の上位に入った赤血球系遺伝子の一部は、scVI 11と重なる20細胞で高頻度に検出した。

**PCA 10・0・7とscVI 10・0・6をまとめると、共通するのは1,197細胞で、上位15遺伝子は全て共通した。** この側では総UMI数が少なく、ミトコンドリア由来UMIの割合が高い。両側に分裂関連遺伝子を発現する細胞があり、左右の分離にはRNA量や細胞の状態が関係している可能性がある。

[安定性の図の読み方](#stability) ｜ [ドットプロット一覧](#dots) ｜ [PCAとscVIの照合](#match) ｜ [SMA候補と文献](#candidates) ｜ [左右の分離](#sides) ｜ [全25クラスタの上位遺伝子](#allgenes) ｜ [解析条件](#methods)

<a id="stability"></a>

## 1　第7号のscvi_tuning.pngは何を示すか

この図は近傍数3通り × Leiden分解能3通り × 5 seedで分類したscVIの結果を要約している。 今回見る場所は最下段の「Exclude 18 + 41」、左から5列目の「15/1」である。図は第7号の主比較4入力を示す。HVGの最低検出数を41細胞にした追加検証と、学習済み座標を固定してLeidenだけを変えた試行はこの図の集計から外した。

![第7号のscVI安定性の図。最下段が初回18・41除外、各列は近傍数と分解能](../../v2/repro/tables/seven/figures/scvi_tuning.png)

| 図 | 何を比べたか | 最下段の15/1の読み方 |
|---|---|---|
| 左 | 5回の再学習・再分類を全10組で比較した調整ランド指数（ARI）の中央値 | **0.64**。全4,087細胞の分け方がseed間でどれだけ一致したか。9設定で最も高い。1が完全一致で、64%の細胞が同じという意味にはならない。 |
| 右 | 第6号のscVI 2（238細胞）と、各回で最も重なるクラスタとのJaccard指数（J）。5回の最小値 | **0.69**。5回全てでJが0.686以上だった。この238細胞と最も重なるのは今回の基準設定ではscVI 3である。 |

各seedでscVIを再学習し、Leidenにも同じseedを指定した。各入力の5つの学習結果それぞれに9設定を適用し、1入力あたり45通りの分類を得た。右図の最下段で最小Jが最大なのは20/1の0.737だった。一方、10/1.3では0.546まで下がった。15/1を使った理由は全体の分類の一致度である。UMAPの形やSMA比率は図の評価に使っていない。[図の数値](../../v2/repro/tables/seven/scvi_grid.csv)

### 今回の各クラスタを基準にした確認

第7号の図だけではscVI 1やPCA 5が単独で残るか判断できない。そこで、今回の各基準クラスタを残り44条件の全クラスタと照合した。Jは共通細胞数を和集合の細胞数で割った値で、各試行で最大のJを使った。以下では基準分類を固定して発現を調べ、再現回数は境界が変わりやすい集団を見分けるために示す。

scVI

| 番号 | J ≥ 0.60の回数 | J中央値 | 最小J |
|---|---:|---:|---:|
| 3 | 43/44 | 0.791 | 0.598 |
| 1 | 38/44 | 0.860 | 0.481 |
| 12 | 42/44 | 0.800 | 0.171 |
| 7 | 0/44 | 0.348 | 0.220 |

PCA

| 番号 | J ≥ 0.60の回数 | J中央値 | 最小J |
|---|---:|---:|---:|
| 11 | 44/44 | 0.939 | 0.885 |
| 8 | 27/44 | 0.754 | 0.256 |
| 5 | 8/44 | 0.434 | 0.247 |

[全クラスタの安定性](../../v2/repro/tables/eight/stability.csv) ｜ [第7号の基準設定のSMA・対照別細胞数とUMAP](07_cluster_exclusion.md)

<a id="dots"></a>

## 2　ミクログリアのマーカーと他の細胞種を確認する

**主要候補は全て、9割以上の細胞でミクログリアと骨髄系の両方の遺伝子を複数検出した。** 4,087細胞全体では3,500細胞（85.6%）だった。各細胞の生カウント1以上を検出とし、次の各組で2遺伝子以上を検出した細胞を数えた。この確認のために細胞を除外したり、クラスタを作り直したりしていない。

- ミクログリア関連6遺伝子はP2ry12、Tmem119、Fcrls、Siglech、Gpr34、Olfml3。[Sousaらのマウス単一細胞研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6216255/)でも恒常性に関連する遺伝子として評価されている。
- 骨髄系の確認用6遺伝子はCsf1r、Aif1、Hexb、C1qa、C1qb、C1qc。いずれも初回選別にも使った遺伝子なので、結果には選別の影響がある。閾値は今回の記述用に置いた。

| ドットプロット | PCA | scVI |
|---|---|---|
| 初回選別の4セット。重複を除き31遺伝子 | [選別マーカー](../../v2/repro/tables/eight/figures/pca_selection.png) | [選別マーカー](../../v2/repro/tables/eight/figures/scvi_selection.png) |
| 先生との議論・ノート06に基づく恒常性、DAM、補体、Dusp1、Lgals1の16遺伝子 | [注目遺伝子](../../v2/repro/tables/eight/figures/pca_state.png) | [注目遺伝子](../../v2/repro/tables/eight/figures/scvi_state.png) |
| ニューロン、アストロサイト、オリゴデンドロサイト、OPC、血管・髄膜・末梢神経・上衣系 | [神経・支持組織](../../v2/repro/tables/eight/figures/pca_neural.png) | [神経・支持組織](../../v2/repro/tables/eight/figures/scvi_neural.png) |
| 単球、境界関連マクロファージ（BAM）、T・NK、B、好中球、赤血球系、血小板 | [免疫・血液系](../../v2/repro/tables/eight/figures/pca_blood.png) | [免疫・血液系](../../v2/repro/tables/eight/figures/scvi_blood.png) |
| 原著のMG-0・2・4・5の代表遺伝子 | [原著との比較](../../v2/repro/tables/eight/figures/pca_paper.png) | [原著との比較](../../v2/repro/tables/eight/figures/scvi_paper.png) |
| 各クラスタ対残り全細胞の上位15遺伝子 | [12枚への目次](#pca15) | [13枚への目次](#scvi15) |

行は今回のクラスタ番号、括弧内は細胞数。点の面積は検出率で、色は各遺伝子のクラスタ平均発現量を、その手法での最大値で割った値。色の濃さは同じ図の同じ遺伝子の列で比べる。背景色は注目した行を示す。[遺伝子一覧](../../v2/repro/tables/eight/panels.json) ｜ [平均発現量・検出率](../../v2/repro/tables/eight/expression.csv.gz)

![scVIでの初回選別マーカーの発現](../../v2/repro/tables/eight/figures/scvi_selection.png)

### 2.1　先生との議論で注目した遺伝子の検出率

scVI（%）

| 番号 | 両マーカー条件 | Apoe | Tyrobp | Trem2 | Dusp1 | Lgals1 | C1qa |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 220/225（97.8%） | 100 | 99.6 | 97.8 | 82.2 | 35.1 | 100 |
| 1 | 489/541（90.4%） | 100 | 99.1 | 76.9 | 52.7 | 11.5 | 99.8 |

PCA（%）

| 番号 | 両マーカー条件 | Apoe | Tyrobp | Trem2 | Dusp1 | Lgals1 | C1qa |
|---|---:|---:|---:|---:|---:|---:|---:|
| 11 | 184/189（97.4%） | 100 | 99.5 | 96.8 | 81.0 | 31.2 | 100 |
| 8 | 269/298（90.3%） | 100 | 99.0 | 80.5 | 48.3 | 20.1 | 99.0 |
| 5 | 290/298（97.3%） | 100 | 99.7 | 95.6 | 87.9 | 38.9 | 100 |

Apoe、Tyrobp、C1qaは5候補のいずれも約99〜100%で検出した。scVI 1では3よりTrem2、Dusp1、Lgals1の検出率が低い。総UMI数の中央値が1,372対7,511と異なり、低発現遺伝子の検出機会にも差がある。[6月に議論した](06_cluster_first.md)Dusp1・Lgals1がともに高くTrem2が低いという組み合わせは、この2集団の比較では見られなかった。

![scVIの恒常性・DAM・補体とDusp1・Lgals1](../../v2/repro/tables/eight/figures/scvi_state.png)

### 2.2　他の細胞種の転写産物が同じ細胞IDで見つかる集団

**再点検の優先対象は初回31である。** 初回31の404細胞中376細胞が、今回のscVI 4・5・12に入った。下表は両マーカー条件を満たし、さらに同じ細胞IDで他系統の遺伝子も2種類以上検出した数を示す。分母は各クラスタ全体である。

| scVI | 初回31由来 | 他系統の遺伝子 | 同時検出 | Scrubletスコア中央値 |
|---|---:|---|---:|---:|
| 4 | 174/228 | OPCのPdgfra・Cspg4・Vcan | 94/228 | 0.170 |
| 5 | 164/189 | アストロサイトのAqp4・Slc1a3・Gfap | 121/189 | 0.206 |
| 12 | 38/45 | 上衣系のFoxj1・Pifo・Dnah5 | 16/45 | 0.206 |

全4,087細胞でのScrubletスコア中央値は0.025だった。scVI 12はSMA由来が33/45細胞で、上位にRsph1やPifoなどが入った。細胞数とともに、上衣系の発現を考慮して優先順位を下げる。scVI 1で同時検出されたOPC、アストロサイト、上衣系は順に0、3、0細胞、scVI 3では1、22、0細胞だった。

![scVIで検出した他の神経・血管系マーカー](../../v2/repro/tables/eight/figures/scvi_neural.png)

[マウス脊髄のOPC研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC8212781/)・[アストロサイトの研究](https://pmc.ncbi.nlm.nih.gov/articles/pmid/38907165/)・[上衣細胞の単一細胞研究](https://www.frontiersin.org/journals/cellular-neuroscience/articles/10.3389/fncel.2021.703951/full)を細胞種の解釈に使った。ダブレットの残存、周囲のRNAの混入、貪食で取り込んだRNAが候補に挙がる。[発達期のミクログリアによる貪食の報告](https://pmc.ncbi.nlm.nih.gov/articles/PMC6336504/)もあるが、このデータでは同時検出の原因を区別できない。初回31の一括除外は保留した。

[細胞ごとの検出遺伝子数](../../v2/repro/tables/eight/cells.csv.gz) ｜ [クラスタ別の集計](../../v2/repro/tables/eight/identity.csv) ｜ [両マーカーと他系統の同時検出](../../v2/repro/tables/eight/diagnostics.csv)

<a id="match"></a>

## 3　どのクラスタが同じ細胞と遺伝子を共有するか

PCA 10→scVI 10、PCA 0→scVI 0、PCA 7→scVI 6の3組では、細胞IDと上位遺伝子の両方が一致した。 以下の表だけは同じ行で2通りの分類を比較する。クラスタ番号は各手法で別々に振られている。

![左は共通細胞数、色はJ。右は上位15遺伝子の共通数。赤枠は比較を指定された3組](../../v2/repro/tables/eight/figures/pairs.png)

各PCAクラスタで共通細胞数が最多のscVIクラスタを1つずつ示す。「PCA側」「scVI側」は共通細胞がそれぞれのクラスタに占める割合である。1対1に強制すると分割・合流が見えなくなるため、同じscVI番号の重複を許した。

| PCA | scVI | 共通細胞数 | PCA側 | scVI側 | J | 共通遺伝子数／15 | 共通遺伝子の例 |
|---:|---:|---:|---:|---:|---:|---:|---|
| 10 | 10 | 532 | 87.4% | 91.6% | 0.809 | 13 | Tmsb4x, mt-Cytb, mt-Atp6 |
| 0 | 0 | 408 | 87.6% | 86.8% | 0.773 | 14 | Fabp7, Dbi, mt-Cytb |
| 7 | 6 | 136 | 94.4% | 83.4% | 0.795 | 13 | Birc5, Pclaf, Ube2c |
| 11 | 3 | 176 | 93.1% | 78.2% | 0.739 | 14 | Mki67, Kif23, Hist1h1b |
| 8 | 1 | 239 | 80.2% | 44.2% | 0.398 | 6 | Xist, Sparc, C1qa |
| 5 | 7 | 128 | 43.0% | 25.1% | 0.188 | 6 | Cd14, Cd83, Ccl4 |
| 6 | 7 | 221 | 50.8% | 43.3% | 0.305 | 7 | Klf6, Ccl4, Jund |
| 9 | 9 | 120 | 34.7% | 44.0% | 0.240 | 4 | Ccl4, Ccl3, Gem |
| 4 | 8 | 170 | 59.4% | 52.0% | 0.384 | 8 | Spp1, Ctsb, Ctsz |
| 3 | 2 | 324 | 64.3% | 64.7% | 0.476 | 9 | Icam1, Junb, Egr1 |
| 1 | 4 | 200 | 83.7% | 87.7% | 0.749 | 12 | Lhfpl3, Opcml, Anks1b |
| 2 | 5 | 169 | 61.9% | 89.4% | 0.577 | 11 | Gja1, Adora2b, Sox9 |

scVI 11の34細胞中20細胞はPCA 8に入った。両者の上位15遺伝子は8個が共通した。一方、scVI 12の45細胞中37細胞はPCA 2に入ったが、共通の上位遺伝子は0個だった。PCA 2の上位遺伝子だけを調べると、scVI 12に集まった上衣系の発現を見落とす。

全4,087細胞のPCAとscVIの分類間ARIは0.491だった。両手法は同じ細胞・同じHVGを使った。共通遺伝子の多さには同じ細胞を比べていることも影響する。[156組と3クラスタ合計の比較表](../../v2/repro/tables/eight/pairs.csv)には全組の共通率、共通するSMA細胞数、上位15の共通遺伝子名と上位100の共通数を記録した。

<a id="candidates"></a>

## 4　SMAで注目する候補と遺伝子の意味

### 4.1　PCA 11・scVI 3は分裂中のミクログリア候補

scVI 3ではMki67を146/225細胞（64.9%）、残りの細胞では3.6%に検出した。 FcrlsとMki67を同じ細胞で検出したのは139/225細胞だった。PCA 11との共通176細胞にはSMA 135細胞、対照41細胞が含まれた。Mki67、Top2a、Kif23、Aurkb、Birc5、Cdca8などが両手法で上位に入った。

![scVI 3対残り全細胞の上位15遺伝子。scVI 6でも複数の細胞周期関連遺伝子が発現している](../../v2/repro/tables/eight/figures/scvi_de_03.png)

[原著の図4C](https://pmc.ncbi.nlm.nih.gov/articles/PMC9488758/)ではBirc5・Cdca8・Stmn1を分裂型MG-2の特徴として挙げた。このうち2種類以上をscVI 3で170/225、scVI 6で128/163、PCA 11で156/189、PCA 7で110/144細胞に検出した。原著がSMA群と対照群の発現差に注目したMG-5の代表遺伝子S100a11とS100a6は、今回のscVI 1で0/541、scVI 3で1/225細胞に同時検出した。原著と今回の細胞IDの一致は未確認である。[Hammondら](https://pmc.ncbi.nlm.nih.gov/articles/PMC6655561/)も生後5日のマウス脳で増殖中のミクログリアを報告した。したがって、分裂型の存在自体は正常な発達過程でも説明できる。

**どの分母で比べるかによって、SMA群と対照群の差は変わる。** クラスタを使わず、ミクログリア・骨髄系の両条件を満たした細胞のうちMki67、Top2a、Cdk1、Birc5の2種類以上を検出した割合も調べた。以下の「分裂関連」はこの4遺伝子で評価した。

| 比較対象 | SMA群 | 対照群 | 群内割合比 |
|---|---:|---:|---:|
| 全候補でのscVI 3 | 167/2,467（6.77%） | 58/1,620（3.58%） | 1.89 |
| scVI 10・0・6を分母から除いた場合のscVI 3 | 167/1,899（8.79%） | 58/974（5.95%） | 1.48 |
| 両マーカー条件を満たす細胞中の分裂関連細胞 | 236/2,142（11.02%） | 119/1,358（8.76%） | 1.26 |
| 上のうちscVI 3に入った分裂関連細胞／両条件を満たす全細胞 | 122/2,142（5.70%） | 41/1,358（3.02%） | 1.89 |
| 同じ分母でscVI 6に入った分裂関連細胞 | 44/2,142（2.05%） | 26/1,358（1.91%） | 1.07 |

scVI 3で分裂関連の条件を満たす割合はSMA 127/167（76.0%）、対照41/58（70.7%）だった。両群に共通する分裂関連の状態があり、SMA群ではその一部がscVI 3に多く入った。細胞周期の段階、検出できるRNA量、分裂以外の応答のどれがscVI 3と6の差を生むかは残る課題である。[群別検出数](../../v2/repro/tables/eight/diagnostics.csv) ｜ [分母別の比較](../../v2/repro/tables/eight/denominators.csv) ｜ [PCA 11の図](../../v2/repro/tables/eight/figures/pca_de_11.png)

### 4.2　scVI 1のSMA比率と、PCA 8の上位遺伝子を分けて考える

**scVI 1の群内割合はSMA 21.48%（530/2,467）、対照0.68%（11/1,620）で31.64倍だった。** ミクログリア関連6遺伝子中4個以上、骨髄系6遺伝子中2個以上に条件を厳しくした細胞だけで集計しても、167/1,364対6/987で20.14倍だった。クラスタを固定して総UMI数の分布を7区分でそろえると25.46倍だった。分母を変えても偏りは残ったが、対照数が少ないため倍率には不確実性がある。

PCA 8の中で、scVI 1と11に分かれた細胞は異なる遺伝子を発現した。 下表の遺伝子列は検出した細胞数である。

| PCA 8の内訳 | 細胞数 | SMA／対照 | UMI中央値 | Alas2 | Isg20 | Rsad2 | Xist |
|---|---:|---:|---:|---:|---:|---:|---:|
| 全体 | 298 | 265／33 | 1,435 | 38 | 24 | 13 | 132 |
| scVI 1にも入る | 239 | 236／3 | 1,354 | 15 | 6 | 3 | 109 |
| scVI 11にも入る | 20 | 9／11 | 15,383 | 17 | 14 | 10 | 7 |
| scVI 11を除く全て | 278 | 256／22 | 1,407 | 21 | 10 | 3 | 125 |

scVI 11の34細胞を比較の両側から除いて順位を計算し直すと、PCA 8のAlas2は1位から12位に下がり、Isg20・Rsad2・Gypa・Slc4a1は上位15から外れた。scVI 1と共通する239細胞の特徴を読むには、この20細胞を分けた方がよい。

| 遺伝子 | 文献から分かること | 今回の解釈 |
|---|---|---|
| Alas2、Gypa、Slc4a1 | [赤血球系遺伝子の研究](https://doi.org/10.1093/nar/gky193)で赤血球系の指標に使われた。 | 3遺伝子中2個以上をPCA 8とscVI 11の共通20細胞中8細胞で検出し、PCA 8とscVI 1の共通239細胞では0細胞だった。赤血球由来RNAの混在を先に確認する。 |
| Rsad2、Isg20 | [マウスミクログリアの研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5566872/)ではRsad2がインターフェロン応答関連遺伝子として増加した。 | 両遺伝子の検出はscVI 11との共通部分に集中した。SMA由来が多い部分全体にインターフェロン応答が広がったとする根拠は弱い。 |
| Sparc、C1qa | [発達期のSPARC研究](https://pubmed.ncbi.nlm.nih.gov/18366138/)では複数のグリア・血管系で発現した。[SMAモデルの研究](https://pubmed.ncbi.nlm.nih.gov/31801075/)ではC1qを介した感覚運動回路のシナプス除去を示した。 | scVI 1のC1qa検出率は99.8%、残りでも97.4%。発現量の差と、補体の沈着やシナプス除去の機能は分けて評価する。 |
| Xist | [マウスの単一細胞解析](https://pmc.ncbi.nlm.nih.gov/articles/PMC12751069/)ではXistとY染色体遺伝子を性別推定に併用した。 | SMA群内でXistはscVI 1で222/530（41.9%）、残りで106/1,937（5.5%）。性別・個体構成の偏りを確認する必要がある。 |

全候補でXistとY染色体遺伝子の両方を検出した細胞が82個あった。個体別情報と照合できないため細胞の性別は割り当てていない。[第7号のHVG選択](../../v2/repro/first6.py)ではXistと指定したY染色体遺伝子を除いたが、今回の順位付けではこれらも集計した。

[PCA 8の図](../../v2/repro/tables/eight/figures/pca_de_08.png) ｜ [scVI 1の図](../../v2/repro/tables/eight/figures/scvi_de_01.png) ｜ [scVI 11の図](../../v2/repro/tables/eight/figures/scvi_de_11.png) ｜ [条件を変えた遺伝子順位](../../v2/repro/tables/eight/sensitivity.csv) ｜ [UMI区分別細胞数](../../v2/repro/tables/eight/umi_strata.csv) ｜ [標準化後の割合](../../v2/repro/tables/eight/umi_standardized.csv)

### 4.3　PCA 5は炎症関連遺伝子を発現し、scVIでは複数に分かれた

**PCA 5ではCxcl2を285/298細胞、Il1bを264/298細胞で検出した。** 2遺伝子の同時検出はSMA 174/211（82.5%）、対照77/87（88.5%）だった。SMA群だけ、対照群だけでPCA 5と残りを比較しても、いずれも1位Cxcl2、2位Il1bだった。PCA 5の群内割合はSMA群で1.59倍だが、この2遺伝子の発現は両群に共通した。

scVI 7と128細胞・上位6遺伝子、scVI 8と100細胞・上位2遺伝子を共有した。上位100まで広げると、それぞれ63個、30個を共有した。PCA 5とscVI 7、PCA 5とscVI 8のJはそれぞれ0.188と0.190でほぼ同じだった。PCA 5の境界に依存せず、Cxcl2、Il1b、Cd14、Cd83、Ccl4、Nlrp3の発現を追う方針とする。

[別のマウス疾患モデル](https://www.nature.com/articles/s41590-022-01215-0)ではCxcl2、Il1b、Cd14、Nlrp3が炎症応答に関連した。一方、[Marshら](https://pmc.ncbi.nlm.nih.gov/articles/PMC11645269/)はマウス脳の酵素解離に伴うミクログリアの応答にCcl3、Ccl4、Dusp1、Nfkbizなどが含まれることを示した。SMAでの生体内炎症と試料調製時の応答を区別するには、解離前の組織や独立試料での確認が必要となる。

scVI 8ではSpp1、Ctsb、Cybb、Ctsd、Ctszが上位だった。[発達期の白質ミクログリア](https://pmc.ncbi.nlm.nih.gov/articles/PMC6336504/)ではSpp1とGpnmbの共発現が報告された。今回のscVI 8ではSpp1は287/327細胞、Gpnmbは2/327細胞だった。同じ発達期の集団と判断するには情報が足りない。

[PCA 5の図](../../v2/repro/tables/eight/figures/pca_de_05.png) ｜ [scVI 7の図](../../v2/repro/tables/eight/figures/scvi_de_07.png) ｜ [scVI 8の図](../../v2/repro/tables/eight/figures/scvi_de_08.png)

<a id="sides"></a>

## 5　UMAPの左右の分離は何を反映したか

PCAで左、scVIで右に見える3クラスタのほとんどが初回0に由来した。 UMAPの向きは計算ごとに変わるため、図の左右は細胞IDで照合した。PCA 10・0・7の1,219細胞とscVI 10・0・6の1,214細胞のうち、1,197細胞が共通した。PCA側の98.2%、scVI側の98.6%で、Jは0.968だった。

![左列は3クラスタを橙で表示。中央はUMI数、右列はミトコンドリア由来UMIの割合。上がPCA、下がscVI](../../v2/repro/tables/eight/figures/split.png)

| scVIでの区分 | 細胞数 | 初回0由来 | 総UMI中央値 | 検出遺伝子数中央値 | ミトコンドリア由来UMI割合の中央値 | 両マーカー条件を満たす細胞 |
|---|---:|---:|---:|---:|---:|---:|
| 10・0・6 | 1,214 | 1,181 | 1,705 | 775 | 11.59% | 745（61.4%） |
| 残りの10クラスタ | 2,873 | 21 | 5,983 | 2,104 | 6.56% | 2,755（95.9%） |

SMA群内でも総UMI中央値は1,910.5対5,037、対照群内でも1,583対7,193だった。両群で同じ方向の差がある。3クラスタ側の群内割合はSMA 568/2,467（23.0%）、対照646/1,620（39.9%）で、対照に多い。反対側のクラスタを比べるときにこの構成差が倍率に影響する。

遺伝子の違い　手法別に3クラスタをまとめて残りと比較すると、上位15遺伝子は全て同じで、上位100でも99個が一致した。上位15にはミトコンドリア遺伝子7個、リボソーム関連5個、Dbi、Fabp7、Ppiaが入った。scVIの分類を固定し各細胞を1,000 UMIに間引いて順位を再計算しても、上位15のうち11、12、13個が3回の試行でそれぞれ残った。

解釈　総UMI数と転写産物の構成の両方が違う。QCの下限1,000 UMIやミトコンドリア由来UMI割合の上限15%に近い細胞がどの程度残るかに注意が必要となる。ミトコンドリア・リボソーム遺伝子は第7号でHVG候補から除いたので、それらの発現差は分離後の特徴である。細胞の損傷、RNAの回収量、発達・代謝状態の違いがどれだけ寄与したかは未確定である。分裂型に近いscVI 6が含まれるため、3クラスタを一括で外すと一部の分裂関連細胞も除かれる。

[3クラスタ対残りの上位15遺伝子・PCA](../../v2/repro/tables/eight/figures/pca_de_side.png) ｜ [同・scVI](../../v2/repro/tables/eight/figures/scvi_de_side.png) ｜ [検体別の数値](../../v2/repro/tables/eight/diagnostics.csv) ｜ [間引き後の遺伝子順位](../../v2/repro/tables/eight/sensitivity.csv)

<a id="allgenes"></a>

## 6　全25クラスタの上位遺伝子とドットプロット

各行の番号から、そのクラスタと残り全細胞を比較した上位15遺伝子の図を開ける。対象の行を薄い橙色で示した。表には上位5遺伝子を示した。[全15位までの数値](../../v2/repro/tables/eight/top15.csv) ｜ [100位までの数値](../../v2/repro/tables/eight/top100.csv)

<a id="scvi15"></a>

### scVIの13クラスタ

| 番号と上位15個の図 | 1位 | 2位 | 3位 | 4位 | 5位 |
|---|---|---|---|---|---|
| [scVI 3](../../v2/repro/tables/eight/figures/scvi_de_03.png) | Mki67 | Top2a | Cenpe | Kif23 | Hist1h1b |
| [scVI 1](../../v2/repro/tables/eight/figures/scvi_de_01.png) | Sparc | Ubc | Junb | Ftl1 | Nfkbia |
| [scVI 6](../../v2/repro/tables/eight/figures/scvi_de_06.png) | Birc5 | Pclaf | Cdca8 | H2afz | Ube2c |
| [scVI 7](../../v2/repro/tables/eight/figures/scvi_de_07.png) | Cd14 | Klf6 | Mcl1 | Jund | Cd83 |
| [scVI 8](../../v2/repro/tables/eight/figures/scvi_de_08.png) | Spp1 | Ctsb | Cybb | Ctsd | Ctsz |
| [scVI 12](../../v2/repro/tables/eight/figures/scvi_de_12.png) | Riiad1 | Capsl | Dynlrb2 | Dmkn | Fam216b |
| [scVI 11](../../v2/repro/tables/eight/figures/scvi_de_11.png) | Slc4a1 | Gypa | Gata1 | Isg20 | Nxpe2 |
| [scVI 4](../../v2/repro/tables/eight/figures/scvi_de_04.png) | Mmp16 | Lhfpl3 | Opcml | Anks1b | Pdgfra |
| [scVI 5](../../v2/repro/tables/eight/figures/scvi_de_05.png) | Adora2b | Gja1 | Sox9 | Lrig1 | Aqp4 |
| [scVI 10](../../v2/repro/tables/eight/figures/scvi_de_10.png) | Tmsb4x | mt-Cytb | mt-Atp6 | mt-Co3 | mt-Nd4 |
| [scVI 0](../../v2/repro/tables/eight/figures/scvi_de_00.png) | Fabp7 | Dbi | mt-Cytb | mt-Atp6 | Fabp5 |
| [scVI 2](../../v2/repro/tables/eight/figures/scvi_de_02.png) | Egr1 | Ier5 | Icam1 | Wsb1 | Ppp1r10 |
| [scVI 9](../../v2/repro/tables/eight/figures/scvi_de_09.png) | Ccl4 | Ccl3 | Gem | Rsrp1 | Smad7 |

<a id="pca15"></a>

### PCAの12クラスタ

| 番号と上位15個の図 | 1位 | 2位 | 3位 | 4位 | 5位 |
|---|---|---|---|---|---|
| [PCA 11](../../v2/repro/tables/eight/figures/pca_de_11.png) | Mki67 | Kif23 | Hist1h1b | Top2a | Cenpe |
| [PCA 8](../../v2/repro/tables/eight/figures/pca_de_08.png) | Alas2 | Isg20 | Xist | Rsad2 | Hbq1a |
| [PCA 5](../../v2/repro/tables/eight/figures/pca_de_05.png) | Cxcl2 | Il1b | Cd14 | Cd83 | Ccl4 |
| [PCA 7](../../v2/repro/tables/eight/figures/pca_de_07.png) | Birc5 | Pclaf | Ube2c | Cdca8 | Nusap1 |
| [PCA 10](../../v2/repro/tables/eight/figures/pca_de_10.png) | Tmsb4x | mt-Cytb | mt-Atp6 | mt-Co3 | mt-Co2 |
| [PCA 0](../../v2/repro/tables/eight/figures/pca_de_00.png) | Fabp7 | Dbi | mt-Cytb | Fabp5 | mt-Atp6 |
| [PCA 1](../../v2/repro/tables/eight/figures/pca_de_01.png) | Lhfpl3 | Opcml | Anks1b | Mmp16 | Pdgfra |
| [PCA 2](../../v2/repro/tables/eight/figures/pca_de_02.png) | Gja1 | Mlc1 | Adora2b | Rgma | Sox9 |
| [PCA 3](../../v2/repro/tables/eight/figures/pca_de_03.png) | Icam1 | Junb | Egr1 | Jun | Jund |
| [PCA 4](../../v2/repro/tables/eight/figures/pca_de_04.png) | Spp1 | Ctsb | Ctsz | Cd9 | Ctsd |
| [PCA 6](../../v2/repro/tables/eight/figures/pca_de_06.png) | Klf2 | Klf6 | Ccl4 | Jund | Rhob |
| [PCA 9](../../v2/repro/tables/eight/figures/pca_de_09.png) | Ccl4 | Tnf | Ccl3 | Gadd45b | Dusp2 |

<a id="methods"></a>

## 7　解析条件・再実行と限界

1. 入力　[原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC9488758/)の生後4日マウス脊髄[GSE208629](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208629)で、SMAと同腹ヘテロ対照の検体名付き細胞IDを照合した。[第7号の基準分類](07_cluster_exclusion.md)は初回18・41を除外し、5細胞以上に検出した遺伝子からHVGを選び直した。近傍数15、分解能1.0、seed 0のラベルを使用した。UMAP上の位置は細胞の分類に使っていない。
2. 遺伝子順位　全32,285遺伝子の生カウントから1万UMI換算後のlog1pを計算した。全4,087細胞で5細胞以上に検出した15,393遺伝子を対象に各クラスタ対残り全細胞を比較した。HVG選択時に除いた遺伝子も含めた。ここでの順位は、クラスタ間の発現差で決まる。細胞間のばらつきで選ぶHVGの順位とは異なる。平均発現が高く、同順位を補正したWilcoxon順位和の標準化統計量が正の遺伝子を、統計量の降順に並べた。順位表のAUCは同値に0.5を与えた発現の優越確率、log2FCは1万UMI換算後の非対数平均に双方0.01を加えた比の底2対数である。上位15は探索用のマーカー候補で、群間の疾患差の検定結果とは区別する。
3. 追加の比較　3クラスタをまとめた比較は表中の `side` である。SMA内、対照内、scVI 11を除いた場合、深度を1,000 UMIにそろえた場合（seed 0〜2）でも、分類を固定し直前の手順で順位を再計算した。UMI数による直接標準化では1,000、1,500、2,000、3,000、5,000、8,000、12,000を各区分の下限とし、各群の区分内割合を全4,087細胞の区分構成で重み付けした。いずれも分類自体の深度依存性は残る。
4. 検算　25クラスタと2つの合算比較で先頭遺伝子のAUCをSciPyのMann–Whitney Uで照合した。全細胞ID、群別細胞数、375件のクラスタ別順位と合算30件、156組と合算1組の重なりを検算した。別ディレクトリで生カウントから再実行し、出力した表と画像の一致を確認した。

[生カウントと遺伝子順位](../../v2/repro/markers8.py) ｜ [同時検出・分母・感度分析](../../v2/repro/check8.py) ｜ [作図](../../v2/repro/plot8.py) ｜ [検算](../../v2/repro/verify8.py) ｜ [実行スクリプト](../../v2/repro/run8.sh)

第7号と同じPython環境でリポジトリ直下から実行する。表から図を再作成する場合は次のコマンドを使う。

```bash
bash v2/repro/run8.sh plots
```

[入力ハッシュ一覧](../../v2/repro/inputs.sha256)にあるGSE208629の6ファイルを配置した環境では、生カウントから再集計できる。

```bash
bash v2/repro/run8.sh counts
```

### 次の検証

1. PCA 11・scVI 3とPCA 7・scVI 6をともに残し、細胞周期の段階をそろえて、分裂関連遺伝子以外にSMAで繰り返し高まる遺伝子があるか調べる。
2. scVI 1は総UMI数と性染色体関連の発現をそろえられる範囲で比較する。初回31とscVI 11の混合した発現は別に点検し、除外前後でHVG選択から再分類する。
3. 各群1プールのため、疾患、個体の構成、試料処理の影響を分離できない。SMAでの増加の再現には、独立した個体ごとの発現データまたは組織での同時検出が必要となる。UMAP上の距離だけでは分化の方向や新規細胞型は判定できない。
