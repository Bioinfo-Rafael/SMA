# 第4号　第1段階の84クラスタから19クラスタを選択

**257,219細胞・核から71,080を選び、全てを第2段階に送った。** GSE208629の候補は4,287細胞で、SMA 2,477、同腹対照1,810だった。構成比の分母はこの候補数とする。GSE295514は候補の44,069/71,080（62.0%）を占めるため、同研究を外したカウント9件の解析も独立に評価した。

[84クラスタの採否、スコア、QC、検体数](../../v3/outputs/tables/selection.csv) ｜ [研究別の通過率](../../v3/outputs/tables/first_yield.csv) ｜ [検体別の細胞数](../../v3/outputs/tables/first_sample_id.csv)

## 選択基準と再現性

各研究の全遺伝子の対数発現を使い、[指定4セット](../../v3/markers.csv)をScanpyのscore_genesで評価した。各セットのスコアをGSE内で平均0、標準偏差1に変換した。クラスタ平均が2セット以上で1以上、または1セット以上で2以上ならクラスタ全体を採用した。全84行のうち条件を満たしたのは1、2、3、14〜25、42、47、48、75。残り65クラスタは両基準を下回った。疾患群と過去のクラスタは選択後に集計した。[選択コード](../../v3/select_cells.py)

基準は近傍15、分解能3、seed 0。同じグラフでseedを1〜4、またはseed 0のまま分解能を2・4に変えた6条件で、候補数は67,285〜72,725、候補集合のJaccard指数は0.945〜0.998だった。スコアを全研究でまとめて標準化すると候補数は63,866になった。[設定別](../../v3/outputs/tables/check_first_harmony_repeat.csv) ｜ [全体標準化](../../v3/outputs/tables/selection_global.csv)

## 他の細胞種が含まれる可能性

| 第1段階 | 観測値 | 検証方法 |
|---|---|---|
| 75 | 246細胞・核でPlp1 99.2%、Mbp 94.7%、P2ry12 41.9%、Aif1 7.7%。SMA研究由来は0 | ミエリン関連の転写物が多い。貪食、混入RNA、ダブレット、別系統の細胞が考えられる。75を外して結果への影響を確認 |
| 22 | 31細胞全てがGSE167331。Ccr2 87.1%、Ly6c2 80.6%、P2ry12 0% | TPM単独のクラスタ。22を外す条件と22・75を両方外す条件を追加 |
| 1、2、15、16 | 末梢マクロファージまたはマクロファージのスコアで採用。Microglia、Identityはいずれも平均1未満 | 両セットの少なくとも一方が平均1以上の候補だけに絞った61,938細胞・核と比較 |

[遺伝子別検出率](../../v3/outputs/tables/first_marker_fraction.csv) ｜ [平均発現](../../v3/outputs/tables/first_marker_mean.csv) ｜ [研究別細胞数](../../v3/outputs/tables/first_gse.csv) ｜ [他系統の発現](../../v3/outputs/tables/first_lineages.csv)

75を外したカウント9件では、第2段階の上位30 HVGのうち24個が一致した。第2段階のHarmony 0に最も重なるクラスタは212/242細胞を含み、Jaccard指数0.851、SMA群内割合比1.93だった。GSE173524では候補23核のうち21核が75に属する。この研究からミクログリアの状態の有無を判断するには対象核が少ない。[追加検証](../../v3/outputs/tables/sensitivity_mix.csv) ｜ [標準条件のHVG](../../v3/outputs/tables/hvg_count9.csv) ｜ [75を除いたHVG](../../v3/outputs/tables/hvg_count9_omit_75.csv)

## 図の見方

[全細胞UMAP](../../v3/outputs/figures/first_map.png)の軸と色は[第3号](03_integration.md)に示した。[スコアのヒートマップ](../../v3/outputs/figures/first_scores.png)は横が4セット、縦がクラスタ、色が平均標準化スコアである。

[全84クラスタのdotplot](../../v3/outputs/figures/first_dot_first.png) ｜ [他系統のdotplot](../../v3/outputs/figures/first_dot_lineages.png) ｜ [候補だけのdotplot](../../v3/outputs/figures/selected_dot.png)

横軸がクラスタ、縦軸が遺伝子。円の面積は検出率、色は1万当たりのlog1p値の平均、×は測定対象外を示す。比較対象は全84クラスタまたは採用した19クラスタである。

[全84クラスタのtracksplot](../../v3/outputs/figures/first_tracks_first.png) ｜ [候補だけのtracksplot](../../v3/outputs/figures/selected_tracks.png)

横軸は各クラスタ内の保存順を等幅に分けた区間、縦軸は遺伝子。各区間の発現最大値を遺伝子ごとの最大値で割って高さにした。ラベルの数値は変換前の最大対数発現、色は行の区別に使った。クラスタの幅は細胞数を表さない。
