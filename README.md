# SMA / ALS scRNA-seq project

マウスの脊髄・脳などのscRNA-seq / snRNA-seqデータを使い、SMAで増加するミクログリアの状態を調べる。

## 研究定期レポート

### 2026年12月16日　11研究の統合とSMAのミクログリア候補（v3 第1〜8号）

11研究の257,219細胞・核を調べた。SMAで高頻度かつ安定性の基準を満たした5クラスタは全て分裂関連だった。分裂関連細胞を除いた候補のC5ar1・Cxcl2・Il1b同時検出はSMA 13.00%、同腹対照10.31%。各群1プールで、検出閾値とXistの層別によって差が変わる。

[今回の目次](REPORT_2026-12-16.md) ｜ [第8号の結論](reports/20261216/08_sma_candidates.md) ｜ [図とCSV](v3/outputs/README.md) ｜ [再実行手順と照合表](v3/README.md)

### 2026年12月16日　SMA群に多い炎症関連の発現とDAMの違い（第9号）

分裂関連細胞を除いたミクログリア候補で、C5ar1・Cxcl2・Il1bの同時検出はSMA群12.54%、対照群9.60%だった。PCA 5とscVI 7の共通部分では恒常性マーカーが保たれていた。細胞のまとまりは設定に依存し、解離前の組織での確認が必要である。

[第9号の結果と文献](reports/20261215/09_sma_states.md) ｜ [炎症とDAMの発現差](v2/repro/tables/nine/inflammation.png) ｜ [DAM・補体・恒常性](v2/repro/tables/nine/dam.png) ｜ [各集合の上位50遺伝子](v2/repro/tables/nine/matched_top50.csv)

### 2026年12月16日　SMA群で増えたミクログリア候補のマーカーとクラスタの照合（第8号）

初回18・41を除いた4,087細胞で、PCA 11とscVI 3は176細胞と上位15遺伝子中14個を共有した。共通の145細胞でミクログリア・骨髄系のマーカーと細胞分裂関連の遺伝子を同時に検出した。SMA由来が98.0%のscVI 1には総UMI数とXist検出率の偏りがあった。

[第8号の結果と文献](reports/20261215/08_microglia_markers.md) ｜ [全クラスタのDAM・恒常性13遺伝子とALS比較](reports/20261215/08_microglia_markers.md#dam13) ｜ [ドットプロット一覧](reports/20261215/08_microglia_markers.md#dots) ｜ [PCAとscVIの照合図](v2/repro/tables/eight/figures/pairs.png) ｜ [全25クラスタの上位15遺伝子](reports/20261215/08_microglia_markers.md#allgenes)

### 2026年12月16日　初回18・41の除外と再現性の検証（第7号、12月15日の続報）

第6号のscVI 13・16・17の237細胞中230細胞は初回41由来で、初回18由来は0細胞だった。両方を除くとHVG上位30のうち26遺伝子が入れ替わり、6月の旧93細胞のうち83細胞も外れた。第6号のscVI 2は再学習と設定変更を組み合わせた45回中44回でJaccard指数0.60以上の集団として残った。

[第7号の結果と実験条件](reports/20261215/07_cluster_exclusion.md) ｜ [初回と第6号scVIの細胞追跡](v2/repro/tables/seven/figures/origin.png) ｜ [scVIの4条件のUMAP](v2/repro/tables/seven/figures/scvi_clusters.png) ｜ [上位30遺伝子](v2/repro/tables/seven/figures/scvi_top30.png) ｜ [設定とseedの比較](v2/repro/tables/seven/figures/scvi_tuning.png)

### 2026年12月15日　ミクログリア候補の再分類とSMA群での増加を検証（第6号）

**SMA由来の細胞だけで構成されたクラスタは、当初の38回の解析で0件だった。** scVIで得たクラスタ2（238細胞）が候補細胞に占める割合は、SMA群で6.75%（175/2,594）、同腹対照群で3.35%（63/1,883）と、SMA群で2.02倍だった。

GSE208629で品質管理とダブレット除去を通過した27,397細胞を52クラスタに分類し、4種類のマーカースコアで8クラスタ（4,477細胞）を選んだ。全32,285遺伝子の生カウントから高変動遺伝子を選び直し、PCAとscVIで別々に近傍グラフを作ってLeidenで再分類した。

- 追加26条件のうち25条件で、scVIのクラスタ2とJaccard指数0.60以上で重なる集団が得られた。残る1条件では複数の集団に分かれた。
- 初回のCluster 7でQCを通過した93細胞のうち83細胞がscVIのクラスタ9に入った。この集団の割合はSMA群3.39%、対照群3.29%だった。
- クラスタ2の238細胞中232細胞で細胞周期関連遺伝子を2種類以上検出した。細胞周期の段階をそろえても群間差が残るかを調べる。各群1プールのため、疾患特異性の評価には独立検体が必要となる。

[第6号の結果・実験条件・再実行手順](https://github.com/Bioinfo-Rafael/SMA/blob/analysis/cluster-first-20261215/reports/20261215/06_cluster_first.md) ｜ [解析ブランチ](https://github.com/Bioinfo-Rafael/SMA/tree/analysis/cluster-first-20261215) ｜ [UMAP・発現図・HVG図集](https://github.com/Bioinfo-Rafael/SMA/tree/analysis/cluster-first-20261215/v2/repro/tables/first6/figures) ｜ [同日のレポート](REPORT_2026-12-15.md)

## ディレクトリ構成

| ディレクトリ | 内容 |
|------|------|
| [`v1/`](v1/) | **旧版（凍結）** — scVI ベースの統合パイプライン一式。前処理〜アノテーションまで。詳細は [`v1/README.md`](v1/README.md) |
| [`v2/`](v2/) | 11データセットの前処理・統合、ミクログリア候補の再分類、第6〜9号の検証 |
| [`v3/`](v3/) | 統合解析の入力検査、検体条件、再実行手順、集計CSV |

`v1/` は当時のコード・データ・結果をそのまま保存した参照用スナップショット。
2026年12月16日からの統合解析は `v3/` で行う。
