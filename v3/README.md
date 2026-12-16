# v3　11研究の統合とミクログリア候補の検証

[報告書の目次](../REPORT_2026-12-16.md) ｜ [結果と図の索引](outputs/README.md)

## 第1号の入力検査

v2が保存した行列・検体情報・過去の細胞IDを読み取り、[照合表](tables/)を作る。QC、正規化、モデル学習、クラスタリングは実行しない。原データを読み取る処理は、既存のAnnData・h5py・pandas・SciPyの機能を使う。乱数を使う処理はない。

## Gitのファイルだけで集計表を検算する

リポジトリ直下で次を実行する。既存の環境を使う場合は最後の行だけでよい。

```bash
python3.12 -m venv v3/.venv
v3/.venv/bin/python -m pip install -r v3/requirements.txt
v3/.venv/bin/python -m unittest discover -s v3 -v
```

[検算](test_review.py)ではQCの収支、検体ごとの合計、GEO登録番号の重複、マーカーの欠落、過去の細胞IDの重なりを調べる。小さなテストデータを使い、負値・小数や未照合IDを含む未正規化表が検査で止まることも確かめる。

## 元ファイルから照合表を再作成する

```bash
PYTHON=v2/.venv/bin/python bash v3/run_review.sh
```

[実行スクリプト](run_review.sh)は次の2環境を使う。新しい作業ディレクトリを作り、既存のv1・v2とGit管理中の表を上書きしない。

- ローカルではPython 3.14.5を使った。6月15日版の `v2/results/microglia_subclustering/adata_microglia_subclustered.h5ad` と、Gitにある `v2/repro/{frozen6,tables}` が必要。ローカルのPythonは環境変数 `PYTHON` で指定できる。
- SSH接続先は `rafael`。変更する場合は `SMA_HOST` を指定する。リモートの `/home/suzuki/Learn/SMA` では `.venv-gpu/bin/python`（3.12.14）と既存の `v2/data/`、`v2/results/` を使う。検査に使ったパッケージのバージョンは [requirements.txt](requirements.txt) に記載した。

1. [compare_history.py](compare_history.py) の `export` でローカル06と第6〜9号のID集合を抽出し、検査コードと一緒にリモートの一時ディレクトリへ転送する。発現行列は転送しない。
2. [audit_inputs.py](audit_inputs.py) が03の判定表、02のcuratedと元のobsを収めたCSV、各GSEのstage1_filtered、04dの最終版とouterのflagged版を照合する。[check_counts.py](check_counts.py) でGSE206330の未正規化表を1行ずつ読み、全列の値とIDを検査する。
3. `compare_history.py compare` でリモート06、04d、GSE208629のcurated・stage1_flaggedと比較する。[verify_matrices.py](verify_matrices.py) は疎行列を2,048行ずつ読み、04dの全要素を比較する。
4. [geo_accessions.py](geo_accessions.py) でGEOのfamily SOFTからGSM・BioSample・SRA実験番号を取得する。再利用するキャッシュは `GEO_CACHE` で指定できる。ファイル名は `GSE番号.soft.gz`。GEOの更新で結果が変わる可能性がある。
5. 出力先は `v3/results/review.*/tables/`。保存版と `diff -ru` で比較し、差があれば終了コード1を返す。検査用のIDとキャッシュはGit管理外。リモートではこの実行が作った一時ディレクトリだけを終了時に削除する。

## 表の読み方

- [検体条件](sample_design.csv)はGEO・原著・著者の付表を人が参照できる形に整理した固定の入力表。[出典と判断](../reports/20261216/01_dataset_review.md)を参照。旧[集計表](tables/samples.csv)とは `source_accession` と `sample` の組で結合する。旧 `Condition` は比較用。検体と個体の単位は `unit` で区別する。GSE167331は個体に分けず1行にまとめた。GSE295514の性別はライブラリ名からの推定で、個別のGSM番号は空欄にした。unspecifiedは記載未確認、unassignedは検体への割当未確定を表す。
- [QC](tables/qc.csv)の `input_rows` は02の行数で、空ドロップレットを含みうる。`fractional_entries` は04a〜cの保存行列全体の小数要素数。`duplicate_symbols` は大文字化後、同じ記号の2件目以降の行数。
- [遺伝子数](tables/feature_sets.csv)は各段階に04dと同じ大文字化と重複番号付与を適用した集計。[指定セット](markers.csv)の[収録状況](tables/markers.csv)は、04a〜cに列が残る場合を present、02にだけ列がある場合を filtered、02にも同名の列がない場合を absent とした。別名は未統合。パネル間で同じ遺伝子が複数回現れる。
- [過去のID](tables/history.csv)は行ごとに独立した集合で、同じ細胞が複数行に含まれる。`curated_208629` はGSE208629だけとの共通数。`remote06_6` はリモート06のラベル6との共通数。[QC差分](tables/qc_difference.csv)のWTは同腹対照を指す。

## 第2号以降をリモートで実行する

ローカルで第1号の照合を終えてから、v3の実行コードと固定入力を転送する。大きなデータはリモートで読み込む。下記はリモートの新しい作業場所で再現する例である。既存の作業場所を使う場合は、結果の上書きを避けるために出力先を変更する。

```bash
# ローカルのSMA直下
target=/home/suzuki/Learn/SMA/v3
v2/.venv/bin/python v3/compare_history.py export --v2 v2 --work v3/results
ssh rafael "mkdir -p $target"
scp v3/*.py v3/*.sh v3/*.csv v3/results/reference.csv.gz \
    v2/repro/frozen6/audit.csv.gz v2/repro/config.json "rafael:$target/"

# リモートの /home/suzuki/Learn/SMA 直下
export SMA_RUN="$(mktemp -d "$PWD/v3/run.XXXXXXXX")"
bash v3/run_analysis.sh > "$SMA_RUN/run.log" 2>&1
```

[環境](environment.txt)はリモートのPython 3.12.14とCUDA 12.8で使用した主要パッケージ。[設定](settings.py)には研究の組合せ、seed、パネルとHVG除外規則を記載した。今回の出力先は `v3/results/`。検査用に残す全遺伝子の行列は `full/`、集計CSVは `tables/`、検体別の判定は `GSE番号_qc.csv.gz`、遺伝子IDの変換表は `feature_map.csv.gz` にある。Gitに収めた[集計CSV](outputs/tables/)で数値を確認できる。

## 実行の順序と出力

[run_analysis.sh](run_analysis.sh)で個別の段階を順に実行できる。中断した場合は `SMA_RUN` を元の出力先に設定し、リモートのリポジトリ直下で `source v3/env.sh` を実行したあと、必要な行から再開する。解析の途中ファイルとログはGit管理外に置く。

| 工程 | 主な処理 | 確認できるもの |
|---|---|---|
| [前処理](prepare.py)・[特徴量](features.py) | 検体付表とQCを照合。各研究の遺伝子全列を保持し、スコアを計算 | `full/`、`cells.pkl`、`panel.pkl`、[検体別QC](outputs/tables/samples.csv) |
| [次元削減](embed.py)・[候補選択](select_cells.py) | ScanpyでHVGとPCA、harmonypyで補正。PyTorchの距離計算、UMAPの重み、igraphのLeidenを使う | `first.pkl`、[採否](outputs/tables/selection.csv) |
| [再分類](refit.sh)・[scVI](train.py) | 候補を全列の行列から再抽出し、研究集合ごとにHVGを再計算。カウントだけをscVIへ渡す | `*_counts.h5ad`、`*_linear.npz`、`*_scvi_*.npy` |
| [安定性](stability.py)・[条件の変更](sensitivity.py) | 同じ座標で45回分類し、再学習や入力変更の試行を別に扱う | `*_grid.pkl`、[解析別結果](outputs/tables/analysis.csv) |
| [順位](markers.py)・[照合](rank_agreement.py) | 各クラスタを残りの候補と比較。順位の再利用は基準のScanpy出力と照合 | [照合結果](outputs/tables/rank_validation.csv) |
| [細胞状態](states.py)・[集計](outcomes.py)・[図](figures.py) | 頻度、寄与する検体、過去の所属を固定済みのラベルと照合 | [条件別頻度](outputs/tables/by_condition.csv)、[過去のID](outputs/tables/history.csv)、[図](outputs/README.md) |

`all11` は全11件、`count10` はGSE167331を除く10件、`count9` はさらにGSE295514を除いた9件を表す。第1段階の採否は全条件で共通。各埋め込みの番号はその実行の中だけで有効である。GPUやライブラリの差で境界や番号が変わりうるため、再実行時はIDの重複を確認する。[混在の追加検証](mixture.py)で使う22・75はこの実行の番号である。

### リモート結果をローカルで検算する

`run_dir` にはリモートで使った `SMA_RUN` の絶対パスを入れる。下の例では配布済みの集計を上書きせず、新しいディレクトリに取り込む。

```bash
run_dir=/home/suzuki/Learn/SMA/v3/results
mkdir -p v3/results
new_run=$(mktemp -d v3/results/check.XXXXXXXX)
ssh rafael "cd '$run_dir' && tar czf - tables figures" | tar xzf - -C "$new_run"
diff -qr v3/outputs/tables "$new_run/tables"
v2/.venv/bin/python -m unittest discover -s v3 -v
```

Gitにある集計CSVだけで結果索引と概要図を生成する場合は、ローカルのリポジトリ直下で `python v3/catalog.py` と `python v3/overview.py` を実行する。概要図にはMatplotlibが必要である。
