# percolation

パーコレーションのシミュレーションと解析のあつまりです。GitHub Pages で公開しています。

| ディレクトリ | 内容 |
| --- | --- |
| [`japan/`](japan/) | 市区町村パーコレーション：ブラウザで遊べるシミュレーション |
| [`analysis/`](analysis/) | 行政区域の隣接グラフのパーコレーション解析（Julia） |

## japan/ 市区町村パーコレーション

日本の1,747市区町村をサイトとするサイトパーコレーションを、ブラウザで動かせます。

- スライダーで占有確率 *p* を動かすと、各市区町村が塗られていきます
- 塗られた市区町村だけを通って、選んだ2つの県が陸続きで繋がると「パーコレーション」になり、そのクラスタが赤くなります
- 塗り方は3種類：独立（普通のパーコレーション）、旅行者（隣へ移動する旅を繰り返す）、なめらかな場（塊ができる）
- 「1000回試して p_c を推定」で、その条件での臨界確率を推定できます

外部ライブラリは使っていません。地図データ `japan/data/japan.json` は `julia japan/build_data.jl <japan-topography のパス>` で作り直せます。ローカルで試すときは `python3 -m http.server` などで配信して開いてください（`file://` ではデータを読み込めません）。

## analysis/ 解析コード（Julia）

| ファイル | 内容 |
| --- | --- |
| `percolation_japan.jl` | 隣接グラフの構築、Newman–Ziff 法、本州での p_c |
| `correlated_rg.jl` | 相関のあるパーコレーション（ガウス場・旅行者）、都道府県へのくりこみ |
| `exponents.jl` | フラクタル次元の有限サイズスケーリング |
| `multi_country.jl`, `run_multi.jl` | ドイツ・米国・日本の窓による p_c と Cardy の公式の比較 |
| `area_coverage.jl` | 訪問数の割合と面積の割合 |
| `results/` | 各計算の出力 |

準備：`bash analysis/prepare_data.sh` で境界データを `analysis/data/` に取得し、`julia -e 'using Pkg; Pkg.add("JSON")'` を実行します。そのあと例えば `julia -t auto analysis/percolation_japan.jl` で動きます。

### 主な結果

- 行政区域の地図では境界点の97〜99.9%が3区域の接点で、隣接グラフはほぼ三角形分割になる。そのため無限系では p_c = 1/2 と考えられる
- 本州の新潟県↔静岡県の横断で p_c = 0.4992 ± 0.0001。ドイツ 0.496〜0.499、米国 0.498〜0.507
- 細長い本州の縦断（青森県↔山口県）では 0.72、χ の最大位置では 0.57 と、有限系では定義と形で値が大きく変わる
- 旅行者モデルのような非対称な相関では閾値が 0.32〜0.39 まで下がる
- 面積の小さい方から半分の市区町村を合わせても全国の面積の11.4%しかなく、訪問数の割合と面積の割合は一致しない

## データ

- 国土数値情報（行政区域）N03 2021年1月1日時点（国土交通省）を [smartnews-smri/japan-topography](https://github.com/smartnews-smri/japan-topography) 経由で加工
- ドイツ：BKG VG250 2021年1月1日時点（npm `german-administrative-areas`）
- 米国：U.S. Census Bureau の境界（npm `us-atlas`）
