#!/usr/bin/env bash
# 解析用の境界データを analysis/data/ に用意する
#   日本: smartnews-smri/japan-topography（国土数値情報 N03 2021年1月1日時点）
#   ドイツ: npm german-administrative-areas（BKG VG250 2021年1月1日時点）→ mapshaper で TopoJSON 化
#   米国: npm us-atlas
# 必要なもの: git, node/npm, python3
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p data/npm && cd data
[ -d japan-topography ] || git clone --depth 1 https://github.com/smartnews-smri/japan-topography
cd npm
npm pack german-administrative-areas us-atlas --silent
mkdir -p de us
tar xzf german-administrative-areas-*.tgz -C de --strip-components=1
tar xzf us-atlas-*.tgz -C us --strip-components=1
python3 - <<'PY'
import json
for f in ['gemeinden', 'verwaltungsgemeinschaften', 'kreise']:
    d = json.load(open(f'de/{f}.geo.json'))
    feats = []
    for x in d:
        feats += x['features'] if x['type'] == 'FeatureCollection' else [x]
    land = [{'type': 'Feature', 'properties': {'id': x['properties']['ARS'], 'name': x['properties']['GEN']},
             'geometry': x['geometry']} for x in feats if x['properties']['GF'] == 4]   # GF=4: 陸地
    json.dump({'type': 'FeatureCollection', 'features': land}, open(f'de/{f}_land.geojson', 'w'))
    print(f, len(land))
PY
for f in gemeinden verwaltungsgemeinschaften kreise; do
  npx --yes mapshaper -i de/${f}_land.geojson -o format=topojson de/${f}.topo.json
done
# ドイツ版のページ用に、市町村の形を簡略化した版も作る
npx --yes mapshaper -i de/gemeinden_land.geojson -simplify 3% keep-shapes -o format=topojson quantization=100000 de/gemeinden_s3.topo.json
