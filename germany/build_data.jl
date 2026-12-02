# ドイツ版のデータ作成（市町村 Gemeinde 10,997）
# 実行: bash analysis/prepare_data.sh で境界データを用意してから
#       npx mapshaper -i analysis/data/npm/de/gemeinden_land.geojson -simplify 3% keep-shapes \
#           -o format=topojson quantization=100000 analysis/data/npm/de/gemeinden_s3.topo.json
#       julia germany/build_data.jl [analysis/data/npm/de]
include(joinpath(@__DIR__, "..", "shared", "build_map.jl"))
const D = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "analysis", "data", "npm", "de")

# 州（Land）: ARS の先頭2桁
const LAND = ["シュレースヴィヒ＝ホルシュタイン州", "ハンブルク", "ニーダーザクセン州", "ブレーメン",
    "ノルトライン＝ヴェストファーレン州", "ヘッセン州", "ラインラント＝プファルツ州", "バーデン＝ヴュルテンベルク州",
    "バイエルン州", "ザールラント州", "ベルリン", "ブランデンブルク州", "メクレンブルク＝フォアポンメルン州",
    "ザクセン州", "ザクセン＝アンハルト州", "テューリンゲン州"]
# 郡（Kreis）: ARS の先頭5桁
kreise = geoms(JSON.parsefile(joinpath(D, "kreise.topo.json")), nothing)
kcode = sort(unique(String(g["properties"]["id"]) for g in kreise))
kname = Dict(String(g["properties"]["id"]) => String(g["properties"]["name"]) for g in kreise)
kidx = Dict(c => i for (i, c) in enumerate(kcode))

r = build((
    detail = joinpath(D, "gemeinden.topo.json"),
    simple = joinpath(D, "gemeinden_s3.topo.json"),
    object = nothing,
    id = gm -> String(gm["properties"]["id"]),
    name = (gm, id) -> String(gm["properties"]["name"]),
    proj = (x, y) -> (x / 1000, y / 1000),                    # UTM (m) → km
    region = id -> parse(Int, id[1:2]),
    region_label = "州", region_names = LAND,
    units = [("kreis", "郡（Kreis）", id -> kidx[id[1:5]], [kname[c] for c in kcode]),
             ("land", "州（Land）", id -> parse(Int, id[1:2]), LAND)],
    # 外周を角の市町村で区切る: ブンデ（北海とオランダ）, ユッカーミュンデ（バルト海とポーランド）,
    #                           パッサウ（チェコとオーストリア）, ヴァイル・アム・ライン（フランスとスイス）
    arcs = [("N", "北の海岸（北海・バルト海）", "034570024024", "130750136136"),
            ("E", "東の国境（ポーランド・チェコ）", "130750136136", "092620000000"),
            ("S", "南の国境（オーストリア・スイス）", "092620000000", "083360091091"),
            ("W", "西の国境（フランス〜オランダ）", "083360091091", "034570024024")],
    presets = [("南北縦断", "北の海岸 ↔ 南の国境", "N", "S"),
               ("東西横断", "西の国境 ↔ 東の国境", "W", "E")],
    views = [("all", "全土", Int[]), ("north", "北部", [1, 2, 3, 4, 12, 13, 15]), ("south", "南部", [7, 8, 9, 10])],
    unit_name = "市町村", unit_short = "市町村",
    source = "BKG VG250（2021年1月1日時点）の市町村（Gemeinde）境界、npm german-administrative-areas 経由",
    out = joinpath(@__DIR__, "data", "germany.json")))
