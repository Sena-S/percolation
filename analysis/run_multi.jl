# 実行: julia -t auto run_multi.jl [各窓の試行回数] [窓の数]
include(joinpath(@__DIR__, "multi_country.jl"))
nrun = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 3000
nwin = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 120
D = joinpath(@__DIR__, "data/npm/")
prop(k) = g -> g["properties"][k]
km(x, y) = (x / 1000, y / 1000)                                  # UTM (m) → km
de_g = load_region(D * "de/gemeinden.topo.json"; idof=prop("id"), nameof=prop("name"), proj=km)
de_v = load_region(D * "de/verwaltungsgemeinschaften.topo.json"; idof=prop("id"), nameof=prop("name"), proj=km)
de_k = load_region(D * "de/kreise.topo.json"; idof=prop("id"), nameof=prop("name"), proj=km)
# us-atlas の Albers 投影は d3.geoAlbersUsa (scale 1300): 1 px ≈ 6371/1300 km
us = load_region(D * "us/counties-albers-10m.json"; obj="counties", idof=g -> g["id"],
                 nameof=prop("name"), proj=(x, y) -> (x * 6371 / 1300, y * 6371 / 1300))
jp = load_region(joinpath(@__DIR__, "data/japan-topography/data/municipality/topojson/s0010/N03-21_210101_designated_city.json");
                 idof=prop("N03_007"), nameof=g -> something(g["properties"]["N03_004"], g["properties"]["N03_003"], ""), proj=lonlat_km(36.0))
tri = triangular_region(220)

println("Cardy の予言: 正方形 R=", round(cardy(1.0), digits=4), ",  縦横比2（長い方向）R=", round(cardy(2.0), digits=4))
println()
for (n, R) in ("ドイツ 市町村" => de_g, "ドイツ 市町村連合" => de_v, "ドイツ 郡" => de_k,
               "米国 郡" => us, "日本 市区町村(2021)" => jp)
    summary(n, R)
end

allrows = []
println("\n=== 対照: 三角格子（厳密に p_c = 1/2, 2次元パーコレーション）  単位=格子間隔 ===")
append!(allrows, study_levels(["三角格子" => tri], [8.0, 16.0, 32.0, 64.0]; nwin, nrun))
println("\n=== ドイツ 市町村: 窓の大きさを変える ===")
append!(allrows, study_levels(["ドイツ 市町村" => de_g], [25.0, 50.0, 100.0, 200.0]; nwin, nrun))
println("\n=== 米国 郡: 窓の大きさを変える ===")
append!(allrows, study_levels(["米国 郡" => us], [150.0, 300.0, 600.0, 1000.0]; nwin, nrun))
println("\n=== ドイツ: 同じ窓で解像度を変える（市町村 / 市町村連合 / 郡）===")
append!(allrows, study_levels(["ドイツ 市町村" => de_g, "ドイツ 市町村連合" => de_v, "ドイツ 郡" => de_k],
                              [120.0, 200.0]; nwin, nrun))
println("\n=== 日本 市区町村(2021): 窓の大きさを変える（海岸にかからない窓のみ）===")
append!(allrows, study_levels(["日本 市区町村(2021)" => jp], [30.0, 50.0, 80.0]; nwin, nrun))

open(joinpath(@__DIR__, "multi_country_results.csv"), "w") do io
    println(io, "system,L,aspect,meanN,p_half,R_at_half,se,cardy")
    for r in allrows; println(io, join(r, ",")); end
end
