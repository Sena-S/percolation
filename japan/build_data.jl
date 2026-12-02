# ブラウザ用データの作成: 市区町村の形（SVG パス）と隣接リスト
#   形: smartnews-smri/japan-topography s0001（軽量版）
#   隣接: 同 s0010（詳細版）で境界線を共有する組
# 実行: julia japan/build_data.jl <japan-topography を clone したディレクトリ>
#   git clone https://github.com/smartnews-smri/japan-topography
#   julia -e 'using Pkg; Pkg.add("JSON")'
include(joinpath(@__DIR__, "..", "analysis", "percolation_japan.jl"))
const T = joinpath(length(ARGS) >= 1 ? ARGS[1] : "japan-topography", "data/municipality/topojson")

g = load_graph(joinpath(T, "s0010/N03-21_210101_designated_city.json"))
comp = components(g)
honshu = argmax(c -> count(==(c), comp), unique(comp))

topo = JSON.parsefile(joinpath(T, "s0001/N03-21_210101_designated_city.json"))
sx, sy = topo["transform"]["scale"]; tx, ty = topo["transform"]["translate"]
const LON0, LAT1, K = 122.9, 45.6, cosd(37.0)
const S = 1000 / ((148.9 - LON0) * K)                       # 横幅 1000 px
proj(lon, lat) = ((lon - LON0) * K * S, (LAT1 - lat) * S)
arcs = map(topo["arcs"]) do a
    x = 0; y = 0
    [(x += p[1]; y += p[2]; proj(x * sx + tx, y * sy + ty)) for p in a]
end
ringpts(r) = (pts = NTuple{2,Float64}[];
    for a in r
        seg = a >= 0 ? arcs[a+1] : reverse(arcs[~a+1])
        append!(pts, isempty(pts) ? seg : seg[2:end])
    end; pts)
function ringpath(r)
    pts = ringpts(r); io = IOBuffer()
    px, py = round(Int, 10pts[1][1]), round(Int, 10pts[1][2])
    print(io, "M", px / 10, " ", py / 10)
    for p in pts[2:end]                                        # 相対座標で短く
        qx, qy = round(Int, 10p[1]), round(Int, 10p[2])
        (qx == px && qy == py) && continue
        print(io, "l", (qx - px) / 10, " ", (qy - py) / 10); px, py = qx, qy
    end
    print(io, "z"); String(take!(io))
end
paths = Dict{String,String}()
function addpaths!(paths, topo)
for gm in first(values(topo["objects"]))["geometries"]
    code = gm["properties"]["N03_007"]; (code === nothing || !haskey(gm, "arcs")) && continue
    polys = gm["type"] == "Polygon" ? [gm["arcs"]] : gm["arcs"]
    paths[code] = get(paths, code, "") * join(ringpath(r) for rs in polys for r in rs)
end
end
addpaths!(paths, topo)
# 軽量版で消えてしまう小さな町村は詳細版の形で補う
lost = filter(c -> !haskey(paths, c), g.codes)
println("軽量版で消えた市区町村: ", [g.names[findfirst(==(c), g.codes)] for c in lost])
topo = JSON.parsefile(joinpath(T, "s0010/N03-21_210101_designated_city.json"))
sx, sy = topo["transform"]["scale"]; tx, ty = topo["transform"]["translate"]
arcs = map(topo["arcs"]) do a
    x = 0; y = 0
    [(x += p[1]; y += p[2]; proj(x * sx + tx, y * sy + ty)) for p in a]
end
fine = Dict{String,String}(); addpaths!(fine, topo)
for c in lost; haskey(fine, c) && (paths[c] = fine[c]); end
miss = count(c -> !haskey(paths, c), g.codes)
println("市区町村 $(nv(g)), 形のないもの $miss")
out = Dict(
    "source" => "国土数値情報（行政区域）N03 2021年1月1日時点 / smartnews-smri/japan-topography",
    "width" => 1000, "height" => ceil(Int, (LAT1 - 24.0) * S),
    "codes" => g.codes, "names" => g.names,
    "honshu" => [comp[i] == honshu for i in 1:nv(g)],
    "adj" => [Int.(a) .- 1 for a in g.adj],                     # 0 始まり
    "paths" => [get(paths, c, "") for c in g.codes])
open(joinpath(@__DIR__, "data/japan.json"), "w") do io; JSON.json(io, out); end
println("書き出し: data/japan.json  ", round(filesize(joinpath(@__DIR__, "data/japan.json")) / 1e6, digits=2), " MB")
