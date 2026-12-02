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
# ---- 本州の岸の区分: 1 = 日本海側, 2 = 太平洋・瀬戸内海側, 0 = それ以外
#   外縁（1つの区域にしか属さない境界線）を持つ本州の市区町村を岸とみなし、県で振り分ける。
#   両端の青森県・山口県は「縦断」の端なので岸には含めない。兵庫県は北部が日本海、南部が瀬戸内海。
detail = JSON.parsefile(joinpath(T, "s0010/N03-21_210101_designated_city.json"))
dsx, dsy = detail["transform"]["scale"]; dtx, dty = detail["transform"]["translate"]
darcs = map(detail["arcs"]) do a
    x = 0; y = 0
    [(x += p[1]; y += p[2]; (x * dsx + dtx, y * dsy + dty)) for p in a]
end
idx = Dict(c => i for (i, c) in enumerate(g.codes))
owner = Dict{Int,Set{Int}}()
own!(i, a::Integer) = push!(get!(owner, a >= 0 ? a : ~a, Set{Int}()), i)
own!(i, a::AbstractVector) = foreach(x -> own!(i, x), a)
for gm in first(values(detail["objects"]))["geometries"]
    c = gm["properties"]["N03_007"]; (c === nothing || !haskey(gm, "arcs")) && continue
    own!(idx[c], gm["arcs"])
end
lat = zeros(nv(g)); npt = zeros(nv(g)); coastal = falses(nv(g))
for (k, s) in owner
    length(s) == 1 && (coastal[first(s)] = true)
    for i in s, p in darcs[k+1]; lat[i] += p[2]; npt[i] += 1; end
end
lat ./= max.(npt, 1)
const JSEA = Set(["05", "06", "15", "16", "17", "18", "26", "31", "32"])
const PAC = Set(["03", "04", "07", "08", "11", "12", "13", "14", "22", "23", "24", "27", "30", "33", "34"])
coast = map(1:nv(g)) do i
    (comp[i] == honshu && coastal[i]) || return 0
    pc = g.codes[i][1:2]
    pc in JSEA ? 1 : pc in PAC ? 2 : pc == "28" ? (lat[i] > 35.15 ? 1 : 2) : 0
end
println("本州の岸: 日本海側 ", count(==(1), coast), ", 太平洋・瀬戸内海側 ", count(==(2), coast))

# ---- 面積 [km²]: 詳細版の境界から、局所的な正距円筒図法 + 靴ひも公式で計算
dring(r) = reduce(vcat, [a >= 0 ? darcs[a+1] : reverse(darcs[~a+1]) for a in r])
function ringarea(pts)
    lat0 = sum(last, pts) / length(pts); kx = 111.32 * cosd(lat0); ky = 110.57
    s = 0.0
    for i in 1:length(pts)-1
        s += (pts[i][1] * pts[i+1][2] - pts[i+1][1] * pts[i][2]) * kx * ky
    end
    abs(s) / 2
end
polyarea(rs) = ringarea(dring(rs[1])) - sum(ringarea(dring(r)) for r in rs[2:end]; init=0.0)
area = zeros(nv(g))
for gm in first(values(detail["objects"]))["geometries"]
    c = gm["properties"]["N03_007"]; (c === nothing || !haskey(gm, "arcs")) && continue
    area[idx[c]] += gm["type"] == "Polygon" ? polyarea(gm["arcs"]) : sum(polyarea(rs) for rs in gm["arcs"])
end
@printf("面積: 合計 %.0f km², 最大 %s %.0f km², 最小 %s %.1f km²\n", sum(area),
        g.names[argmax(area)], maximum(area), g.names[argmin(area)], minimum(area))

# ---- 県境の線（軽量版の arc のうち、別の県の市区町村どうしが共有するもの）
light = JSON.parsefile(joinpath(T, "s0001/N03-21_210101_designated_city.json"))
lsx, lsy = light["transform"]["scale"]; ltx, lty = light["transform"]["translate"]
larcs = map(light["arcs"]) do a
    x = 0; y = 0
    [(x += p[1]; y += p[2]; proj(x * lsx + ltx, y * lsy + lty)) for p in a]
end
lpref = Dict{Int,Set{String}}()
lown!(pc, a::Integer) = push!(get!(lpref, a >= 0 ? a : ~a, Set{String}()), pc)
lown!(pc, a::AbstractVector) = foreach(x -> lown!(pc, x), a)
for gm in first(values(light["objects"]))["geometries"]
    c = gm["properties"]["N03_007"]; (c === nothing || !haskey(gm, "arcs")) && continue
    lown!(c[1:2], gm["arcs"])
end
border = IOBuffer()
for (k, s) in lpref
    length(s) >= 2 || continue
    pts = larcs[k+1]
    print(border, "M", round(pts[1][1], digits=1), " ", round(pts[1][2], digits=1))
    for p in pts[2:end]; print(border, "L", round(p[1], digits=1), " ", round(p[2], digits=1)); end
end

# ---- 共通の地図パーコレーション（shared/map-percolation.js）が読む形式
const PREFS = ["北海道", "青森県", "岩手県", "宮城県", "秋田県", "山形県", "福島県", "茨城県", "栃木県",
    "群馬県", "埼玉県", "千葉県", "東京都", "神奈川県", "新潟県", "富山県", "石川県", "福井県", "山梨県",
    "長野県", "岐阜県", "静岡県", "愛知県", "三重県", "滋賀県", "京都府", "大阪府", "兵庫県", "奈良県",
    "和歌山県", "鳥取県", "島根県", "岡山県", "広島県", "山口県", "徳島県", "香川県", "愛媛県", "高知県",
    "福岡県", "佐賀県", "長崎県", "熊本県", "大分県", "宮崎県", "鹿児島県", "沖縄県"]
pref0 = [parse(Int, c[1:2]) - 1 for c in g.codes]                   # 0 始まりの県番号
prefBorder = String(take!(border))
# 表示範囲（経度・緯度の範囲 → 画面座標）
viewbox(lo0, la0, lo1, la1) = (x0 = (lo0 - LON0) * K * S; y0 = (LAT1 - la1) * S;
    round.([x0, y0, (lo1 - LON0) * K * S - x0, (LAT1 - la0) * S - y0], digits=1))
out = Dict(
    "source" => "国土数値情報（行政区域）N03 2021年1月1日時点 / smartnews-smri/japan-topography",
    "width" => 1000, "height" => ceil(Int, (LAT1 - 24.0) * S),
    "unitName" => "市区町村", "unitShort" => "区域",
    "codes" => g.codes, "names" => g.names,
    "adj" => [Int.(a) .- 1 for a in g.adj],                     # 0 始まり
    "paths" => [get(paths, c, "") for c in g.codes],
    "area" => round.(area, digits=2),
    "regions" => Dict("label" => "都道府県", "names" => PREFS, "of" => pref0),
    "regionBorder" => prefBorder,
    "units" => [Dict("key" => "pref", "label" => "都道府県", "names" => PREFS, "of" => pref0, "border" => "")],
    "endsLabel" => "本州の岸",
    "ends" => [Dict("key" => "JS", "name" => "日本海側の岸（本州）", "members" => findall(==(1), coast) .- 1),
               Dict("key" => "PS", "name" => "太平洋・瀬戸内海側の岸（本州）", "members" => findall(==(2), coast) .- 1)],
    "presets" => [Dict("label" => "本州横断", "sub" => "日本海側 ↔ 太平洋側", "a" => "JS", "b" => "PS"),
                  Dict("label" => "本州縦断", "sub" => "青森県 ↔ 山口県", "a" => "r1", "b" => "r34")],
    "views" => [Dict("key" => "all", "label" => "全国", "box" => [0, 0, 1000, ceil(Int, (LAT1 - 24.0) * S)]),
                Dict("key" => "east", "label" => "東日本", "box" => viewbox(135.3, 34.2, 142.3, 41.6)),
                Dict("key" => "west", "label" => "西日本", "box" => viewbox(129.3, 30.9, 137.6, 36.7))])
open(joinpath(@__DIR__, "data/japan.json"), "w") do io; JSON.json(io, out); end
println("書き出し: data/japan.json  ", round(filesize(joinpath(@__DIR__, "data/japan.json")) / 1e6, digits=2), " MB")
