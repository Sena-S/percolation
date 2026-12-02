# 本州横断（日本海側の岸 ↔ 太平洋・瀬戸内海側の岸）の p_c と、縦断（青森↔山口）との対称性
#   三角形分割なら R_横断(p) = 1 − R_縦断(1−p)。p = 1/2 での和が 1 になるかを確かめる
#   （1つ1つのサンプルで「片方だけが起きる」かは japan/ のページと同じ判定で別に数えた: p=0.3 で約1.7%が例外）
# 実行: julia -t auto analysis/honshu_crossing.jl
include(joinpath(@__DIR__, "percolation_japan.jl"))
const P = joinpath(@__DIR__, "data/japan-topography/data/municipality/topojson/s0010/N03-21_210101_designated_city.json")
g = load_graph(P); comp = components(g); hon = argmax(c -> count(==(c), comp), unique(comp))
topo = JSON.parsefile(P); sx, sy = topo["transform"]["scale"]; tx, ty = topo["transform"]["translate"]
arcs = map(topo["arcs"]) do a; x=0; y=0; [(x+=p[1]; y+=p[2]; (x*sx+tx, y*sy+ty)) for p in a]; end
idx = Dict(c => i for (i, c) in enumerate(g.codes))
owner = Dict{Int,Set{Int}}(); lat = zeros(nv(g)); cnt = zeros(nv(g))
col!(i, a::Integer) = (k = a >= 0 ? a : ~a; push!(get!(owner, k, Set{Int}()), i))
col!(i, a::AbstractVector) = foreach(x -> col!(i, x), a)
for gm in first(values(topo["objects"]))["geometries"]
    c = gm["properties"]["N03_007"]; (c === nothing || !haskey(gm, "arcs")) && continue
    col!(idx[c], gm["arcs"])
end
for (k, s) in owner, i in s; for p in arcs[k+1]; lat[i] += p[2]; cnt[i] += 1; end; end
lat ./= max.(cnt, 1)
coastal = falses(nv(g))
for (k, s) in owner; length(s) == 1 && (coastal[first(s)] = true); end
JSEA = Set(["05","06","15","16","17","18","26","31","32"])          # 秋田 山形 新潟 富山 石川 福井 京都 鳥取 島根
PAC  = Set(["03","04","07","08","11","12","13","14","22","23","24","27","30","33","34"])  # 岩手〜広島（埼玉は海なし）
side = zeros(Int, nv(g))
for i in 1:nv(g)
    (comp[i] == hon && coastal[i]) || continue
    pc = g.codes[i][1:2]
    if pc in JSEA; side[i] = 1
    elseif pc in PAC; side[i] = 2
    elseif pc == "28"; side[i] = lat[i] > 35.15 ? 1 : 2              # 兵庫: 北は日本海, 南は瀬戸内海
    end
end
println("日本海側 ", count(==(1), side), "  太平洋・瀬戸内海側 ", count(==(2), side))
println("日本海側の例: ", g.names[findall(==(1), side)][1:6])
println("太平洋側で緯度が高い/内陸っぽい例: ", [g.names[i] for i in findall(==(2), side) if g.codes[i][1:2] in ("08","12","22")][1:8])
gh = induced_subgraph(g, findall(==(hon), comp)); sh = side[comp .== hon]
r = estimate(gh, sh .== 1, sh .== 2; label="本州横断（日本海側の岸 ↔ 太平洋・瀬戸内海側の岸）", nrun=200_000)
ps = r.ps; R = mean(c.R for c in r.curves); i = findfirst(>=(0.5), ps); @printf("  p=1/2 での横断確率 R = %.4f\n", R[i])
blk = simulate(gh, sh .== 1, sh .== 2; nrun=200_000)
ps2 = collect(0.05:0.0025:0.6)
vals = [crossing(ps2, observables(blk, b, ps2).R, 0.5) for b in 1:20]
@printf("  本州横断 R=1/2 となる p: %.4f ± %.4f\n", meanerr(vals)...)
# 自己整合性: 両端（青森・山口）の非占有での縦断。p=1/2 で R_横断(占有) + R_縦断(非占有) = 1 になるはず
isA = startswith.(gh.codes, "02"); isB = startswith.(gh.codes, "35")
b2 = simulate(gh, isA, isB; nrun=200_000)
Rlong = mean(observables(b2, b, [0.5]).R[1] for b in 1:20)
@printf("  p=1/2: 横断(占有) %.4f + 縦断(非占有=占有と同じ分布) %.4f = %.4f\n", R[i], Rlong, R[i] + Rlong)
