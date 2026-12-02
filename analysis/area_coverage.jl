# 「訪問数で p 割」のとき「面積で何割」が埋まるか
#   市区町村 i を重み w_i に比例する確率で、重複なしで順に訪れる（重み付き非復元抽出）。
#   訪問数の割合 p = n/N に対して、訪問済み面積の割合 A(p) を計算し、A = 1/2 となる p* を求める。
#   重み付き非復元抽出は Efraimidis–Spirakis 法: キー u^(1/w_i) の大きい順に並べるのと同じ分布。
#
# 使い方: julia area_coverage.jl [重みCSV(コード,重み)]   ※ CSV を渡すとそれを重みとして使う
include(joinpath(@__DIR__, "percolation_japan.jl"))

const WARD = joinpath(@__DIR__, "data/japan-topography/data/municipality/topojson/s0010/N03-21_210101.json")
const HOPPO = Set(["01695", "01696", "01697", "01698", "01699", "01700"])   # 北方領土の6村

"TopoJSON から市区町村（区単位）ごとの面積 [km²]"
function municipal_areas(path)
    topo = JSON.parsefile(path)
    sx, sy = topo["transform"]["scale"]; tx, ty = topo["transform"]["translate"]
    arcs = map(topo["arcs"]) do a
        x = 0; y = 0
        [(x += p[1]; y += p[2]; (x * sx + tx, y * sy + ty)) for p in a]
    end
    ring(r) = reduce(vcat, [a >= 0 ? arcs[a+1] : reverse(arcs[~a+1]) for a in r])
    function ringarea(pts)                                  # 局所正距円筒 + 靴ひも公式
        lat0 = sum(last, pts) / length(pts); kx = 111.32 * cosd(lat0); ky = 110.57
        s = 0.0
        for i in 1:length(pts)-1
            s += pts[i][1] * kx * pts[i+1][2] * ky - pts[i+1][1] * kx * pts[i][2] * ky
        end
        abs(s) / 2
    end
    polyarea(rs) = ringarea(ring(rs[1])) - sum(ringarea(ring(r)) for r in rs[2:end]; init=0.0)
    area = Dict{String,Float64}(); name = Dict{String,String}()
    for g in first(values(topo["objects"]))["geometries"]
        p = g["properties"]; code = p["N03_007"]
        (code === nothing || code in HOPPO || !haskey(g, "arcs")) && continue
        A = g["type"] == "Polygon" ? polyarea(g["arcs"]) : sum(polyarea(rs) for rs in g["arcs"])
        area[code] = get(area, code, 0.0) + A
        name[code] = join(filter(!isnothing, [p["N03_001"], p["N03_003"], p["N03_004"]]))
    end
    codes = sort(collect(keys(area)))
    codes, [area[c] for c in codes], [name[c] for c in codes]
end

"重み w で非復元抽出したときの A(p)（平均と 5–95% 区間）"
function coverage_curve(a, w; nrun=20_000, rng=Xoshiro(1))
    N = length(a); tot = sum(a)
    acc = zeros(N, nrun); key = zeros(N)
    for r in 1:nrun
        for i in 1:N; key[i] = w[i] > 0 ? log(rand(rng)) / w[i] : -Inf; end   # log(u^(1/w))
        ord = sortperm(key; rev=true)
        s = 0.0
        for n in 1:N; s += a[ord[n]]; acc[n, r] = s / tot; end
    end
    m = vec(mean(acc, dims=2))
    lo = [quantile(view(acc, n, :), 0.05) for n in 1:N]; hi = [quantile(view(acc, n, :), 0.95) for n in 1:N]
    m, lo, hi
end

function quantile(v, q)
    s = sort(v); s[clamp(round(Int, q * length(s)), 1, length(s))]
end

function report(label, a, w; nrun=20_000, pnow=953 / 1896)
    N = length(a); m, lo, hi = coverage_curve(a, w; nrun)
    x = collect(1:N) ./ N
    pstar = crossing(x, m, 0.5)
    k = round(Int, pnow * N)
    @printf("  %-34s p* = %.3f   p=%.4f で面積 %.1f%% (5–95%%: %.1f–%.1f%%)\n",
            label, pstar, pnow, 100m[k], 100lo[k], 100hi[k])
    (; label, x, m, lo, hi, pstar)
end

function main_area(weightfile=nothing)
    codes, a, names = municipal_areas(WARD)
    N = length(a); tot = sum(a)
    @printf("市区町村（区単位, 北方領土除く）N = %d, 総面積 %.0f km²\n", N, tot)
    s = sort(a)
    @printf("面積の偏り: 小さい方から半分(%d)の合計 = 全体の %.1f%%,  大きい方から半分 = %.1f%%\n",
            N ÷ 2, 100sum(s[1:N÷2]) / tot, 100sum(s[N-N÷2+1:end]) / tot)
    @printf("  中央値 %.0f km², 平均 %.0f km², 最大 %s %.0f km², 最小 %s %.1f km²\n",
            s[N÷2], tot / N, names[argmax(a)], maximum(a), names[argmin(a)], minimum(a))
    println("\n重み w ∝ 面積^α で訪問した場合（α=0 は完全ランダム, α=1 は地図上のランダムな点）")
    res = [report("α = $α", a, a .^ α) for α in (0.0, 0.25, 0.5, 0.75, 1.0)]
    push!(res, report("α = -0.5（小さい区域を優先）", a, a .^ -0.5))
    if weightfile !== nothing
        wd = Dict{String,Float64}()
        for l in readlines(weightfile)[2:end]
            f = split(l, ","); wd[lpad(strip(f[1]), 5, '0')] = parse(Float64, f[2])
        end
        miss = count(c -> !haskey(wd, c), codes)
        miss > 0 && println("  重みの無い市区町村 $miss 件は重みの中央値で補完")
        med = median(collect(values(wd)))
        w = [get(wd, c, med) for c in codes]
        push!(res, report("与えられた重み ($(basename(weightfile)))", a, w))
    end
    open(joinpath(@__DIR__, "area_coverage.csv"), "w") do io
        println(io, "p," * join(["A_" * replace(r.label, " " => "") for r in res], ","))
        for n in 1:N
            println(io, @sprintf("%.5f", n / N), ",", join([@sprintf("%.5f", r.m[n]) for r in res], ","))
        end
    end
    open(joinpath(@__DIR__, "municipal_areas.csv"), "w") do io
        println(io, "code,name,area_km2")
        for i in 1:N; @printf(io, "%s,%s,%.3f\n", codes[i], names[i], a[i]); end
    end
    res
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_area(length(ARGS) >= 1 ? ARGS[1] : nothing)
end
