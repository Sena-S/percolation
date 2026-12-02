# 複数の国の行政区域グラフでサイトパーコレーションの p_c と普遍性を調べる
#
#   1. TopoJSON から隣接グラフ・重心・「外縁（海岸/国境）に触れる区域」・境界点の次数を作る
#   2. 国の内部に長方形の窓を置き、窓内の区域だけで「左辺に接する区域 ↔ 右辺に接する区域」の
#      到達確率 R(p) を Newman–Ziff 法で計算する
#        - 正方形: p_c で R = 1/2 （三角形分割の自己整合性）
#        - 縦横比 2: p_c で R = Cardy の公式の値（格子によらない普遍量）
#   3. 窓の大きさを変えて R(p)=1/2 となる p の収束を見る
include(joinpath(@__DIR__, "percolation_japan.jl"))

# ================================================================ TopoJSON 読み込み
struct Region
    g::MuniGraph
    xy::Vector{NTuple{2,Float64}}     # 重心（投影座標, km）
    ext::BitVector                    # 外縁に触れる区域
    junction::Dict{Int,Int}           # 境界点で接する区域数(=arc 端点の次数) の分布
end

"""
path: TopoJSON, obj: オブジェクト名, idof/nameof: properties/geometry から ID・名前を取る関数,
proj: (x, y) → (km, km) の投影, keep: geometry を使うかの判定
"""
function load_region(path; obj=nothing, idof, nameof=idof, proj=(x, y) -> (x, y), keep=g -> true)
    topo = JSON.parsefile(path)
    o = obj === nothing ? first(values(topo["objects"])) : topo["objects"][obj]
    tr = get(topo, "transform", nothing)
    # arc の座標をデコード（量子化されていれば差分の累積和）
    arcs = map(topo["arcs"]) do a
        pts = Vector{NTuple{2,Float64}}(undef, length(a))
        if tr === nothing
            for (i, p) in enumerate(a); pts[i] = (Float64(p[1]), Float64(p[2])); end
        else
            sx, sy = tr["scale"]; tx, ty = tr["translate"]; x = 0; y = 0
            for (i, p) in enumerate(a)
                x += p[1]; y += p[2]; pts[i] = (x * sx + tx, y * sy + ty)
            end
        end
        pts
    end
    # 端点の次数（同じ座標に集まる arc 端の数）= その点で接する区域数（外側を含む）
    endcount = Dict{NTuple{2,Float64},Int}()
    for pts in arcs, e in (pts[1], pts[end])
        endcount[e] = get(endcount, e, 0) + 1
    end
    junction = Dict{Int,Int}()
    for k in values(endcount); junction[k] = get(junction, k, 0) + 1; end

    id2i = Dict{String,Int}(); ids = String[]; names = String[]; arcsets = Vector{Set{Int}}()
    collect!(s, a::Integer) = push!(s, a >= 0 ? a : ~a)
    collect!(s, a::AbstractVector) = foreach(x -> collect!(s, x), a)
    for gm in o["geometries"]
        (haskey(gm, "arcs") && keep(gm)) || continue
        id = idof(gm); id === nothing && continue
        if !haskey(id2i, id)
            id2i[id] = length(ids) + 1; push!(ids, id); push!(names, nameof(gm)); push!(arcsets, Set{Int}())
        end
        collect!(arcsets[id2i[id]], gm["arcs"])
    end
    owners = Dict{Int,Vector{Int}}()
    for (i, s) in enumerate(arcsets), a in s; push!(get!(owners, a, Int[]), i); end
    nbr = [Set{Int32}() for _ in ids]; ext = falses(length(ids))
    for (a, v) in owners
        length(v) == 1 && (ext[v[1]] = true)          # 1つの区域にしか属さない arc = 外縁
        for i in v, j in v; i != j && push!(nbr[i], j); end
    end
    xy = map(arcsets) do s                              # 重心は境界点の単純平均で近似
        sx = 0.0; sy = 0.0; n = 0
        for a in s, p in arcs[a+1]; sx += p[1]; sy += p[2]; n += 1; end
        proj(sx / n, sy / n)
    end
    Region(MuniGraph(names, ids, [sort!(collect(s)) for s in nbr]), xy, ext, junction)
end

lonlat_km(lat0) = (x, y) -> (x * 111.32 * cosd(lat0), y * 110.57)   # 局所的な正距円筒図法

function summary(name, R::Region)
    g = R.g; comp = components(g)
    big = maximum(count(==(c), comp) for c in unique(comp))
    j = R.junction; j3 = get(j, 3, 0); j4p = sum(v for (k, v) in j if k >= 4; init=0)
    @printf("%-28s N=%6d  E=%6d  平均次数=%.2f  最大連結成分=%d  境界点のうち3区域の接点=%.1f%%\n",
            name, nv(g), ne(g), 2ne(g) / nv(g), big, 100 * j3 / (j3 + j4p))
end

# ================================================================ Cardy の公式
const Γ13 = 2.678938534707747; const Γ23 = 1.3541179394264004
agm(a, b) = (for _ in 1:60; a, b = (a + b) / 2, sqrt(a * b); end; a)
ellK(m) = π / (2agm(1.0, sqrt(1 - m)))                  # 第1種完全楕円積分 K(m), m = k²
function hyp2f1(a, b, c, z)
    s = 1.0; t = 1.0
    for n in 0:100_000
        t *= (a + n) * (b + n) / ((c + n) * (n + 1)) * z; s += t
        abs(t) < 1e-15 && break
    end
    s
end
"縦横比 r = 横/縦 の長方形を左右に横断する確率（臨界点, Cardy 1992）"
cardy(r) = cardy_tall(1 / r)
function cardy_tall(r)
    # 長方形を上半平面に写す: r = K(1-m)/(2K(m)) を満たす m を二分法で求める
    lo, hi = 1e-14, 1 - 1e-14
    for _ in 1:200
        m = (lo + hi) / 2
        ellK(1 - m) / (2ellK(m)) > r ? (lo = m) : (hi = m)
    end
    k = sqrt((lo + hi) / 2); η = ((1 - k) / (1 + k))^2
    3Γ23 / Γ13^2 * η^(1 / 3) * hyp2f1(1 / 3, 2 / 3, 4 / 3, η)
end

# ================================================================ 窓での到達確率
struct Rect; x0::Float64; y0::Float64; w::Float64; h::Float64; end

"窓内の区域の部分グラフと、左辺側・右辺側の区域（窓の外の左/右にある区域と隣接するもの）"
function window_graph(R::Region, rc::Rect)
    inside(p) = rc.x0 <= p[1] < rc.x0 + rc.w && rc.y0 <= p[2] < rc.y0 + rc.h
    mem = findall(i -> inside(R.xy[i]), 1:nv(R.g))
    isempty(mem) && return nothing
    any(R.ext[mem]) && return nothing                    # 海岸・国境・湖にかかる窓は使わない
    sub = induced_subgraph(R.g, mem)
    A = falses(length(mem)); B = falses(length(mem))
    for (k, v) in enumerate(mem), w in R.g.adj[v]
        x = R.xy[w][1]
        x < rc.x0 && (A[k] = true)
        x >= rc.x0 + rc.w && (B[k] = true)
    end
    (any(A) && any(B)) || return nothing
    (sub, A, B)
end

"n 個占有で初めて A–B が繋がる確率分布"
function span_hist(g, A, B, nrun, rng)
    N = nv(g); h = zeros(N + 1)
    a1 = zeros(N); a2 = zeros(N); a3 = zeros(N)
    order = collect(1:N); parent = zeros(Int, N); flag = zeros(UInt8, N)
    for _ in 1:nrun
        h[nz_run!(a1, a2, a3, g, order, parent, flag, A, B, rng)] += 1
    end
    h ./ nrun
end

function Rcurve(h, ps)
    N = length(h) - 1; c = cumsum(h[1:N])
    map(ps) do p
        w = binom_weights(N, p)              # 二項分布の重みは p ごとに1回だけ計算
        sum(w[n+1] * c[n] for n in 1:N)
    end
end

"国の内部に置いた窓（ランダムな位置）。levels のどの Region でも有効な窓だけを残す"
function sample_windows(levels, w, h; nwin, rng, maxtry=50_000)
    R0 = levels[1]
    xs = first.(R0.xy); ys = last.(R0.xy)
    extpts = [R.xy[i] for R in levels for i in findall(R.ext)]   # 外縁区域の重心（先に安く判定）
    rects = Rect[]; tries = 0
    while length(rects) < nwin && tries < maxtry
        tries += 1
        rc = Rect(minimum(xs) + rand(rng) * (maximum(xs) - minimum(xs) - w),
                  minimum(ys) + rand(rng) * (maximum(ys) - minimum(ys) - h), w, h)
        any(p -> rc.x0 <= p[1] < rc.x0 + w && rc.y0 <= p[2] < rc.y0 + h, extpts) && continue
        all(R -> window_graph(R, rc) !== nothing, levels) && push!(rects, rc)
    end
    rects
end

"窓の集合で平均した R(p)。横長(横断)と縦長(縦断)の両方向を平均して異方性を消す"
function window_R(R::Region, rects, ps; nrun, seed=1)
    curves = Vector{Vector{Float64}}(undef, length(rects)); sizes = zeros(Int, length(rects))
    Threads.@threads for k in eachindex(rects)
        rng = Xoshiro(seed + k)
        sub, A, B = window_graph(R, rects[k])
        curves[k] = Rcurve(span_hist(sub, A, B, nrun, rng), ps); sizes[k] = nv(sub)
    end
    M = reduce(hcat, curves)
    (; R=vec(mean(M, dims=2)), se=vec(std(M, dims=2)) ./ sqrt(length(curves)), N=mean(sizes), Rk=curves)
end

transpose_region(R::Region) = Region(R.g, [(p[2], p[1]) for p in R.xy], R.ext, R.junction)

# 共通の窓で複数の解像度（例: ドイツの市町村/市町村連合/郡）を比べる
function study_levels(levels::Vector{Pair{String,Region}}, Ls; ratios=(1.0, 2.0), nwin=120, nrun=3000)
    ps = collect(0.30:0.005:0.70); i5 = findfirst(==(0.5), ps)
    rows = []
    @printf("  %8s %5s  %-22s %7s  %-12s %-20s\n", "窓の縦", "縦横比", "解像度", "平均N", "R=1/2のp", "p=1/2のR（Cardy）")
    for L in Ls, r in ratios
        res = Dict{String,Any}()
        for dir in 1:2                                               # 横断 / 縦断
            lv = dir == 1 ? last.(levels) : transpose_region.(last.(levels))
            rects = sample_windows(lv, r * L, L; nwin, rng=Xoshiro(round(Int, 1000L + 10r + dir)))
            isempty(rects) && continue
            for (k, (lab, _)) in enumerate(levels)
                push!(get!(res, lab, []), window_R(lv[k], rects, ps; nrun))
            end
        end
        for (lab, _) in levels
            haskey(res, lab) || continue
            Rs = res[lab]; Rm = mean(x.R for x in Rs); Nm = mean(x.N for x in Rs)
            se = sqrt.(sum(x.se .^ 2 for x in Rs)) ./ length(Rs)
            @printf("  %6.0fkm  %4.1f  %-22s %7.0f  %.4f       %.3f ± %.3f (%.3f)\n",
                    L, r, lab, Nm, crossing(ps, Rm, 0.5), Rm[i5], se[i5], cardy(r))
            push!(rows, (lab, L, r, Nm, crossing(ps, Rm, 0.5), Rm[i5], se[i5], cardy(r)))
        end
    end
    rows
end

# ================================================================ 対照: 三角格子（区域の重心を格子点に）
function triangular_region(L)
    g = begin
        id(x, y) = (y - 1) * L + x
        adj = [Int32[] for _ in 1:L^2]
        for y in 1:L, x in 1:L, (dx, dy) in ((1, 0), (0, 1), (-1, 1))
            x2, y2 = x + dx, y + dy
            (1 <= x2 <= L && 1 <= y2 <= L) || continue
            push!(adj[id(x, y)], id(x2, y2)); push!(adj[id(x2, y2)], id(x, y))
        end
        MuniGraph(string.(1:L^2), string.(1:L^2), adj)
    end
    xy = [((x - 1) + (y - 1) / 2, (y - 1) * sqrt(3) / 2) for y in 1:L for x in 1:L]
    ext = BitVector([x == 1 || x == L || y == 1 || y == L for y in 1:L for x in 1:L])
    Region(g, xy, ext, Dict(3 => 1))
end
