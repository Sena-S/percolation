# 日本の市区町村を頂点とするサイトパーコレーション: 臨界確率 p_c のモンテカルロ推定
#
#   頂点 : 市区町村（政令指定都市は1市、東京23区は各区を1つ）
#   辺   : 境界線(TopoJSON の arc)を共有する市区町村の組（陸上で接しているもの）
#   手法 : Newman–Ziff 法（ランダム順にサイトを1つずつ occupy し union-find で
#          クラスタを管理 → 占有数 n ごとの観測量を二項分布で畳み込んで p の関数にする）
#
# 使い方: julia -t auto percolation_japan.jl [TopoJSONのパス] [試行回数]

using JSON, Random, Statistics, Printf

# ---------------------------------------------------------------- グラフ構築
struct MuniGraph
    names::Vector{String}
    codes::Vector{String}
    adj::Vector{Vector{Int32}}
end

function load_graph(path::AbstractString)
    topo = JSON.parsefile(path)
    obj = first(values(topo["objects"]))
    code2id = Dict{String,Int}()
    names = String[]; codes = String[]
    arcs_of = Vector{Set{Int}}()
    collect_arcs!(s, a::Integer) = push!(s, a >= 0 ? a : ~a)        # 負値は反転 arc
    collect_arcs!(s, a::AbstractVector) = foreach(x -> collect_arcs!(s, x), a)
    for g in obj["geometries"]
        pr = g["properties"]
        code = pr["N03_007"]
        code === nothing && continue                     # 所属未定地などは除外
        if !haskey(code2id, code)
            code2id[code] = length(codes) + 1
            nm = join(filter(!isnothing, [pr["N03_001"], pr["N03_003"], pr["N03_004"]]))
            push!(codes, code); push!(names, nm); push!(arcs_of, Set{Int}())
        end
        haskey(g, "arcs") && collect_arcs!(arcs_of[code2id[code]], g["arcs"])
    end
    owners = Dict{Int,Vector{Int}}()
    for (i, s) in enumerate(arcs_of), a in s
        push!(get!(owners, a, Int[]), i)
    end
    nbr = [Set{Int32}() for _ in codes]
    for v in values(owners), i in v, j in v
        i != j && push!(nbr[i], j)
    end
    MuniGraph(names, codes, [sort!(collect(s)) for s in nbr])
end

nv(g::MuniGraph) = length(g.adj)
ne(g::MuniGraph) = sum(length, g.adj) ÷ 2

function components(g::MuniGraph)
    comp = zeros(Int, nv(g)); c = 0
    for s in 1:nv(g)
        comp[s] != 0 && continue
        c += 1; comp[s] = c; stack = [s]
        while !isempty(stack)
            u = pop!(stack)
            for w in g.adj[u]
                comp[w] == 0 && (comp[w] = c; push!(stack, w))
            end
        end
    end
    comp
end

function induced_subgraph(g::MuniGraph, keep::Vector{Int})
    newid = zeros(Int32, nv(g)); newid[keep] = 1:length(keep)
    adj = [Int32[newid[w] for w in g.adj[v] if newid[w] != 0] for v in keep]
    MuniGraph(g.names[keep], g.codes[keep], adj)
end

# ---------------------------------------------------------------- Newman–Ziff
@inline function findroot!(parent, i)
    r = i
    while parent[r] > 0; r = parent[r]; end
    while parent[i] > 0                      # 経路圧縮
        nxt = parent[i]; parent[i] = r; i = nxt
    end
    r
end

"""
1回の試行。n = 1..N 個占有した時点での
  smax[n]  : 最大クラスタサイズ
  s2[n]    : Σ s²（全クラスタ）
  を加算し、端集合 A と B が同一クラスタで結ばれた最初の n を返す（無ければ N+1）。
"""
function nz_run!(acc_smax, acc_smax2, acc_s2, g, order, parent, flag, isA, isB, rng;
                 ordergen! = (o, r) -> randperm!(r, o))
    N = nv(g)
    ordergen!(order, rng)          # 占有する順番（独立なら一様ランダム置換）
    fill!(parent, 0)                         # 0: 未占有, 負: 根(-サイズ), 正: 親
    @inbounds for i in 1:N
        flag[i] = (isA[i] ? 0x01 : 0x00) | (isB[i] ? 0x02 : 0x00)
    end
    smax = 0; s2 = 0; nspan = N + 1
    @inbounds for n in 1:N
        v = order[n]
        parent[v] = -1; r = v; s2 += 1
        for w in g.adj[v]
            parent[w] == 0 && continue
            rw = findroot!(parent, w)
            rw == r && continue
            sa = -parent[r]; sb = -parent[rw]
            s2 += 2sa * sb
            if sa < sb; r, rw = rw, r; end   # サイズで union
            parent[r] = -(sa + sb); parent[rw] = r
            flag[r] |= flag[rw]
        end
        sr = -parent[r]
        sr > smax && (smax = sr)
        if nspan > N && flag[r] == 0x03
            nspan = n
        end
        acc_smax[n] += smax; acc_smax2[n] += smax^2; acc_s2[n] += s2
    end
    nspan
end

"""Newman–Ziff を nrun 回 × nblock ブロック。ブロックごとの n 平均量を返す。"""
function simulate(g, isA, isB; nrun=10^5, nblock=20, seed=2026,
                  makegen = () -> ((o, r) -> randperm!(r, o)))   # スレッドごとに順番生成器を作る
    N = nv(g)
    Smax = zeros(N, nblock); Smax2 = zeros(N, nblock); S2 = zeros(N, nblock)
    Span = zeros(N + 1, nblock)                      # 最初に繋がった n のヒストグラム
    Threads.@threads for b in 1:nblock
        rng = Xoshiro(seed + b); ordergen! = makegen()
        order = collect(1:N); parent = zeros(Int, N); flag = zeros(UInt8, N)
        a1 = zeros(N); a2 = zeros(N); a3 = zeros(N); h = zeros(N + 1)
        per = cld(nrun, nblock)
        for _ in 1:per
            h[nz_run!(a1, a2, a3, g, order, parent, flag, isA, isB, rng; ordergen!)] += 1
        end
        Smax[:, b] = a1 ./ per; Smax2[:, b] = a2 ./ per; S2[:, b] = a3 ./ per
        Span[:, b] = h ./ per
    end
    (; Smax, Smax2, S2, Span, N)
end

# ---------------------------------------------------------------- n → p の畳み込み
function binom_weights(N, p)
    lf = [0.0; cumsum(log.(1:N))]                  # log k!
    n = 0:N
    lw = lf[N+1] .- lf[n.+1] .- lf[N.-n.+1] .+ n .* log(p) .+ (N .- n) .* log1p(-p)
    w = exp.(lw .- maximum(lw)); w ./ sum(w)       # w[n+1] = P(n | p)
end

conv(Q, w) = sum(w[n+1] * Q[n] for n in 1:length(Q))     # Q_0 = 0 とする量用

# 1ブロック分の観測量を p の関数として
function observables(blk, b, ps)
    N = blk.N
    R = similar(ps); P∞ = similar(ps); χ = similar(ps); U = similar(ps)
    cdf = cumsum(blk.Span[1:N, b])                 # n 個占有時に A–B 連結している確率
    for (k, p) in enumerate(ps)
        w = binom_weights(N, p)
        R[k]  = conv(cdf, w)
        m1    = conv(blk.Smax[:, b], w)
        m2    = conv(blk.Smax2[:, b], w)
        P∞[k] = m1 / N
        χ[k]  = (conv(blk.S2[:, b], w) - m2) / N  # 最大クラスタを除いた平均クラスタサイズ
        U[k]  = m2 / m1^2                          # 最大クラスタの揺らぎ比
    end
    (; R, P∞, χ, U)
end

function crossing(ps, y, level)
    k = findfirst(>=(level), y)
    (k === nothing || k == 1) && return NaN
    ps[k-1] + (level - y[k-1]) * (ps[k] - ps[k-1]) / (y[k] - y[k-1])
end

function peak(ps, y)                                # 放物線補間で極大位置
    k = clamp(argmax(y), 2, length(y) - 1)
    y0, y1, y2 = y[k-1], y[k], y[k+1]
    d = y0 - 2y1 + y2
    ps[k] + (d == 0 ? 0.0 : 0.5 * (y0 - y2) / d * (ps[k+1] - ps[k]))
end

meanerr(x) = (mean(x), std(x) / sqrt(length(x)))

function estimate(g, isA, isB; label, nrun, nblock=20, seed=2026, verbose=true)
    blk = simulate(g, isA, isB; nrun, nblock, seed)
    ps = collect(0.30:0.0025:0.95)
    est = Dict(k => Float64[] for k in (:span, :chi, :dP))
    curves = [observables(blk, b, ps) for b in 1:nblock]
    for c in curves
        push!(est[:span], crossing(ps, c.R, 0.5))
        push!(est[:chi], peak(ps, c.χ))
        dP = diff(c.P∞) ./ diff(ps)                 # P∞ の傾き最大点
        push!(est[:dP], peak((ps[1:end-1] .+ ps[2:end]) ./ 2, dP))
    end
    if verbose
        println("\n=== $label  (N = $(nv(g)), E = $(ne(g)), 平均次数 = ",
                @sprintf("%.3f", 2ne(g) / nv(g)), ", 試行 $(nrun)) ===")
        any(isA) && @printf("  R_AB(p)=1/2 となる p            : %.4f ± %.4f\n", meanerr(est[:span])...)
        @printf("  χ(p) (有限クラスタ平均サイズ) 最大 : %.4f ± %.4f\n", meanerr(est[:chi])...)
        @printf("  dP∞/dp 最大                      : %.4f ± %.4f\n", meanerr(est[:dP])...)
    end
    (; ps, curves, est)
end

# ---------------------------------------------------------------- 検証: 正方格子
function square_lattice(L)
    id(x, y) = (y - 1) * L + x
    adj = [Int32[] for _ in 1:L^2]
    for y in 1:L, x in 1:L
        x < L && (push!(adj[id(x, y)], id(x + 1, y)); push!(adj[id(x + 1, y)], id(x, y)))
        y < L && (push!(adj[id(x, y)], id(x, y + 1)); push!(adj[id(x, y + 1)], id(x, y)))
    end
    g = MuniGraph(string.(1:L^2), string.(1:L^2), adj)
    isA = [i <= L for i in 1:L^2]; isB = [i > L^2 - L for i in 1:L^2]
    g, isA, isB
end

# ---------------------------------------------------------------- メイン
function main(path, nrun)
    println("スレッド数: ", Threads.nthreads())

    g0, A0, B0 = square_lattice(42)                    # N≈1764: 日本と同程度の規模
    estimate(g0, A0, B0; label="検証: 正方格子 42×42 (上端↔下端, 厳密値 p_c=0.592746)", nrun)

    g = load_graph(path)
    comp = components(g)
    sizes = sort([(count(==(c), comp), c) for c in unique(comp)], rev=true)
    println("\n市区町村数 $(nv(g)), 隣接ペア $(ne(g)), 連結成分 $(length(sizes))")
    println("  大きい成分: ", join([string(s) for (s, _) in sizes[1:6]], ", "))
    isolated = count(isempty, g.adj)
    println("  孤立頂点（離島のみの町村など）: $isolated")

    # 陸続きの島ごとに独立なので、主要4島をそれぞれ別の系として扱う
    for (s, c) in sizes[2:4]
        sub = induced_subgraph(g, findall(==(c), comp))
        none = falses(nv(sub))
        estimate(sub, none, none; label="成分 N=$s（例: $(sub.names[1]) を含む）", nrun)
    end

    # 本州（最大連結成分）: 青森県 ↔ 山口県 の縦断
    hon = findall(==(sizes[1][2]), comp)
    gh = induced_subgraph(g, hon)
    isA = startswith.(gh.codes, "02"); isB = startswith.(gh.codes, "35")
    @printf("\n本州成分: 青森県 %d 市町村, 山口県 %d 市町\n", count(isA), count(isB))
    r_hon = estimate(gh, isA, isB; label="本州（青森県 ↔ 山口県 縦断）", nrun)

    # 本州: 日本海側 ↔ 太平洋側 の横断（新潟県 ↔ 静岡県 を例に）
    isA2 = startswith.(gh.codes, "15"); isB2 = startswith.(gh.codes, "22")
    r_hon2 = estimate(gh, isA2, isB2; label="本州（新潟県 ↔ 静岡県 横断）", nrun)

    # 曲線を CSV に保存（ブロック平均）
    open(joinpath(@__DIR__, "honshu_curves.csv"), "w") do io
        println(io, "p,R_aomori_yamaguchi,R_niigata_shizuoka,P_inf,chi")
        avg(r, f) = mean(getfield(c, f) for c in r.curves)
        R1 = avg(r_hon, :R); R2 = avg(r_hon2, :R); P = avg(r_hon, :P∞); X = avg(r_hon, :χ)
        for k in eachindex(r_hon.ps)
            @printf(io, "%.4f,%.6f,%.6f,%.6f,%.6f\n", r_hon.ps[k], R1[k], R2[k], P[k], X[k])
        end
    end

    (; g, gh, r_hon, r_hon2)
end

if abspath(PROGRAM_FILE) == @__FILE__
    path = length(ARGS) >= 1 && !isempty(ARGS[1]) ? ARGS[1] :
        joinpath(@__DIR__, "data/japan-topography/data/municipality/topojson/s0010/N03-21_210101_designated_city.json")
    nrun = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200_000
    main(path, nrun)
end
