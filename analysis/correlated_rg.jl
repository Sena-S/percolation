# 相関のあるサイトパーコレーション と 市区町村 → 都道府県 の実空間くりこみ
# 使い方: julia -t auto correlated_rg.jl [試行回数]
include(joinpath(@__DIR__, "percolation_japan.jl"))

const DATA = joinpath(@__DIR__,
    "data/japan-topography/data/municipality/topojson/s0010/N03-21_210101_designated_city.json")

function honshu()
    g = load_graph(DATA)
    comp = components(g)
    big = argmax(c -> count(==(c), comp), unique(comp))
    induced_subgraph(g, findall(==(big), comp))
end

# ================================================================ 相関モデル
# (1) 平滑化ガウス場の閾値モデル:
#     白色雑音 η を「自分と隣の平均」で t 回なめらかにした場 φ をつくり、
#     φ の大きい順に占有する（= 占有率 p の閾値集合）。t=0 は独立なパーコレーション。
#     占有と非占有が統計的に対称（φ → -φ）。
field_order!(g, t) = () -> begin              # スレッドごとに作業配列を持つ
    φ = zeros(nv(g)); ψ = similar(φ)
    function gen!(order, rng)
        randn!(rng, φ)
        for _ in 1:t
            @inbounds for v in 1:nv(g)
                s = φ[v]
                for w in g.adj[v]; s += φ[w]; end
                ψ[v] = s / (1 + length(g.adj[v]))
            end
            copyto!(φ, ψ)          # (変数の入れ替えはクロージャ内で型不安定になるのでコピー)
        end
        sortperm!(order, φ; rev=true)
    end
end

# (2) 旅行者モデル:
#     ランダムな市区町村から出発し、隣へ ℓ-1 歩ランダムウォークする「旅」を繰り返す。
#     初めて訪れた順に占有する。ℓ=1 は独立なパーコレーション。
#     占有集合が「道筋」の集まりになり、占有と非占有の対称性が壊れる。
traveler_order!(g, ℓ) = () -> begin
    N = nv(g); seen = falses(N)
    function gen!(order, rng)
        fill!(seen, false); k = 0
        while k < N
            v = rand(rng, 1:N)
            for step in 1:ℓ
                if !seen[v]
                    seen[v] = true; k += 1; order[k] = v
                    k == N && break
                end
                step < ℓ && !isempty(g.adj[v]) && (v = rand(rng, g.adj[v]))   # 孤立した島では旅を打ち切り
            end
        end
        order
    end
end

# 相関距離の目安: φ の相関が 1/e を切るグラフ距離（市区町村何個ぶんか）
function corr_length(g, t; nsamp=400, rng=Xoshiro(1))
    N = nv(g); dist = zeros(Int, N)
    num = zeros(60); den = zeros(60)
    φ = zeros(N); ψ = similar(φ)
    for _ in 1:nsamp
        randn!(rng, φ)
        for _ in 1:t
            for v in 1:N
                ψ[v] = (φ[v] + sum(φ[w] for w in g.adj[v])) / (1 + length(g.adj[v]))
            end
            copyto!(φ, ψ)
        end
        φ .-= mean(φ); φ ./= std(φ)
        s = rand(rng, 1:N)                                   # BFS で距離
        fill!(dist, -1); dist[s] = 0; q = [s]; h = 1
        while h <= length(q)
            u = q[h]; h += 1
            for w in g.adj[u]
                dist[w] < 0 && (dist[w] = dist[u] + 1; push!(q, w))
            end
        end
        for v in 1:N
            d = dist[v]; d < 60 || continue
            num[d+1] += φ[s] * φ[v]; den[d+1] += 1
        end
    end
    C = num ./ max.(den, 1)
    k = findfirst(<(exp(-1)), C)
    k === nothing ? NaN : (k - 2) + (C[k-1] - exp(-1)) / (C[k-1] - C[k])  # 線形補間
end

# 相関モデルでは占有数 n が固定のアンサンブルなので p = n/N でそのまま読む
function canonical(blk)
    N = blk.N; nb = size(blk.Smax, 2); x = (1:N) ./ N
    pc = Float64[]; P05 = Float64[]
    for b in 1:nb
        R = cumsum(blk.Span[1:N, b])
        push!(pc, crossing(collect(x), R, 0.5))
        push!(P05, blk.Smax[round(Int, N / 2), b] / N)
    end
    (; pc=meanerr(pc), P05=meanerr(P05))
end

function correlated_study(gh, nrun)
    AY = (startswith.(gh.codes, "02"), startswith.(gh.codes, "35"))   # 青森 ↔ 山口
    NS = (startswith.(gh.codes, "15"), startswith.(gh.codes, "22"))   # 新潟 ↔ 静岡
    rows = []
    println("\n=== (1) 平滑化ガウス場モデル（本州, 試行 $nrun）===")
    println("  t   ξ(市町村)  p_c[新潟↔静岡]      p_c[青森↔山口]      P∞(p=0.5)")
    for t in (0, 1, 3, 10, 30, 100)
        ξ = corr_length(gh, t)
        r1 = canonical(simulate(gh, NS...; nrun, makegen = field_order!(gh, t)))
        r2 = canonical(simulate(gh, AY...; nrun, makegen = field_order!(gh, t)))
        @printf("%4d  %6.2f    %.4f ± %.4f   %.4f ± %.4f   %.3f\n",
                t, ξ, r1.pc..., r2.pc..., r1.P05[1])
        push!(rows, ("field", t, ξ, r1.pc[1], r2.pc[1], r1.P05[1]))
    end
    println("\n=== (2) 旅行者モデル（本州, 試行 $nrun）===")
    println("   ℓ   p_c[新潟↔静岡]      p_c[青森↔山口]      P∞(p=0.5)")
    for ℓ in (1, 3, 10, 30, 100, 300)
        r1 = canonical(simulate(gh, NS...; nrun, makegen = traveler_order!(gh, ℓ)))
        r2 = canonical(simulate(gh, AY...; nrun, makegen = traveler_order!(gh, ℓ)))
        @printf("%4d   %.4f ± %.4f   %.4f ± %.4f   %.3f\n", ℓ, r1.pc..., r2.pc..., r1.P05[1])
        push!(rows, ("traveler", ℓ, NaN, r1.pc[1], r2.pc[1], r1.P05[1]))
    end
    open(joinpath(@__DIR__, "correlated_results.csv"), "w") do io
        println(io, "model,param,xi,pc_niigata_shizuoka,pc_aomori_yamaguchi,Pinf_at_0.5")
        for r in rows; println(io, join(r, ",")); end
    end
end

# ================================================================ くりこみ
# 県ブロックの占有ルール:
#   :all  … 県内の占有クラスタ1つが、隣接する全ての県との県境に触れている（全方向に貫通）
#   :two  … 県内の占有クラスタ1つが、2つ以上の隣県との県境に触れている（どこかを通り抜ける）
# R_k(p) = 県 k が占有と判定される確率。県の平均 R(p) を p' として p → p' = R(p)。
function prefecture_blocks(gh)
    # 本州成分に1つだけ入る香川県直島町（井島で玉野市と陸続き）などの小ブロックは除く
    pref = [c[1:2] for c in gh.codes]
    gh = induced_subgraph(gh, findall(v -> count(==(pref[v]), pref) >= 5, 1:nv(gh)))
    pref = [c[1:2] for c in gh.codes]
    P = sort(unique(pref)); pid = Dict(p => i for (i, p) in enumerate(P))
    padj = [Set{Int}() for _ in P]
    for v in 1:nv(gh), w in gh.adj[v]
        a, b = pid[pref[v]], pid[pref[w]]
        a != b && push!(padj[a], b)
    end
    blocks = map(eachindex(P)) do k
        mem = findall(==(P[k]), pref)
        sub = induced_subgraph(gh, mem)
        nb = sort(collect(padj[k])); bit = Dict(q => i - 1 for (i, q) in enumerate(nb))
        mask = zeros(UInt32, length(mem))
        for (i, v) in enumerate(mem), w in gh.adj[v]
            q = pid[pref[w]]; q != k && (mask[i] |= UInt32(1) << bit[q])
        end
        (; code=P[k], sub, mask, nnb=length(nb))
    end
    pg = MuniGraph(P, P, [Int32.(sort(collect(s))) for s in padj])
    blocks, pg
end

"県 k の中で、ルールを満たすクラスタが初めて現れる占有数 n の分布"
function block_hist(blk, rule; nrun, rng)
    g = blk.sub; N = nv(g)
    need(m) = rule === :all ? m == (UInt32(1) << blk.nnb) - 1 : count_ones(m) >= 2
    h = zeros(N + 1); order = collect(1:N); parent = zeros(Int, N); fl = zeros(UInt32, N)
    for _ in 1:nrun
        randperm!(rng, order); fill!(parent, 0); copyto!(fl, blk.mask); first = N + 1
        for n in 1:N
            v = order[n]; parent[v] = -1; r = v
            for w in g.adj[v]
                parent[w] == 0 && continue
                rw = findroot!(parent, w); rw == r && continue
                if -parent[r] < -parent[rw]; r, rw = rw, r; end
                parent[r] += parent[rw]; parent[rw] = r; fl[r] |= fl[rw]
            end
            if need(fl[r]); first = n; break; end
        end
        h[first] += 1
    end
    h ./ nrun
end

Rblock(h, p) = (N = length(h) - 1; w = binom_weights(N, p); sum(w[n+1] * sum(h[1:n]) for n in 1:N))

function rg_study(gh, nrun)
    blocks, pg = prefecture_blocks(gh)
    b = sqrt(sum(nv(bl.sub) for bl in blocks) / length(blocks))
    println("\n=== くりこみ: 本州 $(sum(nv(bl.sub) for bl in blocks)) 市区町村 → $(length(blocks)) 都府県 (スケール因子 b ≈ ",
            @sprintf("%.2f", b), ") ===")
    println("  隣県数の分布: ", sort([bl.nnb for bl in blocks]))
    ps = collect(0.01:0.0025:0.99)
    out = Dict{Symbol,Vector{Float64}}()
    for rule in (:all, :two)
        hs = Vector{Vector{Float64}}(undef, length(blocks))
        Threads.@threads for k in eachindex(blocks)
            hs[k] = block_hist(blocks[k], rule; nrun, rng=Xoshiro(100 + k))
        end
        Rk = [[Rblock(h, p) for p in ps] for h in hs]
        R = mean(Rk); out[rule] = R
        d = R .- ps
        ks = findall(i -> sign(d[i]) != sign(d[i+1]) && 2 <= i <= length(d) - 3, 1:length(d)-1)
        isempty(ks) && @printf("  ルール %-4s: 0<p<1 に非自明な固定点なし（R(0.5) = %.3f）\n", rule, R[findfirst(>=(0.5), ps)])
        for i in ks
            pstar = ps[i] - d[i] * (ps[i+1] - ps[i]) / (d[i+1] - d[i])
            λ = (R[i+2] - R[i-1]) / (ps[i+2] - ps[i-1])
            @printf("  ルール %-4s: 固定点 p* = %.4f,  R'(p*) = %.3f,  ν = ln b / ln R' = %.3f\n",
                    rule, pstar, λ, log(b) / log(λ))
        end
        # 県ごとのばらつき: 各県の R_k(p)=1/2 となる p
        half = [crossing(ps, r, 0.5) for r in Rk]
        @printf("           県ごとの R_k=1/2 の p: 最小 %.3f (%s), 最大 %.3f (%s)\n",
                minimum(half), blocks[argmin(half)].code, maximum(half), blocks[argmax(half)].code)
    end

    # ---- 2つのスケールで「到達確率」を比べる。境界条件を揃えるため、
    #      両端の県（の全市区町村 / 県サイトそのもの）は最初から占有されているとする。
    forced_first(isA, isB) = () -> begin
        ends = findall(isA .| isB); rest = findall(.!(isA .| isB))
        (o, r) -> (o[1:length(ends)] = shuffle(r, ends); o[length(ends)+1:end] = shuffle(r, rest); o)
    end
    function forced_curve(g, isA, isB, ps; nrun)
        blk = simulate(g, isA, isB; nrun, makegen = forced_first(isA, isB))
        m = count(isA .| isB); M = nv(g) - m
        cdf = vec(mean(cumsum(blk.Span[1:blk.N, :], dims=1), dims=2))
        [sum(binom_weights(M, p)[k+1] * cdf[m+k] for k in 0:M) for p in ps]
    end
    ps2 = collect(0.05:0.005:0.995)
    pairs = (("青森↔山口", "02", "35"), ("新潟↔静岡", "15", "22"))
    println("\n  端の県を占有済みとしたときの到達確率 R=1/2 の p")
    println("    区間            市区町村   県グラフ   県グラフ∘ルールall   ∘ルールtwo")
    Rall(p) = Rblock_mean(out[:all], ps, p); Rtwo(p) = Rblock_mean(out[:two], ps, p)
    for (name, a, z) in pairs
        Rm = forced_curve(gh, startswith.(gh.codes, a), startswith.(gh.codes, z), ps2; nrun)
        Rp = forced_curve(pg, pg.codes .== a, pg.codes .== z, ps2; nrun=4nrun)
        interp(x, y, q) = (i = clamp(searchsortedlast(x, q), 1, length(x) - 1);
                           y[i] + (q - x[i]) * (y[i+1] - y[i]) / (x[i+1] - x[i]))
        Rp_all = [interp(ps2, Rp, Rall(p)) for p in ps2]; Rp_two = [interp(ps2, Rp, Rtwo(p)) for p in ps2]
        @printf("    %s     %.4f     %.4f       %.4f            %.4f\n", name,
                crossing(ps2, Rm, .5), crossing(ps2, Rp, .5), crossing(ps2, Rp_all, .5), crossing(ps2, Rp_two, .5))
        # 現象論的くりこみ: R_muni(p*) = R_pref(p*)
        d = Rm .- Rp
        for i in findall(i -> sign(d[i]) != sign(d[i+1]) && 2 <= i <= length(d) - 3, 1:length(d)-1)
            t = d[i] / (d[i] - d[i+1]); pstar = ps2[i] + t * (ps2[i+1] - ps2[i])
            sm = (Rm[i+2] - Rm[i-1]) / (ps2[i+2] - ps2[i-1]); sp = (Rp[i+2] - Rp[i-1]) / (ps2[i+2] - ps2[i-1])
            @printf("      曲線の交点（現象論的くりこみの固定点）p* = %.4f, R = %.3f, ν ≈ %.2f\n",
                    pstar, Rm[i] + t * (Rm[i+1] - Rm[i]), log(b) / log(sm / sp))
        end
        open(joinpath(@__DIR__, "rg_curves_$(a)_$(z).csv"), "w") do io
            println(io, "p,R_muni,R_pref,R_pref_of_Rall,R_pref_of_Rtwo")
            for k in eachindex(ps2)
                @printf(io, "%.3f,%.5f,%.5f,%.5f,%.5f\n", ps2[k], Rm[k], Rp[k], Rp_all[k], Rp_two[k])
            end
        end
    end
end

Rblock_mean(R, ps, p) = (i = clamp(searchsortedlast(ps, p), 1, length(ps) - 1);
                         R[i] + (p - ps[i]) * (R[i+1] - R[i]) / (ps[i+1] - ps[i]))

if abspath(PROGRAM_FILE) == @__FILE__
    nrun = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 100_000
    gh = honshu()
    rg_study(gh, nrun)
    correlated_study(gh, nrun)
end
