# 臨界指数の普遍性チェック: 有限サイズスケーリング ⟨S_max⟩ ∝ N^(d_f/d)
#   2次元パーコレーションなら d_f/d = (91/48)/2 = 91/96 ≈ 0.948
#   本州グラフの中で、いくつかの中心からグラフ距離 r の「球」を切り出して大きさ N を変える。
#   比較対照として三角格子の六角形領域（同じ手順）も計算する。
include(joinpath(@__DIR__, "correlated_rg.jl"))

function ball(g, s, r)
    dist = fill(-1, nv(g)); dist[s] = 0; q = [s]; h = 1
    while h <= length(q)
        u = q[h]; h += 1
        dist[u] >= r && continue
        for w in g.adj[u]
            dist[w] < 0 && (dist[w] = dist[u] + 1; push!(q, w))
        end
    end
    sort!(q)
end

function triangular(L)                       # 菱形の三角格子（あとで球を切り出す）
    id(x, y) = (y - 1) * L + x
    adj = [Int32[] for _ in 1:L^2]
    for y in 1:L, x in 1:L, (dx, dy) in ((1, 0), (0, 1), (-1, 1))
        x2, y2 = x + dx, y + dy
        (1 <= x2 <= L && 1 <= y2 <= L) || continue
        push!(adj[id(x, y)], id(x2, y2)); push!(adj[id(x2, y2)], id(x, y))
    end
    MuniGraph(string.(1:L^2), string.(1:L^2), adj)
end

"部分グラフ群で、占有率 p（占有数固定）での ⟨S_max⟩ を測り、log-log の傾きを返す"
function fss(subs, p, makegen_of; nrun, label)
    pts = Tuple{Float64,Float64}[]
    for sub in subs
        N = nv(sub); N < 30 && continue
        none = falses(N)
        blk = simulate(sub, none, none; nrun, nblock=4, makegen = makegen_of(sub))
        push!(pts, (log(N), log(mean(blk.Smax[round(Int, p * N), :]))))
    end
    X = first.(pts); Y = last.(pts)
    A = [ones(length(X)) X]; c = A \ Y
    res = Y - A * c; se = sqrt(sum(abs2, res) / (length(X) - 2) / sum(abs2, X .- mean(X)))
    @printf("  %-34s p=%.3f  d_f/d = %.3f ± %.3f  （N = %d〜%d, %d 点）\n",
            label, p, c[2], se, round(Int, exp(minimum(X))), round(Int, exp(maximum(X))), length(X))
    c[2]
end

function main_exponents(nrun)
    gh = honshu()
    centers = ["長野県松本市", "福島県郡山市", "岐阜県高山市", "岡山県真庭市", "群馬県沼田市", "京都府南丹市"]
    cs = [findfirst(==(c), gh.names) for c in centers]
    subs = [induced_subgraph(gh, ball(gh, c, r)) for c in cs for r in 2:9]
    tri = triangular(61); ct = 30 * 61 + 31
    tsubs = [induced_subgraph(tri, ball(tri, ct, r)) for r in 3:2:29]
    indep = g -> (() -> ((o, r) -> randperm!(r, o)))
    println("期待値（2次元パーコレーション）: d_f/d = 91/96 = 0.948")
    fss(tsubs, 0.5, indep; nrun, label="対照: 三角格子（厳密 p_c=1/2）")
    fss(subs, 0.5, indep; nrun, label="本州・独立")
    # 球の半径で分けて、小さいスケール（格子の不規則さの補正）と大きいスケール（海岸で切れる）を比べる
    fss([induced_subgraph(gh, ball(gh, c, r)) for c in cs for r in 2:5], 0.5, indep; nrun, label="本州・独立 r≤5")
    fss([induced_subgraph(gh, ball(gh, c, r)) for c in cs for r in 6:9], 0.5, indep; nrun, label="本州・独立 r≥6")
    for t in (3, 10)
        fss(subs, 0.5, g -> field_order!(g, t); nrun, label="本州・ガウス場 t=$t")
        fss(tsubs, 0.5, g -> field_order!(g, t); nrun, label="三角格子・ガウス場 t=$t")
    end
    for (ℓ, p) in ((10, 0.356),)
        fss(subs, p, g -> traveler_order!(g, ℓ); nrun, label="本州・旅行者 ℓ=$ℓ（p_c は概算）")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_exponents(length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 20_000)
end
