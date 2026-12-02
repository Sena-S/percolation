# 地図パーコレーション用のデータ（ブラウザで読む JSON）を TopoJSON から作る共通スクリプト
#
#   隣接: 詳細な TopoJSON で境界線（arc）を共有する区域の組
#   形  : 簡略化した TopoJSON から SVG パス（横幅 1000 の画面座標）
#   面積: 詳細な TopoJSON から靴ひも公式（proj で km 単位に投影してから）
#   端  : 最大の陸続き成分の外周を一周たどり、角の区域で区切って東西南北などに分ける
#
# 各国の設定（germany/build_data.jl, usa/build_data.jl）から build(cfg) を呼ぶ。
using JSON, Printf

"TopoJSON の arc を投影済みの座標列にする（量子化されていれば差分を戻す）"
function decode_arcs(topo, proj)
    tr = get(topo, "transform", nothing)
    map(topo["arcs"]) do a
        pts = Vector{NTuple{2,Float64}}(undef, length(a))
        x = 0.0; y = 0.0
        for (i, p) in enumerate(a)
            if tr === nothing
                pts[i] = proj(Float64(p[1]), Float64(p[2]))
            else
                x += p[1]; y += p[2]
                pts[i] = proj(x * tr["scale"][1] + tr["translate"][1], y * tr["scale"][2] + tr["translate"][2])
            end
        end
        pts
    end
end

geoms(topo, obj) = topo["objects"][obj === nothing ? first(keys(topo["objects"])) : obj]["geometries"]
polys(gm) = gm["type"] == "Polygon" ? [gm["arcs"]] : gm["arcs"]
ringpts(arcs, r) = (pts = NTuple{2,Float64}[];
    for a in r
        seg = a >= 0 ? arcs[a+1] : reverse(arcs[~a+1])
        append!(pts, isempty(pts) ? seg : seg[2:end])
    end; pts)
function ringarea(pts)
    s = 0.0
    for i in 1:length(pts)-1; s += pts[i][1] * pts[i+1][2] - pts[i+1][1] * pts[i][2]; end
    abs(s) / 2
end

function components(adj)
    n = length(adj); c = zeros(Int, n); k = 0
    for s in 1:n
        c[s] != 0 && continue
        k += 1; c[s] = k; st = [s]
        while !isempty(st)
            u = pop!(st)
            for w in adj[u]; c[w] == 0 && (c[w] = k; push!(st, w)); end
        end
    end
    c
end

"""
cfg のキー:
  detail, simple       : TopoJSON のパス（詳細 / 簡略化）, object: オブジェクト名（nothing なら先頭）
  id(gm)               : 区域の ID（nothing なら使わない）, name(gm, id): 区域の名前
  proj(x, y)           : 座標 → (km, km)（北が +y）
  region(id)           : 端に選べる地域（州・県）の番号 1..R, region_names
  units                : [(key, label, unit(id) -> 番号, names)] 粗視化の単位
  arcs                 : [(key, name, 角の区域ID1, 角の区域ID2)] 外周を角から角まで区切った区分
  presets              : [(label, sub, a, b)]  a, b は端のキー（"r<地域番号-1>" か arcs のキー）
  views                : [(key, label, [地域番号...])]（空なら全体）
  unit_name, unit_short, source, out
"""
function build(cfg)
    detail = JSON.parsefile(cfg.detail)
    darcs = decode_arcs(detail, cfg.proj)
    # ---- 区域と arc の対応
    ids = String[]; names = String[]; idx = Dict{String,Int}(); arcsets = Vector{Set{Int}}()
    own!(i, a::Integer) = push!(arcsets[i], a >= 0 ? a : ~a)
    own!(i, a::AbstractVector) = foreach(x -> own!(i, x), a)
    area = Float64[]
    for gm in geoms(detail, cfg.object)
        haskey(gm, "arcs") || continue
        id = cfg.id(gm); id === nothing && continue
        if !haskey(idx, id)
            push!(ids, id); push!(names, cfg.name(gm, id)); push!(arcsets, Set{Int}()); push!(area, 0.0)
            idx[id] = length(ids)
        end
        i = idx[id]; own!(i, gm["arcs"])
        k = hasproperty(cfg, :area_scale) ? cfg.area_scale(id) : 1.0    # 挿入図などで縮小された地域の補正
        for rs in polys(gm)
            area[i] += k * ringarea(ringpts(darcs, rs[1])) - sum(ringarea(ringpts(darcs, r)) for r in rs[2:end]; init=0.0)
        end
    end
    N = length(ids)
    owners = Dict{Int,Vector{Int}}()
    for (i, s) in enumerate(arcsets), a in s; push!(get!(owners, a, Int[]), i); end
    nbr = [Set{Int}() for _ in 1:N]
    for v in values(owners), i in v, j in v; i != j && push!(nbr[i], j); end
    adj = [sort!(collect(s)) for s in nbr]
    comp = components(adj)
    main = argmax(c -> count(==(c), comp), unique(comp))
    cen = map(arcsets) do s                                  # 区域の重心（境界点の平均で近似）
        sx = 0.0; sy = 0.0; n = 0
        for a in s, p in darcs[a+1]; sx += p[1]; sy += p[2]; n += 1; end
        (sx / n, sy / n)
    end
    @printf("%s: 区域 %d, 隣接 %d, 平均次数 %.2f, 最大成分 %d, 面積 %.0f km²\n", cfg.out, N,
            sum(length, adj) ÷ 2, sum(length, adj) / N, count(==(main), comp), sum(area))

    # ---- 外周: 最大成分の区域にしか属さない arc をつなぎ、いちばん大きな輪を外周とする
    bnd = [a for (a, v) in owners if length(v) == 1 && comp[v[1]] == main]
    key(p) = (round(p[1], digits=6), round(p[2], digits=6))
    at = Dict{NTuple{2,Float64},Vector{Int}}()
    for a in bnd, e in (darcs[a+1][1], darcs[a+1][end]); push!(get!(at, key(e), Int[]), a); end
    seen = Set{Int}(); best = Int[]; bestspan = -1.0
    for a in bnd
        a in seen && continue
        grp = Int[]; st = [a]; push!(seen, a)
        while !isempty(st)
            b = pop!(st); push!(grp, b)
            for e in (darcs[b+1][1], darcs[b+1][end]), c in at[key(e)]
                c in seen || (push!(seen, c); push!(st, c))
            end
        end
        xs = [p[1] for b in grp for p in darcs[b+1]]; ys = [p[2] for b in grp for p in darcs[b+1]]
        span = (maximum(xs) - minimum(xs)) + (maximum(ys) - minimum(ys))
        span > bestspan && (bestspan = span; best = grp)
    end
    # 外周の arc を一周たどる順に並べる（端点を共有する arc を順につなぐ）
    ring = Int[]; used = Set{Int}(); cur = best[1]; e = key(darcs[cur+1][end])
    while true
        push!(ring, cur); push!(used, cur)
        nxt = findfirst(c -> !(c in used), at[e])
        nxt === nothing && break
        c = at[e][nxt]
        e = key(darcs[c+1][1]) == e ? key(darcs[c+1][end]) : key(darcs[c+1][1])
        cur = c
    end
    @printf("  外周: arc %d 本のうち %d 本を一周たどれた\n", length(best), length(ring))
    site_of = [owners[a][1] for a in ring]
    # 角の区域が外周に現れる位置（複数あれば最初）
    pos(id) = (i = idx[id]; k = findfirst(==(i), site_of);
               k === nothing && error("角の区域 $(names[i]) が外周にない"); k)
    M = length(ring)
    ends = map(cfg.arcs) do (k, nm, ca, cb)
        a, b = pos(ca), pos(cb)
        others = [pos(c) for (_, _, x, y) in cfg.arcs for c in (x, y) if c != ca && c != cb]
        fwd(i, j) = i <= j ? (i:j) : vcat(i:M, 1:j)
        seg = fwd(a, b)
        any(o -> o in seg, others) && (seg = fwd(b, a))
        mem = sort(unique(site_of[seg]))
        @printf("  外周 %-4s %-34s %4d 区域\n", k, nm, length(mem))
        Dict("key" => k, "name" => nm, "members" => mem .- 1)
    end

    # ---- 形（SVG パス）: 簡略化版から
    simple = JSON.parsefile(cfg.simple)
    sarcs = decode_arcs(simple, cfg.proj)
    xs = [p[1] for a in sarcs for p in a]; ys = [p[2] for a in sarcs for p in a]
    x0, x1, y0, y1 = minimum(xs), maximum(xs), minimum(ys), maximum(ys)
    S = 1000 / (x1 - x0)
    scr(p) = ((p[1] - x0) * S, (y1 - p[2]) * S)
    function ringpath(r)
        pts = ringpts(sarcs, r); io = IOBuffer()
        q = scr(pts[1]); px, py = round(Int, 10q[1]), round(Int, 10q[2])
        print(io, "M", px / 10, " ", py / 10)
        for p in pts[2:end]
            q = scr(p); qx, qy = round(Int, 10q[1]), round(Int, 10q[2])
            (qx == px && qy == py) && continue
            print(io, "l", (qx - px) / 10, " ", (qy - py) / 10); px, py = qx, qy
        end
        print(io, "z"); String(take!(io))
    end
    paths = fill("", N); sown = Dict{Int,Set{String}}(); bbox = [fill(Inf, 2) fill(-Inf, 2)]
    sbox = Dict{Int,NTuple{4,Float64}}()
    for gm in geoms(simple, cfg.object)
        haskey(gm, "arcs") || continue
        id = cfg.id(gm); (id === nothing || !haskey(idx, id)) && continue
        i = idx[id]
        paths[i] *= join(ringpath(r) for rs in polys(gm) for r in rs)
        b = get(sbox, i, (Inf, Inf, -Inf, -Inf))
        for rs in polys(gm), r in rs, a in r, p in sarcs[(a >= 0 ? a : ~a)+1]
            q = scr(p); b = (min(b[1], q[1]), min(b[2], q[2]), max(b[3], q[1]), max(b[4], q[2]))
        end
        sbox[i] = b
        own2!(a::Integer) = push!(get!(sown, a >= 0 ? a : ~a, Set{String}()), id)
        own2!(a::AbstractVector) = foreach(own2!, a)
        own2!(gm["arcs"])
    end
    @printf("  形のない区域: %d\n", count(isempty, paths))
    # 境界線: 別のグループの区域どうしが共有する arc
    function border(grp)
        io = IOBuffer()
        for (a, s) in sown
            length(Set(grp(id) for id in s)) >= 2 || continue
            pts = sarcs[a+1]; q = scr(pts[1])
            print(io, "M", round(q[1], digits=1), " ", round(q[2], digits=1))
            for p in pts[2:end]; q = scr(p); print(io, "L", round(q[1], digits=1), " ", round(q[2], digits=1)); end
        end
        String(take!(io))
    end
    region = [cfg.region(id) for id in ids]
    units = map(cfg.units) do (k, lab, f, unames)
        of = [f(id) for id in ids]
        Dict("key" => k, "label" => lab, "names" => unames, "of" => of .- 1, "border" => border(f))
    end
    views = map(cfg.views) do (k, lab, regs)
        mem = isempty(regs) ? collect(1:N) : [i for i in 1:N if region[i] in regs && haskey(sbox, i)]
        b = reduce((u, v) -> (min(u[1], v[1]), min(u[2], v[2]), max(u[3], v[3]), max(u[4], v[4])), [sbox[i] for i in mem if haskey(sbox, i)])
        pad = 0.03 * max(b[3] - b[1], b[4] - b[2])
        Dict("key" => k, "label" => lab, "box" => round.([b[1] - pad, b[2] - pad, b[3] - b[1] + 2pad, b[4] - b[2] + 2pad], digits=1))
    end
    out = Dict(
        "source" => cfg.source, "width" => 1000, "height" => ceil(Int, (y1 - y0) * S),
        "unitName" => cfg.unit_name, "unitShort" => cfg.unit_short,
        "names" => names, "adj" => [a .- 1 for a in adj], "paths" => paths, "area" => round.(area, digits=3),
        "regions" => Dict("label" => cfg.region_label, "names" => cfg.region_names, "of" => region .- 1),
        "regionBorder" => border(id -> cfg.region(id)),
        "units" => units, "ends" => ends,
        "presets" => [Dict("label" => l, "sub" => s, "a" => a, "b" => b) for (l, s, a, b) in cfg.presets],
        "views" => views)
    open(cfg.out, "w") do io; JSON.json(io, out); end
    @printf("  書き出し %s  %.2f MB\n", cfg.out, filesize(cfg.out) / 1e6)
    (; ids, names, adj, comp, main, ends, region, idx)
end
