# 本州で Cardy の公式（臨界パーコレーションの横断確率の等角不変性）を確かめる
#
# 1. 本州の海岸線（いちばん長い外周リング）を取り出し、各頂点がどの市区町村の岸かを記録する
# 2. 海岸線上に4つの角を取り、四辺形 (A, B, C, D) を作る（A と C が向かい合う）
# 3. 連続体: メルカトル図法（等角）で格子に描き、A で u=0、C で u=1、残りはノイマン条件で
#    ラプラス方程式を解く。コンダクタンス G から長方形の縦横比を決め、Cardy の公式で横断確率を予測
# 4. 離散: 市区町村を確率 1/2 で独立に塗り、A の岸の区域から C の岸の区域まで繋がる確率を測る
import json, sys, math
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
from scipy.special import ellipk, hyp2f1, gamma
from scipy.optimize import brentq

TOPO = "/home/claude/data/japan-topography/data/municipality/topojson/s0010/N03-21_210101_designated_city.json"
J = json.load(open("/home/claude/percolation/japan/data/japan.json"))
codes = J["codes"]; n = len(codes); cidx = {c: i for i, c in enumerate(codes)}
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)

# ---- 本州の連結成分
rows = [i for i, a in enumerate(J["adj"]) for _ in a]; cols = [j for a in J["adj"] for j in a]
Adj = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
_, lab = connected_components(Adj, directed=False)
aomori = next(i for i, c in enumerate(codes) if c.startswith("02"))
honshu = np.where(lab == lab[aomori])[0]; inH = np.zeros(n, bool); inH[honshu] = True
print("本州の市区町村", len(honshu))

# ---- トポロジー: 弧と所有者
T = json.load(open(TOPO)); sx, sy = T["transform"]["scale"]; tx, ty = T["transform"]["translate"]
arcs = []
for a in T["arcs"]:
    x = y = 0; pts = []
    for p in a: x += p[0]; y += p[1]; pts.append((x * sx + tx, y * sy + ty))
    arcs.append(pts)
owner = {}
def own(i, a):
    if isinstance(a, list):
        for b in a: own(i, b)
    else:
        owner.setdefault(a if a >= 0 else ~a, set()).add(i)
for gm in next(iter(T["objects"].values()))["geometries"]:
    c = gm["properties"].get("N03_007")
    if c is None or "arcs" not in gm or c not in cidx: continue
    own(cidx[c], gm["arcs"])
coast = [k for k, s in owner.items() if len(s) == 1 and inH[next(iter(s))]]
# 端点でつないでリングにする
from collections import defaultdict
ends = defaultdict(list)
key = lambda p: (round(p[0], 7), round(p[1], 7))
for k in coast: ends[key(arcs[k][0])].append(k); ends[key(arcs[k][-1])].append(k)
used = set(); rings = []
for k0 in coast:
    if k0 in used: continue
    ring = []; own_ = []; k = k0; start = key(arcs[k][0]); cur = start; ok = True
    while True:
        used.add(k)
        pts = arcs[k] if key(arcs[k][0]) == cur else arcs[k][::-1]
        ring += pts[:-1]; own_ += [next(iter(owner[k]))] * (len(pts) - 1)
        cur = key(pts[-1])
        if cur == start: break
        nxt = [m for m in ends[cur] if m not in used]
        if not nxt: ok = False; break
        k = nxt[0]
    if ok: rings.append((ring, own_))
rings.sort(key=lambda r: -len(r[0]))
ring, rown = rings[0]
ring = np.array(ring); rown = np.array(rown)
print("外周の頂点", len(ring), " 岸の市区町村", len(set(rown)), " 他のリング", [len(r[0]) for r in rings[1:6]])

# ---- メルカトル（等角）図法, km 単位
R = 6371.0
X = np.radians(ring[:, 0]) * R
Y = np.log(np.tan(np.pi / 4 + np.radians(ring[:, 1]) / 2)) * R
# 弧長に沿ったパラメータ
seg = np.hypot(np.diff(X, append=X[0]), np.diff(Y, append=Y[0])); s = np.concatenate([[0], np.cumsum(seg)[:-1]]); L = seg.sum()

# ---- 格子にラスタ化
H = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0     # 格子間隔 [km]（メルカトル上）
from matplotlib.path import Path
x0, x1, y0, y1 = X.min() - 2 * H, X.max() + 2 * H, Y.min() - 2 * H, Y.max() + 2 * H
nx, ny = int((x1 - x0) / H) + 1, int((y1 - y0) / H) + 1
gx, gy = np.meshgrid(x0 + H * np.arange(nx), y0 + H * np.arange(ny))
inside = Path(np.c_[X, Y]).contains_points(np.c_[gx.ravel(), gy.ravel()]).reshape(ny, nx)
# 主要な連結成分だけ（細い地峡で切れた小片を落とす）
from scipy.ndimage import label as nlabel, binary_dilation
lb, nl = nlabel(inside); big = np.argmax(np.bincount(lb.ravel())[1:]) + 1; inside = lb == big
idx = -np.ones((ny, nx), int); ids = np.argwhere(inside); idx[inside] = np.arange(len(ids))
N = len(ids); print(f"格子 {nx}x{ny}, 内部 {N} 点 (間隔 {H} km)")
# 境界の格子点 → いちばん近い外周の頂点
edge = inside & binary_dilation(~inside)
from scipy.spatial import cKDTree
tree = cKDTree(np.c_[X, Y])
eids = np.argwhere(edge); _, near = tree.query(np.c_[gx[edge], gy[edge]])
edge_s = s[near]                                        # 境界格子点の弧長位置
# ラプラシアン（ノイマン: 外へ出る辺は数えない）
r_, c_ = [], []
for dy, dx in [(0, 1), (1, 0)]:
    a = idx[: ny - dy, : nx - dx]; b = idx[dy:, dx:]; m = (a >= 0) & (b >= 0)
    r_.append(a[m]); c_.append(b[m])
ea = np.concatenate(r_); eb = np.concatenate(c_)
W = sparse.csr_matrix((np.ones(len(ea)), (ea, eb)), shape=(N, N)); W = W + W.T
Lap = sparse.diags(np.asarray(W.sum(1)).ravel()) - W
edge_id = idx[edge]

def arcmask(sv, a, b):                                  # 弧長 a→b（周期）に入るか
    return ((sv - a) % L) < ((b - a) % L)

def conductance(c):                                     # c = 4つの角の弧長（反時計回り順）
    A = edge_id[arcmask(edge_s, c[0], c[1])]; C = edge_id[arcmask(edge_s, c[2], c[3])]
    fix = np.zeros(N, bool); fix[A] = True; fix[C] = True
    val = np.zeros(N); val[C] = 1.0
    free = ~fix
    Lff = Lap[free][:, free]; rhs = -Lap[free][:, fix] @ val[fix]
    u = val.copy(); u[free] = spsolve(Lff.tocsc(), rhs)
    return float(u @ (Lap @ u))                         # = Σ (u_i - u_j)^2

K0 = 3 * gamma(2 / 3) / gamma(1 / 3) ** 2
def cardy_from_G(G):                                    # G = 高さ/幅（A と C が左右の辺）
    # 長方形 幅 2K(k), 高さ K'(k) → G = K'/(2K)
    f = lambda k: ellipk(1 - k * k) / (2 * ellipk(k * k)) - G
    k = brentq(f, 1e-15, 1 - 1e-15)
    eta = ((1 - k) / (1 + k)) ** 2
    return K0 * eta ** (1 / 3) * hyp2f1(1 / 3, 2 / 3, 4 / 3, eta)

assert abs(cardy_from_G(1.0) - 0.5) < 1e-9             # 正方形で 1/2

# ---- 離散: 岸の区域
vs = s                                                  # 頂点ごとの弧長
def members(a, b): return np.unique(rown[arcmask(vs, a, b)])

def crossprob(ii, jj, m, A, C, M):                      # 辺 (ii, jj) のグラフで A から C へ（p = 1/2）
    hit = 0
    for _ in range(M):
        occ = rng.random(m) < 0.5
        keep = occ[ii] & occ[jj]
        g = sparse.csr_matrix((np.ones(keep.sum()), (ii[keep], jj[keep])), shape=(m, m))
        _, lb_ = connected_components(g, directed=False)
        a = set(lb_[A[occ[A]]].tolist())
        if a and not a.isdisjoint(lb_[C[occ[C]]].tolist()): hit += 1
    return hit / M

sub = Adj[honshu][:, honshu]; pos = -np.ones(n, int); pos[honshu] = np.arange(len(honshu))
coo = sparse.triu(sub).tocoo(); RI, RJ = coo.row, coo.col
def discrete(c, M):
    A = pos[members(c[0], c[1])]; C = pos[members(c[2], c[3])]
    return crossprob(RI, RJ, len(honshu), A, C, M), len(A), len(C)

# ---- 対照実験: 同じ本州の形の中に一様ランダムな母点を置いたボロノイ分割（格子上で作る）
def voronoi_graph(m, seeds=None):
    if seeds is None: seeds = ids[rng.choice(N, m, replace=False)] + rng.random((m, 2)) - 0.5
    _, own = cKDTree(seeds).query(ids.astype(float))     # 各格子点の領域
    a = own[ea]; b = own[eb]; d = a != b
    # 隣接はドロネー三角形分割の辺から取る（双対のボロノイ辺 = 外心どうしを結ぶ線分のどこかが本州の内側にあれば隣）。
    # 格子の画素の隣り合いから取ると、細い領域をまたいだ偽の辺や、短い境界の取りこぼしが出る。
    P = []
    from scipy.spatial import Delaunay
    D = Delaunay(seeds); tri = D.simplices; nb = D.neighbors
    def cc(t):
        p = seeds[tri[t]]; ax, ay = p[:, 0, 0], p[:, 0, 1]; bx, by = p[:, 1, 0], p[:, 1, 1]; cx, cy = p[:, 2, 0], p[:, 2, 1]
        dd = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
        ux = ((ax**2 + ay**2) * (by - cy) + (bx**2 + by**2) * (cy - ay) + (cx**2 + cy**2) * (ay - by)) / dd
        uy = ((ax**2 + ay**2) * (cx - bx) + (bx**2 + by**2) * (ax - cx) + (cx**2 + cy**2) * (bx - ax)) / dd
        return np.c_[ux, uy]
    C0 = cc(np.arange(len(tri)))
    def ins(q):
        r = np.rint(q[:, 0]).astype(int); c = np.rint(q[:, 1]).astype(int)
        ok = (r >= 0) & (r < ny) & (c >= 0) & (c < nx); out = np.zeros(len(q), bool)
        out[ok] = inside[r[ok], c[ok]]; return out
    for k in range(3):
        t2 = nb[:, k]; m = t2 > tri.shape[0] * 0 - 1
        t1 = np.where(m)[0]; t2 = t2[m]
        q0 = C0[t1]; q1 = C0[t2]
        keep = np.zeros(len(q0), bool)
        for w in np.linspace(0, 1, 9): keep |= ins(q0 + w * (q1 - q0))
        i = tri[t1, (k + 1) % 3]; j = tri[t1, (k + 2) % 3]
        P.append(np.c_[np.minimum(i, j), np.maximum(i, j)][keep])
    pr = np.unique(np.vstack(P), axis=0)
    return pr[:, 0], pr[:, 1], own
def vdiscrete(vg, c, m, M):
    ii, jj, own = vg
    A = np.unique(own[edge_id[arcmask(edge_s, c[0], c[1])]]); C = np.unique(own[edge_id[arcmask(edge_s, c[2], c[3])]])
    return crossprob(ii, jj, m, A, C, M)

if __name__ == "__main__":
    out = []
    # 向きを確認（反時計回りにする）
    area = 0.5 * np.sum(X * np.roll(Y, -1) - np.roll(X, -1) * Y)
    print("向き", "反時計" if area > 0 else "時計", f" 周長 {L:.0f} km")
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 30
    M = 3000
    for t in range(trials):
        while True:
            c = np.sort(rng.random(4) * L)
            gaps = np.diff(np.r_[c, c[0] + L])
            if gaps.min() > 0.06 * L: break
        G = conductance(c); pred = cardy_from_G(G)
        meas, na, nc = discrete(c, M)
        v1 = vdiscrete(voronoi_graph(len(honshu)), c, len(honshu), M)
        v2 = vdiscrete(voronoi_graph(8000), c, 8000, M)
        v3 = vdiscrete(voronoi_graph(30000), c, 30000, M // 3)
        out.append((pred, meas, v1, v2, v3, G, na, nc))
        print(f"{t:2d} G={G:6.3f} Cardy={pred:.3f} 市区町村={meas:.3f} ボロノイ1173={v1:.3f} ボロノイ8000={v2:.3f} ボロノイ30000={v3:.3f}", flush=True)
    np.save(f"/home/claude/percolation/analysis/results/cardy_honshu_{H}.npy", np.array(out))
