# 凸性の効果を切り分ける: 実際の市区町村 / 市区町村の重心から作ったボロノイ（配置と密度は同じで凸）/ 一様ボロノイ
import sys, re, math
sys.argv = ["x", "11", "1.0", "0"]
exec(open("/home/claude/percolation/analysis/cardy_honshu.py").read().split('if __name__ == "__main__":')[0])
LON0, LAT1, KK = 122.9, 45.6, math.cos(math.radians(37.0)); SS = 1000 / ((148.9 - LON0) * KK)
def parea(p): x, y = p[:, 0], p[:, 1]; return 0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
cent = []
for i in honshu:
    A = 0; cx = cy = 0
    for sub in re.findall(r"M[^M]+", J["paths"][i]):
        nums = list(map(float, re.findall(r"-?\d+\.?\d*", sub)))
        p = np.cumsum(np.array(list(zip(nums[0::2], nums[1::2]))), axis=0)
        if len(p) < 3: continue
        a = parea(p); x, y = p[:, 0], p[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); cr = x * y2 - x2 * y
        A += a; cx += ((x + x2) * cr).sum() / 6; cy += ((y + y2) * cr).sum() / 6
    if abs(A) < 1e-9: cent.append((np.nan, np.nan)); continue
    lon = cx / A / (KK * SS) + LON0; lat = LAT1 - cy / A / SS
    Xm = math.radians(lon) * 6371; Ym = math.log(math.tan(math.pi / 4 + math.radians(lat) / 2)) * 6371
    cent.append(((Ym - y0) / H, (Xm - x0) / H))                   # (行, 列)
cent = np.array(cent)
for k in np.where(np.isnan(cent[:, 0]))[0]:                    # 形のない区域は隣の重心の平均
    nb = [pos[j] for j in J["adj"][honshu[k]] if pos[j] >= 0 and not np.isnan(cent[pos[j], 0])]
    cent[k] = cent[nb].mean(0); print("形なし:", J["names"][honshu[k]])
VC = voronoi_graph(len(honshu), cent)
print("重心ボロノイ 辺", len(VC[0]), " 市区町村 辺", len(RI))
qr = np.random.default_rng(2024); M = 3000; res = []
for t in range(20):
    while True:
        c = np.sort(qr.random(4) * L); gaps = np.diff(np.r_[c, c[0] + L])
        if gaps.min() > 0.06 * L: break
    pred = cardy_from_G(conductance(c))
    real = discrete(c, M)[0]
    vc = vdiscrete(VC, c, len(honshu), M)
    vp = [vdiscrete(voronoi_graph(len(honshu)), c, len(honshu), 1500) for _ in range(4)]
    res.append([pred, real, vc] + vp)
    print(f"{t:2d} Cardy={pred:.3f} 市区町村={real:.3f} 重心ボロノイ={vc:.3f} 一様ボロノイ={' '.join(f'{v:.3f}' for v in vp)}", flush=True)
r = np.array(res); np.save("/home/claude/percolation/analysis/results/cardy_convex.npy", r)
rms = lambda k: np.sqrt(((r[:, k] - r[:, 0]) ** 2).mean())
print("RMS 市区町村", rms(1).round(4), " 重心ボロノイ", rms(2).round(4), " 一様ボロノイ(各回)", [rms(k).round(4) for k in range(3, 7)])
