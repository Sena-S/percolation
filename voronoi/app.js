// ボロノイ分割のパーコレーション
//
// 単位正方形に母点を置き、d3-delaunay でボロノイ分割（正方形で切り取り）を作る。
// 2つの領域が「隣」になるのは、正方形の中で長さが正の境界を共有するとき。
// 正方格子にきっちり並べた場合は境界の長さが 0 の辺（4本が会う頂点）ができるので、
// 「角だけで接するのも隣」の設定では、その正方形の対角を2本とも隣にする。
// 各領域に一様乱数 u を割り当て、u < p を「塗られた」とする。
"use strict";

const $ = (id) => document.getElementById(id);
const st = { p: 0.5, layout: "random", jitter: 0, N: 2500, corner: false, seed: false, del: false, dual: true };
let G;                       // 現在の分割
let curves = [];             // 推定した曲線 [{label, thr: Float64Array(sorted)}]
const EPS = 1e-12;

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}

// ------------------------------------------------------------ 母点
function makePoints() {
  if (st.layout === "random") {
    const n = st.N, pts = new Float64Array(2 * n);
    for (let i = 0; i < 2 * n; i++) pts[i] = rand();
    return pts;
  }
  const m = Math.round(Math.sqrt(st.N)), n = m * m, pts = new Float64Array(2 * n), e = st.jitter;
  for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) {
    const k = a * m + b;
    pts[2 * k] = (b + 0.5 + e * (rand() - 0.5)) / m;
    pts[2 * k + 1] = (a + 0.5 + e * (rand() - 0.5)) / m;
  }
  return pts;
}

// 線分 (x0,y0)-(x1,y1) を単位正方形で切り取った長さ（Liang–Barsky）
function clipLen(x0, y0, x1, y1) {
  let t0 = 0, t1 = 1;
  const dx = x1 - x0, dy = y1 - y0;
  for (const [pp, q] of [[-dx, x0], [dx, 1 - x0], [-dy, y0], [dy, 1 - y0]]) {
    if (pp === 0) { if (q < 0) return 0; continue; }
    const r = q / pp;
    if (pp < 0) { if (r > t1) return 0; if (r > t0) t0 = r; }
    else { if (r < t0) return 0; if (r < t1) t1 = r; }
  }
  return (t1 - t0) * Math.hypot(dx, dy);
}

// ------------------------------------------------------------ 分割と隣接関係
// geometry=false なら描画用の形は作らない（推定のとき）
function build(pts, geometry = true) {
  const n = pts.length / 2;
  const d = new d3.Delaunay(pts);
  const v = d.voronoi([0, 0, 1, 1]);
  const { triangles, halfedges } = d, cc = v.circumcenters;
  const A = [], B = [];                      // 隣接ペア
  const quads = [];                          // 4本が会う頂点の位置
  let nEdgesPos = 0, nZero = 0;
  for (let e = 0; e < halfedges.length; e++) {
    const o = halfedges[e];
    if (o !== -1 && o < e) continue;         // 各辺を1回だけ
    const i = triangles[e], j = triangles[e % 3 === 2 ? e - 2 : e + 1];
    const t = Math.floor(e / 3);
    const x0 = cc[2 * t], y0 = cc[2 * t + 1];
    let len;
    if (o === -1) {                          // 凸包の辺: 外向きの半直線
      const xi = pts[2 * i], yi = pts[2 * i + 1], xj = pts[2 * j], yj = pts[2 * j + 1];
      let nx = yj - yi, ny = xi - xj;
      const k = triangles[e % 3 === 0 ? e + 2 : e - 1];
      if (nx * (pts[2 * k] - xi) + ny * (pts[2 * k + 1] - yi) > 0) { nx = -nx; ny = -ny; }
      len = clipLen(x0, y0, x0 + 1e3 * nx, y0 + 1e3 * ny);
    } else {
      const t2 = Math.floor(o / 3);
      const x1 = cc[2 * t2], y1 = cc[2 * t2 + 1];
      if (Math.hypot(x1 - x0, y1 - y0) < EPS) {          // 長さ 0: 4本が会う頂点
        if (x0 > 0 && x0 < 1 && y0 > 0 && y0 < 1) {
          nZero++;
          if (geometry) quads.push(x0, y0);
          if (st.corner) {
            const k = triangles[e % 3 === 0 ? e + 2 : e - 1], l = triangles[o % 3 === 0 ? o + 2 : o - 1];
            A.push(i, k); B.push(j, l);                  // 対角を2本とも
          }
        }
        continue;
      }
      len = clipLen(x0, y0, x1, y1);
    }
    if (len > EPS) { A.push(i); B.push(j); nEdgesPos++; }
  }
  // 隣接リスト（CSR）
  const deg = new Int32Array(n + 1);
  for (let k = 0; k < A.length; k++) { deg[A[k] + 1]++; deg[B[k] + 1]++; }
  for (let i = 0; i < n; i++) deg[i + 1] += deg[i];
  const adj = new Int32Array(deg[n]), fill = deg.slice(0, n);
  for (let k = 0; k < A.length; k++) { adj[fill[A[k]]++] = B[k]; adj[fill[B[k]]++] = A[k]; }
  // 端に接する領域
  const side = new Uint8Array(n);            // bit 1 左, 2 右, 4 上, 8 下
  let nTri = 0;
  for (let t = 0; t < triangles.length / 3; t++) { const x = cc[2 * t], y = cc[2 * t + 1]; if (x > 0 && x < 1 && y > 0 && y < 1) nTri++; }
  const g = { n, off: deg, adj, side, pts, nZero, nVert: nTri - nZero };
  if (geometry) { g.quads = quads; g.A = A; g.B = B; g.del = d; }
  for (let i = 0; i < n; i++) {
    const poly = v.cellPolygon(i);
    if (!poly) continue;
    let s = 0;
    for (const [x, y] of poly) {
      if (x < 1e-9) s |= 1; if (x > 1 - 1e-9) s |= 2; if (y < 1e-9) s |= 4; if (y > 1 - 1e-9) s |= 8;
    }
    side[i] = s;
  }
  return g;
}

// ------------------------------------------------------------ 解析
// 条件 ok(i) を満たす領域だけで、端 a の集合から端 b に届く領域の印
function crossing(g, ok, a, b) {
  const { n, off, adj, side } = g, mark = new Uint8Array(n), stack = [];
  for (let i = 0; i < n; i++) if ((side[i] & a) && ok(i)) { mark[i] = 1; stack.push(i); }
  while (stack.length) {
    const v = stack.pop();
    for (let k = off[v]; k < off[v + 1]; k++) { const w = adj[k]; if (!mark[w] && ok(w)) { mark[w] = 1; stack.push(w); } }
  }
  // b に届いた成分だけ残す
  const hit = new Uint8Array(n); let any = false;
  for (let i = 0; i < n; i++) if (mark[i] && (side[i] & b) && !hit[i]) {
    any = true; hit[i] = 1; stack.push(i);
    while (stack.length) {
      const v = stack.pop();
      for (let k = off[v]; k < off[v + 1]; k++) { const w = adj[k]; if (mark[w] && !hit[w]) { hit[w] = 1; stack.push(w); } }
    }
  }
  return { any, hit };
}

// 左右の横断が起きる p（領域を u の小さい順に足していき、左右が繋がった瞬間の u）
function threshold(g) {
  const n = g.n, u = new Float64Array(n);
  for (let i = 0; i < n; i++) u[i] = rand();
  const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => u[a] - u[b]);
  const par = new Int32Array(n + 2).map((_, i) => i), on = new Uint8Array(n);
  const find = (x) => { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
  const uni = (a, b) => { a = find(a); b = find(b); if (a !== b) par[a] = b; };
  const L = n, R = n + 1;
  for (const v of order) {
    on[v] = 1;
    if (g.side[v] & 1) uni(v, L); if (g.side[v] & 2) uni(v, R);
    for (let k = g.off[v]; k < g.off[v + 1]; k++) if (on[g.adj[k]]) uni(v, g.adj[k]);
    if (find(L) === find(R)) return u[v];
  }
  return 1;
}

// ------------------------------------------------------------ 描画
let pal;
function readPalette() { const css = getComputedStyle(document.documentElement); pal = (v) => css.getPropertyValue(v).trim(); }

const S = 900;
// 各ピクセルがどの領域に入るかを一度だけ求めておく（ボロノイ分割なので、いちばん近い母点を探すだけ）。
// p を動かすたびには、領域ごとの色をピクセルに書き込むだけで済む。
let idmap = null, edge = null, img = null, overlay = null;
function prepare() {
  const d = G.del;
  idmap = new Int32Array(S * S); edge = new Uint8Array(S * S);
  let hint = 0;
  for (let y = 0; y < S; y++) {
    let h = hint;
    for (let x = 0; x < S; x++) { h = d.find((x + 0.5) / S, (y + 0.5) / S, h); idmap[y * S + x] = h; if (x === 0) hint = h; }
  }
  for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) {
    const k = y * S + x, id = idmap[k];
    if ((x + 1 < S && idmap[k + 1] !== id) || (y + 1 < S && idmap[k + S] !== id)) edge[k] = 1;
  }
  img = $("map").getContext("2d").createImageData(S, S);
  // 重ね描き（隣どうしの線・母点・4本の頂点）は p によらないので別のキャンバスに描いておく
  overlay = document.createElement("canvas"); overlay.width = overlay.height = S;
  drawOverlay();
}
function drawOverlay() {
  const g = overlay.getContext("2d");
  g.clearRect(0, 0, S, S);
  if (st.del) {
    g.strokeStyle = pal("--ink"); g.globalAlpha = 0.45; g.lineWidth = G.n > 5000 ? 0.6 : 1; g.beginPath();
    for (let k = 0; k < G.A.length; k++) {
      const a = G.A[k], b = G.B[k];
      g.moveTo(G.pts[2 * a] * S, G.pts[2 * a + 1] * S); g.lineTo(G.pts[2 * b] * S, G.pts[2 * b + 1] * S);
    }
    g.stroke(); g.globalAlpha = 1;
  }
  if (st.seed) {
    const r = G.n > 5000 ? 1.4 : G.n > 1000 ? 2 : 3; g.fillStyle = pal("--ink"); g.beginPath();
    for (let i = 0; i < G.n; i++) { const x = G.pts[2 * i] * S, y = G.pts[2 * i + 1] * S; g.moveTo(x + r, y); g.arc(x, y, r, 0, 7); }
    g.fill();
  }
  if (G.quads.length && G.n <= 2600) {
    g.fillStyle = pal("--ink"); const r = G.n > 1000 ? 2.2 : 3.5; g.beginPath();
    for (let k = 0; k < G.quads.length; k += 2) { const x = G.quads[k] * S, y = G.quads[k + 1] * S; g.moveTo(x + r, y); g.arc(x, y, r, 0, 7); }
    g.fill();
  }
  g.fillStyle = pal("--span"); g.globalAlpha = 0.9;
  g.fillRect(0, 0, 5, S); g.fillRect(S - 5, 0, 5, S); g.globalAlpha = 1;
}
function rgba(hex) {                         // "#rrggbb" → ImageData 用の 32bit 値（リトルエンディアン）
  const v = parseInt(hex.replace("#", ""), 16);
  return (0xff000000 | ((v & 0xff) << 16) | (v & 0xff00) | ((v >> 16) & 0xff)) >>> 0;
}

function draw(a) {
  const g = $("map").getContext("2d"), p = st.p, u = G.u, n = G.n;
  const cE = rgba(pal("--empty")), cV = rgba(pal("--end")), cO = rgba(pal("--occ")), cS = rgba(pal("--span")), cB = rgba(pal("--panel"));
  const col = new Uint32Array(n);
  for (let i = 0; i < n; i++) col[i] = a.occ.hit[i] ? cS : u[i] < p ? cO : a.dual && a.vac.hit[i] ? cV : cE;
  const buf = new Uint32Array(img.data.buffer);
  for (let k = 0; k < S * S; k++) buf[k] = edge[k] ? cB : col[idmap[k]];
  g.putImageData(img, 0, 0);
  g.drawImage(overlay, 0, 0);
}

const COLORS = ["--span", "--big", "--area", "--ink", "--muted"];
const XMIN = 0.3, XMAX = 0.75;
function drawCurve() {
  const cv = $("curve"), g = cv.getContext("2d"), W = cv.width, H = cv.height;
  const L = 60, Rm = 20, Tm = 30, B = 50;
  const X = (v) => L + (v - XMIN) / (XMAX - XMIN) * (W - L - Rm), Y = (v) => H - B - v * (H - Tm - B);
  g.clearRect(0, 0, W, H);
  g.strokeStyle = pal("--line"); g.lineWidth = 1; g.strokeRect(X(XMIN), Y(1), X(XMAX) - X(XMIN), Y(0) - Y(1));
  g.fillStyle = pal("--muted"); g.font = "19px system-ui";
  for (let x = 0.3; x <= 0.751; x += 0.05) g.fillText(x.toFixed(2), X(x) - 18, H - 22);
  for (let y = 0; y <= 1.001; y += 0.25) g.fillText(y.toFixed(2), 6, Y(y) + 6);
  g.font = "italic 20px system-ui"; g.fillStyle = pal("--ink"); g.fillText("p", X(XMAX) - 12, H - 2);
  // 目印
  g.setLineDash([3, 4]); g.lineWidth = 1.5;
  for (const [x, lab, col] of [[0.5, "1/2", "--area"], [0.5927, "正方 0.593", "--ink"], [0.4073, "角も隣 0.407", "--muted"]]) {
    g.strokeStyle = pal(col); g.beginPath(); g.moveTo(X(x), Y(0)); g.lineTo(X(x), Y(1)); g.stroke();
    g.fillStyle = pal(col); g.font = "16px system-ui"; g.fillText(lab, X(x) + 4, Y(1) + 18 + (x < 0.45 ? 20 : x > 0.55 ? 40 : 0));
  }
  g.strokeStyle = pal("--line"); g.beginPath(); g.moveTo(X(XMIN), Y(0.5)); g.lineTo(X(XMAX), Y(0.5)); g.stroke();
  g.setLineDash([]);
  curves.forEach((c, k) => {
    g.strokeStyle = pal(COLORS[k % COLORS.length]); g.lineWidth = 3; g.beginPath();
    const m = c.thr.length;
    let first = true;
    for (let s = 0; s <= 300; s++) {
      const x = XMIN + (XMAX - XMIN) * s / 300;
      let lo = 0, hi = m; while (lo < hi) { const mid = (lo + hi) >> 1; if (c.thr[mid] <= x) lo = mid + 1; else hi = mid; }
      const y = lo / m;
      first ? g.moveTo(X(x), Y(y)) : g.lineTo(X(x), Y(y)); first = false;
    }
    g.stroke();
  });
  g.strokeStyle = pal("--span"); g.globalAlpha = 0.5; g.lineWidth = 1.5;
  if (st.p >= XMIN && st.p <= XMAX) { g.beginPath(); g.moveTo(X(st.p), Y(0)); g.lineTo(X(st.p), Y(1)); g.stroke(); }
  g.globalAlpha = 1;
  $("curve-legend").innerHTML = curves.map((c, k) =>
    `<li><i style="background:var(${COLORS[k % COLORS.length]})"></i>${c.label}：横断確率が 1/2 になる p ≈ <b>${c.median.toFixed(3)}</b></li>`).join("");
}

function update() {
  const p = st.p, u = G.u;
  const occ = crossing(G, (i) => u[i] < p, 1, 2);
  const vac = crossing(G, (i) => !(u[i] < p), 4, 8);
  const a = { occ, vac, dual: st.dual && !occ.any };
  $("pval").textContent = p.toFixed(3);
  const s = $("status");
  if (occ.any && vac.any) { s.className = "status both"; s.textContent = "両方起きました（4本の頂点で対角が交差）"; a.dual = st.dual; }
  else if (occ.any) { s.className = "status on"; s.textContent = "パーコレーション！ 左右が繋がりました"; }
  else if (vac.any) { s.className = "status dual"; s.textContent = "空の領域が上下に繋がり、左右を遮っています"; }
  else { s.className = "status none"; s.textContent = "どちらも起きていません（4本の頂点で対角が繋がらない）"; }
  draw(a); drawCurve();
}

function resample() { for (let i = 0; i < G.n; i++) G.u[i] = rand(); update(); }

function regen() {
  G = build(makePoints());
  G.u = new Float64Array(G.n);
  prepare();
  regenStats();
  resample();
}

function setSeg(id, val) { $(id).querySelectorAll("button").forEach((b) => b.classList.toggle("on", b.dataset.v === String(val))); }

function placeMark(m, x) { m.style.display = "block"; m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`; }

function label() {
  const lay = st.layout === "random" ? "ランダム" : `正方格子・ゆらぎ ${st.jitter * 100}%`;
  const n = st.layout === "random" ? st.N : Math.round(Math.sqrt(st.N)) ** 2;
  return `${lay}・${n.toLocaleString()} 領域${st.corner && st.layout === "grid" && st.jitter === 0 ? "・角も隣" : ""}`;
}

function estimate() {
  const M = 300, thr = [];
  const btn = $("estimate"); btn.disabled = true;
  const fixed = st.layout === "grid" && st.jitter === 0;
  const lab = label();
  const chunk = () => {
    const t0 = performance.now();
    while (thr.length < M && performance.now() - t0 < 40) thr.push(threshold(fixed ? G : build(makePoints(), false)));
    btn.textContent = `計算中… ${thr.length}/${M}`;
    if (thr.length < M) { setTimeout(chunk, 0); return; }
    btn.disabled = false; btn.textContent = "300回試して、横断確率の曲線を描く";
    const s = Float64Array.from(thr).sort();
    curves.push({ label: lab, thr: s, median: (s[M / 2 - 1] + s[M / 2]) / 2 });
    if (curves.length > 5) curves.shift();
    $("est-text").textContent = `「${lab}」：p = 1/2 での横断確率 ${(s.filter((x) => x <= 0.5).length / M).toFixed(2)}（±${(0.5 / Math.sqrt(M)).toFixed(2)}）`;
    drawCurve();
  };
  chunk();
}

function init() {
  readPalette();
  $("p").value = st.p;
  placeMark($("half-mark"), 0.5); placeMark($("sq-mark"), 0.5927);
  $("p").addEventListener("input", (e) => { st.p = +e.target.value; update(); });
  $("resample").addEventListener("click", resample);
  $("reseed").addEventListener("click", regen);
  $("to-half").addEventListener("click", () => { st.p = 0.5; $("p").value = 0.5; update(); });
  $("to-sq").addEventListener("click", () => { st.p = 0.5927; $("p").value = st.p; update(); });
  $("estimate").addEventListener("click", estimate);
  $("layout").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
    st.layout = b.dataset.v; setSeg("layout", st.layout); $("jitter-box").hidden = st.layout !== "grid"; regen();
  }));
  $("jitter").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => { st.jitter = +b.dataset.v; setSeg("jitter", b.dataset.v); regen(); }));
  $("nsel").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => { st.N = +b.dataset.v; setSeg("nsel", b.dataset.v); regen(); }));
  $("corner").addEventListener("change", (e) => { st.corner = e.target.checked; const u = G.u; G = Object.assign(build(G.pts), { u }); prepare(); regenStats(); update(); });
  $("show-seed").addEventListener("change", (e) => { st.seed = e.target.checked; drawOverlay(); update(); });
  $("show-del").addEventListener("change", (e) => { st.del = e.target.checked; drawOverlay(); update(); });
  $("show-dual").addEventListener("change", (e) => { st.dual = e.target.checked; update(); });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { readPalette(); drawOverlay(); update(); });
  regen();
}
function regenStats() {
  // 隣の数の平均は、正方形の端に接する領域を除いて数える（端の領域は隣が少ない）
  let sum = 0, cnt = 0;
  for (let i = 0; i < G.n; i++) if (!G.side[i]) { sum += G.off[i + 1] - G.off[i]; cnt++; }
  $("s-deg").textContent = cnt ? (sum / cnt).toFixed(2) : "–";
  $("s-quad").textContent = G.nZero ? `${G.nZero.toLocaleString()} / ${G.nVert.toLocaleString()} 個` : `0 / ${G.nVert.toLocaleString()} 個`;
  $("quad-legend").hidden = !G.quads.length || G.n > 2600;
}
init();
