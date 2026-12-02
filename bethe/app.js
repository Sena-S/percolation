// ベーテ格子（分岐する木）のパーコレーション
//
// 根からは z 本、ほかの点からは z−1 本の枝が出る木を、深さ D まで作る。
// 各点に一様乱数 u を割り当て、u < p を「塗られた」とする（根は出発点なので常に塗られているとみなす）。
// 根から塗られた点だけをたどって、いちばん外側の世代（葉）まで行けるかを見る。
// 理論: 高さ h（葉が 0）の点が「塗られていて、自分の枝の先の葉まで繋がっている」確率 R_h は
//       R_0 = p,  R_{h+1} = p[1 − (1 − R_h)^{z−1}]
//       根から葉まで繋がる確率 = 1 − (1 − R_{D−1})^z
"use strict";

const $ = (id) => document.getElementById(id);
const MAXD = { 3: 10, 4: 7, 5: 6 };              // 点の数が数千で収まる深さ
const st = { p: 0.55, z: 3, D: 9 };
let T;                                           // 木: { n, par, gen, kids, x, y, u }
let estPts = [];                                 // 推定した点 [p, 実測確率]

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}

// ------------------------------------------------------------ 木の構築と配置
function buildTree(z, D) {
  const par = [-1], gen = [0], kids = [[]];
  let front = [0];
  for (let g = 1; g <= D; g++) {
    const next = [];
    for (const v of front) {
      const k = g === 1 ? z : z - 1;
      for (let c = 0; c < k; c++) {
        const i = par.length; par.push(v); gen.push(g); kids.push([]); kids[v].push(i); next.push(i);
      }
    }
    front = next;
  }
  const n = par.length;
  // 葉を円周に等間隔に並べ、内側の点は子の角度の平均に置く
  const ang = new Float64Array(n);
  front.forEach((v, k) => { ang[v] = 2 * Math.PI * (k + 0.5) / front.length; });
  for (let i = n - 1; i >= 0; i--) if (kids[i].length) ang[i] = kids[i].reduce((s, c) => s + ang[c], 0) / kids[i].length;
  const x = new Float64Array(n), y = new Float64Array(n);
  for (let i = 0; i < n; i++) { const r = gen[i] / D; x[i] = r * Math.cos(ang[i]); y[i] = r * Math.sin(ang[i]); }
  return { n, par, gen, kids, x, y, u: new Float64Array(n), leaves: front };
}

function resample() { for (let i = 0; i < T.n; i++) T.u[i] = rand(); T.u[0] = 0; update(); }

// ------------------------------------------------------------ 理論
const f = (R, p, z) => p * (1 - (1 - R) ** (z - 1));
function theoryReach(p, z, D) {                   // 深さ D の木で根から葉まで繋がる確率
  let R = p;
  for (let h = 1; h < D; h++) R = f(R, p, z);
  return 1 - (1 - R) ** z;
}
function fixedR(p, z) {                           // 0 でない固定点（なければ 0）
  if (p * (z - 1) <= 1) return 0;                 // p ≤ p_c では 0 だけ（臨界点のすぐ近くは収束が遅いので先に判定）
  let R = 1;
  for (let k = 0; k < 2000; k++) R = f(R, p, z);
  return R < 1e-9 ? 0 : R;
}
const Pinf = (p, z) => 1 - (1 - fixedR(p, z)) ** z;

// ------------------------------------------------------------ 1サンプルの解析
function analyze(p, u = T.u) {
  const { n, gen, kids } = T, D = st.D;
  const occ = (i) => u[i] < p;
  // 根のクラスタ
  const inC = new Uint8Array(n); let size = 0, maxg = 0;
  const stack = [0]; inC[0] = 1;
  while (stack.length) {
    const v = stack.pop(); size++; maxg = Math.max(maxg, gen[v]);
    for (const c of kids[v]) if (occ(c)) { inC[c] = 1; stack.push(c); }
  }
  // 各点が「塗られていて、自分の枝の先の葉まで繋がっている」か（葉から順に）
  const conn = new Uint8Array(n);
  const cnt = new Float64Array(D + 1), tot = new Float64Array(D + 1);
  for (let i = n - 1; i >= 1; i--) {
    conn[i] = occ(i) && (gen[i] === D || kids[i].some((c) => conn[c])) ? 1 : 0;
    const h = D - gen[i]; cnt[h] += conn[i]; tot[h]++;
  }
  const Rk = Array.from({ length: D }, (_, h) => cnt[h] / tot[h]);   // 高さ h = 0..D−1 の実測
  return { inC, size, maxg, reach: maxg === D, Rk };
}

// ------------------------------------------------------------ 描画
let pal;
function readPalette() {
  const css = getComputedStyle(document.documentElement);
  pal = (v) => css.getPropertyValue(v).trim();
}

function drawTree(a) {
  const cv = $("tree"), g = cv.getContext("2d"), W = cv.width, H = cv.height;
  const cx = W / 2, cy = H / 2, R = W / 2 - 14, p = st.p;
  const { n, par, x, y, u } = T;
  g.clearRect(0, 0, W, H);
  const lw = Math.max(0.6, 3.2 - 0.25 * st.D);
  const groups = [[pal("--line"), lw * 0.7, (i) => !(u[i] < p && u[par[i]] < p)],
                  [pal("--occ"), lw, (i) => u[i] < p && u[par[i]] < p && !a.inC[i]],
                  [pal("--span"), lw * 1.6, (i) => a.inC[i]]];
  for (const [col, w, sel] of groups) {
    g.strokeStyle = col; g.lineWidth = w; g.beginPath();
    for (let i = 1; i < n; i++) if (sel(i)) { const j = par[i]; g.moveTo(cx + R * x[j], cy + R * y[j]); g.lineTo(cx + R * x[i], cy + R * y[i]); }
    g.stroke();
  }
  const rad = Math.max(1.2, 7 - 0.6 * st.D);
  const dots = [[pal("--empty"), (i) => !(u[i] < p)], [pal("--occ"), (i) => u[i] < p && !a.inC[i]], [pal("--span"), (i) => a.inC[i]]];
  for (const [col, sel] of dots) {
    g.fillStyle = col; g.beginPath();
    for (let i = 0; i < n; i++) if (sel(i)) { g.moveTo(cx + R * x[i] + rad, cy + R * y[i]); g.arc(cx + R * x[i], cy + R * y[i], rad, 0, 7); }
    g.fill();
  }
  g.strokeStyle = pal("--ink"); g.lineWidth = 2; g.beginPath(); g.arc(cx, cy, rad + 4, 0, 7); g.stroke();   // 根
  if (a.reach) { g.strokeStyle = pal("--span"); g.globalAlpha = 0.25; g.lineWidth = 6; g.beginPath(); g.arc(cx, cy, R + 6, 0, 7); g.stroke(); g.globalAlpha = 1; }
}

function axes(g, W, H, xl, yl) {
  const L = 58, Rm = 20, Tm = 34, B = 46;
  const X = (v) => L + v * (W - L - Rm), Y = (v) => H - B - v * (H - Tm - B);
  g.clearRect(0, 0, W, H);
  g.strokeStyle = pal("--line"); g.lineWidth = 1; g.strokeRect(X(0), Y(1), X(1) - X(0), Y(0) - Y(1));
  g.fillStyle = pal("--muted"); g.font = "17px system-ui";
  for (let k = 0; k <= 10; k += 2) { g.fillText((k / 10).toFixed(1), X(k / 10) - 12, H - 20); g.fillText((k / 10).toFixed(1), 10, Y(k / 10) + 6); }
  g.font = "italic 18px system-ui"; g.fillStyle = pal("--ink");
  g.fillText(xl, X(1) - g.measureText(xl).width, H - 2); g.fillText(yl, X(0), Tm - 10);
  return { X, Y };
}

function drawFlow(a) {
  const cv = $("flow"), g = cv.getContext("2d"), p = st.p, z = st.z;
  const { X, Y } = axes(g, cv.width, cv.height, "R", "R'");
  g.setLineDash([4, 4]); g.strokeStyle = pal("--muted");
  g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(1), Y(1)); g.stroke(); g.setLineDash([]);
  g.strokeStyle = pal("--big"); g.lineWidth = 2.5; g.beginPath();
  for (let k = 0; k <= 200; k++) { const R = k / 200; k ? g.lineTo(X(R), Y(f(R, p, z))) : g.moveTo(X(R), Y(f(R, p, z))); }
  g.stroke();
  // 階段: 葉 R_0 = p から D−1 回
  g.strokeStyle = pal("--span"); g.lineWidth = 2; g.beginPath();
  let R = p; g.moveTo(X(R), Y(0));
  for (let h = 1; h < st.D; h++) { const R2 = f(R, p, z); g.lineTo(X(R), Y(R2)); g.lineTo(X(R2), Y(R2)); R = R2; }
  g.stroke();
  // 固定点
  const Rs = fixedR(p, z);
  g.fillStyle = pal("--ink");
  g.beginPath(); g.arc(X(0), Y(0), 4.5, 0, 7); g.fill();
  if (Rs > 0) { g.beginPath(); g.arc(X(Rs), Y(Rs), 5.5, 0, 7); g.fill(); g.fillText("R*", X(Rs) + 8, Y(Rs) + 14); }
  // 実測（高さ h の点の割合を対角線上に）
  g.font = "16px system-ui";
  a.Rk.forEach((r, h) => {
    g.fillStyle = pal("--span"); g.beginPath(); g.arc(X(r), Y(r), 4, 0, 7); g.fill();
    if (h === 0 || h === a.Rk.length - 1) { g.fillStyle = pal("--ink"); g.fillText(h === 0 ? "葉" : "根の子", X(r) + 6, Y(r) - 6); }
  });
  g.fillStyle = pal("--muted"); g.font = "17px system-ui";
  g.fillText(`傾き p(z−1) = ${(p * (z - 1)).toFixed(2)}`, X(0.03), Y(0.93));
}

function drawCurve() {
  const cv = $("curve"), g = cv.getContext("2d"), z = st.z;
  const { X, Y } = axes(g, cv.width, cv.height, "p", "繋がる確率");
  const pc = 1 / (z - 1);
  g.strokeStyle = pal("--area"); g.setLineDash([2, 3]); g.lineWidth = 1.5;
  g.beginPath(); g.moveTo(X(pc), Y(0)); g.lineTo(X(pc), Y(1)); g.stroke(); g.setLineDash([]);
  g.strokeStyle = pal("--ink"); g.lineWidth = 3; g.beginPath();
  for (let k = 0; k <= 300; k++) { const p = k / 300; k ? g.lineTo(X(p), Y(Pinf(p, z))) : g.moveTo(X(p), Y(Pinf(p, z))); }
  g.stroke();
  g.strokeStyle = pal("--big"); g.lineWidth = 1.5; g.beginPath();
  for (let k = 0; k <= 300; k++) { const p = k / 300; k ? g.lineTo(X(p), Y(theoryReach(p, z, st.D))) : g.moveTo(X(p), Y(theoryReach(p, z, st.D))); }
  g.stroke();
  g.strokeStyle = pal("--span"); g.lineWidth = 1.5;
  g.beginPath(); g.moveTo(X(st.p), Y(0)); g.lineTo(X(st.p), Y(1)); g.stroke();
  g.fillStyle = pal("--span");
  for (const [p, r] of estPts) { g.beginPath(); g.arc(X(p), Y(r), 4.5, 0, 7); g.fill(); }
  g.fillStyle = pal("--muted"); g.font = "17px system-ui";
  g.fillText(`深さ ${st.D}`, X(0.03), Y(0.93)); g.fillText("無限に深い木", X(0.03), Y(0.85));
  g.strokeStyle = pal("--big"); g.lineWidth = 1.5; g.beginPath(); g.moveTo(X(0.3), Y(0.94)); g.lineTo(X(0.37), Y(0.94)); g.stroke();
  g.strokeStyle = pal("--ink"); g.lineWidth = 3; g.beginPath(); g.moveTo(X(0.3), Y(0.86)); g.lineTo(X(0.37), Y(0.86)); g.stroke();
}

function update() {
  const a = analyze(st.p);
  $("pval").textContent = st.p.toFixed(3);
  const s = $("status");
  if (a.reach) { s.className = "status on"; s.textContent = "パーコレーション！ 根から外周まで繋がりました"; }
  else { s.className = "status"; s.textContent = `外周まで届いていません（${a.maxg} 世代目まで）`; }
  $("s-size").textContent = `${a.size} / ${T.n}`;
  $("s-depth").textContent = `${a.maxg} / ${st.D}`;
  drawTree(a); drawFlow(a); drawCurve();
}

function placeMark(m, x) { m.style.display = "block"; m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`; }

function rebuild() {
  const max = MAXD[st.z];
  $("depth").max = max; if (st.D > max) st.D = max;
  $("depth").value = st.D; $("depth-val").textContent = st.D;
  T = buildTree(st.z, st.D);
  const pc = 1 / (st.z - 1);
  $("pc-val").textContent = st.z === 3 ? "1/2" : `1/${st.z - 1} ≈ ${pc.toFixed(3)}`;
  placeMark($("pc-mark"), pc);
  $("node-count").textContent = `点の数 ${T.n.toLocaleString()}（外周の葉 ${T.leaves.length.toLocaleString()}）。外周の点が全体の ${(100 * T.leaves.length / T.n).toFixed(0)}% を占めるのが、ベーテ格子の特徴です。`;
  estPts = []; $("est-text").textContent = "";
  resample();
}

let sweeping = false;
function sweep() {
  if (sweeping) { sweeping = false; return; }
  sweeping = true; $("sweep").textContent = "■ 止める";
  let p = 0;
  const step = () => {
    if (!sweeping) { $("sweep").textContent = "▶ 0→1 を再生"; return; }
    p = Math.min(1, p + 0.003); st.p = p; $("p").value = p; update();
    if (p >= 1) { sweeping = false; $("sweep").textContent = "▶ 0→1 を再生"; return; }
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

function estimate() {
  const M = 2000, u = new Float64Array(T.n); let hit = 0, k = 0;
  const btn = $("estimate"); btn.disabled = true;
  const chunk = () => {
    const t0 = performance.now();
    while (k < M && performance.now() - t0 < 30) {
      for (let i = 0; i < T.n; i++) u[i] = rand(); u[0] = 0;
      if (analyze(st.p, u).reach) hit++;
      k++;
    }
    btn.textContent = `計算中… ${k}/${M}`;
    if (k < M) { setTimeout(chunk, 0); return; }
    btn.disabled = false; btn.textContent = "2000回試して、外周まで届く確率を測る";
    const r = hit / M, th = theoryReach(st.p, st.z, st.D);
    estPts.push([st.p, r]);
    $("est-text").textContent = `p = ${st.p.toFixed(3)}：実測 ${r.toFixed(3)} ± ${Math.sqrt(r * (1 - r) / M).toFixed(3)}、理論（深さ ${st.D}）${th.toFixed(3)}、無限に深い木 ${Pinf(st.p, st.z).toFixed(3)}`;
    update();
  };
  chunk();
}

function init() {
  readPalette();
  $("p").value = st.p;
  $("p").addEventListener("input", (e) => { st.p = +e.target.value; update(); });
  $("resample").addEventListener("click", resample);
  $("sweep").addEventListener("click", sweep);
  $("to-pc").addEventListener("click", () => { st.p = 1 / (st.z - 1); $("p").value = st.p; update(); });
  $("to-half").addEventListener("click", () => { st.p = 0.5; $("p").value = 0.5; update(); });
  $("estimate").addEventListener("click", estimate);
  $("depth").addEventListener("input", (e) => { st.D = +e.target.value; $("depth-val").textContent = st.D; rebuild(); });
  $("zsel").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
    st.z = +b.dataset.v;
    $("zsel").querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
    st.D = Math.min(st.D, MAXD[st.z]); rebuild();
  }));
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { readPalette(); update(); });
  rebuild();
}
init();
