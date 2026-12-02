// 地図パーコレーション（日本・ドイツ・米国で共通）
//
// 国ごとの data/*.json（shared/build_map.jl などで作る）を読み、地図の区域をサイトとするパーコレーションを動かす。
// 「単位」（区域 or 州・県・郡などのまとまり）ごとに、塗られる p の値 t[u] を決め、t[u] < p の単位を塗る。
//   区域・独立           : t = [0,1) の一様乱数（各区域が独立に確率 p で塗られる）
//   区域・旅行者/天気    : 塗る順番を決め、k 番目に t = (k+1/2)/N（先頭から割合 p を塗る）
//   まとまり・直接       : まとまりそのものに上と同じ規則で t を与える
//   まとまり・粗視化     : 区域の t から、まとまりの中の塗られた面積が過半を超える p をまとまりの t とする
// 塗られた単位だけで、選んだ2つの場所（地域 or 外周の区分）が陸続きで繋がるかを union-find で判定する。
//
// 使い方: <body data-src="data/germany.json"> とし、このファイルを読み込む。
"use strict";

const $ = (id) => document.getElementById(id);
const SVGNS = "http://www.w3.org/2000/svg";
const MODEL_NAME = { indep: "独立", traveler: "旅行者", field: "天気（雨雲）" };

// 区域のデータ
let D, N, madj, marea, region, paths = [], cls = [];
let endSets = {};                 // 外周の区分などのキー → 区域の集合
// 単位のグラフ: { key, label, n, adj, of[区域] = 単位, area[単位], name(単位) }
let G, GRAPHS = {};
// サンプル: t[単位], ord = t の昇順, tm = 区域の値（粗視化用）, firstP = 初めて繋がる p, areaP = 面積が半分を超える p
let t, ord, tm, firstP, areaP;
let inA, inB, comp;
let parent, size, flag;
const st = { p: 0.3, model: "indep", param: 10, A: "", B: "", unit: "base", coarse: false };

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {                       // mulberry32
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}
const randInt = (n) => Math.floor(rand() * n);
function gauss() { return Math.sqrt(-2 * Math.log(1 - rand())) * Math.cos(2 * Math.PI * rand()); }
function argsort(v, n) {
  const idx = new Uint32Array(n);
  for (let i = 0; i < n; i++) idx[i] = i;
  return idx.sort((a, b) => v[a] - v[b]);
}

// ------------------------------------------------------------ union-find
function find(i) {
  let r = i;
  while (parent[r] !== r) r = parent[r];
  while (parent[i] !== r) { const n = parent[i]; parent[i] = r; i = n; }
  return r;
}
function union(a, b) {
  a = find(a); b = find(b);
  if (a === b) return a;
  if (size[a] < size[b]) [a, b] = [b, a];
  parent[b] = a; size[a] += size[b]; flag[a] |= flag[b];
  return a;
}

// ------------------------------------------------------------ 単位のグラフ
function buildGraphs() {
  GRAPHS.base = { key: "base", label: D.unitName, n: N, adj: madj, of: Int32Array.from({ length: N }, (_, i) => i),
                  area: Float64Array.from(marea), name: (u) => D.names[u] };
  for (const u of D.units) {
    const n = u.names.length, of = Int32Array.from(u.of), sets = Array.from({ length: n }, () => new Set());
    const area = new Float64Array(n);
    for (let i = 0; i < N; i++) {
      area[of[i]] += marea[i];
      for (const w of madj[i]) if (of[w] !== of[i]) sets[of[i]].add(of[w]);
    }
    GRAPHS[u.key] = { key: u.key, label: u.label, n, adj: sets.map((s) => [...s]), of, area, name: (k) => u.names[k],
                      members: Array.from({ length: n }, () => []), border: u.border };
    for (let i = 0; i < N; i++) GRAPHS[u.key].members[of[i]].push(i);
  }
  for (const g of Object.values(GRAPHS)) g.areaTot = g.area.reduce((s, x) => s + x, 0);
}

function components(g) {
  const c = new Int32Array(g.n).fill(-1); let k = 0;
  for (let s = 0; s < g.n; s++) {
    if (c[s] >= 0) continue;
    const stack = [s]; c[s] = k;
    while (stack.length) { const u = stack.pop(); for (const w of g.adj[u]) if (c[w] < 0) { c[w] = k; stack.push(w); } }
    k++;
  }
  return c;
}

function setUnit() {
  G = GRAPHS[st.unit];
  comp = components(G);
  t = new Float64Array(G.n);
  setEnds();
  const svg = $("map");
  svg.classList.toggle("coarse", st.unit !== "base");
  const ub = $("unit-border");
  ub.setAttribute("d", G.border || "");
}

// 端: "r<番号>" は地域（州・県）、それ以外は外周の区分など。単位では、その区域を含む単位
const endName = (s) => s[0] === "r" ? D.regions.names[+s.slice(1)] : D.ends.find((e) => e.key === s).name;
const inEnd = (i, s) => s[0] === "r" ? region[i] === +s.slice(1) : endSets[s].has(i);
function setEnds() {
  inA = new Uint8Array(G.n); inB = new Uint8Array(G.n);
  for (let i = 0; i < N; i++) { if (inEnd(i, st.A)) inA[G.of[i]] = 1; if (inEnd(i, st.B)) inB[G.of[i]] = 1; }
}

// ------------------------------------------------------------ 塗る値 t の生成
// グラフ g の上で、モデルに従って値 v を作る（独立: 一様乱数, それ以外: 順番から (k+1/2)/n）
function genValues(g, model, param, v) {
  const n = g.n, adj = g.adj;
  if (model === "indep") { for (let i = 0; i < n; i++) v[i] = rand(); return v; }
  const out = new Int32Array(n);
  if (model === "traveler") {                 // 長さ ℓ の旅を繰り返し、初めて訪れた順
    const seen = new Uint8Array(n); let k = 0;
    while (k < n) {
      let u = randInt(n);
      for (let s = 0; s < param; s++) {
        if (!seen[u]) { seen[u] = 1; out[k++] = u; if (k === n) break; }
        if (s < param - 1 && adj[u].length) u = adj[u][randInt(adj[u].length)];
      }
    }
  } else {                                    // 天気（雨雲）: 雨の強さ = 乱数を隣と t 回平均した場。強い順に「雨」
    let phi = new Float64Array(n), psi = new Float64Array(n);
    for (let i = 0; i < n; i++) phi[i] = gauss();
    for (let s = 0; s < param; s++) {
      for (let u = 0; u < n; u++) {
        let x = phi[u]; for (const w of adj[u]) x += phi[w];
        psi[u] = x / (1 + adj[u].length);
      }
      [phi, psi] = [psi, phi];
    }
    for (let i = 0; i < n; i++) phi[i] = -phi[i];
    const idx = argsort(phi, n);
    for (let i = 0; i < n; i++) out[i] = idx[i];
  }
  for (let k = 0; k < n; k++) v[out[k]] = (k + 0.5) / n;
  return v;
}

// 粗視化: 各まとまりで、区域を値の小さい順に塗っていき、塗られた面積がまとまりの面積の半分を超えた値
function coarse(g, vm, out) {
  for (let u = 0; u < g.n; u++) {
    const ms = g.members[u].slice().sort((a, b) => vm[a] - vm[b]);
    let s = 0; out[u] = 1;
    for (const i of ms) { s += marea[i]; if (s > g.area[u] / 2) { out[u] = vm[i]; break; } }
  }
  return out;
}

// 現在の単位とモデルで1サンプル: 値 v[単位] と、区域の値 vm（粗視化のときのみ意味がある）
function sample(v, vm) {
  if (st.unit === "base") genValues(G, st.model, st.param, v);
  else if (!st.coarse) genValues(G, st.model, st.param, v);
  else { genValues(GRAPHS.base, st.model, st.param, vm); coarse(G, vm, v); }
}

// このサンプルで2つの場所が初めて繋がる p（繋がらなければ Infinity）
function firstCrossing(o, v) {
  const n = G.n, occ = new Uint8Array(n);
  for (let i = 0; i < n; i++) { parent[i] = i; size[i] = 1; flag[i] = inA[i] | (inB[i] << 1); }
  for (let k = 0; k < n; k++) {
    const u = o[k]; occ[u] = 1;
    let r = find(u);
    for (const w of G.adj[u]) if (occ[w]) r = union(r, w);
    if (flag[find(u)] === 3) return v[u];        // 最後に塗った単位の値 = 繋がる瞬間の p
  }
  return Infinity;
}

// このサンプルで塗られた面積が全体の半分を超える p
function areaHalf(o, v) {
  let s = 0;
  for (let k = 0; k < G.n; k++) { s += G.area[o[k]]; if (s > G.areaTot / 2) return v[o[k]]; }
  return 1;
}

// ------------------------------------------------------------ 描画
let pending = false;
function requestRender() { if (!pending) { pending = true; requestAnimationFrame(() => { pending = false; render(); }); } }

function render() {
  const p = st.p, n = G.n;
  let cnt = 0, A = 0;
  for (let i = 0; i < n; i++) { parent[i] = i; size[i] = 1; flag[i] = inA[i] | (inB[i] << 1); }
  for (let u = 0; u < n; u++) {
    if (t[u] >= p) continue;
    cnt++; A += G.area[u];
    for (const w of G.adj[u]) if (t[w] < p) union(u, w);
  }
  let big = -1, bigSize = 0, spanRoot = -1;
  for (let u = 0; u < n; u++) {
    if (t[u] >= p || parent[u] !== u) continue;
    if (size[u] > bigSize) { bigSize = size[u]; big = u; }
    if (flag[u] === 3) spanRoot = u;
  }
  const ucls = new Array(n);
  for (let u = 0; u < n; u++) {
    if (t[u] >= p) ucls[u] = (inA[u] || inB[u]) ? "a" : "e";
    else { const r = find(u); ucls[u] = r === spanRoot ? "s" : r === big ? "b" : "o"; }
    if (inA[u] || inB[u]) ucls[u] += " end";
  }
  for (let i = 0; i < N; i++) {
    const c = ucls[G.of[i]];
    if (cls[i] !== c) { paths[i].setAttribute("class", c); cls[i] = c; }
  }
  $("pval").textContent = p.toFixed(3);
  $("s-n").textContent = `${cnt} / ${n}`;
  $("s-n-label").textContent = `塗られた${st.unit === "base" ? D.unitShort : G.label}`;
  $("s-area").textContent = `${(100 * A / G.areaTot).toFixed(1)}%`;
  $("s-area-box").classList.toggle("on", A > G.areaTot / 2);
  $("s-max").textContent = `${bigSize}（${(100 * bigSize / n).toFixed(1)}%）`;
  const short = (x) => x.replace(/（.*?）/g, "");               // 状態表示ではかっこ書きを省く
  const s = $("status"), nameA = short(endName(st.A)), nameB = short(endName(st.B));
  if (!sameLand()) { s.className = "status"; s.textContent = `${nameA}と${nameB}は陸続きではないので、繋がりません`; }
  else if (spanRoot >= 0) { s.className = "status on"; s.textContent = `パーコレーション！ ${nameA}と${nameB}が繋がりました`; }
  else { s.className = "status"; s.textContent = `${nameA}と${nameB}はまだ繋がっていません`; }
}

function sameLand() {
  const ca = new Set();
  for (let u = 0; u < G.n; u++) if (inA[u]) ca.add(comp[u]);
  for (let u = 0; u < G.n; u++) if (inB[u] && ca.has(comp[u])) return true;
  return false;
}

const placeMark = (m, x) => {
  m.style.display = "block";
  m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`;   // つまみの幅を補正
};
function updateMark() {
  placeMark($("area-mark"), areaP);
  $("s-pa").textContent = areaP.toFixed(3);
  if (!isFinite(firstP)) { $("pc-mark").style.display = "none"; $("s-pc").textContent = "繋がらない"; return; }
  placeMark($("pc-mark"), firstP);
  $("s-pc").textContent = firstP.toFixed(3);
}

function recompute() {                 // 値 t はそのままで、端が変わったときなど
  ord = argsort(t, G.n);
  firstP = firstCrossing(ord, t);
  areaP = areaHalf(ord, t);
  updateMark(); render();
}
function resample() { sample(t, tm); recompute(); }

// ------------------------------------------------------------ p のスイープ（アニメーション）
let sweeping = false;
function sweep() {
  if (sweeping) { sweeping = false; return; }
  sweeping = true; $("sweep").textContent = "■ 止める";
  let p = 0, hold = 0;
  const step = () => {
    if (!sweeping) { $("sweep").textContent = "▶ 0→1 を再生"; return; }
    if (hold > 0) hold--;
    else {
      const before = p > firstP, beforeA = p > areaP;
      p = Math.min(1, p + 0.0025);
      if (!before && p > firstP) hold = 70;                   // 繋がった瞬間で一時停止
      if (!beforeA && p > areaP) hold = Math.max(hold, 45);   // 面積が半分を超えた瞬間も
    }
    st.p = p; $("p").value = p; render();
    if (p >= 1) { sweeping = false; $("sweep").textContent = "▶ 0→1 を再生"; return; }
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

// ------------------------------------------------------------ 多数のサンプルで p_c を推定
function estimate() {
  const M = N > 5000 ? 400 : 1000, out = [], outA = [];
  const v = new Float64Array(G.n), vm = new Float64Array(N);
  const btn = $("estimate"); btn.disabled = true;
  const chunk = () => {
    const t0 = performance.now();
    while (out.length < M && performance.now() - t0 < 40) {
      sample(v, vm);
      const o = argsort(v, G.n);
      out.push(firstCrossing(o, v)); outA.push(areaHalf(o, v));
    }
    btn.textContent = `計算中… ${out.length}/${M}`;
    if (out.length < M) { setTimeout(chunk, 0); return; }
    btn.disabled = false; btn.innerHTML = `${M}回試して p<sub>c</sub> を推定`;
    render();                                // union-find の作業領域を表示用に戻す
    showEstimate(out, outA);
  };
  chunk();
}

function showEstimate(ps, pa) {
  $("est-panel").hidden = false;
  const nameA = endName(st.A), nameB = endName(st.B), M = ps.length;
  const model = st.model === "indep" ? "独立" : `${MODEL_NAME[st.model]}（${st.model === "traveler" ? "ℓ" : "t"}=${st.param}）`;
  const unit = st.unit === "base" ? D.unitName : `${G.label}${st.coarse ? "（粗視化）" : ""}`;
  const ok = ps.filter((x) => isFinite(x)).sort((a, b) => a - b);
  const sa = pa.slice().sort((a, b) => a - b), medA = sa[Math.floor(sa.length / 2)];
  const head = `${nameA} ↔ ${nameB}、単位：${unit}、塗り方：${model}。`;
  const areaLine = `<br><span style="color:var(--area)">■</span> 面積が半分を超える p の中央値 <b>${medA.toFixed(3)}</b>` +
    `（5–95%: ${sa[Math.floor(sa.length * .05)].toFixed(3)}–${sa[Math.floor(sa.length * .95)].toFixed(3)}）`;
  if (!ok.length) {
    $("est-text").innerHTML = head + "<br>陸続きではないので、どの p でも繋がりません。" + areaLine;
    drawHist([], NaN, sa, M); return;
  }
  const med = M / 2 <= ok.length ? ok[Math.floor(M / 2)] : NaN;   // R(p)=1/2 となる p
  const mean = ok.reduce((a, b) => a + b, 0) / ok.length;
  const sd = Math.sqrt(ok.reduce((a, b) => a + (b - mean) ** 2, 0) / ok.length);
  $("est-text").innerHTML = head +
    `<br><span style="color:var(--span)">■</span> R(p)=1/2 となる <b>p<sub>c</sub> ≈ ${isFinite(med) ? med.toFixed(3) : "—"}</b>` +
    `（${M}サンプル、初めて繋がる p の平均 ${mean.toFixed(3)}、標準偏差 ${sd.toFixed(3)}）` + areaLine;
  drawHist(ok, med, sa, M);
}

function drawHist(xs, med, xa, M) {
  const cv = $("est-canvas"), g = cv.getContext("2d");
  const W = cv.width, H = cv.height, L = 40, R = 12, T = 12, B = 28;
  const css = getComputedStyle(document.documentElement);
  const col = (v) => css.getPropertyValue(v).trim();
  g.clearRect(0, 0, W, H);
  const bins = new Array(100).fill(0), binsA = new Array(100).fill(0);
  for (const x of xs) bins[Math.min(99, Math.floor(x * 100))]++;
  for (const x of xa) binsA[Math.min(99, Math.floor(x * 100))]++;
  const maxb = Math.max(1, ...bins, ...binsA);
  const X = (p) => L + p * (W - L - R), Y = (f) => H - B - f * (H - T - B);
  const bar = (b, i) => { const h = b / maxb; g.fillRect(X(i / 100) + 0.5, Y(h), (W - L - R) / 100 - 1, Y(0) - Y(h)); };
  g.globalAlpha = 0.45; g.fillStyle = col("--span"); bins.forEach(bar);
  g.globalAlpha = 0.75; g.fillStyle = col("--area"); binsA.forEach(bar);
  g.globalAlpha = 1;
  g.strokeStyle = col("--span"); g.lineWidth = 2; g.beginPath();
  let c = 0; g.moveTo(X(0), Y(0));
  bins.forEach((b, i) => { c += b; g.lineTo(X((i + 1) / 100), Y(c / M)); });
  g.stroke();
  g.setLineDash([4, 4]); g.strokeStyle = col("--ink"); g.lineWidth = 1;
  if (isFinite(med)) { g.beginPath(); g.moveTo(X(med), Y(0)); g.lineTo(X(med), Y(1)); g.stroke(); }
  g.beginPath(); g.moveTo(X(0), Y(0.5)); g.lineTo(X(1), Y(0.5)); g.stroke(); g.setLineDash([]);
  g.fillStyle = col("--muted"); g.font = "12px system-ui";
  for (let k = 0; k <= 10; k++) g.fillText((k / 10).toFixed(1), X(k / 10) - 9, H - 10);
  g.fillText("1", 26, Y(1) + 4); g.fillText("1/2", 14, Y(0.5) + 4); g.fillText("0", 26, Y(0) + 4);
  g.fillText("p →", W - 70, H - 10 - 14);
}

// プリセットの p_c を、読み込み後に裏で少しずつ見積もる（独立・区域単位）
// 表示中の状態（G, inA, inB, union-find の作業領域）には触らず、専用の配列で計算する
function crossingAlone(adj, A, B, o, v, P, S, F, occ) {
  const n = adj.length;
  const fd = (i) => { let r = i; while (P[r] !== r) r = P[r]; while (P[i] !== r) { const x = P[i]; P[i] = r; i = x; } return r; };
  for (let i = 0; i < n; i++) { P[i] = i; S[i] = 1; F[i] = A[i] | (B[i] << 1); occ[i] = 0; }
  for (let k = 0; k < n; k++) {
    const u = o[k]; occ[u] = 1;
    for (const w of adj[u]) {
      if (!occ[w]) continue;
      let a = fd(u), b = fd(w); if (a === b) continue;
      if (S[a] < S[b]) [a, b] = [b, a];
      P[b] = a; S[a] += S[b]; F[a] |= F[b];
    }
    if (F[fd(u)] === 3) return v[u];
  }
  return Infinity;
}
function presetEstimates() {
  const btns = [...document.querySelectorAll(".preset")];
  const P = new Int32Array(N), S = new Int32Array(N), F = new Uint8Array(N), occ = new Uint8Array(N), v = new Float64Array(N);
  const M = N > 5000 ? 120 : 300;
  let k = 0;
  const next = () => {
    if (k >= btns.length) return;
    const b = btns[k++], xs = [];
    const A = new Uint8Array(N), B = new Uint8Array(N);
    for (let i = 0; i < N; i++) { A[i] = inEnd(i, b.dataset.a) ? 1 : 0; B[i] = inEnd(i, b.dataset.b) ? 1 : 0; }
    const run = () => {
      const t0 = performance.now();
      while (xs.length < M && performance.now() - t0 < 25) {
        for (let i = 0; i < N; i++) v[i] = rand();
        xs.push(crossingAlone(madj, A, B, argsort(v, N), v, P, S, F, occ));
      }
      if (xs.length < M) { setTimeout(run, 0); return; }
      xs.sort((x, y) => x - y);
      const m = xs[M / 2];
      b.querySelector(".pc").innerHTML = isFinite(m) ? `p<sub>c</sub> ≈ ${m.toFixed(2)}` : "繋がらない";
      setTimeout(next, 0);
    };
    run();
  };
  next();
}

// ------------------------------------------------------------ 表示範囲
function setView(key) {
  const v = D.views.find((x) => x.key === key) || D.views[0];
  $("map").setAttribute("viewBox", v.box.join(" "));
  document.querySelectorAll(".vbtn").forEach((b) => b.classList.toggle("on", b.dataset.view === v.key));
}

// ------------------------------------------------------------ 初期化
function buildMap() {
  const svg = $("map");
  svg.setAttribute("viewBox", `0 0 ${D.width} ${D.height}`);
  const tip = $("tip");
  const frag = document.createDocumentFragment();
  for (let i = 0; i < N; i++) {
    const p = document.createElementNS(SVGNS, "path");
    p.setAttribute("d", D.paths[i]);
    p.dataset.i = i;
    frag.appendChild(p); paths.push(p); cls.push("");
  }
  svg.appendChild(frag);
  for (const [id, d, c] of [["unit-border", "", "border unit"], ["region-border", D.regionBorder, "border"]]) {
    const b = document.createElementNS(SVGNS, "path");                 // 境界線（いちばん上に重ねる）
    b.id = id; b.setAttribute("d", d); b.setAttribute("class", c);
    svg.appendChild(b);
  }
  const show = (e) => {
    const el = e.target; if (el.tagName !== "path" || el.dataset.i === undefined) { tip.hidden = true; return; }
    const i = +el.dataset.i, u = G.of[i];
    let txt = `${G.name(u)}（${t[u] < st.p ? "塗られている" : "塗られていない"}）`;
    if (st.unit !== "base") txt += ` ／ ${D.names[i]}`;
    if (st.coarse) txt += `: ${tm[i] < st.p ? "塗" : "未"}`;
    tip.textContent = txt;
    const box = svg.parentElement.getBoundingClientRect();
    tip.style.left = `${Math.max(4, Math.min(e.clientX - box.left + 10, box.width - tip.offsetWidth - 4))}px`;
    tip.style.top = `${e.clientY - box.top + 12}px`;
    tip.hidden = false;
  };
  svg.addEventListener("pointermove", show);
  svg.addEventListener("pointerdown", show);
  svg.addEventListener("pointerleave", () => { tip.hidden = true; });
}

function buildControls() {
  // つなぐ場所の選択肢: 外周の区分 + 地域
  for (const id of ["prefA", "prefB"]) {
    const sel = $(id);
    if (D.ends.length) {
      const g1 = document.createElement("optgroup"); g1.label = D.endsLabel || "外周";
      for (const e of D.ends) g1.appendChild(new Option(e.name, e.key));
      sel.appendChild(g1);
    }
    const g2 = document.createElement("optgroup"); g2.label = D.regions.label;
    D.regions.names.forEach((name, k) => g2.appendChild(new Option(name, `r${k}`)));
    sel.appendChild(g2);
  }
  // プリセット
  const pre = $("presets");
  for (const p of D.presets) {
    const b = document.createElement("button");
    b.type = "button"; b.className = "preset"; b.dataset.a = p.a; b.dataset.b = p.b;
    b.innerHTML = `${p.label}<small>${p.sub}<br><span class="pc">p<sub>c</sub> を見積もり中…</span></small>`;
    pre.appendChild(b);
  }
  // 単位
  const us = $("unit");
  us.appendChild(new Option(`${D.unitName}（${N.toLocaleString()}）`, "base"));
  for (const u of D.units) {
    us.appendChild(new Option(`${u.label}（${u.names.length}）`, u.key));
    us.appendChild(new Option(`${u.label}に粗視化`, `${u.key}:coarse`));
  }
  // 表示範囲
  const vw = $("views");
  for (const v of D.views) {
    const b = document.createElement("button");
    b.type = "button"; b.className = "vbtn"; b.dataset.view = v.key; b.textContent = v.label;
    b.addEventListener("click", () => setView(v.key));
    vw.appendChild(b);
  }

  st.A = D.presets[0].a; st.B = D.presets[0].b;
  $("prefA").value = st.A; $("prefB").value = st.B;
  $("p").value = st.p;
  $("p").addEventListener("input", (e) => { st.p = +e.target.value; requestRender(); });

  const markPreset = () => document.querySelectorAll(".preset").forEach((b) => {
    const a = b.dataset.a, c = b.dataset.b;
    b.classList.toggle("on", (st.A === a && st.B === c) || (st.A === c && st.B === a));
  });
  const onPref = () => { st.A = $("prefA").value; st.B = $("prefB").value; setEnds(); recompute(); markPreset(); };
  $("prefA").addEventListener("change", onPref);
  $("prefB").addEventListener("change", onPref);
  document.querySelectorAll(".preset").forEach((b) => b.addEventListener("click", () => {
    $("prefA").value = b.dataset.a; $("prefB").value = b.dataset.b; onPref();
  }));
  markPreset();

  $("unit").addEventListener("change", (e) => {
    const [key, c] = e.target.value.split(":");
    st.unit = key; st.coarse = c === "coarse";
    $("est-panel").hidden = true;
    setUnit(); resample();
  });
  $("model").addEventListener("change", (e) => {
    st.model = e.target.value;
    const wrap = $("param-wrap"), sl = $("param");
    wrap.hidden = st.model === "indep";
    if (st.model === "traveler") { $("param-label").textContent = "旅の長さ ℓ"; sl.min = 1; sl.max = 100; sl.value = 10; }
    if (st.model === "field") { $("param-label").textContent = "雨雲の大きさ t"; sl.min = 0; sl.max = 60; sl.value = 10; }
    st.param = +sl.value; $("param-val").textContent = sl.value;
    resample();
  });
  $("param").addEventListener("input", (e) => { $("param-val").textContent = e.target.value; });
  $("param").addEventListener("change", (e) => { st.param = +e.target.value; resample(); });
  $("resample").addEventListener("click", resample);
  $("sweep").addEventListener("click", sweep);
  $("estimate").addEventListener("click", estimate);
  $("estimate").innerHTML = `${N > 5000 ? 400 : 1000}回試して p<sub>c</sub> を推定`;
}

fetch(document.body.dataset.src).then((r) => r.json()).then((data) => {
  D = data; N = D.names.length; madj = D.adj; marea = D.area;
  region = Int32Array.from(D.regions.of);
  for (const e of D.ends) endSets[e.key] = new Set(e.members);
  parent = new Int32Array(N); size = new Int32Array(N); flag = new Uint8Array(N);
  tm = new Float64Array(N);
  buildGraphs();
  buildMap(); buildControls();
  setUnit(); setView(D.views[0].key); resample();
  $("loading").hidden = true;
  setTimeout(presetEstimates, 300);
}).catch((e) => {
  $("status").textContent = "データの読み込みに失敗しました: " + e;
});
