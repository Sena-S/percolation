// 日本の市区町村パーコレーション
// 各市区町村に値 val を割り当て、val < p の区域を塗る。
//   独立: val は [0,1) の一様乱数（各区域が独立に確率 p で塗られる）
//   旅行者・なめらかな場: 塗る順番を決め、k 番目の区域に val = (k+1/2)/N（先頭から割合 p を塗る）
// 塗られた区域だけで2つの県が陸続きで繋がるかを union-find で判定する。
"use strict";

const PREFS = ["北海道", "青森県", "岩手県", "宮城県", "秋田県", "山形県", "福島県", "茨城県", "栃木県",
  "群馬県", "埼玉県", "千葉県", "東京都", "神奈川県", "新潟県", "富山県", "石川県", "福井県", "山梨県",
  "長野県", "岐阜県", "静岡県", "愛知県", "三重県", "滋賀県", "京都府", "大阪府", "兵庫県", "奈良県",
  "和歌山県", "鳥取県", "島根県", "岡山県", "広島県", "山口県", "徳島県", "香川県", "愛媛県", "高知県",
  "福岡県", "佐賀県", "長崎県", "熊本県", "大分県", "宮崎県", "鹿児島県", "沖縄県"];

const $ = (id) => document.getElementById(id);
const SVGNS = "http://www.w3.org/2000/svg";

let D, N, adj, pref, comp, coast, paths = [], cls = [];
let inA, inB;                         // つなぐ2つの端（県 or 本州の岸）に属するか
let order, val, firstP;        // firstP: このサンプルで初めて繋がる p（繋がらなければ Infinity）
let parent, size, flag;
const st = { p: 0.3, model: "indep", param: 10, A: "2", B: "35" };   // 初期設定は本州縦断（青森↔山口）
// 端の選び方: 県コード（"1"〜"47"）か、本州の岸 "JS"（日本海側）/ "PS"（太平洋・瀬戸内海側）
const ENDS = { JS: "日本海側の岸（本州）", PS: "太平洋・瀬戸内海側の岸（本州）" };
const endName = (s) => ENDS[s] || PREFS[+s - 1];
const inEnd = (i, s) => s === "JS" ? coast[i] === 1 : s === "PS" ? coast[i] === 2 : pref[i] === +s;
function setEnds() {
  for (let i = 0; i < N; i++) { inA[i] = inEnd(i, st.A) ? 1 : 0; inB[i] = inEnd(i, st.B) ? 1 : 0; }
}

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {                       // mulberry32
  seed = (seed + 0x6D2B79F5) >>> 0;
  let t = seed;
  t = Math.imul(t ^ (t >>> 15), t | 1);
  t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
}
const randInt = (n) => Math.floor(rand() * n);
function gauss() { return Math.sqrt(-2 * Math.log(1 - rand())) * Math.cos(2 * Math.PI * rand()); }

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
const endFlag = (i) => inA[i] | (inB[i] << 1);

// ------------------------------------------------------------ 塗る順番
function genOrder(model, param, out, v) {
  if (model === "indep") {                    // 各区域に独立な一様乱数。順番はその昇順
    for (let i = 0; i < N; i++) v[i] = rand();
    const idx = Array.from({ length: N }, (_, i) => i).sort((a, b) => v[a] - v[b]);
    for (let i = 0; i < N; i++) out[i] = idx[i];
    return out;
  } else if (model === "traveler") {          // 長さ ℓ の旅を繰り返し、初めて訪れた順
    const seen = new Uint8Array(N); let k = 0;
    while (k < N) {
      let v = randInt(N);
      for (let s = 0; s < param; s++) {
        if (!seen[v]) { seen[v] = 1; out[k++] = v; if (k === N) break; }
        if (s < param - 1 && adj[v].length) v = adj[v][randInt(adj[v].length)];
      }
    }
  } else {                                    // なめらかな場: 隣と t 回平均して大きい順
    let phi = new Float64Array(N), psi = new Float64Array(N);
    for (let i = 0; i < N; i++) phi[i] = gauss();
    for (let s = 0; s < param; s++) {
      for (let v = 0; v < N; v++) {
        let x = phi[v]; for (const w of adj[v]) x += phi[w];
        psi[v] = x / (1 + adj[v].length);
      }
      [phi, psi] = [psi, phi];
    }
    const idx = Array.from({ length: N }, (_, i) => i).sort((a, b) => phi[b] - phi[a]);
    for (let i = 0; i < N; i++) out[i] = idx[i];
  }
  for (let k = 0; k < N; k++) v[out[k]] = (k + 0.5) / N;
  return out;
}

// このサンプルで2つの場所が初めて繋がる p（繋がらなければ Infinity）
function firstCrossing(ord, v) {
  const occ = new Uint8Array(N);
  for (let i = 0; i < N; i++) { parent[i] = i; size[i] = 1; flag[i] = endFlag(i); }
  for (let n = 0; n < N; n++) {
    const u = ord[n]; occ[u] = 1;
    let r = find(u);
    for (const w of adj[u]) if (occ[w]) r = union(r, w);
    if (flag[find(u)] === 3) return v[u];      // 最後に塗った区域の値 = 繋がる瞬間の p
  }
  return Infinity;
}

// ------------------------------------------------------------ 描画
function render() {
  const p = st.p; let n = 0;
  for (let i = 0; i < N; i++) { parent[i] = i; size[i] = 1; flag[i] = endFlag(i); }
  for (let i = 0; i < N; i++) {
    if (val[i] >= p) continue;
    n++;
    for (const w of adj[i]) if (val[w] < p) union(i, w);
  }
  let big = -1, bigSize = 0, spanRoot = -1;
  for (let i = 0; i < N; i++) {
    if (val[i] >= p || parent[i] !== i) continue;
    if (size[i] > bigSize) { bigSize = size[i]; big = i; }
    if (flag[i] === 3) spanRoot = i;
  }
  for (let i = 0; i < N; i++) {
    let c;
    if (val[i] >= p) c = (inA[i] || inB[i]) ? "a" : "e";
    else {
      const r = find(i);
      c = r === spanRoot ? "s" : r === big ? "b" : "o";
    }
    if (inA[i] || inB[i]) c += " end";
    if (cls[i] !== c) { paths[i].setAttribute("class", c); cls[i] = c; }
  }
  $("pval").textContent = st.p.toFixed(3);
  $("s-n").textContent = `${n} / ${N}`;
  $("s-max").textContent = `${bigSize}（${(100 * bigSize / N).toFixed(1)}%）`;
  const s = $("status");
  const nameA = endName(st.A), nameB = endName(st.B);
  if (!sameLand()) {
    s.className = "status"; s.textContent = `${nameA}と${nameB}は陸続きではないので、繋がりません`;
  } else if (spanRoot >= 0) {
    s.className = "status on"; s.textContent = `パーコレーション！ ${nameA}と${nameB}が繋がりました`;
  } else {
    s.className = "status"; s.textContent = `${nameA}と${nameB}はまだ繋がっていません`;
  }
}

function sameLand() {
  const ca = new Set(), cb = new Set();
  for (let i = 0; i < N; i++) { if (inA[i]) ca.add(comp[i]); if (inB[i]) cb.add(comp[i]); }
  for (const c of ca) if (cb.has(c)) return true;
  return st.A === st.B;
}

function updateMark() {
  const m = $("pc-mark");
  if (!isFinite(firstP)) { m.style.display = "none"; $("s-pc").textContent = "繋がらない"; return; }
  const x = firstP;
  m.style.display = "block";
  m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`;   // つまみの幅を補正
  $("s-pc").textContent = `p = ${x.toFixed(3)}`;
}

function resample() {
  genOrder(st.model, st.param, order, val);
  firstP = firstCrossing(order, val);
  updateMark();
  render();
}

// ------------------------------------------------------------ p のスイープ（アニメーション）
let sweeping = false;
function sweep() {
  if (sweeping) { sweeping = false; return; }
  sweeping = true; $("sweep").textContent = "止める";
  let p = 0, hold = 0;
  const step = () => {
    if (!sweeping) { $("sweep").textContent = "p を 0→1 に動かす"; return; }
    if (hold > 0) hold--;
    else {
      const before = p > firstP;
      p = Math.min(1, p + 0.0025);
      if (!before && p > firstP) hold = 70;                   // 繋がった瞬間で一時停止
    }
    st.p = p; $("p").value = p; render();
    if (p >= 1) { sweeping = false; $("sweep").textContent = "p を 0→1 に動かす"; return; }
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

// ------------------------------------------------------------ 多数のサンプルで p_c を推定
function estimate() {
  const M = 1000, out = [], ord = new Int32Array(N), v = new Float64Array(N);
  const btn = $("estimate"); btn.disabled = true;
  const saved = { parent: parent.slice(), size: size.slice(), flag: flag.slice() };
  const chunk = () => {
    for (let k = 0; k < 25 && out.length < M; k++) {
      genOrder(st.model, st.param, ord, v);
      out.push(firstCrossing(ord, v));
    }
    btn.textContent = `計算中… ${out.length}/${M}`;
    if (out.length < M) { setTimeout(chunk, 0); return; }
    btn.disabled = false; btn.textContent = "1000回試して p_c を推定";
    parent.set(saved.parent); size.set(saved.size); flag.set(saved.flag);
    showEstimate(out);
  };
  chunk();
}

function showEstimate(ps) {
  $("est-panel").hidden = false;
  const nameA = endName(st.A), nameB = endName(st.B);
  const model = { indep: "独立", traveler: `旅行者（ℓ=${st.param}）`, field: `なめらかな場（t=${st.param}）` }[st.model];
  const ok = ps.filter((x) => isFinite(x)).sort((a, b) => a - b);
  if (!ok.length) { $("est-text").textContent = `${nameA}と${nameB}は陸続きではないので、どの p でも繋がりません。`; return; }
  const med = ok[Math.floor(ok.length / 2)];
  const mean = ok.reduce((a, b) => a + b, 0) / ok.length;
  const sd = Math.sqrt(ok.reduce((a, b) => a + (b - mean) ** 2, 0) / ok.length);
  $("est-text").innerHTML =
    `${nameA} ↔ ${nameB}、塗り方：${model}。<br>R(p)=1/2 となる <b>p<sub>c</sub> ≈ ${med.toFixed(3)}</b>` +
    `（1000サンプル、初めて繋がる p の平均 ${mean.toFixed(3)}、標準偏差 ${sd.toFixed(3)}）`;
  drawHist(ok, med);
}

function drawHist(xs, med) {
  const cv = $("est-canvas"), g = cv.getContext("2d");
  const W = cv.width, H = cv.height, L = 40, R = 12, T = 12, B = 28;
  const css = getComputedStyle(document.documentElement);
  const col = (v) => css.getPropertyValue(v).trim();
  g.clearRect(0, 0, W, H);
  const bins = new Array(100).fill(0);
  for (const x of xs) bins[Math.min(99, Math.floor(x * 100))]++;
  const maxb = Math.max(...bins);
  const X = (p) => L + p * (W - L - R), Y = (f) => H - B - f * (H - T - B);
  g.fillStyle = col("--occ");
  bins.forEach((b, i) => { const h = b / maxb; g.fillRect(X(i / 100) + 0.5, Y(h), (W - L - R) / 100 - 1, Y(0) - Y(h)); });
  g.strokeStyle = col("--span"); g.lineWidth = 2; g.beginPath();
  let c = 0; g.moveTo(X(0), Y(0));
  bins.forEach((b, i) => { c += b; g.lineTo(X((i + 1) / 100), Y(c / xs.length)); });
  g.stroke();
  g.setLineDash([4, 4]); g.strokeStyle = col("--ink"); g.lineWidth = 1;
  g.beginPath(); g.moveTo(X(med), Y(0)); g.lineTo(X(med), Y(1)); g.stroke();
  g.beginPath(); g.moveTo(X(0), Y(0.5)); g.lineTo(X(1), Y(0.5)); g.stroke(); g.setLineDash([]);
  g.fillStyle = col("--muted"); g.font = "12px system-ui";
  for (let k = 0; k <= 10; k++) g.fillText((k / 10).toFixed(1), X(k / 10) - 9, H - 10);
  g.fillText("1", 26, Y(1) + 4); g.fillText("1/2", 14, Y(0.5) + 4); g.fillText("0", 26, Y(0) + 4);
  g.fillText("p →", W - 70, H - 10 - 14);
}

// ------------------------------------------------------------ 表示範囲
function lonlatToXY(lon, lat) {
  const K = Math.cos(37 * Math.PI / 180), S = 1000 / ((148.9 - 122.9) * K);
  return [(lon - 122.9) * K * S, (45.6 - lat) * S];
}
function setView(v) {
  const svg = $("map");
  if (v === "all") { svg.setAttribute("viewBox", `0 0 ${D.width} ${D.height}`); }
  else {
    const [lo0, la0, lo1, la1] = v === "east" ? [135.3, 34.2, 142.3, 41.6] : [129.3, 30.9, 137.6, 36.7];
    const [x0, y0] = lonlatToXY(lo0, la1), [x1, y1] = lonlatToXY(lo1, la0);
    svg.setAttribute("viewBox", `${x0} ${y0} ${x1 - x0} ${y1 - y0}`);
  }
  document.querySelectorAll(".vbtn").forEach((b) => b.classList.toggle("on", b.dataset.view === v));
}

// ------------------------------------------------------------ 初期化
function components() {
  const c = new Int32Array(N).fill(-1); let k = 0;
  for (let s = 0; s < N; s++) {
    if (c[s] >= 0) continue;
    const stack = [s]; c[s] = k;
    while (stack.length) { const u = stack.pop(); for (const w of adj[u]) if (c[w] < 0) { c[w] = k; stack.push(w); } }
    k++;
  }
  return c;
}

function buildMap() {
  const svg = $("map");
  svg.setAttribute("viewBox", `0 0 ${D.width} ${D.height}`);
  const tip = $("tip");
  for (let i = 0; i < N; i++) {
    const p = document.createElementNS(SVGNS, "path");
    p.setAttribute("d", D.paths[i]);
    p.dataset.i = i;
    svg.appendChild(p); paths.push(p); cls.push("");
  }
  const show = (e) => {
    const t = e.target; if (t.tagName !== "path") { tip.hidden = true; return; }
    const i = +t.dataset.i;
    tip.textContent = `${D.names[i]}（${val[i] < st.p ? "塗られている" : "塗られていない"}）`;
    const box = svg.parentElement.getBoundingClientRect();
    tip.style.left = `${Math.min(e.clientX - box.left + 10, box.width - tip.offsetWidth - 4)}px`;
    tip.style.top = `${e.clientY - box.top + 12}px`;
    tip.hidden = false;
  };
  svg.addEventListener("pointermove", show);
  svg.addEventListener("pointerdown", show);
  svg.addEventListener("pointerleave", () => { tip.hidden = true; });
}

function buildControls() {
  for (const id of ["prefA", "prefB"]) {
    const sel = $(id);
    const g1 = document.createElement("optgroup"); g1.label = "本州の岸";
    for (const [v, name] of Object.entries(ENDS)) g1.appendChild(new Option(name, v));
    const g2 = document.createElement("optgroup"); g2.label = "都道府県";
    PREFS.forEach((name, k) => g2.appendChild(new Option(name, String(k + 1))));
    sel.append(g1, g2);
  }
  $("prefA").value = st.A; $("prefB").value = st.B;
  $("p").value = st.p;
  $("p").addEventListener("input", (e) => { st.p = +e.target.value; render(); });
  const onPref = () => {
    st.A = $("prefA").value; st.B = $("prefB").value; setEnds();
    firstP = firstCrossing(order, val); updateMark(); render(); markPreset();
  };
  // 横断・縦断のプリセット（どちら向きに選んでも点灯）
  const markPreset = () => document.querySelectorAll(".preset").forEach((b) => {
    const a = b.dataset.a, c = b.dataset.b;
    b.classList.toggle("on", (st.A === a && st.B === c) || (st.A === c && st.B === a));
  });
  document.querySelectorAll(".preset").forEach((b) => b.addEventListener("click", () => {
    $("prefA").value = b.dataset.a; $("prefB").value = b.dataset.b; onPref();
  }));
  markPreset();
  $("prefA").addEventListener("change", onPref);
  $("prefB").addEventListener("change", onPref);
  $("model").addEventListener("change", (e) => {
    st.model = e.target.value;
    const wrap = $("param-wrap"), sl = $("param");
    wrap.hidden = st.model === "indep";
    if (st.model === "traveler") { $("param-label").textContent = "旅の長さ ℓ"; sl.min = 1; sl.max = 100; sl.value = 10; }
    if (st.model === "field") { $("param-label").textContent = "なめらかさ t"; sl.min = 0; sl.max = 60; sl.value = 10; }
    st.param = +sl.value; $("param-val").textContent = sl.value;
    resample();
  });
  $("param").addEventListener("input", (e) => { $("param-val").textContent = e.target.value; });
  $("param").addEventListener("change", (e) => { st.param = +e.target.value; resample(); });
  $("resample").addEventListener("click", resample);
  $("sweep").addEventListener("click", sweep);
  $("estimate").addEventListener("click", estimate);
  document.querySelectorAll(".vbtn").forEach((b) => b.addEventListener("click", () => setView(b.dataset.view)));
}

fetch("data/japan.json").then((r) => r.json()).then((data) => {
  D = data; N = D.codes.length; adj = D.adj;
  pref = D.codes.map((c) => parseInt(c.slice(0, 2), 10));
  comp = components();
  order = new Int32Array(N); val = new Float64Array(N);
  parent = new Int32Array(N); size = new Int32Array(N); flag = new Uint8Array(N);
  coast = D.coast; inA = new Uint8Array(N); inB = new Uint8Array(N); setEnds();
  buildMap(); buildControls(); resample();
}).catch((e) => {
  $("status").textContent = "データの読み込みに失敗しました: " + e;
});
