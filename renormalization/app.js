// くりこみで見るパーコレーション
//
// L×L の格子（正方格子 or 三角格子）の各サイトに一様乱数 u を割り当て、u < p を占有とする。
// b×b のブロックをルール（多数決 / 縦に貫通 / どちらかに貫通 / 両方に貫通）で1サイトにまとめ、
// L → L/b → L/b² … と粗視化した格子を並べて表示する。
// ブロックが占有になる確率 R(p) は、b×b ブロックの 2^(b²) 通りの配置を数え上げて正確に求める。
"use strict";

const $ = (id) => document.getElementById(id);
const PC = { square: 0.592746, tri: 0.5, honey: 0.697043 };                 // 本当の臨界確率（サイトパーコレーション）
const L0 = { 2: 256, 3: 243, 4: 256 };                     // 元の格子の一辺 = b^k
const NB = {                                               // 近傍（三角格子はレンガ積みの斜め2つを足す）
  square: [[1, 0], [-1, 0], [0, 1], [0, -1]],
  tri: [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]],
};
// ハニカム格子はレンガ積みで表す: 左右2つと、上か下のどちらか1つ（x+y の偶奇で交互）の3近傍
const HONEY_EVEN = [[1, 0], [-1, 0], [0, 1]], HONEY_ODD = [[1, 0], [-1, 0], [0, -1]];
const nbAt = (lattice, x, y) => lattice === "honey" ? (((x + y) & 1) ? HONEY_ODD : HONEY_EVEN) : NB[lattice];
const RULE_NOTE = {
  majority: "ブロック内の過半数が占有なら占有（ちょうど半分ならランダム）。",
  vertical: "ブロックの上端から下端まで、占有サイトだけで繋がっていれば占有。",
  either: "上下か左右の、どちらかを貫通していれば占有。",
  both: "上下と左右の、両方を貫通していれば占有。",
};
const RULE_NAME = { majority: "多数決", vertical: "縦に貫通", either: "どちらかに貫通", both: "両方に貫通" };

const st = { p: 0.47, lattice: "tri", rule: "majority", b: 3 };   // 初期設定: 三角格子 × 多数決（固定点が正確な p_c = 1/2）
let levels = [];      // { L, occ: Uint8Array, tie: Float32Array, frac, span, canvas, ctx, img, info }
let u0;               // 元の格子の一様乱数
let curve;            // 現在の R(p) の係数 Nk

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}

// ------------------------------------------------------------ ブロック内の貫通判定
// cells(i) が占有かを返す関数で、b×b ブロックの上下・左右の貫通を調べる
const bfsBuf = { seen: new Uint8Array(16), stack: new Int32Array(16) };
function spans(b, occ, vertical, lattice, par = 0) {
  const n = b * b, seen = bfsBuf.seen, stack = bfsBuf.stack;
  seen.fill(0, 0, n);
  let sp = 0;
  for (let a = 0; a < b; a++) {
    const i = vertical ? a : a * b;                         // 上端の行 / 左端の列
    if (occ(i)) { seen[i] = 1; stack[sp++] = i; }
  }
  while (sp) {
    const i = stack[--sp], x = i % b, y = (i / b) | 0;
    if ((vertical ? y : x) === b - 1) return true;
    for (const [dx, dy] of nbAt(lattice, x + par, y)) {
      const X = x + dx, Y = y + dy;
      if (X < 0 || X >= b || Y < 0 || Y >= b) continue;
      const j = Y * b + X;
      if (!seen[j] && occ(j)) { seen[j] = 1; stack[sp++] = j; }
    }
  }
  return false;
}

// ------------------------------------------------------------ R(p) の数え上げ
const curveCache = {};
function binom(n, k) { let r = 1; for (let i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }
function counts(lattice, rule, b) {
  const key = `${lattice}-${rule}-${b}`;
  if (curveCache[key]) return curveCache[key];
  const n = b * b, Nk = new Array(n + 1).fill(0);
  if (rule === "majority") {
    for (let k = 0; k <= n; k++) Nk[k] = 2 * k > n ? binom(n, k) : 2 * k === n ? binom(n, k) / 2 : 0;
  } else {
    for (let m = 0; m < (1 << n); m++) {          // ハニカムでも上下反転で偶奇が入れ替わるだけなので、偶数の位置で数えればよい
      const occ = (i) => (m >> i) & 1;
      const v = spans(b, occ, true, lattice);
      const ok = rule === "vertical" ? v
        : rule === "either" ? (v || spans(b, occ, false, lattice))
        : (v && spans(b, occ, false, lattice));
      if (ok) { let k = 0; for (let i = 0; i < n; i++) k += (m >> i) & 1; Nk[k]++; }
    }
  }
  return (curveCache[key] = Nk);
}
const R = (Nk, p) => { const n = Nk.length - 1; let s = 0; for (let k = 0; k <= n; k++) s += Nk[k] * p ** k * (1 - p) ** (n - k); return s; };
function fixedPoint(Nk) {
  let lo = 0.02, hi = 0.98;
  if ((R(Nk, lo) - lo) * (R(Nk, hi) - hi) > 0) return { p: NaN, nu: NaN };
  for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; (R(Nk, m) - m) * (R(Nk, lo) - lo) > 0 ? lo = m : hi = m; }
  const p = (lo + hi) / 2, h = 1e-5, lam = (R(Nk, p + h) - R(Nk, p - h)) / (2 * h);
  return { p, lam, nu: Math.log(Nk.length === 5 ? 2 : Nk.length === 10 ? 3 : 4) / Math.log(lam) };
}

// ------------------------------------------------------------ 粗視化
function coarsen(fine, coarse) {
  const b = st.b, Lf = fine.L, Lc = coarse.L, lat = st.lattice, n = b * b;
  const occF = fine.occ;
  for (let Y = 0; Y < Lc; Y++) for (let X = 0; X < Lc; X++) {
    const x0 = X * b, y0 = Y * b, par = (x0 + y0) & 1;
    const occ = (i) => occF[(y0 + ((i / b) | 0)) * Lf + x0 + (i % b)];
    let o;
    if (st.rule === "majority") {
      let c = 0; for (let i = 0; i < n; i++) c += occ(i);
      o = 2 * c > n ? 1 : 2 * c === n ? (coarse.tie[Y * Lc + X] < 0.5 ? 1 : 0) : 0;
    } else {
      const v = spans(b, occ, true, lat, par);
      o = st.rule === "vertical" ? v : st.rule === "either" ? (v || spans(b, occ, false, lat, par)) : (v && spans(b, occ, false, lat, par));
      o = o ? 1 : 0;
    }
    coarse.occ[Y * Lc + X] = o;
  }
}

// クラスタ解析: 最大クラスタと、上端の行と下端の行をつなぐクラスタ
const uf = { parent: new Int32Array(L0[2] * L0[2]), size: new Int32Array(L0[2] * L0[2]), flag: new Uint8Array(L0[2] * L0[2]) };
function find(i) { const P = uf.parent; let r = i; while (P[r] !== r) r = P[r]; while (P[i] !== r) { const n = P[i]; P[i] = r; i = n; } return r; }
function analyze(lv) {
  const L = lv.L, occ = lv.occ, lat = st.lattice, P = uf.parent, S = uf.size, F = uf.flag;
  let cnt = 0;
  for (let i = 0; i < L * L; i++) { P[i] = i; S[i] = 1; F[i] = (i < L ? 1 : 0) | (i >= L * (L - 1) ? 2 : 0); }
  for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
    const i = y * L + x; if (!occ[i]) continue; cnt++;
    for (const [dx, dy] of nbAt(lat, x, y)) {
      const X = x + dx, Y = y + dy; if (X < 0 || X >= L || Y < 0 || Y >= L) continue;
      const j = Y * L + X; if (j < i || !occ[j]) continue;      // 各辺を1回だけ
      let a = find(i), c = find(j); if (a === c) continue;
      if (S[a] < S[c]) [a, c] = [c, a];
      P[c] = a; S[a] += S[c]; F[a] |= F[c];
    }
  }
  let big = -1, bs = 0, span = -1;
  for (let i = 0; i < L * L; i++) {
    if (!occ[i] || P[i] !== i) continue;
    if (S[i] > bs) { bs = S[i]; big = i; }
    if (F[i] === 3) span = i;
  }
  const col = lv.col;
  for (let i = 0; i < L * L; i++) {
    if (!occ[i]) { col[i] = 0; continue; }
    const r = find(i); col[i] = r === span ? 3 : r === big ? 2 : 1;
  }
  lv.frac = cnt / (L * L); lv.span = span >= 0;
}

// ------------------------------------------------------------ 描画
let palette;
function readPalette() {
  const css = getComputedStyle(document.documentElement);
  const hex = (v) => { const c = css.getPropertyValue(v).trim(); return [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16)); };
  palette = [hex("--empty"), hex("--occ"), hex("--big"), hex("--span"), hex("--panel")];
}

function drawLevel(lv) {
  const { canvas, img } = lv, W = canvas.width, H = canvas.height, L = lv.L, d = img.data, col = lv.col;
  const tri = st.lattice === "tri", honey = st.lattice === "honey";
  const cw = tri ? W / (L * 1.5) : W / L, ch = tri ? H / L : H / L;
  let k = 0;
  for (let Y = 0; Y < H; Y++) {
    const y = Math.min(L - 1, (Y / ch) | 0);
    const off = tri ? y * 0.5 : 0;
    for (let X = 0; X < W; X++, k += 4) {
      const x = Math.floor(X / cw - off);
      let c = (x < 0 || x >= L) ? palette[4] : palette[col[y * L + x]];
      if (honey && ch >= 4 && y < L - 1 && x >= 0 && x < L && ((x + y) & 1) && Y - y * ch >= ch - Math.max(1, ch / 8)) c = palette[4];
      d[k] = c[0]; d[k + 1] = c[1]; d[k + 2] = c[2]; d[k + 3] = 255;
    }
  }
  lv.ctx.putImageData(img, 0, 0);
}

function update() {
  const p = st.p;
  const lv0 = levels[0];
  for (let i = 0; i < u0.length; i++) lv0.occ[i] = u0[i] < p ? 1 : 0;
  for (let k = 1; k < levels.length; k++) coarsen(levels[k - 1], levels[k]);
  let pk = p;
  levels.forEach((lv, k) => {
    analyze(lv); drawLevel(lv);
    lv.pred = pk; pk = R(curve, pk);
    lv.info.innerHTML = `<b>レベル ${k}</b>（${lv.L}×${lv.L}）<br>占有率 ${lv.frac.toFixed(3)}` +
      (k ? `<span class="pred">（R を ${k} 回: ${lv.pred.toFixed(3)}）</span>` : "") +
      (lv.span ? `<span class="chip">上下が繋がる</span>` : "");
  });
  $("pval").textContent = p.toFixed(3);
  const fp = fixedPoint(curve).p, last = levels[levels.length - 1].frac;
  const msg = $("flow-msg");
  if (Math.abs(p - fp) < 0.012) msg.textContent = "p ≈ p*：何段粗くしても、占有率も見た目もあまり変わりません（臨界点・自己相似）。";
  else if (p < fp) msg.textContent = `p < p*：粗くするほど空になっていきます（0 へ流れる）。最後の段の占有率 ${last.toFixed(2)}。`;
  else msg.textContent = `p > p*：粗くするほど埋まっていきます（1 へ流れる）。最後の段の占有率 ${last.toFixed(2)}。`;
  drawFlow();
}

function drawFlow() {
  const cv = $("flow"), g = cv.getContext("2d"), W = cv.width, H = cv.height;
  const css = getComputedStyle(document.documentElement), col = (v) => css.getPropertyValue(v).trim();
  const Lm = 44, Rm = 28, Tm = 28, Bm = 36;
  const X = (p) => Lm + p * (W - Lm - Rm), Y = (q) => H - Bm - q * (H - Tm - Bm);
  g.clearRect(0, 0, W, H);
  g.strokeStyle = col("--line"); g.lineWidth = 1;
  g.strokeRect(X(0), Y(1), X(1) - X(0), Y(0) - Y(1));
  g.setLineDash([4, 4]); g.strokeStyle = col("--muted");
  g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(1), Y(1)); g.stroke(); g.setLineDash([]);
  // R(p)
  g.strokeStyle = col("--big"); g.lineWidth = 2.5; g.beginPath();
  for (let i = 0; i <= 200; i++) { const p = i / 200; i ? g.lineTo(X(p), Y(R(curve, p))) : g.moveTo(X(p), Y(R(curve, p))); }
  g.stroke();
  // 固定点と本当の p_c
  const fp = fixedPoint(curve).p;
  g.fillStyle = col("--ink");
  for (const q of [0, 1, fp]) if (isFinite(q)) { g.beginPath(); g.arc(X(q), Y(q), q === fp ? 6 : 4, 0, 7); q === fp ? g.stroke() : g.fill(); }
  g.strokeStyle = col("--area"); g.lineWidth = 1.5; g.setLineDash([2, 3]);
  g.beginPath(); g.moveTo(X(PC[st.lattice]), Y(0)); g.lineTo(X(PC[st.lattice]), Y(1)); g.stroke(); g.setLineDash([]);
  // 流れの向き（下端の矢印）
  g.fillStyle = col("--muted");
  for (let i = 1; i < 10; i++) {
    const p = i / 10; if (Math.abs(p - fp) < 0.04) continue;
    const dir = R(curve, p) > p ? 1 : -1, x = X(p), y = Y(0) + 16;
    g.beginPath(); g.moveTo(x + 6 * dir, y); g.lineTo(x - 4 * dir, y - 4); g.lineTo(x - 4 * dir, y + 4); g.fill();
  }
  // 階段（cobweb）
  g.strokeStyle = col("--span"); g.lineWidth = 2; g.beginPath();
  let p = st.p; g.moveTo(X(p), Y(0));
  for (let k = 0; k < 12; k++) {
    const q = R(curve, p);
    g.lineTo(X(p), Y(q)); g.lineTo(X(q), Y(q));
    p = q;
  }
  g.stroke();
  // 各段の実測値
  g.font = "12px system-ui";
  levels.forEach((lv, k) => {
    const x = X(lv.frac), y = Y(lv.frac);
    g.fillStyle = col("--span"); g.beginPath(); g.arc(x, y, 4.5, 0, 7); g.fill();
    g.fillStyle = col("--ink"); g.fillText(String(k), x + 6, y - 6);
  });
  g.fillStyle = col("--muted");
  for (let i = 0; i <= 10; i += 2) { g.fillText((i / 10).toFixed(1), X(i / 10) - 9, H - 4); g.fillText((i / 10).toFixed(1), 8, Y(i / 10) + 4); }
  g.font = "italic 14px system-ui"; g.fillStyle = col("--ink");
  g.fillText("p", X(1) + 8, Y(0) + 5); g.fillText("p' = R(p)", X(0), Tm - 10);
}

// ------------------------------------------------------------ 構築
function build() {
  const b = st.b, box = $("levels");
  box.innerHTML = "";
  levels = [];
  for (let L = L0[b]; L >= 2 && levels.length < 6; L /= b) {
    const wrap = document.createElement("figure"); wrap.className = "level";
    const canvas = document.createElement("canvas");
    const tri = st.lattice === "tri";
    canvas.width = tri ? 480 : 360; canvas.height = tri ? Math.round(480 / 1.5 * Math.sqrt(3) / 2) : 360;
    const info = document.createElement("figcaption");
    wrap.append(canvas, info); box.appendChild(wrap);
    const ctx = canvas.getContext("2d");
    levels.push({ L, occ: new Uint8Array(L * L), col: new Uint8Array(L * L), tie: new Float32Array(L * L),
                  canvas, ctx, img: ctx.createImageData(canvas.width, canvas.height), info });
  }
  resample(false);
}

function resample(draw = true) {
  const L = L0[st.b];
  u0 = new Float32Array(L * L);
  for (let i = 0; i < u0.length; i++) u0[i] = rand();
  for (const lv of levels) for (let i = 0; i < lv.tie.length; i++) lv.tie[i] = rand();
  if (draw !== false) update();
}

function setCurve() {
  curve = counts(st.lattice, st.rule, st.b);
  const fp = fixedPoint(curve);
  $("fix-val").textContent = isFinite(fp.p) ? fp.p.toFixed(3) : "なし";
  $("pc-val").textContent = PC[st.lattice].toFixed(st.lattice === "tri" ? 1 : 4);
  $("rule-note").textContent = RULE_NOTE[st.rule];
  placeMark($("fix-mark"), fp.p); placeMark($("pc-mark"), PC[st.lattice]);
  // 表: 現在の格子での全ルール × b の固定点と ν
  let html = "<tr><th>ルール</th><th>b=2</th><th>b=3</th><th>b=4</th></tr>";
  for (const rule of Object.keys(RULE_NAME)) {
    html += `<tr${rule === st.rule ? ' class="on"' : ""}><td>${RULE_NAME[rule]}</td>`;
    for (const b of [2, 3, 4]) {
      const f = fixedPoint(counts(st.lattice, rule, b));
      const cur = rule === st.rule && b === st.b;
      html += `<td${cur ? ' class="cur"' : ""}>${isFinite(f.p) ? f.p.toFixed(3) : "–"}<small>ν ${isFinite(f.nu) ? f.nu.toFixed(2) : "–"}</small></td>`;
    }
    html += "</tr>";
  }
  html += `<tr class="truth"><td>正確な値</td><td colspan="3">p<sub>c</sub> = ${{ tri: "1/2", square: "0.5927", honey: "0.6970" }[st.lattice]}、ν = 4/3</td></tr>`;
  $("fix-table").innerHTML = html;
}

function placeMark(m, x) {
  if (!isFinite(x)) { m.style.display = "none"; return; }
  m.style.display = "block";
  m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`;
}

let sweeping = false;
function sweep() {
  if (sweeping) { sweeping = false; return; }
  sweeping = true; $("sweep").textContent = "■ 止める";
  let p = 0, hold = 0; const fp = fixedPoint(curve).p;
  const step = () => {
    if (!sweeping) { $("sweep").textContent = "▶ 0→1 を再生"; return; }
    if (hold > 0) hold--;
    else { const before = p >= fp; p = Math.min(1, p + 0.004); if (!before && p >= fp) hold = 60; }
    st.p = p; $("p").value = p; update();
    if (p >= 1) { sweeping = false; $("sweep").textContent = "▶ 0→1 を再生"; return; }
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

function seg(id, key, conv, after) {
  $(id).querySelectorAll("button").forEach((btn) => btn.addEventListener("click", () => {
    st[key] = conv(btn.dataset.v);
    $(id).querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === btn));
    after();
  }));
}

function init() {
  readPalette();
  $("p").value = st.p;
  $("p").addEventListener("input", (e) => { st.p = +e.target.value; update(); });
  $("resample").addEventListener("click", () => resample());
  $("sweep").addEventListener("click", sweep);
  $("to-fix").addEventListener("click", () => { const f = fixedPoint(curve).p; if (isFinite(f)) { st.p = f; $("p").value = f; update(); } });
  $("to-pc").addEventListener("click", () => { st.p = PC[st.lattice]; $("p").value = st.p; update(); });
  seg("lattice", "lattice", (v) => v, () => { setCurve(); build(); update(); });
  seg("rule", "rule", (v) => v, () => { setCurve(); update(); });
  seg("bsize", "b", (v) => +v, () => { setCurve(); build(); update(); });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { readPalette(); update(); });
  setCurve(); build(); update();
}
init();
