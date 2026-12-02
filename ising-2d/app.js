// 2次元イジング模型: モンテカルロ（Wolff / メトロポリス）と 3×3 多数決のブロックスピン変換
//   E = −J Σ s_i s_j − h Σ s_i（J = 1、正方格子 243×243、周期境界）
"use strict";

const $ = (id) => document.getElementById(id);
const L = 243, N = L * L, B = 3, TC = 2 / Math.log(1 + Math.SQRT2);
const st = { T: TC, h: 0, speed: 2, paused: false, algo: "wolff" };
const s = new Int8Array(N);
let levels = [];                       // { L, s: Int8Array, canvas, ctx, img, info }
const cAvg = [], mAvg = { m: 0, am: 0, n: 0 };
let history = [];                      // 磁化の測定点 [T, |m|]

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}

// 近傍（周期境界）
const R = new Int32Array(N), Lf = new Int32Array(N), U = new Int32Array(N), D = new Int32Array(N);
for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
  const i = y * L + x;
  R[i] = y * L + (x + 1) % L; Lf[i] = y * L + (x + L - 1) % L;
  D[i] = ((y + 1) % L) * L + x; U[i] = ((y + L - 1) % L) * L + x;
}

// ------------------------------------------------------------ 更新
function metropolisSweep() {
  const T = st.T, h = st.h;
  const acc = new Float64Array(5 * 2);           // ΔE = 2 s (Σ近傍 + h) の受理確率を前計算
  for (let k = 0; k < 5; k++) for (let sg = 0; sg < 2; sg++) {
    const nb = 2 * k - 4, sv = sg ? 1 : -1, dE = 2 * sv * (nb + h);
    acc[k * 2 + sg] = dE <= 0 ? 1 : Math.exp(-dE / T);
  }
  for (let n = 0; n < N; n++) {
    const i = (rand() * N) | 0, sv = s[i];
    const k = (s[R[i]] + s[Lf[i]] + s[U[i]] + s[D[i]] + 4) >> 1;
    if (rand() < acc[k * 2 + (sv > 0 ? 1 : 0)]) s[i] = -sv;
  }
}

const stack = new Int32Array(N);
function wolffSweep() {                          // 合計でおよそ N 個のスピンを反転させるまで塊を反転
  const pAdd = 1 - Math.exp(-2 / st.T);
  let flipped = 0, tries = 0;
  while (flipped < N && tries < N) {
    tries++;
    const seedI = (rand() * N) | 0, sv = s[seedI];
    let sp = 0; stack[sp++] = seedI; s[seedI] = -sv; flipped++;
    while (sp) {
      const i = stack[--sp];
      const nb = [R[i], Lf[i], U[i], D[i]];
      for (let k = 0; k < 4; k++) {
        const j = nb[k];
        if (s[j] === sv && rand() < pAdd) { s[j] = -sv; stack[sp++] = j; flipped++; }
      }
    }
  }
}

// ------------------------------------------------------------ ブロックスピン変換と測定
function coarsen() {
  for (let k = 1; k < levels.length; k++) {
    const f = levels[k - 1], c = levels[k], Lc = c.L, Lfine = f.L;
    for (let Y = 0; Y < Lc; Y++) for (let X = 0; X < Lc; X++) {
      let sum = 0;
      for (let dy = 0; dy < B; dy++) for (let dx = 0; dx < B; dx++) sum += f.s[(Y * B + dy) * Lfine + X * B + dx];
      c.s[Y * Lc + X] = sum > 0 ? 1 : -1;
    }
  }
}

function neighborCorr(lv) {                      // 上下左右の隣どうしの相関（周期境界）
  const n = lv.L, a = lv.s; let c = 0;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = y * n + x;
    c += a[i] * (a[y * n + (x + 1) % n] + a[((y + 1) % n) * n + x]);
  }
  return c / (2 * n * n);
}

function measure() {
  let m = 0; for (let i = 0; i < N; i++) m += s[i]; m /= N;
  const a = 0.04;
  mAvg.m = m;
  mAvg.am = mAvg.n ? (1 - a) * mAvg.am + a * Math.abs(m) : Math.abs(m); mAvg.n++;
  levels.forEach((lv, k) => {
    const c = neighborCorr(lv);
    cAvg[k] = cAvg[k] === undefined ? c : (1 - a) * cAvg[k] + a * c;
  });
}

const onsager = (T) => (T >= TC - 0.001 ? 0 : (1 - Math.sinh(2 / T) ** -4) ** 0.125);   // T_c ではちょうど 0

// ------------------------------------------------------------ 描画
let pal;
function readPalette() {
  const css = getComputedStyle(document.documentElement);
  pal = (v) => css.getPropertyValue(v).trim();
}
const rgb = (c) => [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16));

function drawLevels() {
  const up = rgb(pal("--up")), dn = rgb(pal("--down"));
  levels.forEach((lv, k) => {
    const d = lv.img.data;
    for (let i = 0; i < lv.L * lv.L; i++) {
      const c = lv.s[i] > 0 ? up : dn, o = 4 * i;
      d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 255;
    }
    lv.ctx.putImageData(lv.img, 0, 0);
    let m = 0; for (let i = 0; i < lv.L * lv.L; i++) m += lv.s[i];
    lv.info.innerHTML = `<b>レベル ${k}</b>（${lv.L}×${lv.L}）<br>磁化 ${(m / (lv.L * lv.L)).toFixed(2)}、隣の相関 ${(cAvg[k] ?? 0).toFixed(2)}`;
  });
}

function axes(g, W, H, xl, yl, xr = [0, 1], yr = [0, 1]) {
  const Lm = 58, Rm = 20, Tm = 34, Bm = 46;
  const X = (v) => Lm + (v - xr[0]) / (xr[1] - xr[0]) * (W - Lm - Rm), Y = (v) => H - Bm - (v - yr[0]) / (yr[1] - yr[0]) * (H - Tm - Bm);
  g.clearRect(0, 0, W, H);
  g.strokeStyle = pal("--line"); g.lineWidth = 1; g.strokeRect(X(xr[0]), Y(yr[1]), X(xr[1]) - X(xr[0]), Y(yr[0]) - Y(yr[1]));
  g.fillStyle = pal("--muted"); g.font = "17px system-ui";
  for (let k = 0; k <= 5; k++) {
    const vx = xr[0] + (xr[1] - xr[0]) * k / 5, vy = yr[0] + (yr[1] - yr[0]) * k / 5;
    g.fillText(vx.toFixed(1), X(vx) - 12, H - 20); g.fillText(vy.toFixed(1), 10, Y(vy) + 6);
  }
  g.font = "italic 18px system-ui"; g.fillStyle = pal("--ink");
  g.fillText(xl, X(xr[1]) - g.measureText(xl).width, H - 2); g.fillText(yl, X(xr[0]), Tm - 10);
  return { X, Y };
}

function drawFlow() {
  const cv = $("flow"), g = cv.getContext("2d");
  const { X, Y } = axes(g, cv.width, cv.height, "c_k", "c_k+1");
  g.setLineDash([4, 4]); g.strokeStyle = pal("--muted"); g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(1), Y(1)); g.stroke(); g.setLineDash([]);
  const c = cAvg.map((v) => Math.max(0, v ?? 0));
  g.strokeStyle = pal("--span"); g.lineWidth = 2; g.beginPath();
  for (let k = 0; k + 1 < c.length; k++) {           // 階段: (c_k, c_k) → (c_k, c_{k+1}) → (c_{k+1}, c_{k+1})
    if (k === 0) g.moveTo(X(c[0]), Y(c[0]));
    g.lineTo(X(c[k]), Y(c[k + 1])); g.lineTo(X(c[k + 1]), Y(c[k + 1]));
  }
  g.stroke();
  g.font = "16px system-ui";
  c.forEach((v, k) => {
    g.fillStyle = pal("--span"); g.beginPath(); g.arc(X(v), Y(v), 5, 0, 7); g.fill();
    g.fillStyle = pal("--ink"); g.fillText(String(k), X(v) + 7, Y(v) - 7);
  });
  g.fillStyle = pal("--ink"); g.beginPath(); g.arc(X(0), Y(0), 5, 0, 7); g.fill();
  g.strokeStyle = pal("--ink"); g.lineWidth = 2; g.beginPath(); g.arc(X(1), Y(1), 6, 0, 7); g.stroke();
  g.fillStyle = pal("--muted"); g.font = "15px system-ui";
  g.fillText("T = ∞（無秩序）", X(0) + 10, Y(0) - 10); g.fillText("T = 0（そろう）", X(1) - 120, Y(1) + 24);
}

function drawMag() {
  const cv = $("mag"), g = cv.getContext("2d");
  const { X, Y } = axes(g, cv.width, cv.height, "T", "|m|", [1, 4], [0, 1]);
  g.strokeStyle = pal("--span"); g.setLineDash([2, 3]); g.lineWidth = 1.5;
  g.beginPath(); g.moveTo(X(TC), Y(0)); g.lineTo(X(TC), Y(1)); g.stroke(); g.setLineDash([]);
  g.strokeStyle = pal("--big"); g.lineWidth = 2.5; g.beginPath();
  for (let k = 0; k <= 300; k++) { const T = 1 + 3 * k / 300; k ? g.lineTo(X(T), Y(onsager(T))) : g.moveTo(X(T), Y(onsager(T))); }
  g.stroke();
  g.fillStyle = pal("--span"); g.globalAlpha = 0.5;
  for (const [T, m] of history) { g.beginPath(); g.arc(X(T), Y(m), 3.5, 0, 7); g.fill(); }
  g.globalAlpha = 1; g.beginPath(); g.arc(X(st.T), Y(mAvg.am), 6, 0, 7); g.fill();
  g.fillStyle = pal("--muted"); g.font = "15px system-ui"; g.fillText("T_c", X(TC) + 5, Y(0.95));
}

function updateText() {
  $("Tval").textContent = st.T.toFixed(3);
  $("s-m").textContent = mAvg.m.toFixed(3);
  $("s-am").textContent = mAvg.am.toFixed(3);
  $("s-ex").textContent = onsager(st.T).toFixed(3);
  const d = st.T - TC;
  $("msg").textContent = Math.abs(d) < 0.03 ? "T ≈ T_c：どの段にもあらゆる大きさの塊が残り、粗くしても見た目が変わりにくくなります。"
    : d > 0 ? "T > T_c：粗くするほどばらばらになります（無秩序へ流れる）。"
    : "T < T_c：粗くするほど一色にそろいます（秩序へ流れる）。";
}

let frameNo = 0;
function frame() {
  if (!st.paused) {
    for (let k = 0; k < st.speed; k++) (st.algo === "wolff" && st.h === 0 ? wolffSweep : metropolisSweep)();
    coarsen(); measure();
    if (++frameNo % 10 === 0 && mAvg.n > 30) { history.push([st.T, mAvg.am]); if (history.length > 400) history.shift(); }
    drawLevels(); drawFlow(); drawMag(); updateText();
  }
  requestAnimationFrame(frame);
}

function build() {
  const box = $("levels");
  for (let n = L; n >= 3; n /= B) {
    const wrap = document.createElement("figure"); wrap.className = "level";
    const canvas = document.createElement("canvas"); canvas.width = n; canvas.height = n; canvas.className = "pixel";
    const info = document.createElement("figcaption");
    wrap.append(canvas, info); box.appendChild(wrap);
    const ctx = canvas.getContext("2d");
    levels.push({ L: n, s: n === L ? s : new Int8Array(n * n), canvas, ctx, img: ctx.createImageData(n, n), info });
  }
}

function randomize() { for (let i = 0; i < N; i++) s[i] = rand() < 0.5 ? 1 : -1; mAvg.n = 0; cAvg.length = 0; }
function setT(T) { st.T = T; $("T").value = T; mAvg.n = 0; }

function init() {
  readPalette(); build(); randomize();
  const m = $("tc-mark"), x = (TC - 1) / 3;
  m.style.display = "block"; m.style.left = `calc(${(x * 100).toFixed(2)}% + ${(8 - 16 * x).toFixed(1)}px)`;
  $("T").addEventListener("input", (e) => { st.T = +e.target.value; mAvg.n = 0; });
  $("h").addEventListener("input", (e) => { st.h = +e.target.value; $("hval").textContent = st.h.toFixed(2); });
  $("speed").addEventListener("input", (e) => { st.speed = +e.target.value; $("speedval").textContent = st.speed; });
  $("pause").addEventListener("click", () => { st.paused = !st.paused; $("pause").textContent = st.paused ? "▶ 再開" : "❚❚ 一時停止"; });
  $("randomize").addEventListener("click", randomize);
  $("allup").addEventListener("click", () => { s.fill(1); mAvg.n = 0; });
  $("to-tc").addEventListener("click", () => setT(TC));
  const note = () => { $("algo-note").textContent = st.algo === "wolff"
    ? "同じ向きの塊をまとめて反転させます。臨界点の近くでもすぐに平衡に達します。"
    : "スピンを1つずつ反転させます。T_c の近くでは大きな塊がなかなか動かない（臨界減速）様子が見えます。"; };
  $("algo").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
    st.algo = b.dataset.v; $("algo").querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b)); note();
  }));
  note();
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", readPalette);
  requestAnimationFrame(frame);
}
init();
