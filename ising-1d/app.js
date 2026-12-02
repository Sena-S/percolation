// 1次元イジング模型: 熱浴法のモンテカルロと、スピンを1つおきに間引くくりこみ（デシメーション）
//   E = −J Σ s_i s_{i+1} − h Σ s_i（J = 1、周期境界）
//   デシメーション（h = 0）: t = tanh(J/T) は t' = t² に、相関長 ξ = −1/ln t は ξ/2 になる
"use strict";

const $ = (id) => document.getElementById(id);
const N = 3200, LEVELS = 6, SHOW = 400, PER = 100;   // 鎖 3,200 スピン。時空図は先頭 400、各段は 100 個ずつ表示
const st = { T: 1.0, h: 0, speed: 3, paused: false };
const s = new Int8Array(N);
const corr = new Float64Array(LEVELS);           // 各段の隣どうしの相関（移動平均）
let corrInit = false;

// ------------------------------------------------------------ 乱数
let seed = (Date.now() ^ (Math.random() * 2 ** 32)) >>> 0;
function rand() {
  seed = (seed + 0x6D2B79F5) >>> 0;
  let x = seed;
  x = Math.imul(x ^ (x >>> 15), x | 1);
  x ^= x + Math.imul(x ^ (x >>> 7), x | 61);
  return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
}

// 温度スライダー（0..1）を対数目盛りで T = 0.2〜5 に
const toT = (x) => 0.2 * 25 ** x, fromT = (T) => Math.log(T / 0.2) / Math.log(25);

function sweep() {
  const T = st.T, h = st.h;
  for (let k = 0; k < N; k++) {
    const i = (rand() * N) | 0;
    const H = s[(i + N - 1) % N] + s[(i + 1) % N] + h;
    s[i] = rand() < 1 / (1 + Math.exp(-2 * H / T)) ? 1 : -1;
  }
}

function measure() {
  const a = 0.03;                                 // 移動平均の重み
  for (let k = 0; k < LEVELS; k++) {
    const d = 1 << k; let c = 0;
    for (let i = 0; i < N; i++) c += s[i] * s[(i + d) % N];
    c /= N;
    corr[k] = corrInit ? (1 - a) * corr[k] + a * c : c;
  }
  corrInit = true;
}

// ------------------------------------------------------------ 描画
let pal;
function readPalette() {
  const css = getComputedStyle(document.documentElement);
  pal = (v) => css.getPropertyValue(v).trim();
}
const hex = (c) => [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16));

function pushRow() {                              // 時空図を1行ずらして、いちばん下に今の鎖を描く
  const cv = $("st"), g = cv.getContext("2d"), W = cv.width, H = cv.height, rh = 2, cw = W / SHOW;
  g.drawImage(cv, 0, rh, W, H - rh, 0, 0, W, H - rh);
  const up = pal("--up"), down = pal("--down");
  for (let i = 0; i < SHOW; i++) { g.fillStyle = s[i] > 0 ? up : down; g.fillRect(i * cw, H - rh, cw + 0.5, rh); }
}

function drawLevels() {
  const cv = $("levels"), g = cv.getContext("2d"), W = cv.width, H = cv.height;
  const Lm = 96, gap = 10, sh = (H - gap * (LEVELS - 1)) / LEVELS;
  g.clearRect(0, 0, W, H);
  const up = pal("--up"), down = pal("--down");
  for (let k = 0; k < LEVELS; k++) {
    // どの段も同じマスの大きさで 100 個: 間引いた鎖を「同じ尺度」で並べる
    const d = 1 << k, cw = (W - Lm) / PER, y = k * (sh + gap);
    for (let j = 0; j < PER; j++) { g.fillStyle = s[j * d] > 0 ? up : down; g.fillRect(Lm + j * cw, y, cw + 0.4, sh); }
    g.fillStyle = pal("--ink"); g.font = "bold 17px system-ui"; g.fillText(`${k}回`, 4, y + sh / 2 - 2);
    g.fillStyle = pal("--muted"); g.font = "15px system-ui"; g.fillText(`${d}個おき`, 4, y + sh / 2 + 17);
  }
}

function drawFlow() {
  const cv = $("flow"), g = cv.getContext("2d"), W = cv.width, H = cv.height;
  const L = 58, Rm = 20, Tm = 34, B = 46;
  const X = (v) => L + v * (W - L - Rm), Y = (v) => H - B - v * (H - Tm - B);
  g.clearRect(0, 0, W, H);
  g.strokeStyle = pal("--line"); g.lineWidth = 1; g.strokeRect(X(0), Y(1), X(1) - X(0), Y(0) - Y(1));
  g.setLineDash([4, 4]); g.strokeStyle = pal("--muted"); g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(1), Y(1)); g.stroke(); g.setLineDash([]);
  g.strokeStyle = pal("--big"); g.lineWidth = 2.5; g.beginPath();
  for (let k = 0; k <= 100; k++) { const t = k / 100; k ? g.lineTo(X(t), Y(t * t)) : g.moveTo(X(t), Y(0)); }
  g.stroke();
  const t0 = Math.tanh(1 / st.T);
  g.strokeStyle = pal("--span"); g.lineWidth = 2; g.beginPath(); g.moveTo(X(t0), Y(0));
  let t = t0;
  for (let k = 0; k < LEVELS - 1; k++) { const t2 = t * t; g.lineTo(X(t), Y(t2)); g.lineTo(X(t2), Y(t2)); t = t2; }
  g.stroke();
  g.fillStyle = pal("--ink"); g.beginPath(); g.arc(X(0), Y(0), 5, 0, 7); g.fill();
  g.strokeStyle = pal("--ink"); g.lineWidth = 2; g.beginPath(); g.arc(X(1), Y(1), 6, 0, 7); g.stroke();
  g.font = "15px system-ui"; g.fillText("T = ∞（無秩序）", X(0) + 8, Y(0) - 10); g.fillText("T = 0", X(1) - 52, Y(1) + 22);
  for (let k = 0; k < LEVELS; k++) {               // 実測（各段の隣どうしの相関）
    const c = Math.max(0, corr[k]);
    g.fillStyle = pal("--span"); g.beginPath(); g.arc(X(c), Y(c), 5, 0, 7); g.fill();
    if (k < 4) { g.fillStyle = pal("--ink"); g.fillText(String(k), X(c) + 7, Y(c) - 7); }
  }
  g.fillStyle = pal("--muted");
  for (let i = 1; i < 10; i++) { const x = X(i / 10), y = Y(0) + 16; g.beginPath(); g.moveTo(x - 6, y); g.lineTo(x + 4, y - 4); g.lineTo(x + 4, y + 4); g.fill(); }
  g.font = "17px system-ui";
  for (let k = 0; k <= 10; k += 2) { g.fillText((k / 10).toFixed(1), X(k / 10) - 12, H - 4); g.fillText((k / 10).toFixed(1), 10, Y(k / 10) + 6); }
  g.font = "italic 18px system-ui"; g.fillStyle = pal("--ink");
  g.fillText("t", X(1) - 8, H - 22); g.fillText("t' = t²", X(0), Tm - 10);
}

function updateText() {
  const T = st.T, t = Math.tanh(1 / T), xi = -1 / Math.log(t);
  let m = 0; for (let i = 0; i < N; i++) m += s[i];
  $("Tval").textContent = T.toFixed(2);
  $("s-m").textContent = (m / N).toFixed(3);
  $("s-c").textContent = `${corr[0].toFixed(3)}（理論 ${st.h === 0 ? t.toFixed(3) : "–"}）`;
  $("s-xi").textContent = st.h === 0 ? (xi > 1e4 ? "> 10⁴" : xi.toFixed(1)) : "–";
  const seq = []; let u = t; for (let k = 0; k < 4; k++) { u = u * u; seq.push(u.toFixed(2)); }
  $("msg").textContent = `t = tanh(1/T) = ${t.toFixed(3)}。間引くたびに ${seq.join(" → ")} … と 0 に近づきます。`;
}

function frame() {
  if (!st.paused) {
    for (let k = 0; k < st.speed; k++) { sweep(); measure(); pushRow(); }
    drawLevels(); drawFlow(); updateText();
  }
  requestAnimationFrame(frame);
}

function randomize() { for (let i = 0; i < N; i++) s[i] = rand() < 0.5 ? 1 : -1; corrInit = false; }

function init() {
  readPalette();
  randomize();
  $("T").value = fromT(st.T);
  $("T").addEventListener("input", (e) => { st.T = toT(+e.target.value); });
  $("h").addEventListener("input", (e) => { st.h = +e.target.value; $("hval").textContent = st.h.toFixed(2); });
  $("speed").addEventListener("input", (e) => { st.speed = +e.target.value; $("speedval").textContent = st.speed; });
  $("pause").addEventListener("click", () => { st.paused = !st.paused; $("pause").textContent = st.paused ? "▶ 再開" : "❚❚ 一時停止"; });
  $("randomize").addEventListener("click", randomize);
  $("allup").addEventListener("click", () => { s.fill(1); corrInit = false; });
  $("t-low").addEventListener("click", () => { st.T = 0.5; $("T").value = fromT(0.5); });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", readPalette);
  const g = $("st").getContext("2d"); g.fillStyle = pal("--bg"); g.fillRect(0, 0, 800, 360);
  requestAnimationFrame(frame);
}
init();
