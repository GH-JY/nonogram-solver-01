// Reusable cavity-BP core with clamping, damping, optional initial noise and
// hard cell masks (for decimation). Deterministic given cfg.seed.
import { lineCavity } from './bp-line.mjs';
import { verify } from './solver.mjs';

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function matchBlocks(vals, blocks) {
  let nb = 0, run = 0;
  for (let i = 0; i < vals.length; i++) {
    if (vals[i]) run++;
    else if (run) { if (nb >= blocks.length || blocks[nb] !== run) return false; nb++; run = 0; }
  }
  if (run) { if (nb >= blocks.length || blocks[nb] !== run) return false; nb++; }
  return nb === blocks.length;
}

export function countViol(puz, g) {
  const { w: W, h: H, rows, cols } = puz;
  const line = new Uint8Array(Math.max(W, H));
  let v = 0;
  for (let y = 0; y < H; y++) {
    for (let c = 0; c < W; c++) line[c] = g[y * W + c];
    if (!matchBlocks(line.subarray(0, W), rows[y])) v++;
  }
  for (let x = 0; x < W; x++) {
    for (let y = 0; y < H; y++) line[y] = g[y * W + x];
    if (!matchBlocks(line.subarray(0, H), cols[x])) v++;
  }
  return v;
}

export function runBP(puz, cfg = {}) {
  const { w: W, h: H, rows, cols } = puz;
  const N = W * H;
  const sweeps = cfg.sweeps ?? 300;
  const alpha = cfg.alpha ?? 0.5;
  const loExp = cfg.loExp ?? -3;
  const hiExp = cfg.hiExp ?? 3;
  const nLoExp = cfg.annealLoExp ?? loExp; // gradual if annealing requested
  const nHiExp = cfg.annealHiExp ?? hiExp;
  const noise = cfg.noise ?? 0;
  const seed = cfg.seed ?? 1;
  const rand = mulberry32(seed);
  const checkEvery = cfg.checkEvery ?? 10;
  const masks = cfg.masks ?? null; // {fill: Uint8Array(N), empty: Uint8Array(N)} allowed=1

  const LOGW = new Float64Array(N);
  const LOGWC = new Float64Array(N);
  if (noise > 0) {
    for (let i = 0; i < N; i++) {
      LOGW[i] = (rand() * 2 - 1) * noise;
      LOGWC[i] = (rand() * 2 - 1) * noise;
    }
  } else {
    for (let i = 0; i < N; i++) { LOGW[i] = 0; LOGWC[i] = 0; }
  }

  const OUT = new Float64Array(128);
  const mf = new Uint8Array(128), me = new Uint8Array(128);
  const wbuf = new Float64Array(128);
  const g = new Uint8Array(N);

  let logLo = loExp, logHi = hiExp;
  let bestViol = 1e9, bestGrid = null, solved = false, iterDone = 0;
  let contradiction = false;

  if (cfg.initW) { LOGW.set(cfg.initW); LOGWC.set(cfg.initC); }

  function clampLog(v) { return v < logLo ? logLo : v > logHi ? logHi : v; }

  function updateRow(y) {
    const base = y * W;
    for (let c = 0; c < W; c++) {
      const i = base + c;
      mf[c] = masks ? masks.fill[i] : 1;
      me[c] = masks ? masks.empty[i] : 1;
      wbuf[c] = Math.exp(LOGWC[i]);
    }
    const Z = lineCavity(W, rows[y], wbuf, mf, me, OUT);
    if (Z === 0) { contradiction = true; return; }
    for (let c = 0; c < W; c++) {
      let o = OUT[c];
      if (o === Infinity) o = Math.exp(logHi); else if (o === 0) o = Math.exp(logLo);
      const lo = clampLog(Math.log(o));
      LOGW[base + c] = clampLog((1 - alpha) * LOGW[base + c] + alpha * lo);
    }
  }

  function updateCol(x) {
    for (let y = 0; y < H; y++) {
      const i = y * W + x;
      mf[y] = masks ? masks.fill[i] : 1;
      me[y] = masks ? masks.empty[i] : 1;
      wbuf[y] = Math.exp(LOGW[i]);
    }
    const Z = lineCavity(H, cols[x], wbuf, mf, me, OUT);
    if (Z === 0) { contradiction = true; return; }
    for (let y = 0; y < H; y++) {
      const i = y * W + x;
      let o = OUT[y];
      if (o === Infinity) o = Math.exp(logHi); else if (o === 0) o = Math.exp(logLo);
      const lo = clampLog(Math.log(o));
      LOGWC[i] = clampLog((1 - alpha) * LOGWC[i] + alpha * lo);
    }
  }

  const perm = new Int32Array(H + W);
  function sweep() {
    if (cfg.shuffle) {
      for (let k = 0; k < H + W; k++) perm[k] = k;
      for (let k = H + W - 1; k > 0; k--) {
        const r = (rand() * (k + 1)) | 0;
        const t = perm[k]; perm[k] = perm[r]; perm[r] = t;
      }
      for (let k = 0; k < H + W; k++) {
        const li = perm[k];
        if (li < H) updateRow(li); else updateCol(li - H);
        if (contradiction) return;
      }
    } else if (cfg.colFirst) {
      for (let x = 0; x < W; x++) { updateCol(x); if (contradiction) return; }
      for (let y = 0; y < H; y++) { updateRow(y); if (contradiction) return; }
    } else {
      for (let y = 0; y < H; y++) { updateRow(y); if (contradiction) return; }
      for (let x = 0; x < W; x++) { updateCol(x); if (contradiction) return; }
    }
  }

  function threshold() {
    let conf = 0;
    for (let i = 0; i < N; i++) {
      const s = LOGW[i] + LOGWC[i];
      g[i] = s > 0 ? 1 : 0;
      conf += Math.abs(s) > 8 ? 1 : 0;
    }
    return conf;
  }

  for (let it = 0; it < sweeps; it++) {
    if (sweeps > 1) {
      const f = it / (sweeps - 1);
      logLo = loExp + (nLoExp - loExp) * f;
      logHi = hiExp + (nHiExp - hiExp) * f;
    }
    sweep();
    iterDone = it + 1;
    if (contradiction) break;
    if ((it + 1) % checkEvery === 0 || it === sweeps - 1) {
      threshold();
      const v = countViol(puz, g);
      if (v < bestViol) { bestViol = v; bestGrid = g.slice(); }
      if (v === 0) { solved = true; break; }
    }
  }
  if (!bestGrid) { threshold(); bestGrid = g.slice(); bestViol = countViol(puz, g); }
  return { grid: g, bestGrid, bestViol, logW: LOGW, logC: LOGWC, solved: bestViol === 0 && !contradiction, contradiction, sweeps: iterDone };
}
