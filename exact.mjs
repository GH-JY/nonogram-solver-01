// Optimized exact nonogram search: in-place trial propagation with trail undo,
// failed-literal probing on unknown cells with agreement merging (kit-style),
// work budget counted in line solves. Every processed line is validated by the
// exact line solver (including fully-known lines), so contradictions are caught.
// Deterministic.
import { solveLine } from './line.mjs';

export const SOLVED = 0, STUCK = 1, CONTRA = 2, BUDGET = 3;

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export function solveProbe(puz, cfg = {}) {
  const { w, h, rows, cols } = puz;
  const N = w * h;
  const nLines = h + w;
  const maxL = Math.max(w, h);
  const budget = cfg.budget ?? 1e9;
  const probeMode = cfg.probe ?? 'all'; // 'all' | 'none'
  const branchMode = cfg.branch ?? 'fewest'; // 'fewest' | 'randline' | 'belief'
  const orderMode = cfg.order ?? 'fill'; // 'fill' | 'rand'
  const prio = cfg.prio ?? null; // belief log-odds per cell (used by 'belief')
  const rand = mulberry32(cfg.seed ?? 12345);

  const cell = new Uint8Array(N);
  const rowOf = new Uint16Array(N);
  for (let y = 0; y < h; y++) rowOf.fill(y, y * w, y * w + w);
  const unc = new Uint16Array(nLines);
  for (let y = 0; y < h; y++) unc[y] = w;
  for (let x = 0; x < w; x++) unc[h + x] = h;
  let unknownInit = N;
  if (cfg.fixed) {
    const fx = cfg.fixed;
    for (let i = 0; i < N; i++) {
      const v = fx[i];
      if (v) {
        cell[i] = v;
        const y = rowOf[i];
        unc[y]--; unc[h + (i - y * w)]--;
        unknownInit--;
      }
    }
  }
  const inQ = new Uint8Array(nLines);
  const q = new Int32Array(nLines);
  let qh = 0, qt = 0, qn = 0;
  const trail = new Int32Array(N + 16);
  let tl = 0;
  let unknownTotal = unknownInit;
  let work = 0;

  const knownBuf = new Uint8Array(maxL);
  const fm = new Uint8Array(maxL);
  const em = new Uint8Array(maxL);
  const tval = new Int8Array(N);
  const tmark = new Int32Array(N);
  let gen = 0;
  const listA = new Int32Array(N);
  const listM = new Int32Array(N);

  let lastIsRow = false, lastL = 0, lastBase = 0;

  for (let li = 0; li < nLines; li++) push(li);

  function push(li) {
    if (!inQ[li]) { inQ[li] = 1; q[qt] = li; qt++; if (qt === nLines) qt = 0; qn++; }
  }
  function setCell(idx, v) {
    cell[idx] = v;
    trail[tl++] = idx;
    const y = rowOf[idx];
    unc[y]--; unc[h + (idx - y * w)]--;
    unknownTotal--;
  }
  function undoTo(cp) {
    while (tl > cp) {
      const idx = trail[--tl];
      cell[idx] = 0;
      const y = rowOf[idx];
      unc[y]++; unc[h + (idx - y * w)]++;
      unknownTotal++;
    }
  }
  // solve one line into knownBuf/fm/em; records geometry in lastIsRow/lastL/lastBase
  function solveAt(li) {
    const isRow = li < h;
    const L = isRow ? w : h;
    const blocks = isRow ? rows[li] : cols[li - h];
    let base = 0;
    if (isRow) {
      base = li * w;
      for (let c = 0; c < L; c++) knownBuf[c] = cell[base + c];
    } else {
      const x = li - h;
      for (let y = 0; y < L; y++) knownBuf[y] = cell[y * w + x];
    }
    lastIsRow = isRow; lastL = L; lastBase = base;
    return solveLine(L, blocks, knownBuf, fm, em);
  }

  function validateAll() {
    for (let li = 0; li < nLines; li++) {
      if (++work > budget) return BUDGET;
      if (!solveAt(li)) return CONTRA;
    }
    return SOLVED;
  }

  // returns SOLVED/CONTRA/BUDGET after reaching a fixpoint (or STUCK when cells remain)
  function propagate() {
    while (qn > 0) {
      const li = q[qh]; qh++; if (qh === nLines) qh = 0; qn--;
      inQ[li] = 0;
      if (++work > budget) return BUDGET;
      if (!solveAt(li)) return CONTRA;
      if (lastIsRow) {
        const base = lastBase;
        for (let c = 0; c < lastL; c++) {
          if (knownBuf[c] !== 0) continue;
          if (fm[c]) { setCell(base + c, 1); push(h + c); }
          else if (em[c]) { setCell(base + c, 2); push(h + c); }
        }
      } else {
        const x = li - h;
        for (let y = 0; y < lastL; y++) {
          if (knownBuf[y] !== 0) continue;
          if (fm[y]) { setCell(y * w + x, 1); push(y); }
          else if (em[y]) { setCell(y * w + x, 2); push(y); }
        }
      }
      if (unknownTotal === 0) return validateAll();
    }
    return STUCK;
  }

  // try one value for cell c from the current state; leave state applied
  function trial(c, v) {
    const y = rowOf[c], x = c - y * w;
    setCell(c, v);
    push(y); push(h + x);
    return propagate();
  }

  function probe() {
    for (;;) {
      let moved = false;
      for (let c = 0; c < N; c++) {
        if (cell[c] !== 0) continue;
        const cp = tl;
        // A: FILL
        const stA = trial(c, 1);
        if (stA === SOLVED) return SOLVED;
        if (stA === BUDGET) return BUDGET;
        gen++;
        let lenA = 0;
        if (stA === STUCK) {
          for (let t = cp; t < tl; t++) {
            const idx = trail[t];
            tval[idx] = cell[idx];
            tmark[idx] = gen;
            listA[lenA++] = idx;
          }
        }
        undoTo(cp);
        // B: EMPTY
        const stB = trial(c, 2);
        if (stB === SOLVED) return SOLVED;
        if (stB === BUDGET) return BUDGET;
        if (stA === CONTRA && stB === CONTRA) { undoTo(cp); return CONTRA; }
        if (stA === CONTRA) {
          moved = true;
          continue; // B forced; keep applied
        }
        if (stB === CONTRA) {
          undoTo(cp);
          for (let k = 0; k < lenA; k++) {
            const idx = listA[k];
            setCell(idx, tval[idx]);
            const y = rowOf[idx];
            push(y); push(h + (idx - y * w));
          }
          moved = true;
          const st = propagate();
          if (st === CONTRA) return CONTRA;
          if (st === SOLVED) return SOLVED;
          if (st === BUDGET) return BUDGET;
          continue;
        }
        // both STUCK: keep cells assigned identically by both closures
        let lenM = 0;
        for (let t = cp; t < tl; t++) {
          const idx = trail[t];
          if (tmark[idx] === gen && tval[idx] === cell[idx]) listM[lenM++] = idx;
        }
        undoTo(cp);
        if (lenM > 0) {
          moved = true;
          for (let k = 0; k < lenM; k++) {
            const idx = listM[k];
            setCell(idx, tval[idx]);
            const y = rowOf[idx];
            push(y); push(h + (idx - y * w));
          }
          const st = propagate();
          if (st === CONTRA) return CONTRA;
          if (st === SOLVED) return SOLVED;
          if (st === BUDGET) return BUDGET;
        }
      }
      if (!moved) return STUCK;
    }
  }

  function firstUnknown(li) {
    if (li < h) {
      const base = li * w;
      for (let c = 0; c < w; c++) if (cell[base + c] === 0) return base + c;
    } else {
      const x = li - h;
      for (let y = 0; y < h; y++) if (cell[y * w + x] === 0) return y * w + x;
    }
    return -1;
  }

  function pickBranch() {
    if (branchMode === 'belief' && prio) {
      let best = -1, bv = -1;
      for (let c = 0; c < N; c++) {
        if (cell[c] !== 0) continue;
        const a = Math.abs(prio[c]);
        if (a > bv) { bv = a; best = c; }
      }
      return best;
    }
    if (branchMode === 'randline') {
      let cnt = 0;
      for (let li = 0; li < nLines; li++) if (unc[li] > 0) cnt++;
      if (cnt === 0) return -1;
      let r = (rand() * cnt) | 0;
      let li = -1;
      for (let k = 0; k < nLines; k++) {
        if (unc[k] > 0) { if (r === 0) { li = k; break; } r--; }
      }
      if (li < 0) return -1;
      // random unknown cell in line li
      const kth = (rand() * unc[li]) | 0;
      let seen = 0;
      if (li < h) {
        const base = li * w;
        for (let c = 0; c < w; c++) if (cell[base + c] === 0) { if (seen === kth) return base + c; seen++; }
      } else {
        const x = li - h;
        for (let y = 0; y < h; y++) if (cell[y * w + x] === 0) { if (seen === kth) return y * w + x; seen++; }
      }
      return -1;
    }
    let best = -1, bn = 1e9;
    for (let li = 0; li < nLines; li++) {
      const u = unc[li];
      if (u > 0 && u < bn) { bn = u; best = li; }
    }
    if (best < 0) return -1;
    return firstUnknown(best);
  }

  function dfs() {
    let st = propagate();
    if (st !== STUCK) return st;
    if (probeMode !== 'none') {
      st = probe();
      if (st !== STUCK) return st;
    }
    const c = pickBranch();
    if (c < 0) return validateAll();
    const first = branchMode === 'belief' && prio ? (prio[c] > 0 ? 1 : 2)
      : orderMode === 'rand' && rand() < 0.5 ? 2 : 1;
    const second = 3 - first;
    const cp = tl;
    let stA = trial(c, first);
    if (stA === SOLVED) return SOLVED;
    if (stA === BUDGET) return BUDGET;
    if (stA === STUCK) {
      const st = dfs();
      if (st === SOLVED) return SOLVED;
      if (st === BUDGET) return BUDGET;
      // subtree exhausted: value first yields no solution
    }
    undoTo(cp);
    let stB = trial(c, second);
    if (stB === SOLVED) return SOLVED;
    if (stB === BUDGET) return BUDGET;
    if (stB === STUCK) {
      const st = dfs();
      if (st === SOLVED) return SOLVED;
      if (st === BUDGET) return BUDGET;
    }
    undoTo(cp);
    return CONTRA;
  }

  const st = dfs();
  return { status: st, solved: st === SOLVED, grid: cell, work };
}
