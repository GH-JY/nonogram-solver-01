// Deterministic work-budgeted solver pipeline (production candidate).
// All budgets are in work units (~42us each on the reference machine).
// A BP run is charged C_BP units per cell-sweep. No clock or env reads.
import { runBP } from './bp.mjs';
import { solveProbe } from './exact.mjs';
import { verify } from './solver.mjs';

const C_BP = 0.07; // units per cell-sweep
const NAMES = ['SO', 'ST', 'CO', 'BU'];

export function solveInstance(puz, cap) {
  const { w, h } = puz;
  const N = w * h;
  const events = [];
  let used = 0;
  let left = cap;

  function attempt(tag, fixed, probe, budget) {
    const b = Math.min(budget, left);
    if (b <= 0) { events.push(tag + ':--'); return null; }
    const r = solveProbe(puz, { budget: b, probe, branch: 'fewest', order: 'fill', seed: 1000, fixed });
    left -= r.work;
    used += r.work;
    if (r.solved) {
      const g = new Uint8Array(N);
      for (let i = 0; i < N; i++) g[i] = r.grid[i] === 1 ? 1 : 0;
      if (verify(puz, g)) { events.push(tag + ':OK(' + r.work + ')'); return g; }
      events.push(tag + ':BAD(' + r.work + ')');
      return null;
    }
    events.push(tag + ':' + NAMES[r.status] + '(' + r.work + ')');
    return null;
  }

  function bpRun(tag, sweeps, alpha, hi) {
    const charge = Math.round(C_BP * N * sweeps);
    if (charge > left) { events.push(tag + ':--'); return null; }
    left -= charge;
    used += charge;
    const bp = runBP(puz, { sweeps, alpha, hiExp: hi, loExp: -hi, seed: 1000, checkEvery: 20 });
    if (bp.solved) {
      const g = new Uint8Array(N);
      for (let i = 0; i < N; i++) g[i] = bp.bestGrid[i] === 1 ? 1 : 0;
      if (verify(puz, g)) { events.push(tag + ':BPOK'); return { bp, grid: g }; }
      events.push(tag + ':BPBAD');
    }
    return { bp, grid: null };
  }

  function band(bp, level) {
    const fixed = new Uint8Array(N);
    for (let i = 0; i < N; i++) {
      const s = bp.logW[i] + bp.logC[i];
      if (Math.abs(s) >= level) fixed[i] = s > 0 ? 1 : 2;
    }
    return fixed;
  }

  const done = (g) => ({ grid: g, used, events });

  // S0: cheap exact attempt from scratch (covers all small instances).
  let g = attempt('S0n', null, 'none', 1200);
  if (g) return done(g);

  // S1: hi5 alpha .5 primary (95/96 of portfolio successes).
  let r = bpRun('BP5', 200, 0.5, 5);
  if (r && r.grid) return done(r.grid);
  if (r) {
    g = attempt('L10n', band(r.bp, 10), 'none', 10000); if (g) return done(g);
    g = attempt('L10a', band(r.bp, 10), 'all', 110000); if (g) return done(g);
  }

  // S2: hi8 alpha .5 low-level probe-none band (oos5/oos10 rescue class).
  r = bpRun('BP8', 200, 0.5, 8);
  if (r && r.grid) return done(r.grid);
  if (r) {
    g = attempt('L4n', band(r.bp, 4), 'none', 70000); if (g) return done(g);
  }

  // S3: alpha=1 hi8 (oos2/oos3 rescue class).
  r = bpRun('BP1', 200, 1, 8);
  if (r && r.grid) return done(r.grid);
  if (r) {
    g = attempt('H12n', band(r.bp, 12), 'none', 45000); if (g) return done(g);
    g = attempt('H16n', band(r.bp, 16), 'none', 45000); if (g) return done(g);
  }

  // S4: hi3 hi-anneal (portfolio completeness, last resort).
  r = bpRun('BP3', 200, 0.5, 3);
  if (r && r.grid) return done(r.grid);
  if (r) {
    g = attempt('L6a', band(r.bp, 6), 'all', 135000); if (g) return done(g);
    g = attempt('L6n', band(r.bp, 6), 'none', 60000); if (g) return done(g);
    g = attempt('L5a', band(r.bp, 5), 'all', 60000); if (g) return done(g);
  }

  return { grid: null, used, events };
}

// Class-based caps and floors (work units), calibrated from the oos benchmark.
export const CLASS_CAPS = { small: 60000, mid: 260000, big: 400000 };
export const CLASS_FLOORS = { small: 2000, mid: 40000, big: 80000 };

export function classOf(puz) {
  const s = Math.max(puz.w, puz.h);
  return s <= 30 ? 'small' : s <= 55 ? 'mid' : 'big';
}

// Solve a whole set (array of puzzles in id order) under a global budget.
// Deterministic: allocation depends only on sizes and per-instance usage.
export function solveSet(puzzles, globalCap) {
  let remaining = globalCap;
  const results = [];
  for (let i = 0; i < puzzles.length; i++) {
    const puz = puzzles[i];
    const cls = classOf(puz);
    let reserve = 0;
    for (let j = i + 1; j < puzzles.length; j++) reserve += CLASS_FLOORS[classOf(puzzles[j])];
    const allow = Math.max(0, Math.min(CLASS_CAPS[cls], remaining - reserve));
    const r = solveInstance(puz, allow);
    remaining -= r.used;
    results.push({ cls, allow, ...r });
  }
  return { results, used: globalCap - remaining };
}

export const GLOBAL_CAP_DEFAULT = 750000;
