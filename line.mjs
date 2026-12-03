// Exact nonogram line solver (optimized marking pass).
// Identical semantics to line.mjs solveLine: computes forced fill/empty cells
// across all consistent placements and detects contradiction, O(blocks*length).
// The canBeFilled marking uses a difference array over placements (O(1) per
// placement) instead of painting each block's cells.
const A = new Uint8Array(1 << 16);
const B = new Uint8Array(1 << 16);
const emp = new Uint16Array(256);
const canFill = new Uint8Array(256);
const canEmpty = new Uint8Array(256);
const D = new Int32Array(256);

export function solveLine(L, blocks, known, outFill, outEmpty) {
  const n = blocks.length;
  const W = L + 1;
  const size = (n + 1) * W;
  if (size > A.length) throw new Error('line too long');
  A.fill(0, 0, size);
  B.fill(0, 0, size);

  // prefix counts of known-empty cells
  emp[0] = 0;
  for (let i = 0; i < L; i++) emp[i + 1] = emp[i] + (known[i] === 2 ? 1 : 0);

  function canPlace(j, s) {
    const b = blocks[j];
    const e = s + b;
    if (e > L) return false;
    if (emp[e] !== emp[s]) return false; // no known-empty inside the block
    if (e < L && known[e] === 1) return false; // cell right after the block must be empty
    return true;
  }

  // A[j][i]: blocks 0..j-1 can be placed inside [0,i), gaps consistent, block j may start at >= i
  A[0] = 1;
  for (let i = 1; i <= L; i++) A[i] = A[i - 1] && known[i - 1] !== 1 ? 1 : 0;
  for (let j = 1; j <= n; j++) {
    const b = blocks[j - 1];
    const base = j * W;
    const prev = (j - 1) * W;
    for (let i = 1; i <= L; i++) {
      let v = 0;
      if (A[base + i - 1] && known[i - 1] !== 1) v = 1; // cell i-1 stays empty
      if (!v) {
        const s = i - 1 - b;
        if (s >= 0 && A[prev + s] && canPlace(j - 1, s)) v = 1; // block j-1 ends just before i, gap at i-1
      }
      A[base + i] = v;
    }
  }

  // B[j][i]: blocks j..n-1 can be placed inside [i,L), gaps consistent (cell i-1 assumed gap by caller)
  {
    const base = n * W;
    let filled = false;
    B[base + L] = 1;
    for (let i = L - 1; i >= 0; i--) {
      if (known[i] === 1) filled = true;
      B[base + i] = filled ? 0 : 1;
    }
  }
  for (let j = n - 1; j >= 0; j--) {
    const b = blocks[j];
    const base = j * W;
    const next = (j + 1) * W;
    B[base + L] = 0;
    for (let i = L - 1; i >= 0; i--) {
      let v = 0;
      if (known[i] !== 1 && B[base + i + 1]) v = 1; // skip cell i as gap
      if (!v && canPlace(j, i)) {
        const e = i + b;
        if (e === L) v = B[next + L]; // only valid when no block remains after this one
        else if (known[e] !== 1 && B[next + e + 1]) v = 1;
      }
      B[base + i] = v;
    }
  }

  if (B[0] !== 1) return false; // no consistent placement

  // canBeFilled / canBeEmpty across all solutions
  canFill.fill(0, 0, L);
  canEmpty.fill(0, 0, L);
  D.fill(0, 0, L + 1);

  // a cell can be empty iff cell c not known filled and some split at c+1:
  // cells [0,c+1) resolved by A (cell c as a gap), blocks j.. placed in [c+1,L) by B
  for (let c = 0; c < L; c++) {
    if (known[c] === 1) { canEmpty[c] = 0; continue; }
    let ok = 0;
    for (let j = 0; j <= n; j++) {
      if (A[j * W + c + 1] && B[j * W + c + 1]) { ok = 1; break; }
    }
    canEmpty[c] = ok;
  }

  // a cell can be filled iff some block j placed at s covers it, with a consistent prefix and suffix
  for (let j = 0; j < n; j++) {
    const b = blocks[j];
    const base = j * W;
    const next = (j + 1) * W;
    for (let s = 0; s + b <= L; s++) {
      if (!A[base + s] || !canPlace(j, s)) continue;
      const e = s + b;
      let ok;
      if (e === L) ok = j === n - 1 ? 1 : 0; // no later block may remain
      else ok = known[e] !== 1 && B[next + e + 1] ? 1 : 0;
      if (ok) { D[s]++; D[e]--; }
    }
  }
  let acc = 0;
  for (let c = 0; c < L; c++) {
    acc += D[c];
    canFill[c] = acc > 0 ? 1 : 0;
  }

  // mustFill = filled in every solution = not canBeEmpty; mustEmpty = not canBeFilled
  for (let c = 0; c < L; c++) {
    const f = canFill[c] ? 0 : 1;
    const e = canEmpty[c] ? 0 : 1;
    outFill[c] = e;
    outEmpty[c] = f;
  }
  return true;
}

// Brute force: enumerate all grids for small L, return {exists, mustFill, mustEmpty} or null if none exists.
export function bruteLine(L, blocks, known) {
  const grid = new Uint8Array(L);
  const unionFill = new Uint8Array(L);
  const intersectFill = new Uint8Array(L).fill(1);
  let count = 0;
  function clueOf(cells) {
    const out = [];
    let run = 0;
    for (let i = 0; i < L; i++) {
      if (cells[i]) run++;
      else if (run) { out.push(run); run = 0; }
    }
    if (run) out.push(run);
    return out;
  }
  function rec(i) {
    if (i === L) {
      const c = clueOf(grid);
      if (c.length !== blocks.length || c.some((v, k) => v !== blocks[k])) return;
      for (let k = 0; k < L; k++) if (known[k] && known[k] !== (grid[k] ? 1 : 2)) return;
      count++;
      for (let k = 0; k < L; k++) {
        if (grid[k]) unionFill[k] = 1;
        else intersectFill[k] = 0;
      }
      return;
    }
    grid[i] = 0; rec(i + 1);
    grid[i] = 1; rec(i + 1);
  }
  rec(0);
  if (count === 0) return null;
  return { mustFill: intersectFill, mustEmpty: unionFill.map((v) => (v ? 0 : 1)) };
}
