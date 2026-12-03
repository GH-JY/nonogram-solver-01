// Optimized sum-product BP cavity messages.
// Same math as bp.mjs lineCavity:
//   forward/backward DP over (block index, position) with weights w[],
//   cavity odds = fillMass(excluding own w) / emptyMass.
// Speedups vs bp.mjs:
//   - prefix counts of forbidden fill targets => O(1) block-feasibility checks
//   - reciprocal prefix products (no per-placement division / t-loop)
//   - fill mass accumulated with a difference array: O(1) per placement
const H = new Float64Array(1 << 16);
const R = new Float64Array(1 << 16);
const WP = new Float64Array(256);
const INV = new Float64Array(256);
const BAD = new Int32Array(256);
const S = new Float64Array(256);

export function lineCavity(L, blocks, w, maskFill, maskEmpty, outOdds) {
  const n = blocks.length;
  const M = L + 1; // state index 0..M (M = after sentinel)
  const Wd = M + 1;
  const size = (n + 1) * Wd;
  if (size > H.length) throw new Error('line too long');
  if (L + 2 > 256) throw new Error('line too long');
  H.fill(0, 0, size);
  R.fill(0, 0, size);

  BAD[0] = 0;
  for (let c = 0; c < L; c++) BAD[c + 1] = BAD[c] + (maskFill[c] ? 0 : 1);
  WP[0] = 1;
  for (let c = 0; c < L; c++) WP[c + 1] = WP[c] * w[c];
  for (let c = 0; c <= L; c++) INV[c] = 1 / WP[c];

  // forward
  H[0] = 1;
  for (let j = 0; j <= n; j++) {
    const jb = j * Wd;
    for (let i = 0; i < M; i++) {
      const v = H[jb + i];
      if (v === 0) continue;
      // empty step at cell i (sentinel cell L: always empty)
      if (i === L || maskEmpty[i]) H[jb + i + 1] += v;
      // place block j at i
      if (j < n) {
        const e = i + blocks[j];
        if (e <= L && BAD[e] === BAD[i] && (e === L || maskEmpty[e]))
          H[(j + 1) * Wd + e + 1] += v * WP[e] * INV[i];
      }
    }
  }
  const Z = H[n * Wd + M];

  // backward
  R[n * Wd + M] = 1;
  for (let j = n; j >= 0; j--) {
    const jb = j * Wd;
    for (let i = M - 1; i >= 0; i--) {
      let v = 0;
      if (i === L || maskEmpty[i]) v += R[jb + i + 1];
      if (j < n) {
        const e = i + blocks[j];
        if (e <= L && BAD[e] === BAD[i] && (e === L || maskEmpty[e]))
          v += WP[e] * INV[i] * R[(j + 1) * Wd + e + 1];
      }
      R[jb + i] = v;
    }
  }

  // fill mass per cell via difference array:
  // S[c] = sum of (placement mass) over placements covering c; fill odds
  // numerator excluding own weight is S[c]/w[c].
  S.fill(0, 0, L + 1);
  for (let j = 0; j < n; j++) {
    const b = blocks[j];
    const jb = j * Wd;
    const nb = (j + 1) * Wd;
    for (let s = 0; s + b <= L; s++) {
      const v = H[jb + s];
      if (v === 0) continue;
      const e = s + b;
      if (e !== L && !maskEmpty[e]) continue;
      if (BAD[e] !== BAD[s]) continue;
      const tail = R[nb + e + 1];
      if (tail === 0) continue;
      const mass = v * (WP[e] * INV[s]) * tail;
      S[s] += mass;
      S[e] -= mass;
    }
  }
  let acc = 0;
  for (let c = 0; c < L; c++) {
    acc += S[c];
    if (acc > 0) {
      const em = Z - acc;
      outOdds[c] = em > 0 ? acc / (w[c] * em) : Infinity;
    } else {
      outOdds[c] = 0; // cell never covered by any consistent placement
    }
  }
  return Z;
}
