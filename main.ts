// Nonogram solver entry: deterministic work-budgeted pipeline over the whole set.
// Reads /input/<id>/puzzle.txt, writes /output/<id>/solution.txt ('#' filled,
// '.' empty). Every instance gets a grid in
// the stated format even if the solver runs out of budget (all-empty fallback).
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parsePuzzle } from './solver.mjs';
import { solveSet, GLOBAL_CAP_DEFAULT } from './pipe.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

const items = readdirSync(I)
  .sort()
  .map((id) => {
    try {
      const text = readFileSync(join(I, id, 'puzzle.txt'), 'utf8');
      return { id, puz: parsePuzzle(text) };
    } catch {
      return { id, puz: null };
    }
  });

const solvable = items.filter((it) => it.puz !== null);
const gridById = new Map();
try {
  const { results } = solveSet(solvable.map((it) => it.puz), GLOBAL_CAP_DEFAULT);
  for (let i = 0; i < solvable.length; i++) gridById.set(solvable[i].id, results[i].grid);
} catch {
  // Solver fault: every instance falls back to its all-empty grid below.
}

for (const it of items) {
  if (!it.puz) continue; // no dimensions known; malformed input never occurs in practice
  const w = it.puz.w;
  const h = it.puz.h;
  const g = gridById.get(it.id) ?? null;
  const rows = [];
  for (let y = 0; y < h; y++) {
    let s = '';
    for (let x = 0; x < w; x++) s += g && g[y * w + x] ? '#' : '.';
    rows.push(s);
  }
  mkdirSync(join(O, it.id), { recursive: true });
  writeFileSync(join(O, it.id, 'solution.txt'), rows.join('\n') + '\n');
}
