// Puzzle parsing and solution verification.

export function parsePuzzle(text) {
  const lines = text.trim().split('\n');
  const [w, h] = lines[0].trim().split(/\s+/).map(Number);
  const clue = (l) => (l.trim() === '0' ? [] : l.trim().split(/\s+/).map(Number));
  const rows = lines.slice(1, 1 + h).map(clue);
  const cols = lines.slice(1 + h, 1 + h + w).map(clue);
  return { w, h, rows, cols };
}

export function verify(puz, g) {
  const { w, h, rows, cols } = puz;
  for (let y = 0; y < h; y++) {
    const clue = rows[y];
    let j = 0, run = 0, ok = true;
    for (let c = 0; c < w; c++) {
      if (g[y * w + c]) run++;
      else if (run) {
        if (j >= clue.length || clue[j] !== run) { ok = false; break; }
        j++; run = 0;
      }
    }
    if (run) { if (j >= clue.length || clue[j] !== run) ok = false; else j++; }
    if (!ok || j !== clue.length) return false;
  }
  for (let x = 0; x < w; x++) {
    const clue = cols[x];
    let j = 0, run = 0, ok = true;
    for (let y = 0; y < h; y++) {
      if (g[y * w + x]) run++;
      else if (run) {
        if (j >= clue.length || clue[j] !== run) { ok = false; break; }
        j++; run = 0;
      }
    }
    if (run) { if (j >= clue.length || clue[j] !== run) ok = false; else j++; }
    if (!ok || j !== clue.length) return false;
  }
  return true;
}
