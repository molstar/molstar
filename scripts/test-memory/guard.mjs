/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The heap guard's verdict and the lines `run.mjs` ends on (`merge-checks.mjs` shows a step's last lines).

/**
 * The guard over the recorder's lines: a worker's heap at a file's end over `maxHeap` MB (read again after a
 * collection) fails it, and so does a run that wrote no lines (the recorder did not run: nothing was guarded).
 */
export function guard(records, maxHeap) {
  const over = records.filter((r) => r.end.heap > maxHeap);
  const empty = records.length === 0;
  const failed = over.length > 0 || empty;
  const label = empty ? 'FAILED: no file recorded' : over.length ? `FAILED: ${over.length} file(s) over` : 'passed';
  return { over, failed, label };
}

const Ansi = /\u001b\[[0-9;]*m/g;

/** Vitest's summary from its output: the failed files (the first `max`, once each), then "Test Files" and "Tests". */
export function vitestSummary(output, max = 5) {
  const lines = output.replace(Ansi, '').split('\n');
  const failed = [
    ...new Set(lines.filter((l) => /^\s*FAIL\s/.test(l)).map((l) => l.trim().replace(/\s+>.*$/, ''))),
  ].slice(0, max);
  const totals = lines.filter((l) => /^\s*(Test Files|Tests)\s/.test(l)).map((l) => l.trim());
  return [...failed, ...totals];
}
