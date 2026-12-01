/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick tier's reporter: the records the cases left on their tests' meta (`quickCase` in `quick.ts`) as one table
// against the baseline, the cases that moved, and under `--update` the baseline written anew (controls never are).
// Plain JavaScript, a Vitest reporter by shape: the configs load it natively.

import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname } from 'node:path';

/** @typedef {{ id: string; bytesPerStep: number; baseline?: number; control?: number; note: string }} AllocRecord */

/** A move this small (bytes a step), or under 2 % of the baseline, is not reported. */
const Warn = 1;

/** @param {number | undefined} x */
const cell = (x) => (x === undefined ? '-' : x.toFixed(2)).padStart(9);

/** @param {Record<string, number>} entries */
const byKey = (entries) => Object.fromEntries(Object.entries(entries).sort(([a], [b]) => a.localeCompare(b)));

export class PerfReporter {
  /** @type {AllocRecord[]} */
  records = [];

  /**
   * @param {string} baselinePath
   * @param {boolean} update
   * @param {number} threshold
   */
  constructor(baselinePath, update, threshold) {
    this.baselinePath = baselinePath;
    this.update = update;
    this.threshold = threshold;
  }

  /** @param {{ meta(): { alloc?: AllocRecord[] } }} test */
  onTestCaseResult(test) {
    const alloc = test.meta().alloc;
    if (alloc) this.records.push(...alloc);
  }

  onTestRunEnd() {
    if (!this.records.length) return;
    const rows = [...this.records].sort((a, b) => a.id.localeCompare(b.id));
    const width = Math.max(...rows.map((r) => r.id.length));
    /** @type {string[]} */
    const moved = [];
    const lines = [
      `${'case'.padEnd(width)}  ${'B/step'.padStart(9)} ${'baseline'.padStart(9)} ${'delta'.padStart(9)}  note`,
    ];
    for (const r of rows) {
      const delta = r.baseline === undefined ? undefined : r.bytesPerStep - r.baseline;
      const flag = this.flag(r, delta);
      lines.push(
        `${r.id.padEnd(width)}  ${cell(r.bytesPerStep)} ${cell(r.baseline)} ${cell(delta)}  ${flag} ${r.note}`,
      );
      if (flag === 'moved' || flag === 'FAIL') moved.push(`${r.id}: ${cell(delta).trim()} B/step`);
    }
    console.log(
      `\nperf:quick (bytes allocated a step; fails over the baseline + ${this.threshold}, or + 10 % of a larger one)\n${lines.join('\n')}`,
    );
    if (moved.length) {
      console.log(`moved: ${moved.join('; ')}${this.update ? '' : ' (record an intended move with --update)'}`);
    }
    if (this.update) this.writeBaseline(rows);
  }

  /**
   * @param {AllocRecord} r
   * @param {number | undefined} delta
   */
  flag(r, delta) {
    if (r.control !== undefined) return `control +${r.control.toFixed(1)} B`;
    if (delta === undefined || r.baseline === undefined) return 'new';
    if (delta > Math.max(this.threshold, 0.1 * r.baseline)) return 'FAIL';
    if (Math.abs(delta) >= Math.max(Warn, 0.02 * r.baseline)) return 'moved';
    return '';
  }

  /** @param {AllocRecord[]} rows */
  writeBaseline(rows) {
    /** @type {Record<string, number>} */
    let baseline = {};
    try {
      baseline = JSON.parse(readFileSync(this.baselinePath, 'utf8'));
    } catch {
      baseline = {};
    }
    for (const r of rows) {
      if (r.control === undefined) baseline[r.id] = Math.max(0, Math.round(r.bytesPerStep * 10) / 10);
    }
    mkdirSync(dirname(this.baselinePath), { recursive: true });
    writeFileSync(this.baselinePath, `${JSON.stringify(byKey(baseline), null, 2)}\n`);
    console.log(`perf:quick: baseline written (${this.baselinePath})`);
  }
}
