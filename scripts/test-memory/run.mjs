/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The tests' memory, as the OS sees it and per file: runs `vitest run` with the recorder (`record.mjs`) and samples the
// RSS of Vitest's process tree, then prints the peak per worker and in total, the files running at the peak, and the
// files that grow a worker most. With `--max-heap`, a guard: it fails when a worker's heap at a file's end passes it.
//
//   node scripts/test-memory/run.mjs [--gc] [--max-heap <MB>] [--out <file>] [--log <file>] [--top <n>] [-- <vitest args>]
//
// --gc        collect before each reading (what a worker keeps; slower, and lower RSS than a plain run)
// --max-heap  the guard's bound (MB) on a worker's heap at the end of any file (after its cleanup); a reading over it
//             is collected and read again, so it fails on what the worker keeps, not on garbage
// --out       also write the report to this file
// --log       keep the recorder's lines (JSON, one a file) in this file
// e.g. `node scripts/test-memory/run.mjs -- --mode medium --exclude '**/*particle*'`

import { spawn, spawnSync } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { guard, vitestSummary } from './guard.mjs';

const root = path.resolve(import.meta.dirname, '../..');
const argv = process.argv.slice(2);
const sep = argv.indexOf('--');
const own = sep >= 0 ? argv.slice(0, sep) : argv;
const vitestArgs = sep >= 0 ? argv.slice(sep + 1) : [];
const value = (name) => {
  const i = own.indexOf(name);
  return i >= 0 ? own[i + 1] : undefined;
};
const gc = own.includes('--gc');
const maxHeap = value('--max-heap') ? Number(value('--max-heap')) : undefined;
const out = value('--out');
const top = Number(value('--top') ?? 25);
const keep = value('--log');

const log = path.join(os.tmpdir(), `molstar-test-memory-${process.pid}.jsonl`);
fs.rmSync(log, { force: true });
// its entry by this Node, not `.bin`'s script: on Windows that is a `.cmd`, which `spawn` refuses without a shell
const bin = path.join(root, 'node_modules/vitest/vitest.mjs');
const started = Date.now();
// Vitest's output passed through as it comes, and kept: its summary closes the report
const child = spawn(process.execPath, [bin, 'run', ...vitestArgs], {
  cwd: root,
  stdio: ['inherit', 'pipe', 'pipe'],
  env: {
    ...process.env,
    MOLSTAR_MEMORY_LOG: log,
    ...(gc ? { MOLSTAR_MEMORY_GC: '1' } : {}),
    ...(maxHeap !== undefined ? { MOLSTAR_MEMORY_CONFIRM: String(maxHeap) } : {}),
  },
});

let output = '';
child.stdout.on('data', (d) => {
  process.stdout.write(d);
  output += d;
});
child.stderr.on('data', (d) => {
  process.stderr.write(d);
  output += d;
});

// the RSS of Vitest's process tree (the main process and its workers), every half second; `ps` reports kilobytes
const samples = [];
function sample() {
  if (process.platform === 'win32') return;
  const ps = spawnSync('ps', ['-Ao', 'pid=,ppid=,rss='], { encoding: 'utf8' });
  const rows = ps.stdout
    .trim()
    .split('\n')
    .map((l) => l.trim().split(/\s+/).map(Number));
  const children = new Map();
  for (const [pid, ppid] of rows) children.set(ppid, [...(children.get(ppid) ?? []), pid]);
  const tree = new Set([child.pid]);
  for (const pid of tree) for (const c of children.get(pid) ?? []) tree.add(c);
  const rss = new Map(rows.filter(([pid]) => tree.has(pid)).map(([pid, , kb]) => [pid, Math.round(kb / 1024)]));
  samples.push({ t: Date.now(), rss });
}
const timer = setInterval(sample, 500);

const code = await new Promise((resolve) => child.once('exit', (c, signal) => resolve(c ?? (signal ? 1 : 0))));
clearInterval(timer);
const wall = ((Date.now() - started) / 1000).toFixed(0);

const records = fs.existsSync(log)
  ? fs
      .readFileSync(log, 'utf8')
      .split('\n')
      .filter(Boolean)
      .map((l) => JSON.parse(l))
  : [];
if (keep) fs.copyFileSync(log, keep);
fs.rmSync(log, { force: true });
const rel = (f) => (f ? path.relative(root, f).split(path.sep).join('/') : '?');
const lines = [];
const say = (s = '') => lines.push(s);

// the peaks: of the tree, and of each process (a worker's own peak is also in its records)
const sum = (s) => [...s.rss.values()].reduce((a, b) => a + b, 0);
const peakSample = samples.reduce((a, s) => (!a || sum(s) > sum(a) ? s : a), undefined);
const byPid = new Map();
for (const r of records) byPid.set(r.pid, [...(byPid.get(r.pid) ?? []), r]);
const procPeak = new Map();
for (const s of samples) for (const [pid, mb] of s.rss) procPeak.set(pid, Math.max(procPeak.get(pid) ?? 0, mb));
for (const [pid, rs] of byPid)
  procPeak.set(pid, Math.max(procPeak.get(pid) ?? 0, ...rs.map((r) => Math.max(r.end.peak, r.end.rss))));

const peaks = [...byPid.keys()].map((pid) => procPeak.get(pid)).sort((a, b) => b - a);
const pct = (q) => peaks[Math.min(peaks.length - 1, Math.floor(q * peaks.length))] ?? 0;
say(
  `# vitest run ${vitestArgs.join(' ')}${gc ? ' (collected before each reading)' : ''}: exit ${code}, ${wall} s, ${records.length} files, ${byPid.size} workers, ${os.availableParallelism()} cores, ${Math.round(os.totalmem() / 1024 ** 3)} GB`,
);
say(
  `peak RSS of the tree: ${peakSample ? sum(peakSample) : '?'} MB, ${peakSample?.rss.size ?? 0} processes, at ${peakSample ? ((peakSample.t - started) / 1000).toFixed(0) : '?'} s`,
);
say(
  `peak RSS per worker: max ${pct(0)} MB, median ${peaks[Math.floor(peaks.length / 2)] ?? 0} MB (over ${peaks.length} workers)`,
);
const heaps = records.map((r) => r.end.heap);
say(`heap at a file's end: max ${Math.max(0, ...heaps)} MB`);

if (peakSample) {
  say('\n## At the peak: each process, its RSS and the file it ran');
  for (const [pid, mb] of [...peakSample.rss].sort((a, b) => b[1] - a[1])) {
    const running = (byPid.get(pid) ?? []).find((r) => r.start.t <= peakSample.t && peakSample.t <= r.end.t);
    const last = (byPid.get(pid) ?? []).filter((r) => r.end.t <= peakSample.t).at(-1);
    const what = running ? rel(running.file) : last ? `after ${rel(last.file)}` : pid === child.pid ? '(main)' : '';
    say(`  ${String(mb).padStart(5)} MB  ${what}`);
  }
}

// each worker's course: what it keeps after its first file, at most, and after its last (with `--gc`, a creep over a
// run is memory files leave behind; without, it is also what the collector has not yet taken)
say('\n## Workers by peak RSS: files, heap at the end of its first file, the most, its last; peak RSS (MB)');
for (const [pid, rs] of [...byPid].sort((a, b) => procPeak.get(b[0]) - procPeak.get(a[0])).slice(0, top)) {
  const heap = rs.map((r) => r.end.heap);
  say(
    `  ${String(rs.length).padStart(4)} files  heap ${String(heap[0]).padStart(4)} max ${String(Math.max(...heap)).padStart(4)} last ${String(heap.at(-1)).padStart(4)}  rss ${String(procPeak.get(pid)).padStart(5)}  ${rel(rs[0].file).split('/').slice(0, 3).join('/')}…`,
  );
}

const row = (r, n) =>
  `${String(n).padStart(5)}  heap ${String(r.start.heap).padStart(4)}→${String(r.end.heap).padEnd(4)} rss ${String(r.start.rss).padStart(4)}→${String(r.end.rss).padEnd(4)} ext ${String(r.end.external).padStart(4)}  ${rel(r.file)}`;
const list = (title, key) => {
  say(`\n## ${title}`);
  for (const r of [...records].sort((a, b) => key(b) - key(a)).slice(0, top))
    say(row(r, key(r) > 0 ? `+${key(r)}` : key(r)));
};
list("By the file's own heap growth (MB, end - start)", (r) => r.end.heap - r.start.heap);
list("By the file's own RSS growth (MB, end - start)", (r) => r.end.rss - r.start.rss);
list("By how far the file raised its worker's peak RSS (MB)", (r) => r.end.peak - r.start.peak);

let failed = code;
let verdict;
if (maxHeap !== undefined) {
  verdict = guard(records, maxHeap);
  say(`\n## Guard: a worker's heap at a file's end under ${maxHeap} MB: ${verdict.label}`);
  for (const r of verdict.over) say(row(r, r.end.heap));
  if (verdict.failed) failed ||= 1;
}
// the last lines, for a caller that shows only the tail (merge-checks): the memory, then Vitest's summary
say(
  `\nmemory: tree ${peakSample ? sum(peakSample) : '?'} MB at most, a worker ${pct(0)} MB, a file's end heap ${Math.max(0, ...heaps)} MB; vitest exit ${code}, ${wall} s${verdict ? `; guard (${maxHeap} MB) ${verdict.label}` : ''}`,
);
for (const l of vitestSummary(output)) say(l);

const report = lines.join('\n');
console.log(`\n${report}`);
if (out) fs.writeFileSync(out, `${report}\n`);
process.exit(failed);
