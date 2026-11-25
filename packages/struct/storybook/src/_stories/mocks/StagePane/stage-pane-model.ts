/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane mock's data and stand-in commands: a fake 80-residue, two-chain structure, its PAE matrix, the
// highlight channels, and the pane's own state with the commands that change it (stage-pane.*, highlight.*, pae.*).
// None of these is in the fake plugin: each registered command is a design gap or a choice, named in the stories' notes.

import { State } from '@molstar/core/reactive';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin, type SelectionSummary, type Target } from '../../support/fake-plugin.js';

// --- The fake structure: chain A is residues 0..39, chain B 40..79 ---

export const N = 80;
export const CHAIN_LENGTH = 40;
export type Interval = readonly [number, number];
export type Box = { rows: Interval; cols: Interval; mean: number };

export const chainOf = (i: number) => (i < CHAIN_LENGTH ? 'A' : 'B');
export const residueName = (i: number) => `${chainOf(i)}${(i % CHAIN_LENGTH) + 1}`;

/** The viewer spec's numbers this mock uses (views.md, extensions.md configuration). */
export const viewerSpec = {
  stagePane: { floating: { width: 420, height: 420, inset: 12 } },
  /** gap: `compactBelowPx` is not in the stage pane drafts; the shell's compact width. */
  compactBelowPx: 480,
};

function merge(ivs: readonly Interval[]): Interval[] {
  const sorted = [...ivs].sort((a, b) => a[0] - b[0]);
  const out: [number, number][] = [];
  for (const [a, b] of sorted) {
    const last = out[out.length - 1];
    if (last && a <= last[1] + 1) last[1] = Math.max(last[1], b);
    else out.push([a, b]);
  }
  return out;
}

/** An address as selection.md writes it: 'A:12-20, B:3'. */
export function addressOf(ivs: readonly Interval[]): string {
  const out: string[] = [];
  for (const [a, b] of merge(ivs)) {
    for (const c of [0, 1]) {
      const lo = Math.max(a, c * CHAIN_LENGTH);
      const hi = Math.min(b, c * CHAIN_LENGTH + CHAIN_LENGTH - 1);
      if (lo <= hi)
        out.push(`${c ? 'B' : 'A'}:${(lo % CHAIN_LENGTH) + 1}${hi > lo ? `-${(hi % CHAIN_LENGTH) + 1}` : ''}`);
    }
  }
  return out.join(', ');
}

export function parseAddress(address: string): number[] {
  const out: number[] = [];
  for (const m of address.matchAll(/([AB]):(\d+)(?:-(\d+))?/g)) {
    const base = m[1] === 'A' ? 0 : CHAIN_LENGTH;
    const lo = Number(m[2]) - 1;
    const hi = (m[3] ? Number(m[3]) : Number(m[2])) - 1;
    for (let k = lo; k <= hi; k++) out.push(base + k);
  }
  return out;
}

export const targetOf = (ivs: readonly Interval[]): Target => ({ select: { address: addressOf(ivs) } });
export const residuesOf = (t: Target | null | undefined): number[] =>
  t && 'address' in t.select ? parseAddress(t.select.address) : [];

/** A summary in Mol* words, remembering its ranges: `models.selection` has no target (gap). */
const summaryRanges = new WeakMap<SelectionSummary, readonly Interval[]>();
export function summaryOf(ivs: readonly Interval[]): SelectionSummary {
  const count = parseAddress(addressOf(ivs)).length;
  const summary: SelectionSummary = {
    label: count === 1 ? residueName(ivs[0][0]) : `${count} residues`,
    perStructure: [{ structure: 'AF-P12345', label: 'AF-P12345', count }],
    empty: false,
  };
  summaryRanges.set(summary, ivs);
  return summary;
}
export const rangesOf = (s: SelectionSummary): readonly Interval[] => summaryRanges.get(s) ?? [];

// --- The PAE matrix: rows aligned on, columns scored; four domains, two per chain ---

let matrix: Float32Array | undefined;
export function paeMatrix(): Float32Array {
  if (matrix) return matrix;
  const m = new Float32Array(N * N);
  const domain = (i: number) => Math.floor(i / 20);
  for (let i = 0; i < N; i++) {
    for (let j = 0; j < N; j++) {
      const di = domain(i);
      const dj = domain(j);
      let base: number;
      if (di === dj) base = 1.5 + Math.abs(i - j) * 0.08;
      else if (chainOf(i) === chainOf(j)) base = 7 + 3 * Math.abs(di - dj);
      else base = (di === 1 && dj === 2) || (di === 2 && dj === 1) ? 9 : 22;
      // Fake noise (a generic hash would do; this is data for a picture only).
      const noise = (Math.abs(Math.sin(i * 12.9898 + j * 78.233) * 43758.5453) % 1) * 3;
      m[i * N + j] = Math.min(30, base + noise);
    }
  }
  return (matrix = m);
}

export function meanError(rows: Interval, cols: Interval): number {
  const m = paeMatrix();
  let sum = 0;
  let n = 0;
  for (let i = rows[0]; i <= rows[1]; i++) {
    for (let j = cols[0]; j <= cols[1]; j++) {
      sum += m[i * N + j];
      n++;
    }
  }
  return n ? sum / n : 0;
}

/** The scale: 0 Å dark blue, 30 Å white. A data color. */
export function errorColor(e: number): [number, number, number] {
  const t = Math.max(0, Math.min(1, e / 30));
  return [Math.round(0 + 255 * t), Math.round(83 + 172 * t), Math.round(214 + 41 * t)];
}

// --- The mock's context: plugin, pane state, channels, PAE state ---

export type PaeStatus = 'fetchable' | 'fetching' | 'loaded';

export interface StageMockOptions {
  /** The person's selection before the story starts. */
  personSelection?: readonly Interval[];
  paeStatus?: PaeStatus;
  /** The first fetch fails (the next one works). */
  failFirstFetch?: boolean;
  /** Another plot, as tabs. */
  ramachandran?: boolean;
}

export function createStageMock(options: StageMockOptions = {}) {
  const plugin = new FakeStructPlugin();
  const ok = (changed = true): CommandResult => ({ ok: true, changed });

  // Channels: `preview` (the plot's pointer), `marks.pae` (its dragged box).
  const preview = new State<readonly number[]>([]);
  const mark = new State<readonly number[]>([]);
  const markBox = new State<Box | undefined>(undefined);
  const hasModel = new State(true);
  /** The stage's status line: a failed fetch is an error there with Retry (visual-language.md B9). */
  const status = new StatusModel();

  // Which plot the stage pane shows (the pane's place is the shell's: a card, or a window).
  const active = new State<string>('pae');
  const pae = {
    status: new State<PaeStatus>(options.paeStatus ?? 'loaded'),
    strips: new State(true),
    hoverCell: new State<{ i: number; j: number } | undefined>(undefined),
    drawing: new State<Box | undefined>(undefined),
    failures: options.failFirstFetch ? 1 : 0,
  };

  plugin.register('highlight.set', (a: { channel: string; target: Target }) => {
    if (a.channel !== 'preview') return { ok: false, class: 'invalid', message: `No channel '${a.channel}'.` };
    preview.set(residuesOf(a.target));
    return ok();
  });
  plugin.register('highlight.mark', (a: { owner: string; target: Target }) => {
    if (a.owner !== 'pae') return { ok: false, class: 'invalid', message: `Unknown owner '${a.owner}'.` };
    mark.set(residuesOf(a.target));
    return ok();
  });
  plugin.register('highlight.clear', (a: { channel?: string; owner?: string }) => {
    if (a.channel === 'preview') {
      if (!preview.value.length) return ok(false);
      preview.set([]);
    } else if (a.owner === 'pae') {
      if (!mark.value.length) return ok(false);
      mark.set([]);
      markBox.set(undefined);
    } else return { ok: false, class: 'invalid', message: 'Name a channel or an owner.' };
    return ok();
  });

  plugin.register('pae.fetch', () => {
    // gap: commands.run is synchronous here; the busy state and a failure are read from a state the handler sets.
    pae.status.set('fetching');
    setTimeout(() => {
      if (pae.failures > 0) {
        pae.failures--;
        // A command that ran and failed (B9): the pane goes back to what it was (no PAE, its Fetch offer) and the
        // failure is posted to the stage's status line with its hint and Retry, never as a line in the pane.
        pae.status.set('fetchable');
        status.post('Could not fetch PAE: AlphaFold DB did not answer.', 'error', {
          detail: 'Check the connection and try again.',
          actions: [{ label: 'Retry', run: () => plugin.commands.run('pae.fetch') }],
        });
      } else pae.status.set('loaded');
    }, 900);
    return ok();
  });
  plugin.register('pae.set-strips', (a: { on: boolean }) => {
    pae.strips.set(a.on);
    return ok();
  });
  plugin.register('structure.set-open', (a: { open: boolean }) => {
    hasModel.set(a.open);
    return ok();
  });

  if (options.personSelection) {
    plugin.commands.run('selection.set', { summary: summaryOf(options.personSelection) });
  }

  return { plugin, active, pae, preview, mark, markBox, hasModel, status };
}

export type StageMock = ReturnType<typeof createStageMock>;
