/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection mock's model: a fake structure (residues on a plane), the stand-in commands the drafts name
// (selection.extend, .toggle, .add, .set-mode, .save-named, ...), and the gesture matrix (ux-principles.md, the row of
// "an atom or residue in 3D"). Everything a person does runs a command through `plugin.commands.run`; what the fake
// plugin lacks is registered here and noted as a gap by the stories.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  type Address,
  type CommandResult,
  emptySelection,
  FakeStructPlugin,
  type SelectionSummary,
  type Target,
} from '../../support/fake-plugin.js';

// --- The fake structure ---

export interface Residue {
  id: string;
  chain: string;
  num: number;
  name: string;
  atoms: number;
  /** Position on the canvas, percent. */
  x: number;
  y: number;
  ligand?: boolean;
}

const names = ['ALA', 'GLY', 'LEU', 'VAL', 'SER', 'LYS', 'GLU', 'THR', 'ARG', 'ASP', 'ILE', 'PHE'];

function buildResidues(): Residue[] {
  const out: Residue[] = [];
  for (let i = 0; i < 24; i++) {
    out.push({
      id: `A:${i + 1}`,
      chain: 'A',
      num: i + 1,
      name: names[(i * 5) % names.length],
      atoms: 8,
      x: 8 + i * 3.6,
      y: 40 + 12 * Math.sin(i * 0.6),
    });
  }
  out.push({ id: 'A:200', chain: 'A', num: 200, name: 'REA', atoms: 3, x: 64, y: 17, ligand: true });
  for (let i = 0; i < 16; i++) {
    out.push({
      id: `B:${i + 1}`,
      chain: 'B',
      num: i + 1,
      name: names[(i * 7 + 2) % names.length],
      atoms: 8,
      x: 14 + i * 4.8,
      y: 72 + 7 * Math.cos(i * 0.5),
    });
  }
  return out;
}

export const residues: readonly Residue[] = buildResidues();
export const byId = new Map(residues.map((r) => [r.id, r]));
const order = new Map(residues.map((r, i) => [r.id, i]));

export const chainColor: Record<string, string> = { A: '#4e79a7', B: '#f28e2b' };
export const ligandColor = '#59a14f';
export const swatches = ['#e15759', '#f28e2b', '#edc948', '#59a14f', '#4e79a7', '#b07aa1', '#9c755f', '#bab0ac'];
export const themes: Record<string, (r: Residue) => string> = {
  'chain-id': (r) => (r.ligand ? ligandColor : chainColor[r.chain]),
  'residue-name': (r) => swatches[names.indexOf(r.name) % swatches.length] ?? swatches[0],
  uniform: () => '#bab0ac',
};

export const restoreToastMs = 8000;
export const structureName = '1CBS';

// --- Words and addresses ---

/** "REA 200 | A" for one, "8 residues" for more (Mol* words). */
export function labelOf(ids: readonly string[]): string {
  if (ids.length === 0) return emptySelection.label;
  if (ids.length === 1) {
    const r = byId.get(ids[0])!;
    return `${r.name} ${r.num} | ${r.chain}`;
  }
  return `${ids.length} residues`;
}

export const atomsOf = (ids: readonly string[]) => ids.reduce((n, id) => n + (byId.get(id)?.atoms ?? 0), 0);

/** The selection as an address list: ranges by chain, author numbering ("A:5-12,A:200,B:3"). */
export function addressOf(ids: readonly string[]): string {
  const sorted = [...ids].sort((a, b) => order.get(a)! - order.get(b)!);
  const parts: string[] = [];
  let i = 0;
  while (i < sorted.length) {
    const first = byId.get(sorted[i])!;
    let j = i;
    while (j + 1 < sorted.length) {
      const next = byId.get(sorted[j + 1])!;
      const cur = byId.get(sorted[j])!;
      if (next.chain !== first.chain || next.num !== cur.num + 1 || next.ligand || cur.ligand) break;
      j++;
    }
    const last = byId.get(sorted[j])!;
    parts.push(j > i ? `${first.chain}:${first.num}-${last.num}` : `${first.chain}:${first.num}`);
    i = j + 1;
  }
  return parts.join(',');
}

export function targetOf(ids: readonly string[]): Target {
  const parts = addressOf(ids).split(',').filter(Boolean);
  const one = (address: string): Address => ({ address });
  return { select: parts.length === 1 ? one(parts[0]) : { combine: 'union', of: parts.map(one) } };
}

/** A command's args: its target as the strip shows it, the fake's atoms as plumbing the log never prints. */
function withIds<T extends object>(ids: readonly string[], rest?: T) {
  const args = { target: targetOf(ids), ...rest };
  Object.defineProperty(args, 'ids', { value: ids, enumerable: false });
  return args as typeof args & { ids: readonly string[] };
}
type Args = { ids?: readonly string[]; [key: string]: unknown };

/** What a summary holds beyond the draft's shape: the elements (the real model has a bundle per structure). */
export type SummaryWithIds = SelectionSummary & { ids: readonly string[] };

export function summaryOf(ids: readonly string[], extraStructures = 0): SummaryWithIds {
  const label = extraStructures ? `${ids.length * (extraStructures + 1)} residues` : labelOf(ids);
  const per = [{ structure: structureName, label: labelOf(ids), count: atomsOf(ids) }];
  for (let i = 0; i < extraStructures; i++)
    per.push({
      structure: ['1TUP', '4HHB', '2HHB', '3J3Q', '7K00'][i] ?? `S${i}`,
      label: labelOf(ids),
      count: atomsOf(ids),
    });
  const s = { label, perStructure: per, empty: ids.length === 0 } as SelectionSummary;
  Object.defineProperty(s, 'ids', { value: ids, enumerable: false });
  return s as SummaryWithIds;
}

export const idsOfSummary = (s: SelectionSummary): readonly string[] => (s as SummaryWithIds).ids ?? [];

// --- The mock ---

export type ClickMode = 'select' | 'interact';
export type Granularity = 'residue' | 'chain';
export type Kind = 'cartoon' | 'ball-and-stick' | 'spacefill' | 'molecular-surface';
export interface Named {
  name: string;
  ids: readonly string[];
}

export class SelectionMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  readonly mode = new State<ClickMode>('select');
  readonly granularity = new State<Granularity>('residue');
  /** `viewerSpec.interaction.clickSlopPx`: 4 px (10 on touch). */
  readonly slopPx = new State(4);
  readonly touchSlopPx = 10;
  readonly hover = new State<string | undefined>(undefined);
  readonly gesture = new State('Click a residue. Shift extends, Cmd/Ctrl toggles.');
  readonly focusIds = new State<readonly string[]>([]);
  readonly paint = new State<ReadonlyMap<string, string>>(new Map());
  readonly hidden = new State<ReadonlySet<string>>(new Set());
  readonly kinds = new State<ReadonlyMap<string, Kind>>(new Map());
  readonly named = new State<readonly Named[]>([]);
  readonly toast = new State(false);
  /** The last picked residue: the start of a Shift+click range. */
  lastPicked: string | undefined;
  /** More structures in the selection (the Crowded story). */
  extraStructures = 0;

  readonly selected: ReadonlyState<ReadonlySet<string>>;
  readonly summary: ReadonlyState<SelectionSummary>;
  readonly history: ReadonlyState<readonly SelectionSummary[]>;
  #timer: ReturnType<typeof setTimeout> | undefined;

  constructor() {
    this.summary = this.plugin.models.selection;
    this.history = this.plugin.models.selection.history;
    this.selected = derive(this.summary, (s) => new Set(idsOfSummary(s)));
    this.#register();
  }

  dispose() {
    clearTimeout(this.#timer);
  }

  get ids(): readonly string[] {
    return idsOfSummary(this.summary.value);
  }

  run(id: string, args: unknown = {}): CommandResult {
    return this.plugin.commands.run(id, args);
  }

  /** The residues a click at the current granularity means. */
  expand(id: string): readonly string[] {
    if (this.granularity.value === 'residue') return [id];
    const chain = byId.get(id)!.chain;
    return residues.filter((r) => r.chain === chain && !r.ligand).map((r) => r.id);
  }

  // The gestures (ux-principles.md, the matrix): each runs one command.

  click(id: string | undefined, mod: { shift: boolean; toggle: boolean }) {
    const select = this.mode.value === 'select';
    if (!id) {
      if (select && !mod.shift && !mod.toggle) {
        const changed = this.clear();
        this.gesture.set(
          changed ? 'Click on empty canvas: selection.clear' : 'Click on empty canvas: nothing was selected',
        );
      } else this.gesture.set('Click on empty canvas with a modifier: nothing');
      return;
    }
    const ids = this.expand(id);
    if (mod.shift && this.lastPicked) {
      this.run('selection.extend', withIds(this.range(this.lastPicked, id), { from: this.lastPicked }));
      this.gesture.set(`Shift+click: extends from ${this.lastPicked} to ${id}`);
    } else if (mod.toggle) {
      this.run('selection.toggle', withIds(ids));
      this.gesture.set(`${isMac() ? 'Cmd' : 'Ctrl'}+click: toggles ${labelOf(ids)}`);
    } else if (select) {
      this.run('selection.set', this.setArgs(ids));
      this.gesture.set(`Click in Select mode: selects ${labelOf(ids)}`);
    } else {
      this.focus(ids);
      this.gesture.set(`Click in Interact mode: focuses ${labelOf(ids)} (select needs a modifier)`);
    }
    this.lastPicked = id;
  }

  /** `selection.set` takes the summary the fake stores; the log shows only the target. */
  setArgs(ids: readonly string[]) {
    const args = withIds(ids);
    Object.defineProperty(args, 'summary', { value: summaryOf(ids, this.extraStructures), enumerable: false });
    return args;
  }

  range(from: string, to: string): readonly string[] {
    const a = order.get(from)!;
    const b = order.get(to)!;
    const [lo, hi] = a < b ? [a, b] : [b, a];
    return residues.slice(lo, hi + 1).map((r) => r.id);
  }

  /** Clears (with Restore): returns whether something was cleared. */
  clear(): boolean {
    const r = this.run('selection.clear');
    if (!r.ok || !r.changed) return false;
    this.toast.set(true);
    clearTimeout(this.#timer);
    this.#timer = setTimeout(() => this.toast.set(false), restoreToastMs);
    return true;
  }

  restore() {
    this.toast.set(false);
    this.run('selection.previous');
  }

  focus(ids: readonly string[], surroundings?: number) {
    const r = this.run('focus.set', withIds(ids, surroundings ? { surroundings } : {}));
    if (r.ok) this.focusIds.set(ids);
  }

  #setSelection(ids: readonly string[]) {
    this.toast.set(false);
    this.run('selection.set', this.setArgs(ids));
  }

  #register() {
    const p = this.plugin;
    const ok: CommandResult = { ok: true, changed: true };
    const current = () => new Set(this.ids);
    p.register('selection.extend', (a: Args) => {
      this.#setSelection([...new Set([...this.ids, ...(a.ids ?? [])])]);
      return ok;
    });
    p.register('selection.add', (a: Args) => {
      this.#setSelection([...new Set([...this.ids, ...(a.ids ?? [])])]);
      return ok;
    });
    p.register('selection.toggle', (a: Args) => {
      const set = current();
      for (const id of a.ids ?? []) set.has(id) ? set.delete(id) : set.add(id);
      this.#setSelection([...set]);
      return ok;
    });
    p.register('selection.set-mode', (a: { mode: ClickMode }) => {
      this.mode.set(a.mode);
      return ok;
    });
    p.register('selection.set-granularity', (a: { granularity: Granularity }) => {
      this.granularity.set(a.granularity);
      return ok;
    });
    p.register('selection.restore', (a: { index: number }) => {
      const entry = this.history.value[this.history.value.length - 1 - a.index];
      if (!entry) return { ok: false, class: 'not-found', message: 'No such earlier selection.' };
      this.#setSelection(idsOfSummary(entry));
      return ok;
    });
    p.register('selection.save-named', (a: { name: string }) => {
      if (!this.ids.length) return { ok: false, class: 'blocked', message: 'Nothing is selected.' };
      if (!a.name.trim()) return { ok: false, class: 'invalid', message: 'A named selection needs a name.' };
      const without = this.named.value.filter((n) => n.name !== a.name);
      this.named.set([...without, { name: a.name, ids: this.ids }]);
      return ok;
    });
    p.register('selection.apply-named', (a: { name: string }) => {
      const n = this.named.value.find((x) => x.name === a.name);
      if (!n) return { ok: false, class: 'not-found', message: `No selection named '${a.name}'.` };
      this.#setSelection(n.ids);
      return ok;
    });
    p.register('selection.remove-named', (a: { name: string }) => {
      this.named.set(this.named.value.filter((n) => n.name !== a.name));
      return ok;
    });
    p.register('focus.clear', () => {
      this.focusIds.set([]);
      return p.commands.run('focus.set', {});
    });
    p.register('representation.color', (a: Args & { color?: string; theme?: string }) => {
      const m = new Map(this.paint.value);
      for (const id of a.ids ?? []) {
        const r = byId.get(id)!;
        m.set(id, a.theme ? (themes[a.theme] ?? themes['chain-id'])(r) : (a.color ?? '#999'));
      }
      this.paint.set(m);
      return ok;
    });
    p.register('representation.set', (a: Args & { type: Kind }) => {
      const m = new Map(this.kinds.value);
      for (const id of a.ids ?? []) m.set(id, a.type);
      this.kinds.set(m);
      return ok;
    });
    p.register('representation.hide', (a: Args) => {
      this.hidden.set(new Set([...this.hidden.value, ...(a.ids ?? [])]));
      return ok;
    });
    p.register('representation.show', (a: Args) => {
      const s = new Set(this.hidden.value);
      for (const id of a.ids ?? []) s.delete(id);
      this.hidden.set(s);
      return ok;
    });
    // Stand-ins that only say they ran.
    for (const id of [
      'component.add',
      'measurement.start',
      'clipping.add',
      'view.show-section',
      'camera.reset',
      'camera.back',
      'canvas.screenshot',
      'target.copy-address',
    ])
      p.register(id, () => ok);
  }

  /** The stage's Escape: the selection (with Restore), when nothing inside it was open. */
  selectAll() {
    this.#setSelection(residues.map((r) => r.id));
  }
}

const isMac = () => typeof navigator !== 'undefined' && /Mac/i.test(navigator.platform);
export { isMac };

export function withTarget(ids: readonly string[], rest?: object) {
  return withIds(ids, rest);
}
