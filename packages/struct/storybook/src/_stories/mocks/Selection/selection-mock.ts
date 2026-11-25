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
import { StatusModel } from '@molstar/ui/status/status-model';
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
/** The canvas's own marks (data drawn in the fake 3D: the selection, the hover and the focus). */
export const selectionColor = '#7bd88f';
export const hoverColor = '#f4d35e';
export const focusColor = '#ff7f50';
export const ligandColor = '#59a14f';
export const swatches = ['#e15759', '#f28e2b', '#edc948', '#59a14f', '#4e79a7', '#b07aa1', '#9c755f', '#bab0ac'];
export const swatchNames = ['Red', 'Orange', 'Yellow', 'Green', 'Blue', 'Purple', 'Brown', 'Gray'];
export const themes: Record<string, (r: Residue) => string> = {
  'chain-id': (r) => (r.ligand ? ligandColor : chainColor[r.chain]),
  'residue-name': (r) => swatches[names.indexOf(r.name) % swatches.length] ?? swatches[0],
  uniform: () => '#bab0ac',
};

export const themeNames: Record<string, string> = {
  'chain-id': 'Chain ID',
  'residue-name': 'Residue name',
  uniform: 'Uniform',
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
export type LayerKind = 'color' | 'transparency' | 'glow' | 'material';
/** A style layer applied to a selection (`plugin.models.layers`: swatch, where, value, remove). */
export interface Layer {
  id: number;
  kind: LayerKind;
  ids: readonly string[];
  where: string;
  /** In words: "Red", "Chain ID", "60 %", "On". */
  value: string;
  color?: string;
  theme?: string;
  amount?: number;
}
export interface Measurement {
  id: number;
  kind: string;
  label: string;
  value: string;
}
export type MeasureKind = 'distance' | 'angle' | 'dihedral' | 'label';
/** How many points each measurement kind needs (views.md: distance 2, angle 3, dihedral 4, label 1). */
export const measureNeeds: Record<MeasureKind, number> = { distance: 2, angle: 3, dihedral: 4, label: 1 };

/** `target: { select: { selection: true } }`: the live selection, resolved at run time (selection.md). */
// gap: `Address` in support/fake-plugin.ts lacks `{ selection: true }`; the mock casts it.
export const selectionTarget = { select: { selection: true } } as unknown as Target;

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
  readonly layers = new State<readonly Layer[]>([]);
  readonly measurements = new State<readonly Measurement[]>([]);
  /** Structures that contribute nothing to a superposition, by name (with the reason the panel gives). */
  noContribution = new Set<string>();
  /** The section a "More" asked for: the panel opens it (`n` makes a repeated ask a change). */
  readonly sectionRequest = new State<{ id: string; n: number } | undefined>(undefined);
  /** The panel's "Save as" row. */
  readonly naming = new State(false);
  #layerId = 0;
  #measureId = 0;
  #requests = 0;
  readonly hidden = new State<ReadonlySet<string>>(new Set());
  readonly kinds = new State<ReadonlyMap<string, Kind>>(new Map());
  readonly named = new State<readonly Named[]>([]);
  readonly toast = new State(false);
  /** The stage's status line: a section's failed run is an error there (visual-language.md B9). */
  readonly status = new StatusModel();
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
    this.status.retire();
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

  /** The action commands' args: the live selection as the target; the fake's atoms as plumbing the log never prints. */
  selArgs<T extends object>(rest?: T) {
    const args = { target: selectionTarget, ...rest };
    Object.defineProperty(args, 'ids', { value: this.ids, enumerable: false });
    return args as typeof args & { ids: readonly string[] };
  }

  /** A section of the Selection panel, opened by a "More" (views.md: the bar's More opens the matching section). */
  openSection(id: string) {
    this.run('view.show-section', { section: 'selection', part: id });
    this.sectionRequest.set({ id, n: ++this.#requests });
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

  /** Focus on the live selection (the panel's Focus and the bar's). */
  focusSelection(rest?: object) {
    const r = this.run('focus.set', this.selArgs(rest));
    if (r.ok) this.focusIds.set(this.ids);
    return r;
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
    const needs = (a: Args): readonly string[] | CommandResult => {
      const ids = a.ids ?? [];
      return ids.length ? ids : { ok: false, class: 'unavailable', message: 'Select something first.' };
    };
    const said = (verb: string, ids: readonly string[]): CommandResult => ({
      ok: true,
      changed: true,
      value: `${verb} ${labelOf(ids)}`,
    });
    p.register(
      'representation.add-layer',
      (a: Args & { kind: LayerKind; color?: string; theme?: string; amount?: number; material?: string }) => {
        const ids = needs(a);
        if (!Array.isArray(ids)) return ids as CommandResult;
        const color = a.color;
        const value =
          a.kind === 'color'
            ? a.theme
              ? (themeNames[a.theme] ?? a.theme)
              : (swatchNames[swatches.indexOf(a.color ?? '')] ?? a.color ?? '')
            : a.kind === 'transparency'
              ? `${Math.round((a.amount ?? 0) * 100)} %`
              : a.kind === 'glow'
                ? a.amount
                  ? 'On'
                  : 'Off'
                : (a.material ?? 'Plastic');
        this.layers.set([
          ...this.layers.value,
          {
            id: ++this.#layerId,
            kind: a.kind,
            ids,
            where: addressOf(ids),
            value,
            color,
            theme: a.theme,
            amount: a.amount,
          },
        ]);
        const verb = {
          color: 'Colored',
          transparency: 'Made transparent',
          glow: 'Glowed',
          material: 'Set material of',
        }[a.kind];
        return said(verb, ids);
      },
    );
    p.register('representation.remove-layer', (a: { layer: number }) => {
      this.layers.set(this.layers.value.filter((l) => l.id !== a.layer));
      return ok;
    });
    p.register('representation.clear-layers', () => {
      this.layers.set([]);
      return ok;
    });
    p.register('representation.set', (a: Args & { type: Kind; mode?: 'add' | 'replace' }) => {
      const ids = needs(a);
      if (!Array.isArray(ids)) return ids as CommandResult;
      const m = new Map(this.kinds.value);
      for (const id of ids) m.set(id, a.type);
      this.kinds.set(m);
      return said(a.mode === 'add' ? 'Added a representation to' : 'Showed as', ids);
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
    p.register('component.add', (a: Args & { name?: string }) => {
      const ids = needs(a);
      if (!Array.isArray(ids)) return ids as CommandResult;
      if (a.name !== undefined && !a.name.trim())
        return { ok: false, class: 'invalid', message: 'A component needs a name.' };
      return said('Made a component of', ids);
    });
    p.register('measurement.add', (a: Args & { kind: MeasureKind }) => {
      const ids = needs(a);
      if (!Array.isArray(ids)) return ids as CommandResult;
      const need = measureNeeds[a.kind];
      if (ids.length !== need)
        return {
          ok: false,
          class: 'blocked',
          message: `A ${a.kind} needs ${need} point${need > 1 ? 's' : ''}, ${ids.length} picked.`,
        };
      const value = { distance: '4.2 Å', angle: '112°', dihedral: '-64°', label: labelOf(ids) }[a.kind];
      this.measurements.set([
        ...this.measurements.value,
        {
          id: ++this.#measureId,
          kind: a.kind,
          label: ids.map((id) => labelOf([id])).join(' – '),
          value,
        },
      ]);
      return { ok: true, changed: true, value: `Added a ${a.kind}` };
    });
    p.register('measurement.remove', (a: { measurement: number }) => {
      this.measurements.set(this.measurements.value.filter((x) => x.id !== a.measurement));
      return ok;
    });
    p.register('clipping.add', (a: Args & { mode?: 'clip' | 'exclude' }) => {
      const ids = needs(a);
      if (!Array.isArray(ids)) return ids as CommandResult;
      return said(a.mode === 'exclude' ? 'Excluded' : 'Clipped to', ids);
    });
    p.register('superposition.run', (a: Args & { method?: string }) => {
      const ids = needs(a);
      if (!Array.isArray(ids)) return ids as CommandResult;
      const per = this.summary.value.perStructure.filter((s) => !this.noContribution.has(s.structure));
      if (per.length < 2)
        return { ok: false, class: 'blocked', message: 'Superposing needs a selection in two or more structures.' };
      return { ok: true, changed: true, value: `Superposed ${per.length} structures` };
    });
    p.register('focus.keep', () => {
      if (!this.focusIds.value.length)
        return { ok: false, class: 'blocked', message: 'Focus something first.', hint: 'Select, then Focus.' };
      return { ok: true, changed: true, value: 'Kept this view as a component' };
    });
    p.register('selection.invert', () => {
      const cur = new Set(this.ids);
      this.#setSelection(residues.filter((r) => !cur.has(r.id)).map((r) => r.id));
      return ok;
    });
    p.register('selection.expand', () => {
      const cur = new Set(this.ids);
      const next = new Set(cur);
      residues.forEach((r, i) => {
        if (!cur.has(r.id) || r.ligand) return;
        for (const j of [i - 1, i + 1])
          if (residues[j]?.chain === r.chain && !residues[j].ligand) next.add(residues[j].id);
      });
      this.#setSelection([...next]);
      return ok;
    });
    // Stand-ins that only say they ran.
    for (const id of [
      'measurement.start',
      'selection.around',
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
