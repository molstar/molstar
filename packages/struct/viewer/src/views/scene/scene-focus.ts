/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Focus group (viewer › Scene › Focus), headless: what is focused (`plugin.models.focus`) as its row (Frame
// again, Keep this view, Unfocus, Unfocus and reset the camera), the recent foci (Focus again), and what can be focused
// in the current structures: v5's focus entries (`focus.entries`: a ligand per residue instance, a branched entity per
// residue, a BIRD molecule per chain) and their polymer chains. A click focuses, Shift adds to the focus. The entries
// are read only while the group is open. The focus's options are a form in Scene's inspector.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult, Target } from '@molstar/struct-plugin';
import type { FocusEntries } from '@molstar/struct-plugin/default';
import type { SceneRow } from './scene-tree.js';

type SceneFacts = Exclude<ReturnType<StructPlugin['models']['scene']['facts']>['value'], 'pending'>;

/** The Focus group's picked row: what the inspector shows the focus's options for. */
export const FocusKey = 'focus:current';
const Section = 'section:focus';

/** What can be focused (an entry, a polymer chain), or was (a recent focus, `index` in the history). */
export interface FocusOffer {
  readonly key: string;
  readonly kind: 'ligand' | 'branched' | 'bird' | 'chain' | 'recent';
  readonly label: string;
  readonly facts: string;
  readonly target: Target;
  readonly index?: number;
}

/** The options of `focus.set` the inspector's form edits (its other params name the target). */
const Options = ['surroundings', 'showInteractions', 'frame'] as const;

export interface SceneFocusHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

/** What the tree gives the group: its row (open or not), a state it reads, a list's length before Show all. */
export interface FocusRowsContext {
  row(r: SceneRow): boolean;
  watch(state: ReadonlyState<unknown>): void;
  limit(list: string): number;
  /** A structure's facts, watched (the tree's own state for them). */
  facts(structure: Ref): SceneFacts | 'pending';
}

/** A target's key: equal targets have one (their normal form). */
const targetKey = (plugin: StructPlugin, t: Target) => JSON.stringify(plugin.targets.normalize(t));

/** Whether the plugin focuses (the `focus` feature composed). */
export function hasFocus(plugin: StructPlugin): boolean {
  return plugin.commands.get('focus.set') !== undefined && !!plugin.models.focus;
}

/**
 * What is focused, in words: the row's own label when a row focused it, else the target printed, else its counts; a
 * target whose structure is gone reads as its print or "gone" (never a throw: the label of a row being removed).
 */
export function focusLabel(plugin: StructPlugin, target: Target, named?: ReadonlyMap<string, string>): string {
  const key = targetKey(plugin, target);
  const own = named?.get(key);
  if (own) return own;
  const printed = plugin.targets.print(target);
  if (printed) return printed;
  try {
    const count = plugin.targets.resolve(target).count;
    return count.residues === 1 ? '1 residue' : `${count.residues.toLocaleString('en-US')} residues`;
  } catch {
    return 'gone';
  }
}

/**
 * The focus's options as a form (viewer › Scene › Focus): `focus.set`'s own params for them, the current focus's
 * values; a change focuses the same target again with it (the camera stays, plugin › Focus).
 */
export class FocusOptionsModel {
  readonly form: ParamsFormModel;
  readonly #stop: () => void;

  constructor(private readonly host: SceneFocusHost) {
    const def = host.plugin.commands.get('focus.set')!;
    const all = (def.params?.({} as never, {} as never) ?? {}) as PD.Params;
    const params: PD.Params = {};
    for (const k of Options) if (all[k]) params[k] = unwrap(all[k]);
    const focus = host.plugin.models.focus;
    this.form = new ParamsFormModel(params, (focus.current.value?.options ?? {}) as never, {
      onChange: (next, changed) => this.#set(changed, (next as Record<string, unknown>)[changed]),
    });
    this.#stop = listen(focus.current, () => {
      const c = focus.current.value;
      if (c) this.form.load(c.options as never);
    });
  }

  #set(key: string, value: unknown) {
    const c = this.host.plugin.models.focus.current.value;
    if (!c) return;
    void this.host.run('focus.set', { target: c.target, ...c.options, [key]: value });
  }

  dispose() {
    this.#stop();
  }
}

/** The focus's surroundings behavior (plugin › Focus › Surroundings), by id: Settings lists it too, generically. */
export const SurroundingsBehavior = 'focus.behavior.surroundings';

/**
 * The surroundings' drawing in the Focus inspector, through the generic behavior commands Settings uses: on or off
 * (`behavior.set-enabled`), its params a form over their definitions (`behavior.params`), a change `behavior.update`.
 * `on` undefined: the composition has no such behavior.
 */
export class FocusSurroundingsModel {
  readonly on: ReadonlyState<boolean | undefined>;
  /** The form once the params' definitions are read (`behavior.params`: from the engine at the first ask). */
  readonly form: ReadonlyState<ParamsFormModel | undefined>;
  readonly #form = new State<ParamsFormModel | undefined>(undefined);
  readonly #stop: () => void;
  #gone = false;

  constructor(private readonly host: SceneFocusHost) {
    const { plugin } = host;
    const info = derive(plugin.models.behaviors, (list) => list.find((b) => b.id === SurroundingsBehavior));
    this.on = derive(info, (i) => (i ? i.state === 'on' : undefined));
    this.form = this.#form.asReadonly;
    void host.run('behavior.params', { id: SurroundingsBehavior }).then((r) => {
      const defs = r.ok ? (r.value as PD.Params | undefined) : undefined;
      const i = info.value;
      if (this.#gone || !defs || !i) return;
      const form = new ParamsFormModel(defs, i.params as never, {
        onChange: (next, changed) =>
          void host.run('behavior.update', {
            id: SurroundingsBehavior,
            params: { [changed]: (next as Record<string, unknown>)[changed] },
          }),
      });
      this.#form.set(form);
    });
    this.#stop = listen(info, () => {
      const i = info.value;
      const form = this.#form.value;
      if (i && form) form.load(i.params as never);
    });
  }

  /** On or off, as Settings switches it (the person's layer, kept). */
  set(on: boolean) {
    return this.host.run('behavior.set-enabled', { id: SurroundingsBehavior, on });
  }

  dispose() {
    this.#gone = true;
    this.#stop();
  }
}

/** A command's optional param as the form's: a value always there (the form fills its default). */
const unwrap = (p: PD.Any): PD.Any => ({ ...p, isOptional: false }) as PD.Any;

/** The entries read for one set of structure versions; `pending` while `focus.entries` runs. */
type Offers = { readonly key: string; readonly list: ReadonlyMap<Ref, readonly FocusOffer[]> | 'pending' };

/**
 * The Focus group: its rows, their words and actions. A label a row gave is kept for its target while that target is
 * focused or recent; a focus of the same target from elsewhere shows its own words.
 */
export class SceneFocus {
  /** Words of the targets the group's rows focused, by target key; pruned to the focused and recent ones. */
  readonly #named = new Map<string, string>();
  /** The key a row is focusing now: the next focus of another target drops its words. */
  #expect: string | undefined;
  readonly #tick = new State(0);
  readonly #offers = new State<Offers | undefined>(undefined);
  readonly current: ReadonlyState<{ target: Target; label: string } | undefined>;
  readonly #stop: () => void;

  constructor(private readonly host: SceneFocusHost) {
    const focus = host.plugin.models.focus;
    // the words of the row that focused it, else the focus's own (v5's: `REA 200 | A`), never the target's keyword
    this.current = derive([focus.current, this.#tick], (c) =>
      c ? { target: c.target, label: this.#named.get(targetKey(host.plugin, c.target)) ?? c.label } : undefined,
    );
    const prune = () => {
      const c = focus.current.value;
      const now = c ? targetKey(host.plugin, c.target) : undefined;
      if (now !== undefined && now !== this.#expect) this.#named.delete(now);
      this.#expect = undefined;
      const keep = new Set(focus.history.value.map((t) => targetKey(host.plugin, t)));
      if (now !== undefined) keep.add(now);
      for (const k of this.#named.keys()) if (!keep.has(k)) this.#named.delete(k);
      this.#tick.set(this.#tick.value + 1);
    };
    this.#stop = listen(focus.current, prune);
  }

  /** The group's rows: the section, and while it is open the focused row, the recent ones and the offers. */
  rows(c: FocusRowsContext) {
    const { scene, focus } = this.host.plugin.models;
    c.watch(this.current);
    c.watch(focus.history);
    c.watch(scene.current);
    c.watch(scene.roots);
    const structures = scene.current.value;
    const current = this.current.value;
    if (!current && !structures.length) return;
    // closed, nothing is read: no entries, no facts (a structure of thousands of ligands costs nothing)
    if (!c.row({ type: 'section', key: Section, level: 0, expandable: true, section: 'focus' })) return;
    if (current) c.row({ type: 'focus', key: FocusKey, level: 1, expandable: false, focus: 'current' });
    for (const o of this.#recent(current?.target)) c.row(this.#row(o));
    for (const s of structures) c.watch(scene.node(s));
    const entries = this.#read(structures, c);
    if (entries === 'pending') {
      c.row({ type: 'loading', key: `${Section}:loading`, level: 1, expandable: false });
      return;
    }
    const many = structures.length > 1;
    const offers: FocusOffer[] = [];
    for (const s of structures) {
      offers.push(...(entries.get(s) ?? []));
      const facts = c.facts(s);
      if (facts !== 'pending') offers.push(...chainOffers(s, facts, many ? `${scene.get(s)?.label ?? s} · ` : ''));
    }
    const list = `${Section}/offers`;
    const limit = c.limit(list);
    for (let i = 0; i < offers.length && i < limit; i++) c.row(this.#row(offers[i]));
    if (offers.length > limit)
      c.row({ type: 'show-all', key: `${list}:all`, level: 1, expandable: false, list, count: offers.length });
  }

  #row(o: FocusOffer): SceneRow {
    return {
      type: 'focus',
      key: o.key,
      level: 1,
      expandable: false,
      focus: o.kind === 'recent' ? 'recent' : 'offer',
      offer: o,
    };
  }

  /** The recent foci but the current one, newest first (`focus.again` by index); not those in a structure now gone. */
  #recent(current: Target | undefined): FocusOffer[] {
    const { plugin } = this.host;
    const scene = plugin.models.scene;
    const now = current && targetKey(plugin, current);
    const out: FocusOffer[] = [];
    plugin.models.focus.history.value.forEach((t, index) => {
      if (Array.isArray(t.structures) && t.structures.some((s: Ref) => !scene.get(s))) return;
      const key = targetKey(plugin, t);
      if (key === now) return;
      const label = focusLabel(plugin, t, this.#named);
      out.push({ key: `focus:recent:${key}`, kind: 'recent', label, facts: 'recent', target: t, index });
    });
    return out;
  }

  /** The current structures' offers: read once per their versions, off the flatten (a Loading row meanwhile). */
  #read(structures: readonly Ref[], c: FocusRowsContext): ReadonlyMap<Ref, readonly FocusOffer[]> | 'pending' {
    const scene = this.host.plugin.models.scene;
    c.watch(this.#offers);
    const key = structures.map((s) => `${s}@${scene.get(s)?.version ?? ''}`).join('|');
    const had = this.#offers.value;
    if (had?.key === key) return had.list;
    this.#offers.set({ key, list: 'pending' });
    void this.host.plugin.commands.run('focus.entries', { structures }).then((r) => {
      if (this.#offers.value?.key !== key) return;
      const data = (r.ok ? (r.value as readonly FocusEntries[]) : []) ?? [];
      this.#offers.set({ key, list: entryOffers(this.host.plugin, data, structures.length > 1) });
    });
    return 'pending';
  }

  // --- the rows' words and actions ---

  label(row: SceneRow): ReadonlyState<string> {
    if (row.offer) return new State(row.offer.label);
    return derive(this.current, (c) => c?.label ?? '');
  }

  facts(row: SceneRow): ReadonlyState<string> {
    if (row.offer) return new State(row.offer.facts);
    if (row.type === 'section') return derive(this.current, (c) => (c ? c.label : 'nothing focused'));
    const options = this.host.plugin.models.focus.current;
    return derive(options, (c) => (c ? `focused · ${c.options.surroundings} Å around` : ''));
  }

  icon(row: SceneRow): string {
    if (row.focus === 'current') return 'focus';
    if (row.focus === 'recent') return 'history';
    return row.offer!.kind === 'chain' ? 'pick-chain' : 'ligand';
  }

  /** A click: an offer focuses (Shift adds it to the focus, v5's shift-click), a recent one focuses again. */
  pick(row: SceneRow, add = false) {
    const o = row.offer;
    if (!o) return;
    if (o.kind === 'recent') {
      this.#expect = targetKey(this.host.plugin, o.target);
      return this.host.run('focus.again', { index: o.index });
    }
    return this.focus(o, add);
  }

  /** Focuses an offer, its words kept for the focused row. */
  focus(offer: FocusOffer, add = false) {
    if (!add) {
      const key = targetKey(this.host.plugin, offer.target);
      this.#named.set(key, offer.label);
      this.#expect = key;
    }
    return this.host.run('focus.set', { target: offer.target, ...(add ? { add: true } : {}) });
  }

  menu(row: SceneRow): ContextMenuItem[] {
    if (row.focus === 'current') return this.actions();
    const o = row.offer;
    if (!o) return [];
    if (o.kind === 'recent')
      return [{ id: 'again', label: 'Focus again', icon: 'focus', run: () => void this.pick(row) }];
    return [
      { id: 'focus', label: 'Focus', icon: 'focus', run: () => void this.focus(o) },
      { id: 'add', label: 'Add to the focus', icon: 'plus', run: () => void this.focus(o, true) },
    ];
  }

  /** The focused row's actions: Frame again, Keep this view, Unfocus, and v5's Reset (Unfocus, the camera reset). */
  actions(): ContextMenuItem[] {
    const has = (id: string) => this.host.plugin.commands.get(id) !== undefined;
    const reset = this.host.plugin.commands.describe('camera.reset')?.available === true;
    const items: ContextMenuItem[] = [
      { id: 'frame', label: 'Frame again', icon: 'scan', run: () => void this.frame() },
    ];
    if (has('focus.keep'))
      items.push({ id: 'keep', label: 'Keep this view', icon: 'pin', run: () => void this.keep() });
    items.push({ id: 'unfocus', label: 'Unfocus', icon: 'x', separated: true, run: () => void this.unfocus() });
    if (reset) {
      items.push({
        id: 'reset',
        label: 'Unfocus and reset the camera',
        icon: 'rotate-ccw',
        run: () => void this.reset(),
      });
    }
    return items;
  }

  unfocus() {
    return this.host.run('focus.clear', {});
  }

  /** v5's Reset: unfocused, the camera back to the whole scene. */
  async reset() {
    await this.host.run('focus.clear', {});
    return this.host.run('camera.reset', {});
  }

  keep() {
    return this.host.run('focus.keep', {});
  }

  /** The camera to the focus again. */
  frame() {
    return this.host.run('camera.frame', { target: { select: { live: 'focus' } } });
  }

  dispose() {
    this.#stop();
  }
}

/** The entries as offers, by structure; `Name · ` first with several structures. */
function entryOffers(plugin: StructPlugin, data: readonly FocusEntries[], many: boolean) {
  const scene = plugin.models.scene;
  const out = new Map<Ref, FocusOffer[]>();
  for (const { structure: s, entries } of data) {
    const where = many ? `${scene.get(s)?.label ?? s} · ` : '';
    out.set(
      s,
      entries.map((e, i) => ({
        key: `focus:${s}:${e.kind}:${i}`,
        kind: e.kind,
        label: e.label,
        // an entity of one entry has its name in the label already
        facts: `${where}${e.label.startsWith(`${e.category}: `) ? e.kind : e.category}`,
        target: e.target,
      })),
    );
  }
  return out;
}

/** A structure's polymer chains, from its facts. */
function chainOffers(s: Ref, facts: SceneFacts, where: string): FocusOffer[] {
  const polymers = new Set(facts.entities.filter((e) => e.kind === 'polymer').map((e) => e.id));
  const entityLabel = new Map(facts.entities.map((e) => [e.id, e.label]));
  return facts.chains
    .filter((c) => polymers.has(c.entity))
    .map((c) => ({
      key: `focus:${s}:chain:${c.label}`,
      kind: 'chain' as const,
      label: `Chain ${c.label}`,
      facts: `${where}${entityLabel.get(c.entity) ?? ''}`,
      target: { structures: [s], select: { address: c.id } },
    }));
}
