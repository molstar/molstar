/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Focus group (viewer › Scene › Focus), headless: what is focused (`plugin.models.focus`) as its row (its
// name; Keep this view and Unfocus on it; picked, its options in Scene's inspector) and, folded under it, a few recent
// foci, same names told apart (picked, their facts; Focus again by the menu, a double-click or the inspector). Nothing
// else: what is focused is picked in Entities (a row's Focus, a double-click) or on the canvas (the author: "the focus
// menu is prolly too overcomplicated").

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import {
  type Ref,
  type SceneNode,
  type StructPlugin,
  type StructResult,
  sceneDisplayLabels,
  type Target,
} from '@molstar/struct-plugin';
import type { SceneRow } from './scene-tree.js';

/** The Focus group's picked row: what the inspector shows the focus's options for. */
export const FocusKey = 'focus:current';
const Section = 'section:focus';

/** The Recent fold's key, and how many recent foci it lists. */
const RecentKey = 'focus:recent';
export const RecentLimit = 5;

/** A recent row's key (`focus:recent:<target key>`): picked, its facts in the inspector. */
const RecentMark = `${RecentKey}:`;
export const isRecentFocusKey = (key: string | undefined): key is string => !!key?.startsWith(RecentMark);

/**
 * A recent focus: its target, its name, its place in the history as read (`focus.again` asks it again by `key`, the
 * target's identity: a focus between shifts the places).
 */
export interface RecentFocus {
  readonly key: string;
  readonly label: string;
  readonly target: Target;
  readonly index: number;
}

export interface SceneFocusHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

/** What the tree gives the group: its row (open or not), a state it reads. */
export interface FocusRowsContext {
  row(r: SceneRow): boolean;
  watch(state: ReadonlyState<unknown>): void;
}

/** A target's key: equal targets have one (their normal form). */
const targetKey = (plugin: StructPlugin, t: Target) => JSON.stringify(plugin.targets.normalize(t));

/** A target in a structure now gone, or one that selects nothing now (a keyword's with its structure removed). */
function gone(plugin: StructPlugin, t: Target): boolean {
  if (Array.isArray(t.structures)) return t.structures.some((s: Ref) => !plugin.models.scene.get(s));
  try {
    return plugin.targets.resolve(t).count.atoms === 0;
  } catch {
    return true;
  }
}

/** What an Entities row's focus is named: a residue's or an entity's label, a chain's with its entity's. */
export function focusWords(n: SceneNode, entity: string | undefined): string {
  return n.kind === 'chain' && entity ? `${n.label} · ${entity}` : n.label;
}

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
 * The Focus group: its rows, their words and actions. Each focus is named once, as it is focused: by the words of the
 * row that focused it (an Entities row's, a recent one's), else the plugin's (v5's: `REA 200 | A`); the names are
 * kept for the recent foci, so two of them never read alike ("1 residue" twice).
 */
export class SceneFocus {
  /** Each focused or recent target's name, by target key. */
  readonly #named = new Map<string, string>();
  /** The words of the row focusing now: the next focus takes them. */
  #words: string | undefined;
  readonly #tick = new State(0);
  readonly current: ReadonlyState<{ target: Target; label: string } | undefined>;
  readonly #stop: () => void;

  constructor(private readonly host: SceneFocusHost) {
    const focus = host.plugin.models.focus;
    this.current = derive([focus.current, this.#tick], (c) =>
      c ? { target: c.target, label: this.#named.get(targetKey(host.plugin, c.target)) ?? c.label } : undefined,
    );
    let last: string | undefined;
    const name = () => {
      const c = focus.current.value;
      const now = c && targetKey(host.plugin, c.target);
      // a new focus takes the row's words, else the plugin's; the same one refocused (its options) keeps its name
      if (c && now && (this.#words !== undefined || now !== last || !this.#named.has(now)))
        this.#named.set(now, this.#words ?? c.label);
      last = now;
      this.#words = undefined;
      const keep = new Set(focus.history.value.map((t) => targetKey(host.plugin, t)));
      if (now) keep.add(now);
      for (const k of this.#named.keys()) if (!keep.has(k)) this.#named.delete(k);
      this.#tick.set(this.#tick.value + 1);
    };
    this.#stop = listen(focus.current, name);
  }

  /** The group's rows: shown while something is focused (it goes with the focus); its row, the Recent fold and its rows. */
  rows(c: FocusRowsContext) {
    const { scene, focus } = this.host.plugin.models;
    c.watch(this.current);
    c.watch(focus.history);
    c.watch(scene.roots);
    const current = this.current.value;
    if (!current) return;
    if (!c.row({ type: 'section', key: Section, level: 0, expandable: true, section: 'focus' })) return;
    c.row({ type: 'focus', key: FocusKey, level: 1, expandable: false, focus: 'current' });
    const recent = this.recent();
    if (!recent.length) return;
    if (
      !c.row({ type: 'focus', key: RecentKey, level: 1, expandable: true, focus: 'recent-fold', count: recent.length })
    )
      return;
    for (const r of recent)
      c.row({ type: 'focus', key: r.key, level: 2, expandable: false, focus: 'recent', recent: r });
  }

  /**
   * The recent foci but the current one, newest first, each target its own row, at most `RecentLimit` (`focus.again`
   * by index); not those in a structure now gone. Same names told apart as Scene tells copies apart
   * (`sceneDisplayLabels`: `HEM 508 | A (2)`), the focused one counted first.
   */
  recent(): RecentFocus[] {
    const { plugin } = this.host;
    const current = this.current.value;
    const now = current && targetKey(plugin, current.target);
    const found: { key: string; label: string; target: Target; index: number }[] = [];
    const history = plugin.models.focus.history.value;
    for (let index = 0; index < history.length && found.length < RecentLimit; index++) {
      const t = history[index];
      if (gone(plugin, t)) continue;
      const key = targetKey(plugin, t);
      if (key === now) continue;
      found.push({ key: `${RecentMark}${key}`, label: focusLabel(plugin, t, this.#named), target: t, index });
    }
    const named = [
      ...(current ? [{ id: FocusKey, label: current.label }] : []),
      ...found.map((f) => ({ id: f.key, label: f.label })),
    ];
    const labels = sceneDisplayLabels(named as unknown as SceneNode[]);
    return found.map((f) => ({ ...f, label: labels.get(f.key) ?? f.label }));
  }

  // --- the rows' words and actions ---

  label(row: SceneRow): ReadonlyState<string> {
    // a recent row's name as it reads now (a kept row's copy may be older), by its target
    if (row.recent) {
      const fallback = row.recent.label;
      return derive(
        [this.current, this.host.plugin.models.focus.history],
        () => this.recentOf(row.key)?.label ?? fallback,
      );
    }
    if (row.focus === 'recent-fold') return new State('Recent');
    return derive(this.current, (c) => c?.label ?? '');
  }

  facts(row: SceneRow): ReadonlyState<string> {
    if (row.recent) return new State('');
    if (row.focus === 'recent-fold') return new State(String(row.count ?? ''));
    if (row.type === 'section') return derive(this.current, (c) => c?.label ?? '');
    const options = this.host.plugin.models.focus.current;
    return derive(options, (c) => (c ? `${c.options.surroundings} Å around` : ''));
  }

  icon(row: SceneRow): string {
    return row.focus === 'current' ? 'focus' : 'history';
  }

  /** A recent focus by its row's key, while it is listed. */
  recentOf(key: string): RecentFocus | undefined {
    return this.recent().find((r) => r.key === key);
  }

  /** Whether the recent row of `key` is what is focused now (Focus again ran): its place taken by the focused row. */
  isCurrent(key: string): boolean {
    const c = this.current.value;
    return !!c && `${RecentMark}${targetKey(this.host.plugin, c.target)}` === key;
  }

  /**
   * Focus again (a recent row's menu, its double-click, its inspector's action), by the recent target's key: its place
   * in the history and its name asked now (a focus since shifted both); gone, nothing runs.
   */
  again(key: string) {
    const r = this.recentOf(key);
    if (!r) return;
    return this.#namedRun(r.label, 'focus.again', { index: r.index });
  }

  /**
   * Focuses a target named by `words` (an Entities row's: `@<row id>`), `add`: joined to the focus (v5's
   * shift-click), the focus keeping its name.
   */
  focus(target: string, words: string, add = false) {
    if (add) return this.host.run('focus.set', { target, add: true });
    return this.#namedRun(words, 'focus.set', { target });
  }

  /** An Entities row's Focus (by its words) and, while something is focused, Add to the focus (v5's shift-click). */
  entitiesMenu(n: SceneNode, entity: string | undefined): ContextMenuItem[] {
    const target = `@${n.id}`;
    const items: ContextMenuItem[] = [
      { id: 'focus', label: 'Focus', icon: 'focus', run: () => void this.focus(target, focusWords(n, entity)) },
    ];
    if (this.current.value)
      items.push({
        id: 'add-focus',
        label: 'Add to the focus',
        icon: 'plus',
        run: () => void this.focus(target, '', true),
      });
    return items;
  }

  async #namedRun(words: string, id: string, args: object) {
    this.#words = words;
    try {
      return await this.host.run(id, args);
    } finally {
      // unchanged (the same focus again): no focus came to take the words
      this.#words = undefined;
    }
  }

  menu(row: SceneRow): ContextMenuItem[] {
    if (row.focus === 'current') return this.actions();
    if (!row.recent) return [];
    return [{ id: 'again', label: 'Focus again', icon: 'focus', run: () => void this.again(row.key) }];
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
