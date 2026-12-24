/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The gesture bindings (_spec/behaviors.md "Bindings"): `{ gesture, modifiers, target, action }`, one table per viewer.
// The action names a model method (continuous) or a command (discrete); the hit says the granularity. Pointer gestures
// only: keys go through `@molstar/ui`'s keymap. Built from a preset and overrides, checked against the actions that
// exist, conflicts reported when the table is built, never a race at run time.

import { type Issue, issueOf } from '@molstar/core/repr/tree';
import { type ChangeKind, changeKindOf, isMethodAction } from './commands.js';
import { ViewerIssues } from './issues.js';
import type { HitTarget } from '@molstar/seq-viewer/models';

/** `back-button`, `forward-button`: a mouse's side buttons (its fourth and fifth). */
export type PointerGesture =
  | 'hover'
  | 'click'
  | 'double-click'
  | 'drag'
  | 'wheel'
  | 'pinch'
  | 'back-button'
  | 'forward-button';
export type Gesture = PointerGesture | 'key';

/** `mod` is Cmd on macOS, Ctrl elsewhere (`modifiersOf`); `space` is the key held during a drag. */
export type Modifier = 'shift' | 'mod' | 'alt' | 'space';

/** A hit's kind, or any: a binding for a kind beats one for any. */
export type BindingTarget = HitTarget | 'any';

export interface GestureBinding {
  readonly gesture: Gesture;
  /** The modifiers held, exactly (none when absent); `'*'`: whatever is held, tried after the exact ones. */
  readonly modifiers?: readonly Modifier[] | '*';
  readonly target: BindingTarget;
  /** A method (`hover`, `pan`, `zoom`) or a command id; null in an override removes the binding. */
  readonly action: string | null;
  /**
   * A layer type's name (an extension's, `rondo:ribbons`): the binding holds on that type's hits only, and wins over
   * the grammar's binding of the same gesture there (`resolveIn`); the input runs it with the hit.
   */
  readonly layer?: string;
}

/** The modifiers held, platform-aware. */
export interface ModifierState {
  shift?: boolean;
  mod?: boolean;
  alt?: boolean;
  space?: boolean;
}

/**
 * The modifiers of a pointer event: Cmd is `mod` on macOS, Ctrl elsewhere. With `out`, it is filled and returned
 * (one record reused for every move).
 */
export function modifiersOf(
  e: { shiftKey?: boolean; metaKey?: boolean; ctrlKey?: boolean; altKey?: boolean },
  mac: boolean,
  space = false,
  out: ModifierState = {},
): ModifierState {
  out.shift = !!e.shiftKey;
  out.mod = mac ? !!e.metaKey : !!e.ctrlKey;
  out.alt = !!e.altKey;
  out.space = space;
  return out;
}

/** A key and the modifiers it is pressed with (`@molstar/ui`'s `KeyChord`). */
export interface KeyChord {
  readonly key: string;
  readonly shift?: boolean;
  readonly alt?: boolean;
  /** Cmd on macOS, Ctrl elsewhere. */
  readonly mod?: boolean;
}

/**
 * A chord as written in the configuration (`Alt+ArrowLeft`, `Shift+Alt+ArrowRight`, `Mod+0`, `+`): modifiers before
 * the key, joined by `+`; a key that is `+` itself comes last (`Alt++`). Undefined for an empty one.
 */
export function parseChord(text: string): KeyChord | undefined {
  if (!text) return undefined;
  const plus = text === '+' || text.endsWith('++');
  const parts = (plus ? text.slice(0, -1) : text).split('+');
  const key = plus ? '+' : parts.pop();
  if (plus) parts.pop();
  if (!key) return undefined;
  const chord: { key: string; shift?: boolean; alt?: boolean; mod?: boolean } = { key };
  for (const p of parts) {
    const m = p.toLowerCase();
    if (m === 'shift') chord.shift = true;
    else if (m === 'alt' || m === 'option') chord.alt = true;
    else if (m === 'mod' || m === 'cmd' || m === 'ctrl') chord.mod = true;
    else return undefined;
  }
  return chord;
}

/**
 * Whether a key event is a chord: the key and every modifier; a printable key with no Shift in its chord matches
 * whatever Shift the layout needs to type it (`+` is Shift+= on many layouts).
 */
export function matchesChord(
  chord: KeyChord,
  e: {
    readonly key: string;
    readonly shiftKey?: boolean;
    readonly altKey?: boolean;
    readonly metaKey?: boolean;
    readonly ctrlKey?: boolean;
  },
  mac: boolean,
): boolean {
  if (chord.key !== e.key || !!chord.alt !== !!e.altKey) return false;
  if (!!chord.mod !== (mac ? !!e.metaKey : !!e.ctrlKey)) return false;
  const printable = chord.key.length === 1 && chord.key !== ' ';
  return printable && !chord.shift ? true : !!chord.shift === !!e.shiftKey;
}

const DataTargets: readonly HitTarget[] = ['cell', 'item'];
const ElementTargets: readonly HitTarget[] = ['cell', 'item', 'row', 'column', 'track', 'summary-row'];

const each = (
  targets: readonly HitTarget[],
  gesture: PointerGesture,
  action: string,
  modifiers?: readonly Modifier[],
): GestureBinding[] => targets.map((target) => ({ gesture, target, action, ...(modifiers ? { modifiers } : {}) }));

/**
 * The selection's clicks (the interaction grammar): click sets, Shift+click extends the range the anchor is in,
 * Cmd/Ctrl+click toggles, a click on empty space clears; the `select` behavior's commands.
 */
export const SelectionClicks: readonly GestureBinding[] = [
  ...each(ElementTargets, 'click', 'selection.set'),
  ...each(ElementTargets, 'click', 'selection.extend', ['shift']),
  ...each(ElementTargets, 'click', 'selection.toggle', ['mod']),
  // a ring's grouped label: its items, all
  { gesture: 'click', target: 'group', action: 'selection.set' },
  { gesture: 'click', target: 'empty', action: 'selection.clear' },
];

/**
 * The selection's drags on data (the interaction grammar): a drag selects a range, Cmd/Ctrl+drag adds it, Alt/Option+drag
 * removes it, Shift+drag extends the range the anchor is in to it.
 */
export const SelectionDrags: readonly GestureBinding[] = [
  ...each(DataTargets, 'drag', 'drag-select'),
  ...each(DataTargets, 'drag', 'drag-add', ['mod']),
  ...each(DataTargets, 'drag', 'drag-subtract', ['alt']),
  ...each(DataTargets, 'drag', 'drag-extend', ['shift']),
];

/** The selection's part of the grammar: its clicks and its drags on data. */
export const SelectionBindings: readonly GestureBinding[] = [...SelectionClicks, ...SelectionDrags];

/**
 * The grammar's hover and navigation. The hover holds with any modifier. Shift+wheel pans (sideways on a vertical
 * wheel); Alt+wheel is left unbound on purpose: the platform's and the host's (a context gesture).
 */
export const NavigationBindings: readonly GestureBinding[] = [
  { gesture: 'hover', modifiers: '*', target: 'any', action: 'hover' },
  { gesture: 'drag', target: 'axis', action: 'pan' },
  { gesture: 'drag', target: 'empty', action: 'pan' },
  // a track's label line pans as its track (a click there selects and clears nothing)
  { gesture: 'drag', target: 'header-label', action: 'pan' },
  { gesture: 'drag', modifiers: ['space'], target: 'any', action: 'pan' },
  { gesture: 'wheel', target: 'any', action: 'pan' },
  { gesture: 'wheel', modifiers: ['shift'], target: 'any', action: 'pan' },
  { gesture: 'wheel', modifiers: ['mod'], target: 'any', action: 'zoom' },
  { gesture: 'pinch', target: 'any', action: 'zoom' },
  // a summary row's double-click opens it (the clades' bindings)
  ...each(
    ElementTargets.filter((t) => t !== 'summary-row'),
    'double-click',
    'view.focus',
  ),
  { gesture: 'double-click', target: 'empty', action: 'view.fit' },
  { gesture: 'double-click', modifiers: ['shift'], target: 'any', action: 'view.zoom-out' },
  { gesture: 'back-button', modifiers: '*', target: 'any', action: 'view.back' },
  { gesture: 'forward-button', modifiers: '*', target: 'any', action: 'view.forward' },
];

/**
 * A tree's nodes (an alignment's rows): a click toggles the clade's fold (decided: a node is chrome, as a group's
 * chevron; a preset may bind it to select), Cmd/Ctrl+click toggles its rows in the selection; a summary row's
 * double-click opens its clade, its rows shown (again: folded).
 */
export const CladeBindings: readonly GestureBinding[] = [
  { gesture: 'click', target: 'tree-node', action: 'clades.toggle' },
  { gesture: 'click', modifiers: ['mod'], target: 'tree-node', action: 'selection.toggle' },
  { gesture: 'double-click', target: 'summary-row', action: 'clades.toggle' },
];

/**
 * A group of tracks' header (its line, a folded row's label column): a click folds or opens it, the chevron and the
 * label one target, as a tree view's row (_spec/behaviors.md "Bindings").
 */
export const GroupBindings: readonly GestureBinding[] = [
  { gesture: 'click', target: 'group-header', action: 'groups.toggle' },
  // a folded section's chevron opens it (_spec/behaviors.md "Behaviors", Groups: a section's fold)
  { gesture: 'click', target: 'section-fold', action: 'section.fold' },
];

/** The default grammar: the hover, navigation, the selection (a drag on data selects), a tree's nodes and groups. */
export const DefaultBindings: readonly GestureBinding[] = [
  ...NavigationBindings,
  ...SelectionBindings,
  ...CladeBindings,
  ...GroupBindings,
];

/** As genome browsers do: a drag on data pans; the selection's clicks are kept, its drags dropped. */
export const GenomeBrowserBindings: readonly GestureBinding[] = [
  ...NavigationBindings,
  ...SelectionClicks,
  ...each(DataTargets, 'drag', 'pan'),
];

export const BindingPresets = {
  default: DefaultBindings,
  'genome-browser': GenomeBrowserBindings,
} as const satisfies Record<string, readonly GestureBinding[]>;

/** The actions every viewer has: the hover and navigation methods and the `navigate` commands. */
export const DefaultActions: readonly string[] = [
  'hover',
  'pan',
  'zoom',
  'view.fit',
  'view.focus',
  'view.back',
  'view.forward',
  'view.zoom-in',
  'view.zoom-out',
  'view.pan-left',
  'view.pan-right',
];

/** The `select` behavior's actions: a viewer has them only when its spec lists the behavior. */
export const SelectActions: readonly string[] = [
  'drag-select',
  'drag-add',
  'drag-subtract',
  'drag-extend',
  'selection.set',
  'selection.extend',
  'selection.toggle',
  'selection.add',
  'selection.subtract',
  'selection.clear',
];

/** The `rows` behavior's actions: a tree node's click. */
export const CladeActions: readonly string[] = ['clades.toggle'];

/** The `groups` behavior's actions: a group header's click, a folded section's chevron. */
export const GroupActions: readonly string[] = ['groups.toggle', 'section.fold'];

export interface BindingTable {
  readonly bindings: readonly GestureBinding[];
  /** Conflicts, actions that do not exist, key gestures: found when the table is built. */
  readonly issues: readonly Issue[];
  /**
   * The action for a gesture with these modifiers on this kind of hit: the exact modifiers' binding (the target's,
   * else `any`'s), then the any-modifiers' one. Map lookups: no allocation.
   */
  resolve(gesture: PointerGesture, modifiers: ModifierState, target: HitTarget): string | undefined;
  /** The action a binding scoped to a layer type gives a gesture on that type's hit (`GestureBinding.layer`), if any. */
  resolveIn(layer: string, gesture: PointerGesture, modifiers: ModifierState, target: HitTarget): string | undefined;
  /** The change kind of the action a gesture resolves to (on a hit of `layer`'s type: its scoped binding's first). */
  changeKind(
    gesture: PointerGesture,
    modifiers: ModifierState,
    target: HitTarget,
    layer?: string,
  ): ChangeKind | undefined;
}

const ModifierOrder: readonly Modifier[] = ['shift', 'mod', 'alt', 'space'];
const AnyModifiers = -1;

function maskOf(mods: readonly Modifier[] | '*' | undefined): number {
  if (mods === '*') return AnyModifiers;
  let m = 0;
  for (const x of mods ?? []) m |= 1 << ModifierOrder.indexOf(x);
  return m;
}

const stateMask = (s: ModifierState) => (s.shift ? 1 : 0) | (s.mod ? 2 : 0) | (s.alt ? 4 : 0) | (s.space ? 8 : 0);

const keyOf = (gesture: string, mask: number, target: string, layer = '') => `${gesture}|${mask}|${target}|${layer}`;

export interface BindingTableOptions {
  /**
   * The actions that exist: methods and command ids (`DefaultActions` and `SelectActions` by default: a viewer passes
   * what its behaviors give). A binding to another is reported and left out.
   */
  readonly actions?: readonly string[];
  /** Change kinds of commands the kind table lacks (an extension's). */
  readonly kinds?: Readonly<Record<string, ChangeKind>>;
  /** The commands' configured keys (`view.keys`): two commands whose chords one key event matches conflict. */
  readonly keys?: Readonly<Record<string, readonly string[]>>;
}

/** What Shift types on the common layouts: a shifted printable chord is matched by its shifted key. */
const Shifted: Readonly<Record<string, string>> = {
  '=': '+',
  '-': '_',
  '0': ')',
  '1': '!',
  '2': '@',
  '3': '#',
  '4': '$',
  '5': '%',
  '6': '^',
  '7': '&',
  '8': '*',
  '9': '(',
  '[': '{',
  ']': '}',
  ';': ':',
  "'": '"',
  ',': '<',
  '.': '>',
  '/': '?',
  '`': '~',
  '\\': '|',
};

/**
 * Pairs of commands whose chords one key event matches (_spec/behaviors.md "Bindings"): a printable chord without Shift
 * matches whatever Shift types it, so `+` (Shift+=) and a `Shift+=` chord are one event.
 */
export function keyConflicts(keys: Readonly<Record<string, readonly string[]>>): Issue[] {
  const events: { id: string; key: string; shift: boolean | undefined; alt: boolean; mod: boolean; text: string }[] =
    [];
  for (const [id, chords] of Object.entries(keys))
    for (const text of chords) {
      const c = parseChord(text);
      if (!c) continue;
      const printable = c.key.length === 1 && c.key !== ' ';
      // the key the event carries: a shifted printable chord's is what Shift types
      const key = printable && c.shift ? (Shifted[c.key] ?? c.key.toUpperCase()) : c.key;
      events.push({ id, key, shift: printable ? undefined : !!c.shift, alt: !!c.alt, mod: !!c.mod, text });
    }
  const out: Issue[] = [];
  for (let i = 0; i < events.length; i++)
    for (let j = i + 1; j < events.length; j++) {
      const a = events[i];
      const b = events[j];
      if (a.id === b.id || a.key !== b.key || a.alt !== b.alt || a.mod !== b.mod) continue;
      if (a.shift !== undefined && b.shift !== undefined && a.shift !== b.shift) continue;
      out.push(
        issueOf(ViewerIssues, 'seq.viewer.binding.conflict', `${a.id}'s ${a.text} and ${b.id}'s ${b.text} are one key`),
      );
    }
  return out;
}

/**
 * A table from a preset and overrides (an application's, then a person's), each layer replacing the bindings of the
 * same gesture, modifiers and target before it (`action: null` removes one). Two bindings of one key within a layer
 * conflict; an action that does not exist is reported and left out; key gestures are reported and left to the keymap.
 */
export function bindingTable(
  preset: readonly GestureBinding[] = DefaultBindings,
  overrides: readonly (readonly GestureBinding[])[] = [],
  options: BindingTableOptions = {},
): BindingTable {
  const actions = new Set(options.actions ?? [...DefaultActions, ...SelectActions, ...CladeActions, ...GroupActions]);
  const issues: Issue[] = options.keys ? keyConflicts(options.keys) : [];
  const table = new Map<string, GestureBinding>();
  for (const layer of [preset, ...overrides]) {
    const seen = new Set<string>();
    for (const b of layer) {
      if (b.gesture === 'key') {
        issues.push(issueOf(ViewerIssues, 'seq.viewer.binding.key', `A key binding for ${b.action}`));
        continue;
      }
      if (b.layer !== undefined && !ScopedGestures.has(b.gesture)) {
        issues.push(issueOf(ViewerIssues, 'seq.viewer.binding.scope', `A scoped binding for ${describe(b)}`));
        continue;
      }
      const key = keyOf(b.gesture, maskOf(b.modifiers), b.target, b.layer);
      if (seen.has(key))
        issues.push(issueOf(ViewerIssues, 'seq.viewer.binding.conflict', `Two bindings for ${describe(b)}`));
      seen.add(key);
      if (b.action === null) {
        table.delete(key);
        continue;
      }
      if (!actions.has(b.action)) {
        issues.push(
          issueOf(ViewerIssues, 'seq.viewer.binding.action', `No action ${b.action} for ${describe(b)}`, {
            hint: ViewerIssues.codes['seq.viewer.binding.action'].hint,
          }),
        );
        table.delete(key);
        continue;
      }
      table.set(key, b);
    }
  }
  // a lookup per gesture, mask and target, so resolving allocates nothing; a layer type's scoped bindings their own
  const index = new Map<string, Map<number, Map<string, string>>>();
  const scoped = new Map<string, Map<string, Map<number, Map<string, string>>>>();
  for (const b of table.values()) {
    let byLayer = index;
    if (b.layer !== undefined) {
      byLayer = scoped.get(b.layer) ?? new Map();
      scoped.set(b.layer, byLayer);
    }
    let byMask = byLayer.get(b.gesture);
    if (!byMask) byLayer.set(b.gesture, (byMask = new Map()));
    const mask = maskOf(b.modifiers);
    let byTarget = byMask.get(mask);
    if (!byTarget) byMask.set(mask, (byTarget = new Map()));
    byTarget.set(b.target, b.action!);
  }
  const lookup = (
    by: Map<string, Map<number, Map<string, string>>>,
    gesture: PointerGesture,
    modifiers: ModifierState,
    target: HitTarget,
  ) => {
    const byMask = by.get(gesture);
    if (!byMask) return undefined;
    const exact = byMask.get(stateMask(modifiers));
    const hit = exact?.get(target) ?? exact?.get('any');
    if (hit !== undefined) return hit;
    const any = byMask.get(AnyModifiers);
    return any?.get(target) ?? any?.get('any');
  };
  const resolve = (gesture: PointerGesture, modifiers: ModifierState, target: HitTarget) =>
    lookup(index, gesture, modifiers, target);
  return {
    bindings: [...table.values()],
    issues,
    resolve,
    resolveIn: (layer, gesture, modifiers, target) => {
      const by = scoped.get(layer);
      return by && lookup(by, gesture, modifiers, target);
    },
    changeKind: (gesture, modifiers, target, layer) => {
      const own = layer === undefined ? undefined : scoped.get(layer);
      const action = (own && lookup(own, gesture, modifiers, target)) ?? resolve(gesture, modifiers, target);
      return action === undefined || isMethodAction(action) ? undefined : changeKindOf(action, options.kinds);
    },
  };
}

/**
 * The gestures a binding may scope to a layer type: the discrete ones whose hit is a layer element's, run as a command
 * with it (_spec/behaviors.md "Bindings", Scoped). Hover, drag, wheel and pinch drive model methods over the view, the
 * buttons the history: scoped there they would never run, so the table refuses them.
 */
const ScopedGestures: ReadonlySet<string> = new Set(['click', 'double-click']);

function describe(b: GestureBinding): string {
  const mods = b.modifiers === '*' ? '(any)+' : b.modifiers?.length ? `${b.modifiers.join('+')}+` : '';
  return `${mods}${b.gesture} on ${b.target}${b.layer ? ` of ${b.layer}` : ''}`;
}
