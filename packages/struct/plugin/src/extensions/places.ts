/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places' contracts as a headless model (plugin › Extensions › Places): the one list of places, what each holds
// (built-ins first, then extensions in composition order), which `when` holds (one that throws is left out with a
// warning, once; a state followed by the caller, EC-40), a lazy owner's entry drawn as its label, a placeholder and
// Retry, and the rules a place keeps for
// every extension: one card and one tool at a time, a corner's overlays past its cap behind a button, a conditional
// tab whose `when` turns false giving way to the one before it (EC-209). Views are opaque here: the viewer draws them.

import { isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import type { ExtensionInfo, ExtensionLoadResult } from './types.js';

/** The one list of places (the code's names: the design's in kebab case). */
export const PlaceNames = [
  'scene-other-row',
  'inspector-section',
  'stage-pane',
  'card',
  'canvas-overlay',
  'tool-mode',
  'atom-menu',
  'canvas-menu',
  'sequence-menu',
  'export-output',
  'export-section',
  'home-import',
  'load-option',
  'rail-tab',
  'palette-prefix',
  'sequence-track',
  'label-line',
  'settings-section',
  'selection-section',
  'canvas-section',
  'scene-row-part',
  'summary-menu',
  'node-menu',
  'canvas-toolbar',
] as const;

export type PlaceName = (typeof PlaceNames)[number];

/** A place's rules beyond showing what `when` allows. */
export interface PlaceContract {
  /** One open at a time: opening another closes it (a card, a tool mode). */
  readonly exclusive?: boolean;
  /** Grouped by this field, each group capped (`maxPerGroup`), the rest behind a button (a corner's overlays). */
  readonly groupBy?: 'corner';
  /** Opened by id, and when its `when` turns false while open, the one opened before shows (a conditional tab). */
  readonly fallsBack?: boolean;
}

export const PlaceContracts: Readonly<Record<PlaceName, PlaceContract>> = {
  'scene-other-row': {},
  'inspector-section': {},
  'stage-pane': {},
  card: { exclusive: true },
  'canvas-overlay': { groupBy: 'corner' },
  'tool-mode': { exclusive: true },
  'atom-menu': {},
  'canvas-menu': {},
  'sequence-menu': {},
  'export-output': { exclusive: true },
  'export-section': {},
  'home-import': {},
  'load-option': {},
  'rail-tab': { exclusive: true, fallsBack: true },
  'palette-prefix': {},
  'sequence-track': {},
  'label-line': {},
  'settings-section': {},
  'selection-section': {},
  'canvas-section': {},
  'scene-row-part': {},
  'summary-menu': {},
  'node-menu': {},
  'canvas-toolbar': {},
};

/** A place entry as the model holds it: its view (or a stub's absence of one) is the viewer's. */
export interface PlaceEntry<C = unknown, V = unknown> {
  readonly place: PlaceName;
  /** `<owner>.<kind>.<name>`: an override reaches it. */
  readonly id: string;
  readonly label?: string;
  /**
   * Shown while it holds; always without one. A state is read now and given to `shown`'s `watch`, so a view asks again
   * when the outside state it depends on changes (EC-40).
   */
  when?(ctx: C): boolean | ReadonlyState<boolean>;
  /** A canvas overlay's corner. */
  readonly corner?: string;
  readonly view?: V;
}

/** What a place shows: a loaded entry, or a lazy owner's placeholder (its label, its state, Retry). */
export type PlaceItem<C = unknown, V = unknown> =
  | { readonly kind: 'entry'; readonly owner: string; readonly entry: PlaceEntry<C, V> }
  | {
      readonly kind: 'placeholder';
      readonly owner: string;
      readonly entry: PlaceEntry<C, V>;
      readonly state: ExtensionInfo['state'];
      readonly error?: string;
      retry(): Promise<ExtensionLoadResult>;
    };

export interface PlacesOptions {
  /** `plugin.extensions`: the owners' states, and the load a placeholder's Retry runs. */
  readonly extensions: {
    readonly list: ReadonlyState<readonly ExtensionInfo[]>;
    load(id: string): Promise<ExtensionLoadResult>;
  };
  report(issue: StructIssue): void;
  /** A group's cap (`viewerSpec.overlay.maxPerCorner`: 2). */
  readonly maxPerGroup?: number;
}

interface Owned {
  readonly owner: string;
  readonly entry: PlaceEntry<any, any>;
  /** Declared by a lazy owner's stub: drawn as a placeholder until the owner loads. */
  readonly stub: boolean;
}

/** The places of one viewer: built-ins and extensions' entries, and what each place shows now. */
export class PlacesModel {
  readonly #options: PlacesOptions;
  readonly #entries: Owned[] = [];
  readonly #threw = new Set<string>();
  /** The open entry of each exclusive place, and what was open before (a falling-back place's history). */
  readonly #open = new Map<PlaceName, string[]>();
  /** Raised by every add, removal, open and close: a view reads `shown` again. */
  readonly version = new State(0);

  constructor(options: PlacesOptions) {
    this.#options = options;
  }

  /**
   * An owner's entries (`viewer` for the built-ins, else an extension's id), after those added before; `stub` for a
   * lazy owner's declared ones. An id taken fails `struct.compose.duplicate-id`. Returns the removal.
   */
  add(owner: string, entries: readonly PlaceEntry<any, any>[], stub = false): () => void {
    // a loaded entry takes its own stub's place (the same id): its order kept, an open place on the id now on it
    const replaced = (e: PlaceEntry) =>
      stub ? -1 : this.#entries.findIndex((x) => x.stub && x.owner === owner && x.entry.id === e.id);
    const taken = new Set(this.#entries.map((e) => e.entry.id));
    for (const e of entries) {
      if (taken.has(e.id) && replaced(e) < 0) {
        const code = 'struct.compose.duplicate-id';
        throw codedError(code, codeMessage(code, { id: e.id }), undefined, undefined, { id: e.id });
      }
      taken.add(e.id);
    }
    const added = entries.map((entry) => ({ owner, entry, stub }));
    for (const a of added) {
      const at = replaced(a.entry);
      if (at >= 0) this.#entries.splice(at, 1, a);
      else this.#entries.push(a);
    }
    this.#bump();
    return () => {
      for (const a of added) {
        const i = this.#entries.indexOf(a);
        if (i >= 0) this.#entries.splice(i, 1);
        this.#threw.delete(a.entry.id);
      }
      this.#bump();
    };
  }

  /**
   * What `place` shows for `ctx`, in order: each entry whose `when` holds (one that throws left out, said once); a stub
   * entry whose owner is not loaded as a placeholder, and none once it is (its loaded entries replace it). `watch` is
   * given what the answer depends on, in this order: the entries' `version`, the owners' list, then each `when` that is
   * a state; a view that follows them asks again when one changes (EC-40).
   */
  shown<C, V>(place: PlaceName, ctx: C, watch?: (state: ReadonlyState<unknown>) => void): PlaceItem<C, V>[] {
    watch?.(this.version);
    watch?.(this.#options.extensions.list);
    const states = new Map(this.#options.extensions.list.value.map((e) => [e.id, e]));
    const out: PlaceItem<C, V>[] = [];
    for (const { owner, entry, stub } of this.#entries) {
      if (entry.place !== place || !this.#holds(entry, ctx, watch)) continue;
      const info = states.get(owner);
      if (!stub) {
        out.push({ kind: 'entry', owner, entry });
        continue;
      }
      if (!info || info.state === 'loaded') continue;
      out.push({
        kind: 'placeholder',
        owner,
        entry,
        state: info.state,
        ...(info.error ? { error: info.error.message } : {}),
        retry: () => this.#options.extensions.load(owner).finally(() => this.#bump()),
      });
    }
    return out;
  }

  /** A grouped place (a corner's overlays): each group's first `maxPerGroup` shown, the rest behind its button. */
  grouped<C, V>(place: PlaceName, ctx: C): Map<string, { shown: PlaceItem<C, V>[]; more: PlaceItem<C, V>[] }> {
    const max = this.#options.maxPerGroup ?? 2;
    const key = PlaceContracts[place].groupBy;
    const out = new Map<string, { shown: PlaceItem<C, V>[]; more: PlaceItem<C, V>[] }>();
    for (const item of this.shown<C, V>(place, ctx)) {
      const g = key ? String(item.entry[key] ?? '') : '';
      let group = out.get(g);
      if (!group) out.set(g, (group = { shown: [], more: [] }));
      (group.shown.length < max ? group.shown : group.more).push(item);
    }
    return out;
  }

  /** Opens an entry of an exclusive place: the one open before it closes (kept as what a falling-back place returns to). */
  open(place: PlaceName, id: string): void {
    if (!this.#entries.some((e) => e.entry.place === place && e.entry.id === id)) return;
    const stack = this.#open.get(place) ?? [];
    this.#open.set(place, [...stack.filter((x) => x !== id), id]);
    this.#bump();
  }

  /** Closes what is open in `place` (Escape, Back): the one before it shows again where the place falls back. */
  close(place: PlaceName): void {
    const stack = this.#open.get(place);
    if (!stack?.length) return;
    this.#open.set(place, PlaceContracts[place].fallsBack ? stack.slice(0, -1) : []);
    this.#bump();
  }

  /**
   * The open entry of an exclusive place for `ctx`: the last opened whose `when` holds and that is still there, so a
   * conditional tab whose `when` turned false gives way to the one opened before (EC-209); none for another place.
   */
  active<C>(place: PlaceName, ctx: C): string | undefined {
    const stack = this.#open.get(place) ?? [];
    const tries = PlaceContracts[place].fallsBack ? [...stack].reverse() : stack.slice(-1);
    for (const id of tries) {
      const e = this.#entries.find((x) => x.entry.place === place && x.entry.id === id);
      if (e && this.#holds(e.entry, ctx)) return id;
    }
    return undefined;
  }

  #holds<C>(entry: PlaceEntry<C>, ctx: C, watch?: (state: ReadonlyState<unknown>) => void): boolean {
    if (!entry.when) return true;
    try {
      const holds = entry.when(ctx);
      if (!isState(holds)) return holds;
      watch?.(holds);
      return (holds as ReadonlyState<boolean>).value;
    } catch (e) {
      if (!this.#threw.has(entry.id)) {
        this.#threw.add(entry.id);
        const code = 'struct.place.when-threw';
        this.#options.report({
          code,
          severity: 'warning',
          message: codeMessage(code, { id: entry.id, message: e instanceof Error ? e.message : String(e) }),
          source: entry.id,
        });
      }
      return false;
    }
  }

  #bump() {
    this.version.set(this.version.value + 1);
  }
}
