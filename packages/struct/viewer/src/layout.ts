/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept layout (viewer › Layout): the shell's keeper (`keepLayout`, ui shell §2 Persistence) over a port on the
// plugin's `layout` store: the shell's layout and each stage pane's place (docked or floating, and its floating box),
// written by `settings.set` the keeper's debounce after the last layout write (on the viewer's timers), read back when
// the viewer is made. Never in a session or a snapshot; an embedded viewer keeps nothing (F-SHELL-10).

import {
  type AreaCorner,
  type Rect,
  type ShellLayout,
  cornerRect,
  findView,
  freeCorner,
} from '@molstar/ui/shell/layout';
import { type LayoutKeeper, type LayoutPort, keepLayout, type KeepTimers } from '@molstar/ui/shell/keep';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import { type ActOptions, UnmeasuredArea } from '@molstar/ui/shell/shell-types';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStagePaneBox } from './spec.js';

/** A stage pane's kept place. */
export interface PanePlace {
  readonly floating: boolean;
  readonly rect?: Rect;
}

/** What the viewer keeps in the `layout` store (beside `theme` and `playback`). */
interface Kept {
  readonly shell?: unknown;
  readonly panes?: Readonly<Record<string, PanePlace>>;
}

export interface PanePlacesOptions {
  /** Keep nothing (embedded). */
  readonly ephemeral?: boolean;
  readonly floating?: { readonly width: number; readonly height: number; readonly inset: number };
  /** The timers the keeper's debounce runs on (a test's fake ones; default the global ones). */
  readonly timers?: KeepTimers;
  /** The stage's corners something already shows in (the legends' top right, viewer › Stage). */
  readonly occupied?: () => readonly AreaCorner[];
  /** Px the bands over the canvas take at the main area's top (viewer › Stage, Bands): a pane opens below them. */
  readonly top?: () => number;
}

/**
 * The port of the `layout` store (ui shell §2, Persistence: the keeper): the shell's layout read from its `shell`,
 * written with the panes' places beside it as the person's `settings.set` (theme, playback and the rest kept).
 */
export function layoutStore(plugin: StructPlugin, panes: () => Readonly<Record<string, PanePlace>>): LayoutPort {
  return {
    read: () => (plugin.models.settings.group('layout').value as Kept).shell,
    async write(shell) {
      const values: Kept = { shell, panes: panes() };
      await plugin.commands.run('settings.set', { area: 'layout', values }, { origin: 'person' });
    },
  };
}

/**
 * The stage panes' places and the kept layout: the shell's keeper over the `layout` store (restored when made, before
 * the views register), each pane's place written beside it; pops panes out and docks them.
 */
export class PanePlaces {
  readonly #shell: ShellModel;
  readonly #options: PanePlacesOptions;
  readonly #panes = new Map<string, PanePlace>();
  readonly #keeper: LayoutKeeper | undefined;
  readonly #stop: () => void;

  constructor(plugin: StructPlugin, shell: ShellModel, options: PanePlacesOptions = {}) {
    this.#shell = shell;
    this.#options = options;
    const kept = plugin.models.settings.group('layout').value as Kept;
    for (const [id, p] of Object.entries(kept.panes ?? {})) this.#panes.set(id, p);
    this.#keeper = options.ephemeral
      ? undefined
      : keepLayout(
          shell,
          layoutStore(plugin, () => this.#places()),
          options.timers ? { timers: options.timers } : {},
        );
    // what a hold changes for a while is no place of a pane (ui shell §2, Holds)
    this.#stop = shell.onChange(({ by }) => {
      if (by.startsWith('hold:')) return;
      this.#afterReset(shell.unheld);
      this.#follow(shell.unheld);
    });
  }

  /** A floating pane's box follows the person's moves of its window (kept when it docks). */
  #follow(l: ShellLayout): void {
    for (const w of l.windows) {
      for (const ref of w.group.views)
        if (this.#panes.get(ref)?.floating) this.#panes.set(ref, { floating: true, rect: w.rect });
    }
  }

  /** The panes' places as written. */
  #places(): Readonly<Record<string, PanePlace>> {
    this.#follow(this.#shell.unheld);
    return Object.fromEntries(this.#panes);
  }

  /** A pane's kept place, if any. */
  pane(id: string): PanePlace | undefined {
    return this.#panes.get(id);
  }

  /**
   * The pane floated over the canvas: at its kept box, else in the stage's first free corner (the shell's
   * `freeCorner`, ui shell §2 Window geometry: the top right unless something shows there) below the bands over the
   * canvas, `stagePane.floating`'s size.
   */
  popOut(id: string, act?: ActOptions): void {
    const rect = this.#panes.get(id)?.rect ?? this.#cornerBox();
    // one move (the shell's `move`): out of the panel or its last window into a window at its box
    if (this.#shell.move(id, { kind: 'float', rect }, act)) this.#shell.show(id, act);
    this.#panes.set(id, { floating: true, rect });
  }

  /** A new pane's box: in a free corner of the canvas below the bands over it (their divider never over the pane). */
  #cornerBox(): Rect {
    const box = this.#options.floating ?? DefaultStagePaneBox;
    const measured = this.#shell.area.value;
    // the area `freeCorner` places in: before the stage is measured, its fallback (1200 x 800)
    const area = measured.width > 0 ? measured : UnmeasuredArea;
    const top = Math.max(0, this.#options.top?.() ?? 0);
    const taken = this.#options.occupied?.() ?? [];
    // narrower than the box and its insets, a row's left and right places coincide: a row is taken when both are
    const narrow = area.width < box.width + 2 * box.inset;
    const marked = narrow
      ? taken.filter((c) =>
          taken.includes(c.replace(/left|right/, (s) => (s === 'left' ? 'right' : 'left')) as AreaCorner),
        )
      : taken;
    // a corner something shows in is taken: a point just inside it, where a pane there would lie
    const at = (c: AreaCorner): Rect => ({
      x: c.endsWith('left') ? box.inset : Math.max(0, area.width - box.inset - 1),
      y: c.startsWith('top') ? top + box.inset : Math.max(0, area.height - box.inset - 1),
      width: 1,
      height: 1,
    });
    const options = { inset: box.inset, top };
    // every corner taken: the top right, as when none is
    return (
      freeCorner(area, box, marked.map(at), options) ??
      freeCorner(area, box, [], options) ??
      cornerRect(area, box, 'top-right', box.inset)
    );
  }

  /** The pane back in the panel (docked, on the rail), its floating box kept for the next Pop out. */
  dock(id: string, act?: ActOptions): void {
    // one move (the shell's `dock`): into the panel, shown there
    // one act: the shell's readers are told of it once
    this.#shell.act(act ?? {}, () => {
      this.#shell.dock(id, undefined, act);
      this.#shell.show(id, act);
    });
    this.#panes.set(id, { floating: false, ...(this.#panes.get(id)?.rect ? { rect: this.#panes.get(id)!.rect } : {}) });
  }

  /** Opens a pane where the person left it. */
  open(id: string, fallback: 'panel' | 'floating' = 'panel', act?: ActOptions): void {
    const floating = this.#panes.get(id)?.floating ?? fallback === 'floating';
    if (floating) this.popOut(id, act);
    else this.#shell.show(id, act);
  }

  /**
   * Every pane's kept place forgotten (each opens at the spec's place again): a reset of the layout (`view.reset-layout`)
   * that ran. Kept aside until the next layout change: the layout back at `before` (the reset undone) brings them back,
   * any other change drops them. The reset's layout write has the keeper's write waiting: the places go with it.
   */
  forget(before: ShellLayout): void {
    this.#forgotten = { panes: new Map(this.#panes), before, reset: this.#shell.unheld };
    this.#panes.clear();
  }

  /** The places a reset forgot, while it may still be undone. */
  #forgotten: { panes: Map<string, PanePlace>; before: ShellLayout; reset: ShellLayout } | undefined;

  /** A layout change after a reset: its undo brings the forgotten places back; another change drops them. */
  #afterReset(l: ShellLayout): void {
    const f = this.#forgotten;
    if (!f || l === f.reset) return;
    this.#forgotten = undefined;
    if (l === f.before || JSON.stringify(l) === JSON.stringify(f.before))
      for (const [id, p] of f.panes) this.#panes.set(id, p);
  }

  /**
   * Whether a pane is open now: docked and not hidden (on the rail, shown or under another panel), or in a window. One
   * a hold hides for a while is open: it comes back.
   */
  shows(id: string): boolean {
    const l = this.#shell.unheld;
    return !!findView(l, id) && !l.hidden.includes(id);
  }

  /** Whether a write waits for the keeper's debounce. */
  get pending(): boolean {
    return this.#keeper?.pending ?? false;
  }

  /** Writes what waits now and waits for the writes in flight (the viewer's `settle`, before its disposal). */
  flush(): Promise<void> {
    return this.#keeper?.flush() ?? Promise.resolve();
  }

  dispose(): void {
    this.#stop();
    this.#keeper?.dispose();
  }
}
