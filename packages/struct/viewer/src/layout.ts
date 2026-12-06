/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept layout (viewer › Layout): the shell's layout and each stage pane's place (docked or
// floating, and its floating box) in the plugin's `layout` store, written by `settings.set` a moment after the person
// stops changing it (`viewerSpec.settings.debounceMs`), read back when the viewer is made. Never in a session or a
// snapshot; an embedded viewer keeps nothing (F-SHELL-10).

import {
  type AreaCorner,
  type Rect,
  type ShellLayout,
  cornerRect,
  findView,
  freeCorner,
} from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import { UnmeasuredArea } from '@molstar/ui/shell/shell-types';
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

export const LayoutDebounceMs = 150;

export interface LayoutKeeperOptions {
  /** Keep nothing (embedded). */
  readonly ephemeral?: boolean;
  readonly floating?: { readonly width: number; readonly height: number; readonly inset: number };
  readonly timers?: { setTimeout(fn: () => void, ms: number): unknown; clearTimeout(id: unknown): void };
  /** The stage's corners something already shows in (the legends' top right, viewer › Stage). */
  readonly occupied?: () => readonly AreaCorner[];
  /** Px the bands over the canvas take at the main area's top (viewer › Stage, Bands): a pane opens below them. */
  readonly top?: () => number;
}

/** Reads the kept layout into the shell, writes the shell's and the panes' back; pops panes out and docks them. */
export class LayoutKeeper {
  readonly #plugin: StructPlugin;
  readonly #shell: ShellModel;
  readonly #options: LayoutKeeperOptions;
  readonly #panes = new Map<string, PanePlace>();
  readonly #stop: () => void;
  #timer: unknown;
  #restoring = false;

  constructor(plugin: StructPlugin, shell: ShellModel, options: LayoutKeeperOptions = {}) {
    this.#plugin = plugin;
    this.#shell = shell;
    this.#options = options;
    const kept = this.#kept();
    for (const [id, p] of Object.entries(kept.panes ?? {})) this.#panes.set(id, p);
    if (!options.ephemeral && kept.shell !== undefined) {
      this.#restoring = true;
      shell.restore(kept.shell);
      this.#restoring = false;
    }
    const sub = shell.layout.subscribe((l) => {
      this.#afterReset(l);
      this.#changed();
    });
    this.#stop = () => sub.unsubscribe();
  }

  #kept(): Kept {
    return this.#plugin.models.settings.group('layout').value as Kept;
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
  popOut(id: string): void {
    const rect = this.#panes.get(id)?.rect ?? this.#cornerBox();
    // one move (the shell's `move`): out of the panel or its last window into a window at its box
    if (this.#shell.move(id, { kind: 'float', rect })) this.#shell.show(id);
    this.#panes.set(id, { floating: true, rect });
    this.#changed();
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
  dock(id: string): void {
    // one move (the shell's `dock`): into the panel, shown there
    this.#shell.dock(id);
    this.#shell.show(id);
    this.#panes.set(id, { floating: false, ...(this.#panes.get(id)?.rect ? { rect: this.#panes.get(id)!.rect } : {}) });
    this.#changed();
  }

  /** Opens a pane where the person left it. */
  open(id: string, fallback: 'panel' | 'floating' = 'panel'): void {
    const floating = this.#panes.get(id)?.floating ?? fallback === 'floating';
    if (floating) this.popOut(id);
    else this.#shell.show(id);
  }

  /**
   * Every pane's kept place forgotten (each opens at the spec's place again): a reset of the layout (`view.reset-layout`)
   * that ran. Kept aside until the next layout change: the layout back at `before` (the reset undone) brings them back,
   * any other change drops them.
   */
  forget(before: ShellLayout): void {
    this.#forgotten = { panes: new Map(this.#panes), before, reset: this.#shell.layout.value };
    this.#panes.clear();
    this.#changed();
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

  /** Whether a pane is open now: docked and not hidden (on the rail, shown or under another panel), or in a window. */
  shows(id: string): boolean {
    const l = this.#shell.layout.value;
    return !!findView(l, id) && !l.hidden.includes(id);
  }

  #changed(): void {
    if (this.#restoring || this.#options.ephemeral) return;
    // a floating pane's box follows the person's moves
    for (const w of this.#shell.layout.value.windows) {
      for (const ref of w.group.views)
        if (this.#panes.get(ref)?.floating) this.#panes.set(ref, { floating: true, rect: w.rect });
    }
    const timers = this.#options.timers ?? globalTimers;
    if (this.#timer !== undefined) timers.clearTimeout(this.#timer);
    this.#timer = timers.setTimeout(() => {
      this.#timer = undefined;
      void this.flush();
    }, LayoutDebounceMs);
  }

  /** Whether a write waits for its debounce. */
  get pending(): boolean {
    return this.#timer !== undefined;
  }

  /** The pending write, written now; nothing when none waits (the viewer's `settle`). */
  async settle(): Promise<void> {
    if (this.#timer !== undefined) await this.flush();
  }

  /** Writes what is pending now (a test, or before disposal). */
  async flush(): Promise<void> {
    if (this.#options.ephemeral) return;
    const timers = this.#options.timers ?? globalTimers;
    if (this.#timer !== undefined) timers.clearTimeout(this.#timer);
    this.#timer = undefined;
    const values: Kept = { shell: this.#shell.save(), panes: Object.fromEntries(this.#panes) };
    await this.#plugin.commands.run('settings.set', { area: 'layout', values }, { origin: 'person' });
  }

  dispose(): void {
    this.#stop();
    const timers = this.#options.timers ?? globalTimers;
    if (this.#timer !== undefined) timers.clearTimeout(this.#timer);
    this.#timer = undefined;
  }
}

const globalTimers = {
  setTimeout: (fn: () => void, ms: number) => setTimeout(fn, ms),
  clearTimeout: (id: unknown) => clearTimeout(id as ReturnType<typeof setTimeout>),
};
