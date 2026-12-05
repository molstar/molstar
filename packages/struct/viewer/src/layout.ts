/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept layout (viewer › Layout): the shell's layout and each stage pane's place (docked or
// floating, and its floating box) in the plugin's `layout` store, written by `settings.set` a moment after the person
// stops changing it (`viewerSpec.settings.debounceMs`), read back when the viewer is made. Never in a session or a
// snapshot; an embedded viewer keeps nothing (F-SHELL-10).

import type { ReadonlyState } from '@molstar/core/reactive';
import { type AreaCorner, type Rect, clampRect, cornerRect, findView, railGroup } from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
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

/** The corners a floating pane opens in, in order: the top ones (the bottom ones hold the status and the toolbar). */
const PaneCorners: readonly AreaCorner[] = ['top-right', 'top-left', 'bottom-left', 'bottom-right'];

/** The first corner not occupied (`PaneCorners`' order); the top right when every one is. */
export function freeCorner(occupied: readonly AreaCorner[]): AreaCorner {
  return PaneCorners.find((c) => !occupied.includes(c)) ?? 'top-right';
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
    const sub = shell.layout.subscribe(() => this.#changed());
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
   * The pane floated over the canvas: at its kept box, else in the stage's first free corner (`freeCorner`: the top
   * right unless something shows there) below the bands over the canvas, `stagePane.floating`'s size.
   */
  popOut(id: string): void {
    const box = this.#options.floating ?? DefaultStagePaneBox;
    const corner = freeCorner(this.#options.occupied?.() ?? []);
    const rect = this.#panes.get(id)?.rect ?? this.#cornerBox(box, corner);
    // one move (the shell's `move`): out of the panel or its last window into a window at its box
    if (this.#shell.move(id, { kind: 'float', rect })) this.#shell.show(id);
    this.#panes.set(id, { floating: true, rect });
    this.#changed();
  }

  /** A new pane's box: in the corner of the canvas below the bands over it (their divider never over the pane). */
  #cornerBox(
    box: { readonly width: number; readonly height: number; readonly inset: number },
    corner: AreaCorner,
  ): Rect {
    const area = this.#shell.area.value;
    const top = Math.max(0, this.#options.top?.() ?? 0);
    if (!top || !area.width) return cornerRect(area, box, corner, box.inset);
    const r = cornerRect({ width: area.width, height: Math.max(0, area.height - top) }, box, corner, box.inset);
    return clampRect({ ...r, y: r.y + top }, area);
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

  /** Reset layout: every pane's kept place forgotten (each opens at the spec's place again), the shell's default. */
  reset(): void {
    this.#panes.clear();
    this.#shell.resetLayout();
    this.#changed();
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

/**
 * A conditional tab whose `when` turns false while open gives way to the tab shown before it (EC-209; viewer ›
 * Layout): the rail's tabs are followed as they are shown, and the newest still present opens. Returns its stop.
 */
export function conditionalTabs(
  shell: ShellModel,
  tabs: readonly { readonly id: string; readonly when?: ReadonlyState<boolean> }[],
): () => void {
  const ids = new Set(tabs.map((t) => t.id));
  const shown: string[] = [];
  const follow = shell.layout.subscribe((l) => {
    const active = railGroup(l)?.active;
    if (!active || !ids.has(active) || shown.at(-1) === active) return;
    const at = shown.indexOf(active);
    if (at >= 0) shown.splice(at, 1);
    shown.push(active);
  });
  const stops = tabs
    .filter((t) => t.when)
    .map((t) =>
      t.when!.subscribe((on) => {
        const g = railGroup(shell.layout.value);
        if (on || g?.active !== t.id) return;
        const absent = shell.absent.value;
        const present = (id: string) => id !== t.id && !absent.has(id);
        // the newest shown before it, else the rail's first present tab (nothing recorded yet)
        const before = [...shown].reverse().find(present) ?? tabs.find((x) => present(x.id))?.id;
        if (!before) return;
        shell.show(before);
        // a folded rail stays folded: the tab it opens to is the one before
        if (g.fold) shell.collapse(g.id, true);
      }),
    );
  return () => {
    follow.unsubscribe();
    for (const s of stops) s.unsubscribe();
  };
}
