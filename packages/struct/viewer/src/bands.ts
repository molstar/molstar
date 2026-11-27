/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands over the canvas (viewer › Stage, Bands): each `stage-top` part shown while its `shown(viewer)` holds, in the
// shell's split above the main view, and closed otherwise; its last height kept in the plugin's `layout` store
// (`bands.<id>`, a person's resize, written a moment after it ends) and shown again at it (a band hidden and shown,
// a reload). Why the store, not the kept layout: a band leaves the layout while hidden (`remember: false`).

import type { ReadonlyState } from '@molstar/core/reactive';
import { DefaultTopSize, findView } from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { StructPlugin } from '@molstar/struct-plugin';

/** The most of the stage's height a band fitting its content takes (`StageTopPart.maxShare`): past it, it scrolls. */
export const BandMaxShare = 0.4;

/** How long after a resize the height is written (ms): a drag writes once. */
export const BandHeightWriteMs = 400;

type Timers = { setTimeout(fn: () => void, ms: number): unknown; clearTimeout(id: unknown): void };

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<unknown>;
}

const keptOf = (v: Readonly<Record<string, unknown>>) => (v.bands ?? {}) as Readonly<Record<string, number>>;

/** A band's kept height (px), else its part's, else the shell's. */
export function bandHeight(plugin: StructPlugin, id: string, fallback?: number): number {
  return keptOf(plugin.models.settings.group('layout').value)[id] ?? fallback ?? DefaultTopSize;
}

/**
 * Shows and closes a band by `shown`, at its kept height, else at what its content wants (`wanted`, at most `maxShare`
 * of the stage, followed while shown), else its part's; keeps its height after a resize. Returns its disposer.
 */
export function bindBand(
  plugin: StructPlugin,
  shell: ShellModel,
  band: {
    readonly id: string;
    readonly heightPx?: number;
    readonly shown: ReadonlyState<boolean>;
    readonly wanted?: ReadonlyState<number | undefined>;
    readonly maxShare?: number;
  },
  timers: Timers = globalThis,
): () => void {
  const { id } = band;
  const dragged = () => keptOf(plugin.models.settings.group('layout').value)[id] !== undefined;
  /** What the content wants, capped by the stage's share (the stage's height unknown: uncapped). */
  const fit = (): number | undefined => {
    const w = band.wanted?.value;
    if (w === undefined) return undefined;
    const stage = shell.area.value.height;
    return Math.ceil(stage > 0 ? Math.min(w, stage * (band.maxShare ?? BandMaxShare)) : w);
  };
  const show = (on: boolean) =>
    on
      ? shell.show(id, {
          target: {
            kind: 'edge',
            of: 'content',
            side: 'top',
            size: dragged() ? bandHeight(plugin, id) : (fit() ?? bandHeight(plugin, id, band.heightPx)),
          },
        })
      : shell.close(id);
  const shownSub = band.shown.subscribe(show);
  let timer: unknown;
  const write = (px: number) => {
    timer = undefined;
    const layout = plugin.models.settings.group('layout');
    if (keptOf(layout.value)[id] === px) return;
    void (plugin.commands as unknown as UntypedRun).run(
      'settings.set',
      { area: 'layout', values: { bands: { ...keptOf(layout.value), [id]: px } } },
      { origin: 'person' },
    );
  };
  /**
   * The size last seen, or last asked for by the band itself: a layout reaching it is no person's resize. Compared by
   * size, never by a flag: a resize asked in a reactive flush is delivered after it (`State.set` enqueues there).
   */
  let last: number | undefined;
  const layoutSub = shell.layout.subscribe((layout) => {
    const size = findView(layout, id)?.group.size;
    if (size === undefined || size === last) return;
    const first = last === undefined;
    last = size;
    // the size it was shown at (the kept one, or the shell's clamp of it to the main area) is no resize
    if (first) return;
    if (timer !== undefined) timers.clearTimeout(timer);
    timer = timers.setTimeout(() => write(size), BandHeightWriteMs);
  });
  // the content's height followed while shown, and the stage's share as the stage changes, until the person drags one
  const follow = () => {
    const group = findView(shell.layout.value, id)?.group;
    const px = fit();
    if (!group || px === undefined || group.size === px || dragged() || timer !== undefined) return;
    shell.resize(group.id, px);
    // what the shell made of it (its clamp): the size the layout will deliver
    last = findView(shell.layout.value, id)?.group.size ?? px;
  };
  const wantedSub = band.wanted?.subscribe(follow);
  const areaSub = band.wanted ? shell.area.subscribe(follow) : undefined;
  const closedSub = band.shown.subscribe((on) => {
    if (!on) last = undefined;
  });
  return () => {
    shownSub.unsubscribe();
    layoutSub.unsubscribe();
    wantedSub?.unsubscribe();
    areaSub?.unsubscribe();
    closedSub.unsubscribe();
    if (timer !== undefined) {
      timers.clearTimeout(timer);
      if (last !== undefined) write(last);
    }
  };
}
