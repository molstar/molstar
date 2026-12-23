/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands over the canvas (viewer › Stage, Bands): each `stage-top` part is the shell's band at the top (ui shell
// §2.1, Bands: its fit to its content, its cap, the person's kept size, the fit again), shown while its `shown(viewer)`
// holds and out of the layout otherwise. What stays the viewer's: when it shows, its content's height told to the shell
// (`contentHeight`, known before the band draws), and its kept size in the plugin's `layout` store (`bands.<id>`,
// written a moment after a resize) so it comes back at it (a band hidden and shown, a reload). Why the store, not the
// kept layout: a band leaves the layout while hidden (`remember: false`: its view unmounted, its brush with it).

import { bandOf } from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StageTopPart } from './spec.js';
import type { StructViewer } from './viewer.js';

/** How long after a resize the size is written (ms): a drag writes once. */
export const BandHeightWriteMs = 400;

type Timers = { setTimeout(fn: () => void, ms: number): unknown; clearTimeout(id: unknown): void };

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<unknown>;
}

const keptOf = (plugin: StructPlugin) =>
  (plugin.models.settings.group('layout').value.bands ?? {}) as Readonly<Record<string, number>>;

/** Binds a `stage-top` part to its band; returns its disposer. */
export function bindBand(
  plugin: StructPlugin,
  shell: ShellModel,
  part: StageTopPart,
  viewer: StructViewer,
  timers: Timers = globalThis,
): () => void {
  const { id } = part;
  const show = (on: boolean) => {
    if (!on) return void shell.close(id);
    const size = keptOf(plugin)[id];
    shell.show(id, { target: { kind: 'band', edge: 'top', ...(size !== undefined ? { size } : {}) } });
  };
  const subs = [part.shown(viewer).subscribe(show)];
  // its content's height, the one the shell fits it to (ui shell §2.1, Bands: the view's input): told as it changes, as
  // the band comes back (its view forgets it as it goes) and over any other measure told meanwhile (the band's own
  // observer): the part's, when it gives one, wins
  const wanted = part.contentHeight?.(viewer);
  if (wanted) {
    const tell = () => {
      const box = shell.bands.boxOf(id);
      if (wanted.value !== undefined && box && box.content !== wanted.value) shell.bands.setContent(id, wanted.value);
    };
    subs.push(wanted.subscribe(tell), shell.bands.geometry.subscribe(tell));
  }
  // the size the person keeps (a drag; none once fitted again), written to the store a moment after it changes
  let timer: unknown;
  let size: number | undefined;
  const write = () => {
    timer = undefined;
    const { [id]: was, ...rest } = keptOf(plugin);
    if (size === was) return;
    const bands = size === undefined ? rest : { ...rest, [id]: size };
    void (plugin.commands as unknown as UntypedRun).run(
      'settings.set',
      { area: 'layout', values: { bands } },
      {
        origin: 'person',
      },
    );
  };
  subs.push(
    shell.layout.subscribe(() => {
      // out of the layout (hidden): nothing changed of its size
      // what a hold makes of it for a while is not the person's size (ui shell §2, Holds)
      const band = bandOf(shell.unheld, id);
      if (!band || (timer === undefined && band.size === keptOf(plugin)[id])) return;
      size = band.size;
      if (timer !== undefined) timers.clearTimeout(timer);
      timer = timers.setTimeout(write, BandHeightWriteMs);
    }),
  );
  return () => {
    for (const s of subs) s.unsubscribe();
    if (timer !== undefined) {
      timers.clearTimeout(timer);
      write();
    }
  };
}
