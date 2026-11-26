/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the events design's code mocks: a host's tooltip and panel, bindings replaced then listened to, an audit log,
// another view synced through states. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { filter } from '@molstar/core/reactive';
import { createStructPlugin, type StructPlugin, type Target } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';

declare const myTooltip: { show(text: string, at?: readonly [number, number]): void };
declare const myPanel: { open(target: Target): void };
declare const audit: { write(entry: { id: string; ok: boolean; ms: number }): void };
declare const otherView: { select(target: Target): void };

export async function exampleEvents(plugin: StructPlugin) {
  // A host's tooltip on hover, from any surface.
  const unlisten = plugin.on('hover', (e) => myTooltip.show(e.label, e.page), { surface: 'canvas' });

  // A host's own panel on click, keeping the default selection behavior.
  plugin.events.click
    .pipe(filter((e) => e.surface === 'canvas' && !!e.target))
    .subscribe((e) => e.target && myPanel.open(e.target));

  // Replacing what a click does: the bindings behavior's table patched in the spec, then listen.
  const plugin2 = await createStructPlugin({
    ...DefaultStructPluginSpec(),
    overrides: {
      'core.behavior.pointer-bindings': {
        params: {
          table: { 'canvas.click@interact': null, 'canvas.click@select': null, 'canvas.dblclick': 'focus.set' },
        },
      },
    },
  });
  plugin2.on('click', (e) => e.target && plugin2.commands.run('my-ext.inspect', { target: e.target }));

  // Logging every command and load, headless.
  plugin.events.command.subscribe((r) => audit.write({ id: r.id, ok: r.result.ok, ms: r.durationMs }));
  plugin.events.loaded.subscribe((l) =>
    console.log(
      'loaded',
      l.made.map((m) => m.kind),
    ),
  );

  // Syncing another view: states, not events.
  plugin.models.selection.byStructure.subscribe(() => otherView.select(plugin.models.selection.asTarget()));

  return unlisten;
}
