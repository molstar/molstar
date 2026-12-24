/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept layout (viewer › Layout): the port of the plugin's `layout` store the shell's keeper (`keepLayout`, ui shell §2
// Persistence) reads and writes. Where each pane and band was left is part of the shell's layout (its `places`).

import type { LayoutPort } from '@molstar/ui/shell/keep';
import type { StructPlugin } from '@molstar/struct-plugin';

/** What the viewer keeps in the `layout` store (beside `legends` and the rest). */
interface Kept {
  readonly shell?: unknown;
  // As stored before the shell kept places
  /** Each stage pane's place: `floating`, `rect`. */
  readonly panes?: Readonly<Record<string, object>>;
  /** Each band's kept size (px). */
  readonly bands?: Readonly<Record<string, number>>;
}

/** The stored shell layout, the places stored beside it once (`panes`, `bands`) in its own. */
function shellOf({ shell, panes, bands }: Kept): unknown {
  if (!shell || typeof shell !== 'object' || (!panes && !bands)) return shell;
  const places: Record<string, unknown> = { ...(shell as { places?: object }).places, ...panes };
  for (const [id, size] of Object.entries(bands ?? {})) places[id] = { size };
  return { ...shell, places };
}

/** The port of the `layout` store: the shell's layout, written as the person's `settings.set` (the rest kept). */
export function layoutStore(plugin: StructPlugin): LayoutPort {
  return {
    read: () => shellOf(plugin.models.settings.group('layout').value as Kept),
    async write(shell) {
      const values: Kept = { shell, panes: undefined, bands: undefined };
      await plugin.commands.run('settings.set', { area: 'layout', values }, { origin: 'person' });
    },
  };
}
