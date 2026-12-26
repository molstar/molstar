/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept layout (viewer › Layout): the port of the plugin's `layout` store the shell's keeper (`keepLayout`, ui shell §2
// Persistence) reads and writes. Where each pane and band was left is part of the shell's layout (its `places`).

import {
  findView,
  removeView,
  setGroupState,
  setHidden,
  type ShellLayout,
  validateLayout,
} from '@molstar/ui/shell/layout';
import type { LayoutPort } from '@molstar/ui/shell/keep';
import type { StructPlugin } from '@molstar/struct-plugin';
import { RetiredParts } from './retired.js';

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

/**
 * A kept layout with the parts that took in the retired ones in their place (viewer › Layout): shown where the retired
 * one was shown, moved nowhere. What is no layout is given back as it is: the shell refuses it.
 */
function withoutRetired(kept: unknown): unknown {
  let l: ShellLayout | undefined = validateLayout(kept);
  if (!l) return kept;
  const was = l;
  for (const [id, heir] of Object.entries(RetiredParts)) {
    const at = id.includes('.') ? findView(l, id) : undefined;
    if (at && at.group.active === id && at.group.views.includes(heir) && !l.hidden.includes(heir))
      l = setGroupState(l, at.group.id, heir, at.group.fold);
    if (at || l.hidden.includes(id)) l = setHidden(removeView(l, id), id, false);
  }
  return l === was ? kept : l;
}

/** The port of the `layout` store: the shell's layout, written as the person's `settings.set` (the rest kept). */
export function layoutStore(plugin: StructPlugin): LayoutPort {
  return {
    read: () => withoutRetired(shellOf(plugin.models.settings.group('layout').value as Kept)),
    async write(shell) {
      // the shell's own doing: nobody pressed it, so its end is not said
      const values: Kept = { shell, panes: undefined, bands: undefined };
      await plugin.commands.run('settings.set', { area: 'layout', values }, { origin: 'person', pressed: false });
    },
  };
}
