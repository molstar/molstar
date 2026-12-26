/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places' rows in a menu, apart from the places' resolver: that reads the spec and so every built-in view, which a
// band or a panel alone does not load (viewer › Hosts › Panels alone).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { pressed, warnThrew } from './guards.js';
import type { ActionContext } from './pieces.js';
import type { ResolvedPlaces } from './places.js';
import type { MenuRowContext, MenuRowPart } from './spec.js';

/**
 * What a per-context place shows for `on`, its `when` asked in the places model (said once when it throws, a state
 * given to `watch`: EC-40); the loaded entries only (a stub's placeholder is the Scene other rows' alone).
 */
export function placeEntries<P>(
  places: ResolvedPlaces,
  place: 'scene-row-part' | MenuRowPart['place'],
  on: unknown,
  watch?: (state: ReadonlyState<unknown>) => void,
): P[] {
  return places.model.shown(place, on, watch).flatMap((i) => (i.kind === 'entry' ? [i.entry as unknown as P] : []));
}

/**
 * A menu's extension rows for `on` (viewer › Places, Menu rows): each whose command is composed and whose `when`
 * holds, as menu items running the command as the person's; the first separated from the built-in rows; a scene row's
 * with its place in the inspector's bar (`common`). Arguments that throw run nothing, said once
 * (`struct.place.args-threw`).
 */
export function menuRows(
  viewer: {
    readonly plugin: StructPlugin;
    readonly places: ResolvedPlaces;
    run(id: string, args?: object): Promise<StructResult>;
  },
  place: MenuRowPart['place'],
  on: MenuRowContext,
): (MenuItem & { readonly common?: number })[] {
  const out: (MenuItem & { readonly common?: number })[] = [];
  on = { ...on, plugin: viewer.plugin };
  for (const r of placeEntries<MenuRowPart>(viewer.places, place, on)) {
    if (r.command !== undefined && !viewer.plugin.commands.get(r.command)) continue;
    out.push({
      id: r.id,
      label: r.label,
      ...(r.icon ? { icon: r.icon } : {}),
      ...(r.common === undefined ? {} : { common: r.common }),
      ...(out.length === 0 ? { separated: true } : {}),
      run: () => {
        const about = { ...on, plugin: viewer.plugin, run: (id, args) => viewer.run(id, args) } satisfies ActionContext;
        if (r.command === undefined || r.run) return pressed(viewer.plugin, r.id, () => r.run?.(about));
        let args: object;
        try {
          args = r.args?.(on) ?? {};
        } catch (e) {
          return warnThrew(viewer.plugin, r.id, 'args', e);
        }
        void viewer.run(r.command, args);
      },
    });
  }
  return out;
}
