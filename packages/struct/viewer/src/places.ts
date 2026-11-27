/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places resolved (viewer › Composition): overrides applied (`null` removes, an object patches), the rail tabs, the
// cards and the toolbar's items ordered by their id lists (`'...'` the rest, in the places' order), every other place
// in the places' order. An id nobody contributes fails creation naming it (EC-221), except one an override removes.

import { codedError } from '@molstar/struct-plugin';
import type {
  CardPart,
  PlaceContribution,
  PlaceOrder,
  RailItemPart,
  RailTabPart,
  SectionPart,
  PagePart,
  StagePanePart,
  StageTopPart,
  StructViewerSpec,
  ToolbarPart,
} from './spec.js';

export interface ResolvedPlaces {
  readonly tabs: readonly RailTabPart[];
  readonly cards: readonly CardPart[];
  readonly panes: readonly StagePanePart[];
  readonly pages: readonly PagePart[];
  readonly tops: readonly StageTopPart[];
  readonly toolbar: readonly ToolbarPart[];
  readonly items: readonly RailItemPart[];
  readonly sections: readonly SectionPart[];
}

function fail(code: string, message: string, id: string): never {
  throw codedError(code, message, undefined, undefined, { id });
}

/** `entries` in the order `order` names them, `'...'` standing for the rest; ids `removed` skipped. */
function ordered<T extends { readonly id: string }>(
  entries: readonly T[],
  order: PlaceOrder | undefined,
  removed: ReadonlySet<string>,
  list: string,
): T[] {
  const list_ = order ?? ['...'];
  if (list_.filter((x) => x === '...').length > 1)
    fail('struct.viewer.order-rest-twice', `"${list}" lists '...' more than once.`, '...');
  const byId = new Map(entries.map((e) => [e.id, e]));
  const named = new Set<string>();
  for (const id of list_) {
    if (id === '...' || removed.has(id)) continue;
    if (!byId.has(id)) fail('struct.viewer.unknown-part', `"${list}" names '${id}', which no place contributes.`, id);
    named.add(id);
  }
  const out: T[] = [];
  for (const id of list_) {
    if (id === '...') out.push(...entries.filter((e) => !named.has(e.id)));
    else if (!removed.has(id)) out.push(byId.get(id)!);
  }
  return out;
}

/** The spec's places, overridden and ordered; throws `struct.viewer.*` on an id nobody contributes. */
export function resolvePlaces(spec: StructViewerSpec): ResolvedPlaces {
  const overrides = spec.overrides ?? {};
  const ids = new Set<string>();
  for (const p of spec.places) {
    if (ids.has(p.id)) fail('struct.viewer.duplicate-part', `Two parts are '${p.id}'.`, p.id);
    ids.add(p.id);
  }
  const removed = new Set<string>();
  for (const [id, o] of Object.entries(overrides)) {
    if (!ids.has(id)) fail('struct.viewer.unknown-override', `The override '${id}' names no part.`, id);
    if (o === null) removed.add(id);
  }
  const places: PlaceContribution[] = spec.places
    .filter((p) => !removed.has(p.id))
    .map((p) => (overrides[p.id] ? ({ ...p, ...overrides[p.id], id: p.id, place: p.place } as PlaceContribution) : p));
  const of = <P extends PlaceContribution['place']>(place: P) =>
    places.filter((p): p is Extract<PlaceContribution, { place: P }> => p.place === place);
  return {
    tabs: ordered(of('rail-tab'), spec.tabs, removed, 'tabs'),
    cards: ordered(of('card'), spec.cards, removed, 'cards'),
    toolbar: ordered(of('canvas-toolbar'), spec.toolbar, removed, 'toolbar'),
    panes: of('stage-pane'),
    pages: of('page'),
    tops: of('stage-top'),
    items: of('rail-item'),
    sections: places.filter(
      (p): p is SectionPart =>
        p.place !== 'rail-tab' &&
        p.place !== 'card' &&
        p.place !== 'canvas-toolbar' &&
        p.place !== 'stage-pane' &&
        p.place !== 'page' &&
        p.place !== 'stage-top' &&
        p.place !== 'rail-item',
    ),
  };
}

/**
 * The views a caller's name may mean: the part's id, else every part whose last segment it is (`scene` for
 * `core.tab.scene`); one is the view, none or several an error the caller says.
 */
export function partIdsOf(name: string, ids: Iterable<string>): string[] {
  const found: string[] = [];
  for (const id of ids) {
    if (id === name) return [id];
    if (id.slice(id.lastIndexOf('.') + 1) === name) found.push(id);
  }
  return found;
}
