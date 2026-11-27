/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places resolved (viewer › Composition): overrides applied (`null` removes, an object patches), the rail tabs, the
// cards and the toolbar's items ordered by their id lists (`'...'` the rest, in the places' order), every other place
// in the places' order. An id nobody contributes fails creation naming it (EC-221), except one an override removes.

import { codedError } from '@molstar/struct-plugin';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {
  CanvasOverlayPart,
  CardPart,
  MenuRowContext,
  MenuRowPart,
  PlaceContribution,
  PlaceOrder,
  RailItemPart,
  RailTabPart,
  SectionPart,
  PagePart,
  SectionPlace,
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
  readonly overlays: readonly CanvasOverlayPart[];
  readonly rows: readonly MenuRowPart[];
  readonly sections: readonly SectionPart[];
}

const SectionPlaces: ReadonlySet<SectionPlace> = new Set<SectionPlace>([
  'home-import',
  'selection-section',
  'settings-section',
  'export-section',
  'export-output',
  'canvas-section',
  'inspector-section',
]);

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
    overlays: of('canvas-overlay'),
    rows: places.filter(
      (p): p is MenuRowPart => p.place === 'atom-menu' || p.place === 'summary-menu' || p.place === 'node-menu',
    ),
    sections: places.filter((p): p is SectionPart => SectionPlaces.has(p.place as SectionPlace)),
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

/** The entries whose `when` threw, said once each (per plugin). */
const Threw = new WeakMap<StructPlugin, Set<string>>();

/**
 * Whether a place entry shows for `on`: its `when`, and one that throws is left out, said once in the log as
 * `struct.place.when-threw` (a warning; plugin › Extensions › Places).
 */
export function placeHolds<C>(
  plugin: StructPlugin,
  entry: { readonly id: string; when?(on: C): boolean },
  on: C,
): boolean {
  if (!entry.when) return true;
  try {
    return entry.when(on);
  } catch (e) {
    let said = Threw.get(plugin);
    if (!said) Threw.set(plugin, (said = new Set()));
    if (!said.has(entry.id)) {
      said.add(entry.id);
      const message = e instanceof Error ? e.message : String(e);
      plugin.models.log.write({
        text: `The place entry "${entry.id}" is left out: its \`when\` failed: ${message}`,
        kind: 'warning',
        code: 'struct.place.when-threw',
        source: entry.id,
      });
    }
    return false;
  }
}

/**
 * A menu's extension rows for `on` (viewer › Places, Menu rows): each whose command is composed and whose `when`
 * holds, as menu items running the command as the person's; the first separated from the built-in rows.
 */
export function menuRows(
  viewer: { readonly plugin: StructPlugin; run(id: string, args?: object): Promise<unknown> },
  rows: readonly MenuRowPart[],
  place: MenuRowPart['place'],
  on: MenuRowContext,
): ContextMenuItem[] {
  const out: ContextMenuItem[] = [];
  for (const r of rows) {
    if (r.place !== place || !viewer.plugin.commands.get(r.command) || !placeHolds(viewer.plugin, r, on)) continue;
    out.push({
      id: r.id,
      label: r.label,
      ...(r.icon ? { icon: r.icon } : {}),
      ...(out.length === 0 ? { separated: true } : {}),
      run: () => void viewer.run(r.command, r.args?.(on) ?? {}),
    });
  }
  return out;
}
