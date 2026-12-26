/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places resolved (viewer › Composition): overrides applied (`null` removes, an object patches), the rail tabs, the
// cards and the toolbar's items ordered by their id lists (`'...'` the rest, in the places' order), every other place
// in the places' order. An id nobody contributes fails creation naming it (EC-221), except one an override removes.
// The entries are held in the plugin's places model (plugin › Extensions › Places): one id each, a place's `when` asked
// there, a lazy viewer part's rows its stubs until its plugin part loads (viewer › Places).

import { derive, listen, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ordered as orderedBy, RestMarker } from '@molstar/ui/contribution-order';
import type { ExtensionLoadResult } from '@molstar/struct-plugin/extension';
import { type PlaceEntry, PlacesModel } from '@molstar/struct-plugin/extensions/places';
import { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import type {
  CanvasOverlayPart,
  CardPart,
  EditorPart,
  LazyStructViewerExtension,
  MenuRowContext,
  PlaceContribution,
  PlaceOrder,
  RailItemPart,
  RailTabPart,
  SectionPart,
  PagePart,
  SceneOtherRowPart,
  SectionPlace,
  StagePanePart,
  StageTopPart,
  StructViewerExtension,
  StructViewerSpec,
  ToolbarPart,
} from './spec.js';
import { PiecePlaces, Pieces, type StructPieceId } from './pieces.js';
import { asked, pressed, warnThrew, type When, whenOf } from './guards.js';
import { checkFields, checkIdle, checkOwners, checkPart, checkPiece, fail, overridden } from './part-check.js';
import { isPieceOf, type PanelFacts } from './panels/panel.js';
import { checkPane, placed } from './placed.js';
import { RetiredParts, RetiredPieces } from './retired.js';
import { meant } from './shape.js';

export { chunkView } from './chunk-view.js';
export { partIdsOf } from './retired.js';
export { mountPlace, placeState, sectionWhen } from './part-view.js';

export interface ResolvedPlaces {
  readonly tabs: readonly RailTabPart[];
  readonly cards: readonly CardPart[];
  readonly panes: readonly StagePanePart[];
  readonly pages: readonly PagePart[];
  readonly tops: readonly StageTopPart[];
  readonly toolbar: readonly ToolbarPart[];
  readonly items: readonly RailItemPart[];
  readonly overlays: readonly CanvasOverlayPart[];
  readonly editors: readonly EditorPart[];
  readonly sections: readonly SectionPart[];
  /**
   * Every entry with its owner (`viewer` for the spec's own, else an extension's id), overridden, in order; `stub` for a
   * lazy part's rows, their places held until it loads.
   */
  readonly owned: readonly Owned[];
  /** What is smaller than a part, as the overrides leave it (viewer › Composition, Pieces). */
  readonly pieces: Pieces;
  /** The entries as the plugin's places model holds them: what a place shows for a context (`shown`). */
  readonly model: PlacesModel;
}

/** An entry and who brings it. */
export type Owned = readonly [owner: string, part: PlaceContribution, stub?: boolean];

const SectionPlaces: ReadonlySet<SectionPlace> = new Set<SectionPlace>([
  'home-import',
  'selection-section',
  'settings-section',
  'export-section',
  'export-output',
  'canvas-section',
  'inspector-section',
]);

/**
 * `entries` in the order `order` names them, `'...'` standing for the rest: the shell's `ordered` (ui shell §2,
 * Contributions), its refusals as `struct.viewer.*` codes; ids `removed` skipped, an id named twice taken once. A list
 * without `'...'` keeps only the parts it names (viewer › Composition), where the shell's puts the others last.
 */
function ordered<T extends { readonly id: string }>(
  entries: readonly T[],
  order: PlaceOrder | undefined,
  removed: ReadonlySet<string>,
  list: string,
): readonly T[] {
  const ids = order ?? [RestMarker];
  const kept = ids.filter((id, i) => id === RestMarker || (!removed.has(id) && ids.indexOf(id) === i));
  const r = orderedBy(entries, kept);
  if (r.refused !== undefined) {
    if (kept.filter((x) => x === RestMarker).length > 1)
      fail('struct.viewer.order-rest-twice', `"${list}" lists '...' more than once.`, RestMarker);
    const id = kept.find((x) => x !== RestMarker && !entries.some((e) => e.id === x)) ?? '';
    fail(
      'struct.viewer.unknown-part',
      `"${list}" names '${id}', which no place contributes${meant(
        id,
        entries.map((e) => e.id),
      )}`,
      id,
    );
  }
  return kept.includes(RestMarker) ? r.entries : r.entries.filter((e) => kept.includes(e.id));
}

/** The places whose parts these panels draw. */
const placesOf = (panels: readonly PanelFacts[]): ReadonlySet<string> => new Set(panels.flatMap((p) => p.places));

/**
 * A page's panels take the parts they draw (viewer › Hosts › Panels alone): one of the page's for another place is
 * refused by name; an extension's others are left, as the same extension serves a viewer.
 */
function drawn(given: StructViewerSpec, panels: readonly PanelFacts[]): StructViewerSpec {
  const taken = placesOf(panels);
  for (const p of given.add ?? []) {
    checkPart(p);
    if (!taken.has(p.place))
      fail(
        'struct.viewer.invalid-part',
        `The part '${p.id}' is of '${p.place}', which no panel alone has: ${[...taken].join(', ')}`,
        p.id,
      );
  }
  const of = <P extends { readonly place: string }>(places: readonly P[]) => places.filter((p) => taken.has(p.place));
  return {
    ...given,
    extensions: given.extensions?.map((e) =>
      isEager(e) ? { ...e, places: of(e.places) } : { ...e, stub: { places: of(e.stub.places) } },
    ),
  };
}

type ViewerPart = NonNullable<StructViewerSpec['extensions']>[number];
const isEager = (e: ViewerPart): e is StructViewerExtension => 'places' in e;
const isLazy = (e: ViewerPart): e is LazyStructViewerExtension => !('places' in e);

/** A lazy part's Scene other rows (placeholders until it loads) and its other places (whole, composed at creation). */
const stubRows = (e: LazyStructViewerExtension) =>
  e.stub.places.filter((p) => p.place === 'scene-other-row') as SceneOtherRowPart[];
const stubParts = (e: LazyStructViewerExtension) =>
  e.stub.places.filter((p): p is PlaceContribution => p.place !== 'scene-other-row');

/**
 * The spec's places, then its eager extensions' (owned by each), overridden and ordered; throws `struct.viewer.*` on an
 * id nobody contributes. Two parts with one id fail when the model takes them (`struct.compose.duplicate-id`). With
 * `panels`, a page's own (viewer › Hosts › Panels alone): only what those draw, mounted yet or not.
 */
export function resolvePlaces(
  given: StructViewerSpec,
  panels?: readonly PanelFacts[],
): Omit<ResolvedPlaces, 'model'> & { retired: string[] } {
  if (panels) given = drawn(given, panels);
  // what an override may name beside a part: any piece in a viewer, of these panels' in a page
  const isPiece = (id: string): id is StructPieceId => (panels ? isPieceOf(panels, id) : id in PiecePlaces);
  const overrides: Record<string, null | object | undefined> = { ...given.overrides };
  const { spec, listed } = placed(given, (spec) => [
    ...(spec.places ?? []).map((p) => ['viewer', p] as const),
    ...(spec.extensions ?? []).filter(isEager).flatMap((e) => e.places.map((p) => [e.id, p] as const)),
    // a lazy part's places but its Scene other rows: whole in its stub, composed as an eager part's
    ...(spec.extensions ?? []).filter(isLazy).flatMap((e) => stubParts(e).map((p) => [e.id, p] as const)),
    // its rows by their stubs, last: an override or an added part may name them (composition: Parts have ids)
    ...(spec.extensions ?? []).filter(isLazy).flatMap((e) => stubRows(e).map((p) => [e.id, p, true] as const)),
  ]);
  const ids = new Map(listed.map(([, p]) => [p.id, p.place] as const));
  // a retired part a host spec still names (an order list, an override, a neighbor of an added part): left out and said (`retired`: the composition
  // warns, `struct.viewer.retired-part`), never a failure at start; a part still contributed under the id keeps it
  const retired = Object.keys(RetiredParts).filter(
    (id) =>
      !panels &&
      !ids.has(id) &&
      // a neighbor by its name too
      (given.add?.some((p) => (p.after ?? p.before) === id) ||
        (id.includes('.') &&
          [spec.tabs, spec.cards, spec.toolbar, Object.keys(overrides)].some((l) =>
            (l as readonly unknown[] | undefined)?.includes(id),
          ))),
  );
  const removed = new Set<string>(retired);
  for (const id of retired) {
    const piece = RetiredPieces[id];
    if (piece && overrides[id] === null && overrides[piece] === undefined) overrides[piece] = null;
  }
  for (const [id, o] of Object.entries(overrides)) {
    if (isPiece(id)) {
      if (o !== undefined) checkPiece(id, o);
      continue;
    }
    if (!ids.has(id) && !removed.has(id))
      fail(
        'struct.viewer.unknown-override',
        `The override '${id}' names no part${panels ? ' of a panel alone' : ''}${meant(id, [
          ...ids.keys(),
          ...Object.keys(PiecePlaces).filter(isPiece),
        ])}`,
        id,
      );
    if (o === null) removed.add(id);
    else if (o !== undefined && ids.has(id)) checkFields(`The override '${id}'`, id, ids.get(id)!, o);
  }
  const owned = listed.flatMap(([owner, p, stub]): Owned[] => {
    const wrote = overrides[p.id];
    if (owner === 'viewer') {
      checkPart(p);
      checkFields(`The part '${p.id}'`, p.id, p.place, p);
      checkIdle(`The part '${p.id}'`, p, p);
    }
    const q = overridden(p, overrides);
    if (!q) return [];
    checkPart(q);
    if (wrote) checkIdle(`The override '${p.id}'`, q, wrote);
    return [[owner, q, stub]];
  });
  for (const [owner, p] of owned) if (owner === 'viewer' || overrides[p.id]) checkPane(p, ids);
  const places = owned.flatMap(([, p, stub]) => (stub ? [] : [p]));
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
    editors: of('editor'),
    sections: places.filter((p): p is SectionPart => SectionPlaces.has(p.place as SectionPlace)),
    owned,
    pieces: new Pieces(overrides),
    retired,
  };
}

/**
 * The viewer's places (viewer › Places): resolved, and held in the plugin's places model, the spec's own first, then
 * each extension's; a lazy viewer part's rows as its stubs. A viewer part whose plugin part is not composed fails
 * (EC-221). `follow` loads a lazy part as its plugin part loads (its rows over its stubs once that one is loaded) and
 * returns its stop. `panels`: a page's own, with no viewer (`resolvePlaces`). `records`: whose sections go with the
 * features they run (a viewer's: its panels', which it has whole).
 */
export function composePlaces(
  plugin: StructPlugin,
  spec: StructViewerSpec,
  panels?: readonly PanelFacts[],
  records: readonly PanelFacts[] = panels ?? [],
): { readonly places: ResolvedPlaces; follow(): () => void } {
  checkOwners(plugin, spec.extensions ?? []);
  const { owned: given, ...rest } = resolvePlaces(spec, panels);
  const uncomposed = records.flatMap((p) => p.uncomposed?.(plugin, !!panels) ?? []);
  const guard = guarded(plugin);
  const resolved = {
    ...rest,
    ...(uncomposed.length
      ? { pieces: new Pieces({ ...spec.overrides, ...Object.fromEntries(uncomposed.map((id) => [id, null])) }) }
      : {}),
    owned: given.map(([owner, p, stub]): Owned => [owner, guard(p), stub]),
    tabs: rest.tabs.map(guard),
    cards: rest.cards.map(guard),
    tops: rest.tops.map(guard),
    toolbar: rest.toolbar.map(guard),
    items: rest.items.map(guard),
  };
  for (const id of resolved.retired)
    plugin.models.log.write({
      text: `'${id}' is retired (now ${RetiredParts[id]}${RetiredPieces[id] ? `, its button '${RetiredPieces[id]}'` : ''}): left out of the spec.`,
      kind: 'warning',
      code: 'struct.viewer.retired-part',
      source: id,
    });
  // a page whose panels draw no row of the scene has none of a lazy part's to load
  const rowed = !panels || placesOf(panels).has('scene-other-row');
  const lazy = rowed ? (spec.extensions ?? []).filter(isLazy) : [];
  // a lazy viewer part not in yet (its error, once its chunk or its rows failed): its owner reads `loading` while its
  // plugin part is loaded, `failed` once it failed, so its stub stays drawn with what happened and Retry
  const parts = new State<ReadonlyMap<string, { readonly error?: string }>>(new Map(lazy.map((e) => [e.id, {}])));
  const setPart = (id: string, v: { readonly error?: string } | undefined) => {
    const m = new Map(parts.value);
    if (v) m.set(id, v);
    else m.delete(id);
    parts.set(m);
  };
  const owners = derive([plugin.extensions.list, parts], (list, p) =>
    list.map((e) => {
      const part = p.get(e.id);
      if (!part || e.state !== 'loaded') return e;
      return part.error !== undefined
        ? { ...e, state: 'failed' as const, error: { code: 'struct.place.view-threw', message: part.error } }
        : { ...e, state: 'loading' as const };
    }),
  );
  const overrides = spec.overrides ?? {};
  const rows = (list: readonly SceneOtherRowPart[]) =>
    list.flatMap((p) => overridden(p, overrides) ?? []).map((p) => entryOf(plugin, p));
  let gone = false;
  const undo: (() => void)[] = [];
  // each lazy part's chunk, asked as its plugin part starts loading (both load at once), forgotten when it fails (a
  // Retry asks again); its rows added once the plugin part is loaded
  const chunks = new Map<string, Promise<readonly SceneOtherRowPart[]>>();
  const adding = new Map<string, Promise<ExtensionLoadResult>>();
  const chunkOf = (e: LazyStructViewerExtension) => {
    let c = chunks.get(e.id);
    if (!c) {
      chunks.set(e.id, (c = e.load().then((part) => part.places)));
      c.catch(() => {}); // its failure is the add's to say
    }
    return c;
  };
  const add = (e: LazyStructViewerExtension): Promise<ExtensionLoadResult> => {
    let a = adding.get(e.id);
    if (a) return a;
    a = chunkOf(e)
      .then((places) => {
        if (gone) return { ok: true } as const;
        undo.push(model.add(e.id, rows(places)));
        setPart(e.id, undefined);
        return { ok: true } as const;
      })
      .catch((err: unknown) => {
        // a chunk that failed, or rows the model refused (an id taken): the stub stays, failed, with Retry
        chunks.delete(e.id);
        const message = err instanceof Error ? err.message : String(err);
        if (!gone) {
          warnThrew(plugin, e.id, 'view', err);
          setPart(e.id, { error: message });
        }
        return {
          ok: false,
          code: 'struct.place.view-threw' as Extract<ExtensionLoadResult, { ok: false }>['code'],
          message,
        };
      });
    adding.set(e.id, a);
    return a;
  };
  const model = new PlacesModel({
    extensions: {
      list: owners,
      // Retry: the plugin part's load, then the viewer part's again when it failed
      async load(id) {
        // failed before this ask: the viewer part is asked again (a failure of this ask's own is its answer)
        const retry = parts.value.get(id)?.error !== undefined;
        const r = await plugin.extensions.load(id);
        const e = lazy.find((x) => x.id === id);
        if (!r.ok || !e || !parts.value.has(id)) return r;
        if (retry) {
          adding.delete(id);
          setPart(id, {});
        }
        return add(e);
      },
    },
    report: (i) => plugin.models.log.write({ text: i.message, kind: 'warning', code: i.code, source: i.source }),
  });
  // each owner's removal: an extension's entries go when it is removed from the plugin
  const removals = new Map<string, (() => void)[]>();
  for (let i = 0; i < resolved.owned.length; ) {
    const [owner, , stub = false] = resolved.owned[i];
    let j = i;
    while (j < resolved.owned.length && resolved.owned[j][0] === owner && !!resolved.owned[j][2] === stub) j++;
    const remove = model.add(
      owner,
      resolved.owned.slice(i, j).map(([, p]) => entryOf(plugin, p)),
      stub,
    );
    // an added part may stand between two of an extension's: each run its own
    if (owner !== 'viewer' && !stub) removals.set(owner, [...(removals.get(owner) ?? []), remove]);
    i = j;
  }
  return {
    places: { ...resolved, model },
    follow() {
      // a mounted extension seen in the plugin's list, then gone (its removal): its viewer part's entries go
      const seen = new Set<string>();
      const check = () => {
        const listed = new Set(plugin.extensions.list.value.map((x) => x.id));
        for (const [owner, remove] of removals) {
          if (listed.has(owner)) seen.add(owner);
          else if (seen.has(owner)) {
            for (const r of remove) r();
            removals.delete(owner);
          }
        }
        for (const e of lazy) {
          const part = parts.value.get(e.id);
          if (!part || part.error !== undefined) continue;
          const state = plugin.extensions.list.value.find((x) => x.id === e.id)?.state;
          if (state === 'loading') chunkOf(e);
          if (state === 'loaded') void add(e);
        }
      };
      const stop = listen(plugin.extensions.list, check);
      check();
      return () => {
        gone = true;
        stop();
        for (const u of undo.reverse()) u();
      };
    },
  };
}

/**
 * A part whose own callbacks throw no further (viewer › Places, Failures): what one says is left out, a press does
 * nothing, each said (`guards.ts`). What asks a `when` guards it there.
 */
const guarded =
  (plugin: StructPlugin) =>
  <P extends PlaceContribution>(part: P): P => {
    const p = part as unknown as Record<string, unknown> & { readonly id: string; readonly label?: string };
    let out: Record<string, unknown> | undefined;
    for (const [what, without] of Object.entries(Without)) {
      const own = p[what];
      if (typeof own !== 'function') continue;
      out ??= { ...p };
      out[what] = (...given: unknown[]) => asked(plugin, p.id, what, () => own.apply(part, given), without(p.label));
    }
    // a menu's row is guarded as it is made (`menuRows`)
    if (typeof p.run === 'function' && !part.place.endsWith('-menu')) {
      const { run } = p;
      out ??= { ...p };
      out.run = (...given: unknown[]) => pressed(plugin, p.id, () => run.apply(part, given));
    }
    return (out as unknown as P) ?? part;
  };

/** What stands for what a part's callback gives, once it threw. */
const Without: Readonly<Record<string, (label?: string) => unknown>> = {
  shown: () => new State(false),
  contentHeight: () => new State(undefined),
  heading: (label) => label,
  actions: () => null,
  visible: () => false,
  menu: () => [],
  on: () => new State(false),
  keys: () => undefined,
  labelOf: (label) => new State(label),
  badge: () => new State(undefined),
};

/**
 * A part as the places model holds it: its `when` whichever it is, guarded. A `node-menu` part is asked only about the
 * rows it is for (its `kinds`; none: every node's row), so its `when` never meets a row without a node unless it names one.
 */
function entryOf(plugin: StructPlugin, p: PlaceContribution): PlaceEntry {
  const own = (p as { readonly when?: When<unknown> }).when;
  const kinds = p.place === 'node-menu' ? ((p.kinds as readonly string[] | undefined) ?? 'node') : undefined;
  if (own === undefined && kinds === undefined) return p as unknown as PlaceEntry;
  const isFor = ({ row, node }: MenuRowContext) =>
    kinds === undefined || (kinds === 'node' ? !!node : kinds.includes(row?.kind ?? node?.kind ?? ''));
  const when = (on: unknown) => isFor(on as MenuRowContext) && (own === undefined || whenOf(plugin, p.id, own, on));
  return { ...p, when } as unknown as PlaceEntry;
}

/**
 * The viewer's editor registry (viewer › Places, Editor): the places' editors, each guarded: one that throws is said
 * once (`struct.place.view-threw`) and the form draws the row's own control (EC-250).
 */
export function placeEditors(plugin: StructPlugin, parts: readonly EditorPart[]): ParamsEditors {
  const editors = new ParamsEditors();
  for (const p of parts)
    editors.register(p.key, (ctx) => {
      try {
        return p.editor(ctx);
      } catch (e) {
        warnThrew(plugin, p.id, 'view', e);
        return null;
      }
    });
  return editors;
}
