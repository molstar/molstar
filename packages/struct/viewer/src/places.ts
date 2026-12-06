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

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRenderer, ViewScope } from '@molstar/ui/dom';
import { codedError } from '@molstar/struct-plugin';
import { ordered as orderedBy, overridden as overriddenBy, RestMarker } from '@molstar/ui/shell/contributions';
import type { ExtensionLoadResult } from '@molstar/struct-plugin/extensions/types';
import { type PlaceEntry, PlacesModel } from '@molstar/struct-plugin/extensions/places';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { ParamsEditors } from '@molstar/ui/components/params/params-editors';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {
  CanvasOverlayPart,
  CardPart,
  EditorPart,
  LazyStructViewerExtension,
  MenuRowContext,
  MenuRowPart,
  PlaceContribution,
  PlaceOrder,
  RailItemPart,
  RailTabPart,
  SectionOn,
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
  /** Every entry with its owner (`viewer` for the spec's own, else an extension's id), overridden, in order. */
  readonly owned: readonly (readonly [owner: string, part: PlaceContribution])[];
  /** The entries as the plugin's places model holds them: what a place shows for a context (`shown`). */
  readonly model: PlacesModel;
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
    fail('struct.viewer.unknown-part', `"${list}" names '${id}', which no place contributes.`, id);
  }
  return kept.includes(RestMarker) ? r.entries : r.entries.filter((e) => kept.includes(e.id));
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
 * An override applied: the shell's `overridden` (ui shell §2, Contributions: `null` removes, an object patches), the
 * part's `place` kept as its `id` is. An override of an id no part has is refused before (`unknown-override`).
 */
function overridden<P extends { readonly id: string; readonly place: string }>(
  p: P,
  overrides: Readonly<Record<string, null | object>>,
): P | undefined {
  const r = overriddenBy([p], overrides as Readonly<Record<string, null | Partial<P>>>);
  const q = 'entries' in r ? r.entries[0] : undefined;
  return q && q.place !== p.place ? { ...q, place: p.place } : q;
}

/**
 * The spec's places, then its eager extensions' (owned by each), overridden and ordered; throws `struct.viewer.*` on an
 * id nobody contributes. Two parts with one id fail when the model takes them (`struct.compose.duplicate-id`).
 */
export function resolvePlaces(spec: StructViewerSpec): Omit<ResolvedPlaces, 'model'> & { retired: string[] } {
  const overrides = spec.overrides ?? {};
  const listed: (readonly [string, PlaceContribution])[] = [
    ...spec.places.map((p) => ['viewer', p] as const),
    ...(spec.extensions ?? []).filter(isEager).flatMap((e) => e.places.map((p) => [e.id, p] as const)),
    // a lazy part's places but its Scene other rows: whole in its stub, composed as an eager part's
    ...(spec.extensions ?? []).filter(isLazy).flatMap((e) => stubParts(e).map((p) => [e.id, p] as const)),
  ];
  // a lazy part's rows are known by their stubs: an override may name them (composition: Parts have ids)
  const ids = new Set([
    ...listed.map(([, p]) => p.id),
    ...(spec.extensions ?? []).filter(isLazy).flatMap((e) => stubRows(e).map((p) => p.id)),
  ]);
  // a retired part a host spec still names (an order list, an override): left out and said (`retired`: the composition
  // warns, `struct.viewer.retired-part`), never a failure at start; a part still contributed under the id keeps it
  const retired = Object.keys(RetiredParts).filter(
    (id) =>
      id.includes('.') &&
      !ids.has(id) &&
      [spec.tabs, spec.cards, spec.toolbar, Object.keys(overrides)].some((l) => l?.includes(id)),
  );
  const removed = new Set<string>(retired);
  for (const [id, o] of Object.entries(overrides)) {
    if (!ids.has(id) && !removed.has(id))
      fail('struct.viewer.unknown-override', `The override '${id}' names no part.`, id);
    if (o === null) removed.add(id);
  }
  const owned = listed.flatMap(([owner, p]) => {
    const q = overridden(p, overrides);
    return q ? [[owner, q] as const] : [];
  });
  const places = owned.map(([, p]) => p);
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
    retired,
  };
}

/**
 * The viewer's places (viewer › Places): resolved, and held in the plugin's places model, the spec's own first, then
 * each extension's; a lazy viewer part's rows as its stubs. A viewer part whose plugin part is not composed fails
 * (EC-221). `follow` loads a lazy part as its plugin part loads (its rows over its stubs once that one is loaded) and
 * returns its stop.
 */
export function composePlaces(
  plugin: StructPlugin,
  spec: StructViewerSpec,
): { readonly places: ResolvedPlaces; follow(): () => void } {
  // composed (the spec's) or mounted (listed): an eager one with no engine hook is not listed until the host is made
  const composed = new Set([
    ...(plugin.spec.extensions ?? []).map((e) => e.id),
    ...plugin.extensions.list.value.map((e) => e.id),
  ]);
  for (const e of spec.extensions ?? [])
    if (!composed.has(e.id))
      fail('struct.viewer.unknown-extension', `The viewer part '${e.id}' has no plugin part: compose '${e.id}'.`, e.id);
  const resolved = resolvePlaces(spec);
  for (const id of resolved.retired)
    plugin.models.log.write({
      text: `'${id}' is retired (now ${RetiredParts[id]}): left out of the spec.`,
      kind: 'warning',
      code: 'struct.viewer.retired-part',
      source: id,
    });
  const lazy = (spec.extensions ?? []).filter(isLazy);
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
    list.flatMap((p) => overridden(p, overrides) ?? []) as unknown as PlaceEntry[];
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
          warnOnce(plugin, e.id, 'view', err);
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
  const removals = new Map<string, () => void>();
  for (let i = 0; i < resolved.owned.length; ) {
    const owner = resolved.owned[i][0];
    let j = i;
    while (j < resolved.owned.length && resolved.owned[j][0] === owner) j++;
    const remove = model.add(
      owner,
      resolved.owned.slice(i, j).map(([, p]) => p as unknown as PlaceEntry),
    );
    if (owner !== 'viewer') removals.set(owner, remove);
    i = j;
  }
  for (const e of lazy) model.add(e.id, rows(stubRows(e)), true);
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
            remove();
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
 * Retired parts by their id or name, and the part that took them in (viewer › History and Log: the Log card is
 * History's lower part; viewer › Settings: the canvas card is Settings' first part): a script, a link or a kept layout naming one still opens.
 */
export const RetiredParts: Readonly<Record<string, string>> = {
  'core.card.log': 'core.tab.history',
  log: 'core.tab.history',
  // the canvas settings are Settings' first part (viewer › Settings)
  'core.card.canvas': 'core.tab.settings',
  canvas: 'core.tab.settings',
  // the state tree is a docked panel (viewer › State tree)
  'core.page.state-tree': 'core.tab.state-tree',
};

/**
 * The views a caller's name may mean: the part's id, else every part whose last segment it is (`scene` for
 * `core.tab.scene`), else what took in a retired part (`RetiredParts`); one is the view, none or several an error the
 * caller says.
 */
export function partIdsOf(name: string, ids: Iterable<string>): string[] {
  const found: string[] = [];
  for (const id of ids) {
    if (id === name) return [id];
    if (id.slice(id.lastIndexOf('.') + 1) === name) found.push(id);
  }
  const heir = RetiredParts[name];
  return found.length || heir === undefined ? found : partIdsOf(heir, ids);
}

/** What each plugin was told of the places' failures: once an entry and a kind. */
const Said = new WeakMap<StructPlugin, Set<string>>();

/** Says a place entry's failure once a plugin (a warning in the log): its `when`, its view, its arguments. */
function warnOnce(plugin: StructPlugin, id: string, what: 'when' | 'view' | 'args', e: unknown): void {
  let said = Said.get(plugin);
  if (!said) Said.set(plugin, (said = new Set()));
  if (said.has(`${what}:${id}`)) return;
  said.add(`${what}:${id}`);
  const message = e instanceof Error ? e.message : String(e);
  const [code, text] =
    what === 'when'
      ? ['struct.place.when-threw', `The place entry "${id}" is left out: its \`when\` failed: ${message}`]
      : what === 'view'
        ? ['struct.place.view-threw', `The place entry "${id}" draws nothing: its view failed: ${message}`]
        : ['struct.place.args-threw', `The place entry "${id}" ran nothing: its arguments failed: ${message}`];
  plugin.models.log.write({ text, kind: 'warning', code, source: id });
}

/**
 * A place entry's `when` state, made by its factory: one that throws is a state that never holds (the entry left out),
 * said once (`struct.place.when-threw`). None without a factory.
 */
export function placeState(
  plugin: StructPlugin,
  id: string,
  make: (() => ReadonlyState<boolean>) | undefined,
): ReadonlyState<boolean> | undefined {
  if (!make) return undefined;
  try {
    return make();
  } catch (e) {
    warnOnce(plugin, id, 'when', e);
    return new State(false);
  }
}

/**
 * A section's `when` as the shell asks it (viewer › Places, sections): with the view's subject; a state answer followed,
 * its changes the shell's `whenChanged`, until `dispose`; one that throws is false, said once (`struct.place.when-threw`).
 */
export function sectionWhen(
  plugin: StructPlugin,
  id: string,
  when: (on: SectionOn) => boolean | ReadonlyState<boolean>,
): {
  when(ctx: { readonly subject: ReadonlyState<unknown> }): boolean;
  whenChanged: ReadonlyState<number>;
  dispose(): void;
} {
  const changed = new State(0);
  const followed = new Map<ReadonlyState<boolean>, () => void>();
  return {
    when(ctx) {
      let answer: boolean | ReadonlyState<boolean>;
      try {
        answer = when({ plugin, subject: ctx.subject.value });
      } catch (e) {
        warnOnce(plugin, id, 'when', e);
        return false;
      }
      if (typeof answer === 'boolean') return answer;
      if (!followed.has(answer))
        followed.set(
          answer,
          listen(answer, () => changed.set(changed.value + 1)),
        );
      return answer.value;
    },
    whenChanged: changed,
    dispose() {
      for (const stop of followed.values()) stop();
      followed.clear();
    },
  };
}

/**
 * Mounts a place entry's view into `host`: one that throws draws nothing, said once (`struct.place.view-threw`, a
 * warning). An extension's view runs as the person, trusted (plugin › Extensions › Trust); this keeps the shell up.
 */
export function mountPlace<C>(
  plugin: StructPlugin,
  id: string,
  view: ViewRenderer<C>,
  host: HTMLElement,
  ctx: C,
  scope: ViewScope,
): () => void {
  try {
    return view.mount(host, ctx, scope);
  } catch (e) {
    warnOnce(plugin, id, 'view', e);
    host.replaceChildren();
    return () => {};
  }
}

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
 * holds, as menu items running the command as the person's; the first separated from the built-in rows. Arguments
 * that throw run nothing, said once (`struct.place.args-threw`).
 */
export function menuRows(
  viewer: {
    readonly plugin: StructPlugin;
    readonly places: ResolvedPlaces;
    run(id: string, args?: object): Promise<unknown>;
  },
  place: MenuRowPart['place'],
  on: MenuRowContext,
): ContextMenuItem[] {
  const out: ContextMenuItem[] = [];
  on = { ...on, plugin: viewer.plugin };
  for (const r of placeEntries<MenuRowPart>(viewer.places, place, on)) {
    if (!viewer.plugin.commands.get(r.command)) continue;
    out.push({
      id: r.id,
      label: r.label,
      ...(r.icon ? { icon: r.icon } : {}),
      ...(out.length === 0 ? { separated: true } : {}),
      run: () => {
        let args: object;
        try {
          args = r.args?.(on) ?? {};
        } catch (e) {
          return warnOnce(viewer.plugin, r.id, 'args', e);
        }
        void viewer.run(r.command, args);
      },
    });
  }
  return out;
}

/**
 * A view whose code is a chunk (viewer › Places): mounted once loaded, nothing when unmounted before; a chunk that
 * fails to load leaves one line in its place (`what` could not load, reload) instead of the content.
 */
export function chunkView<C>(load: () => Promise<ViewRenderer<C>>, what: string): ViewRenderer<C> {
  return {
    mount(host, ctx, scope) {
      let gone = false;
      let unmount: (() => void) | undefined;
      const failed = (e: unknown) => {
        if (gone) return;
        const line = host.ownerDocument.createElement('p');
        line.className = 'msui-block msui-muted';
        line.setAttribute('role', 'status');
        line.textContent = `${what} could not load (${e instanceof Error ? e.message : String(e)}): reload the page.`;
        host.replaceChildren(line);
      };
      load().then((r) => {
        if (gone) return;
        // a mount that throws is a view that could not load too: one line, never an unhandled rejection
        try {
          unmount = r.mount(host, ctx, scope);
        } catch (e) {
          failed(e);
        }
      }, failed);
      return () => {
        gone = true;
        unmount?.();
      };
    },
  };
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
        warnOnce(plugin, p.id, 'view', e);
        return null;
      }
    });
  return editors;
}
