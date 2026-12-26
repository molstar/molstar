/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The parts a page adds, placed among a spec's (viewer › Composition, `add`), for whatever resolves places: it brings no
// view and no default spec, so a panel alone has it too.

import { type Place, PartShapes } from './part-shapes.js';
import { checkPart, fail } from './part-check.js';
import { RetiredParts } from './retired.js';
import { meant } from './shape.js';
import type { PlaceContribution, PlaceOrder, StructViewerSpec } from './spec.js';

/** Refuses a button for a pane that no `stage-pane` part is. */
export function checkPane(part: PlaceContribution, places: ReadonlyMap<string, Place>): void {
  const { id, pane } = part as { readonly id: string; readonly pane?: string };
  if (pane === undefined || places.get(pane) === 'stage-pane') return;
  const at = places.get(pane);
  const panes = [...places].flatMap(([p, place]) => (place === 'stage-pane' ? [p] : []));
  fail(
    'struct.viewer.unknown-part',
    `'${id}' is for the stage pane '${pane}', which ${at ? `is a ${at}` : 'no place contributes'}${meant(pane, panes)}`,
    id,
  );
}

function duplicate(id: string): never {
  fail('struct.compose.duplicate-id', `The id "${id}" is contributed twice.`, id);
}

/** The places with an order list of the spec's. */
const Lists: Readonly<Record<'rail-tab' | 'card' | 'canvas-toolbar', 'tabs' | 'cards' | 'toolbar'>> = {
  'rail-tab': 'tabs',
  card: 'cards',
  'canvas-toolbar': 'toolbar',
};

/**
 * A host's `add` with a neighbor retired since (`RetiredParts`; `resolvePlaces` says so) read as the part that took it
 * in, or as no neighbor where that is of another place: a warning, never a failure at start.
 */
function besideHeirs(
  given: StructViewerSpec,
  list: (spec: StructViewerSpec) => readonly (readonly [owner: string, part: PlaceContribution, stub?: boolean])[],
): StructViewerSpec['add'] {
  if (!given.add!.some((p) => (p.after ?? p.before ?? '') in RetiredParts)) return given.add;
  const places = new Map([...list(given).map(([, p]) => p), ...given.add!].map((p) => [p.id, p.place]));
  const heir = (id: string | undefined, place: string) => {
    if (id === undefined || places.has(id) || !(id in RetiredParts)) return id;
    return places.get(RetiredParts[id]) === place ? RetiredParts[id] : undefined;
  };
  return given.add!.map((p) => ({
    ...p,
    after: heir(p.after, p.place),
    before: heir(p.before, p.place),
  })) as StructViewerSpec['add'];
}

/**
 * A host's spec with its `add` placed (viewer › Composition, `add`): each part next to the one it names, of its own
 * place, whoever brings that (`list`: a spec's parts, its extensions' with them), several next to one in their order; one
 * that names none after the spec's own. An order list that names its neighbor names it too; else it is in the list's rest
 * (`'...'`), or at the end of a list without one.
 */
export function placed<T extends readonly [owner: string, part: PlaceContribution, stub?: boolean]>(
  given: StructViewerSpec,
  list: (spec: StructViewerSpec) => readonly T[],
): { readonly spec: StructViewerSpec; readonly listed: readonly (T | readonly ['viewer', PlaceContribution])[] } {
  type Entry = T | readonly ['viewer', PlaceContribution];
  if (!given.add?.length) return { spec: given, listed: list(given) };
  given = { ...given, add: besideHeirs(given, list) };
  const taken = new Set<string>();
  for (const p of given.add!) {
    checkPart(p);
    if (taken.has(p.id)) duplicate(p.id);
    taken.add(p.id);
  }
  const parts = given.add!.map(({ after, before, ...part }) => ({ after, before, part: part as PlaceContribution }));
  const loose = parts.filter((p) => p.after === undefined && p.before === undefined).map((p) => p.part);
  const spec = { ...given, places: [...(given.places ?? []), ...loose] };
  const there = list(spec);
  // one that has a neighbor is not placed yet: an id there is, is another's
  const waiting = new Set(parts.flatMap((p) => (loose.includes(p.part) ? [] : [p.part.id])));
  for (const [, p] of there) if (waiting.has(p.id)) duplicate(p.id);
  const known = new Map<string, PlaceContribution>(
    [...there.map(([, p]) => p), ...parts.map((p) => p.part)].map((p) => [p.id, p]),
  );
  const next = new Map<string, { readonly before: PlaceContribution[]; readonly after: PlaceContribution[] }>();
  for (const { after, before, part } of parts) {
    if (after !== undefined && before !== undefined)
      fail('struct.viewer.invalid-part', `The part '${part.id}' is both after and before another: name one`, part.id);
    const id = after ?? before;
    if (id === undefined) continue;
    const at = known.get(id);
    if (at?.place !== part.place)
      fail(
        'struct.viewer.unknown-part',
        at
          ? `'${part.id}' is a ${part.place}, '${id}' a ${at.place}: it cannot be next to it`
          : `'${part.id}' is next to '${id}', which no place contributes${meant(id, known.keys())}`,
        id,
      );
    if (!next.has(id)) next.set(id, { before: [], after: [] });
    next.get(id)![after !== undefined ? 'after' : 'before'].push(part);
  }
  /** `items` with what is next to each, and next to that. */
  const around = <E>(items: readonly E[], idOf: (e: E) => string, make: (p: PlaceContribution, by: string) => E[]) => {
    const out: E[] = [];
    const put = (e: E) => {
      const id = idOf(e);
      const n = next.get(id);
      for (const p of n?.before ?? []) make(p, id).forEach(put);
      out.push(e);
      for (const p of n?.after ?? []) make(p, id).forEach(put);
    };
    items.forEach(put);
    return out;
  };
  const patches = (given.overrides ?? {}) as Readonly<Record<string, { readonly order?: number } | null | undefined>>;
  const orderOf = (p: PlaceContribution) => patches[p.id]?.order ?? (p as { readonly order?: number }).order;
  const orders = new Map<string, number | undefined>();
  const listed = around<Entry>(
    there,
    ([, p]) => p.id,
    (part, by) => {
      // a section is ordered by its number before its turn: its neighbor's, where it has none
      const order = orderOf(part) ?? orders.get(by) ?? orderOf(known.get(by)!);
      orders.set(part.id, order);
      return [['viewer', order !== undefined && 'order' in PartShapes[part.place] ? { ...part, order } : part]];
    },
  );
  const lost = parts.find(({ part }) => !listed.some(([, p]) => p.id === part.id));
  if (lost)
    fail(
      'struct.viewer.invalid-part',
      `The part '${lost.part.id}' is next to '${lost.after ?? lost.before}', which is next to it: neither has a place`,
      lost.part.id,
    );
  const lists: { tabs?: PlaceOrder; cards?: PlaceOrder; toolbar?: PlaceOrder } = {};
  for (const [place, name] of Object.entries(Lists)) {
    const order = given[name];
    if (!order) continue;
    // one the list names itself stays where it says
    const out = around(
      order,
      (id) => id,
      (p) => (order.includes(p.id) ? [] : [p.id]),
    );
    if (!order.includes('...'))
      for (const { part } of parts) if (part.place === place && !out.includes(part.id)) out.push(part.id);
    lists[name] = out;
  }
  return { spec: { ...spec, ...lists }, listed };
}
