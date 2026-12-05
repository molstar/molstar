/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Ordered contributions (shell §2, Keeping the layout and its contributions): what an app does to the parts others
// contribute (views, rail items, sections, toolbar items): put them in an order it names, remove or patch some.
// `@molstar/core` has no routine that orders by an id list with a rest marker.

/** What `ordered` and `overridden` give: the entries, or why not. */
export type Contributed<T> =
  | { readonly entries: readonly T[]; readonly refused?: undefined }
  | { readonly refused: string };

/** The default rest marker of an order list. */
export const RestMarker = '...';

/**
 * `entries` in the order of `order`, a list of ids: the listed ones in the list's order, `rest` (default `...`)
 * standing for the others in their own order. A list without the marker puts the others last. Refused, with its reason:
 * an id that is no entry, an id listed twice, a second marker.
 */
export function ordered<T extends { readonly id: string }>(
  entries: readonly T[],
  order: readonly string[],
  options: { readonly rest?: string } = {},
): Contributed<T> {
  const rest = options.rest ?? RestMarker;
  const byId = new Map(entries.map((e) => [e.id, e]));
  const listed = new Set<string>();
  let marker = -1;
  for (let i = 0; i < order.length; i++) {
    const id = order[i];
    if (id === rest) {
      if (marker >= 0) return { refused: `The rest marker '${rest}' is listed twice` };
      marker = i;
    } else if (!byId.has(id)) return { refused: `'${id}' is not one of the entries` };
    else if (listed.has(id)) return { refused: `'${id}' is listed twice` };
    else listed.add(id);
  }
  const others = entries.filter((e) => !listed.has(e.id));
  const out: T[] = [];
  const put = (id: string) => out.push(byId.get(id)!);
  const at = marker >= 0 ? marker : order.length;
  for (let i = 0; i < at; i++) put(order[i]);
  out.push(...others);
  for (let i = at + 1; i < order.length; i++) put(order[i]);
  return { entries: out };
}

/**
 * `entries` with the app's overrides, by id: `null` removes an entry, an object patches it (its id kept). Refused, with
 * its reason, an override of an id that is no entry.
 */
export function overridden<T extends { readonly id: string }>(
  entries: readonly T[],
  overrides: Readonly<Record<string, null | Partial<T>>>,
): Contributed<T> {
  const known = new Set(entries.map((e) => e.id));
  for (const id of Object.keys(overrides)) if (!known.has(id)) return { refused: `'${id}' is not one of the entries` };
  const out: T[] = [];
  for (const e of entries) {
    const o = Object.hasOwn(overrides, e.id) ? overrides[e.id] : undefined;
    if (o === null) continue;
    out.push(o ? { ...e, ...o, id: e.id } : e);
  }
  return { entries: out };
}
