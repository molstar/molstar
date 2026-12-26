/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part an app gives, checked and as plain data (viewer › Composition, Refused by name): for the viewer's spec and for
// panels alone. Apart from the viewer's own parts, which it must not bring.

import { codedError, type StructPlugin } from '@molstar/struct-plugin';
import { overridden as overriddenBy } from '@molstar/ui/contribution-order';
import { partNames, pieceShape, PartIdle, type Place, PartShapes, viewWhy } from './part-shapes.js';
import { NeverLeftOut, PiecePlaces, type StructPieceId } from './pieces.js';
import { unknownKind } from './scene-kinds.js';
import { checkShape, idleOf, isPlain, meant, problemOf, refuse, type Shape, taken } from './shape.js';
import type { PlaceContribution } from './spec.js';

export function fail(code: string, message: string, id: string): never {
  throw codedError(code, message, undefined, undefined, { id });
}

/** A part of a class as a plain one: what its place takes of it. */
export const plainPart = (p: PlaceContribution): PlaceContribution =>
  isPlain(p) ? p : (taken(p, partNames(p.place)) as unknown as PlaceContribution);

/** Overrides with what each says: an `undefined` is left out. */
export const plainOverrides = (given: object): Record<string, null | object | undefined> =>
  Object.fromEntries(
    Object.entries(given).map(([id, o]) => [id, typeof o === 'object' && o !== null ? taken(o, partNames()) : o]),
  );

/** Refuses an override of a piece that is not of its shape, or leaves out what is waited for. */
export function checkPiece(id: StructPieceId, o: object | null): void {
  const why = NeverLeftOut[id];
  if (o !== null) return checkShape(`The override '${id}'`, pieceShape(id, PiecePlaces[id]), o, id);
  if (why) fail('struct.viewer.invalid-part', `'${id}' can be replaced, not left out: ${why}`, id);
}

/** What a part is nothing without, beside its label: any one of each list. */
const Needs: { readonly [P in Place]?: readonly (readonly string[])[] } = {
  'canvas-toolbar': [['command', 'run', 'menu', 'pane']],
  'rail-item': [['command', 'run', 'menu']],
  'atom-menu': [['command', 'run']],
  'canvas-menu': [['command', 'run']],
  'sequence-menu': [['command', 'run']],
  'summary-menu': [['command', 'run']],
  'node-menu': [['command', 'run']],
  'stage-top': [['view'], ['shown']],
  editor: [['key'], ['editor']],
  'scene-other-row': [],
};

/** Refuses what a part or a patch of one says that its place does not take, or that does nothing beside the rest. */
export function checkFields(what: string, id: string, place: Place, given: object): void {
  const { id: _, place: __, ...said } = { ...given } as Record<string, unknown>;
  const fields = PartShapes[place] as Readonly<Record<string, Shape<any>>>;
  const shape: Shape<any> = { is: 'fields', fields, need: [], idle: [] };
  refuse(what, problemOf(shape, typeof given === 'object' ? said : given), id);
}

/** Refuses what `wrote` gives a part that does nothing in it as it is now. */
export function checkIdle(what: string, part: PlaceContribution, wrote: object): void {
  refuse(what, idleOf(PartIdle[part.place] ?? [], part as object as Record<string, unknown>, '', wrote), part.id);
}

/** What is no word is said by its shape. */
const words = (list: readonly unknown[]) => list.filter((v): v is string => typeof v === 'string');

/** Refuses a part that could not be drawn: of no place, with no label, no view, nothing a press does. */
export function checkPart(part: PlaceContribution): void {
  const p = part as unknown as Record<string, unknown> & { id: string; place: Place };
  if (typeof p.id !== 'string' || !p.id)
    fail('struct.viewer.invalid-part', `A part of the place '${p.place}' has no id`, '');
  if (!Object.hasOwn(PartShapes, p.place))
    fail(
      'struct.viewer.invalid-part',
      `The part '${p.id}' is of no place: '${p.place}'${meant(String(p.place), Object.keys(PartShapes))}`,
      p.id,
    );
  const lacks = (what: string) => fail('struct.viewer.invalid-part', `The part '${p.id}' has no ${what}`, p.id);
  if (p.place !== 'editor' && (typeof p.label !== 'string' || !p.label)) lacks('label');
  for (const any of Needs[p.place] ?? [['view']]) if (!any.some((k) => p[k] !== undefined)) lacks(any.join(' or '));
  const why = p.view === undefined ? undefined : viewWhy(p.view);
  if (why) fail('struct.viewer.invalid-part', `The view of '${p.id}' ${why}`, p.id);
  const wrong = p.place === 'node-menu' && Array.isArray(p.kinds) ? unknownKind(words(p.kinds), 'row') : undefined;
  if (wrong)
    fail(
      'struct.viewer.invalid-part',
      `'${p.id}' is for a kind of row there is none of: '${wrong.kind}'${meant(wrong.kind, wrong.known)}`,
      p.id,
    );
}

/** Refuses the viewer part of an extension whose plugin part is not composed (EC-221). */
export function checkOwners(plugin: StructPlugin, parts: readonly { readonly id: string }[]): void {
  // composed (the spec's) or mounted (listed): an eager one with no engine hook is not listed until the host is made
  const composed = new Set([
    ...(plugin.spec.extensions ?? []).map((e) => e.id),
    ...plugin.extensions.list.value.map((e) => e.id),
  ]);
  for (const e of parts)
    if (!composed.has(e.id))
      fail('struct.viewer.unknown-extension', `The viewer part '${e.id}' has no plugin part: compose '${e.id}'.`, e.id);
}

/** The places whose parts are pressed, and the fields that say what a press does and shows of it. */
const Pressed: ReadonlySet<string> = new Set([
  'canvas-toolbar',
  'rail-item',
  'atom-menu',
  'canvas-menu',
  'sequence-menu',
  'summary-menu',
  'node-menu',
]);
const PressFields: ReadonlySet<string> = new Set([
  'command',
  'values',
  'args',
  'needs',
  'pane',
  'run',
  'on',
  'keys',
  'menu',
]);

/**
 * An override applied: the shell's `overridden` (ui shell §2, Contributions: `null` removes, an object patches), the
 * part's `place` kept as its `id` is. An override of an id no part has is refused before (`unknown-override`). A press is
 * one thing: an override that says another (`run`, `command`, `pane`) takes the built-in's whole, what it needs, its
 * state, its key and its menu with it; a new `label` takes the words by state.
 */
export function overridden<P extends { readonly id: string; readonly place: string }>(
  p: P,
  overrides: Readonly<Record<string, null | object | undefined>>,
): P | undefined {
  const o = overrides[p.id] as Readonly<Record<string, unknown>> | null | undefined;
  if (o && Pressed.has(p.place)) {
    const other = ['run', 'command', 'pane'].some((k) => o[k] !== undefined);
    const kept = Object.entries(p).filter(
      ([k]) => !(other && PressFields.has(k)) && !(k === 'labelOf' && (other || o.label !== undefined)),
    );
    p = Object.fromEntries(kept) as unknown as P;
  }
  const r = overriddenBy([p], overrides as Readonly<Record<string, null | Partial<P>>>);
  const q = 'entries' in r ? r.entries[0] : undefined;
  return q && q.place !== p.place ? { ...q, place: p.place } : q;
}
