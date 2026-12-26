/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StateObjectCell, StateTransform } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { canonicalJsonString } from '@molstar/mvs-builder/json';
import { stringHash } from '../helpers/utils.js';

// The params of a document's cells (`load.md §7`, Params and Trust): a picture's by branch, and whether a cell's are
// what the document says.

/** A digest of each branch, by its path: `colorTheme`, `type.params.alpha`; `type`, the type's name itself. */
export type Branches = Readonly<Record<string, string>>;
type Params = Record<string, unknown>;
interface Named {
  readonly name: string;
  readonly params?: Params;
}

const isNamed = (v: unknown): v is Named => typeof (v as Named | undefined)?.name === 'string';
const digest = (v: unknown) => {
  const text = canonicalJsonString((v ?? null) as never);
  // (a short one as it is: the hash of few characters is not much of one)
  return text.length > 16 ? stringHash(text) : text;
};
const InType = 'type.params.';

/** Whether the transform draws: what a person changes of it is one of many things, each its own. */
export const isPicture = (t: StateTransform) =>
  t.transformer.definition.to.some(
    (o) => (o as unknown as { type?: { typeClass?: string } }).type?.typeClass === 'Representation3D',
  );

export function branchesOf(params: Params | undefined): Branches {
  const out: Record<string, string> = {};
  for (const [k, v] of Object.entries(params ?? {})) {
    if (v === undefined) continue;
    if (k !== 'type' || !isNamed(v)) out[k] = digest(v);
    else {
      out.type = v.name;
      for (const [p, w] of Object.entries(v.params ?? {})) if (w !== undefined) out[InType + p] = digest(w);
    }
  }
  return out;
}

/** `now` with the branches of `next` that are said otherwise than `last`. */
export function mergeBranches(now: Params, next: Params, last: Branches, said: Branches): Params {
  const out = { ...now };
  const differ = [...new Set([...Object.keys(last), ...Object.keys(said)])].filter((k) => last[k] !== said[k]);
  const ofType = differ.filter((k) => k === 'type' || k.startsWith(InType));
  if (ofType.length) {
    const { type } = now;
    if (last.type !== said.type || !isNamed(type) || !isNamed(next.type) || type.name !== said.type)
      out.type = next.type;
    else {
      const params = { ...type.params };
      for (const k of ofType) {
        const p = k.slice(InType.length);
        // (no longer said: its default)
        if (next.type.params?.[p] === undefined) delete params[p];
        else params[p] = next.type.params[p];
      }
      out.type = { ...type, params };
    }
  }
  for (const k of differ) {
    if (ofType.includes(k)) continue;
    if (next[k] === undefined) delete out[k];
    else out[k] = next[k];
  }
  return out;
}

const isObject = (v: unknown): v is Params => typeof v === 'object' && v !== null;
/** Deep, `undefined` as absent, an asset by what it asks for. */
function same(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (!isObject(a) || !isObject(b)) return false;
  const [x, y] = [a as unknown as Asset, b as unknown as Asset];
  if (Asset.isUrl(x) && Asset.isUrl(y)) return x.url === y.url && x.body === y.body && same(x.headers, y.headers);
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) if (!same(a[k], b[k])) return false;
  return true;
}

const isPlainValue = (v: unknown) => v === undefined || typeof v === 'number' || typeof v === 'boolean';

/**
 * Whether what `cell` evaluates is what the document says by `t` (Trust): the transformer and the params, both
 * completed by the cell's own definition. `shades`: a picture's numbers and switches of its type aside.
 */
export function isAsSaid(cell: StateObjectCell, t: StateTransform, shades: boolean): boolean {
  if (cell.transform.transformer !== t.transformer) return false;
  const now = cell.transform.params as Params | undefined;
  const next = t.params as Params | undefined;
  if (now === next) return true;
  const definition = cell.params?.definition;
  if (!definition) return same(now ?? {}, next ?? {});
  const full = (p: unknown) => PD.normalizeParams(definition, p ?? {}, 'all') as Params;
  const [a, b] = [full(now), full(next)];
  // what the definition does not know is not said
  if (Object.keys(now ?? {}).some((k) => !(k in a) && now![k] !== undefined)) return false;
  if (!shades || !isPicture(t) || !isNamed(a.type) || !isNamed(b.type)) return same(a, b);
  if (a.type.name !== b.type.name) return false;
  const [p, q] = [a.type.params ?? {}, b.type.params ?? {}];
  for (const k of new Set([...Object.keys(p), ...Object.keys(q)]))
    if (!same(p[k], q[k]) && !(isPlainValue(p[k]) && isPlainValue(q[k]))) return false;
  return same({ ...a, type: 0 }, { ...b, type: 0 });
}
