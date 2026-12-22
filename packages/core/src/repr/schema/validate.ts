/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Validation against a language's description (_spec/schema.md "Validation"): every issue, each with a stable code,
// its severity, a path, the address where the place has one, and an actionable hint. Messages name only the language's
// own vocabulary (its kinds, its params, their types); what the spec wrote is said by the place, never in the text.
// The entry points: a tree, a value, and the member of a union a value is read by; the checks are the checker's.

import { type Issue, isColumn, isNode, isPastExact, type Node, type Value } from '../tree/index.js';
import { isAddressAtom, isQuantity, isSym } from '../tree/values.js';
import { checker, unionNodeMember, type ValidateOptions } from './checker.js';
import type { Language, ParamType } from './language.js';

/** Every issue of a spec against its language. */
export function validate(language: Language, root: Node, options: ValidateOptions = {}): Issue[] {
  const c = checker(language, options);
  c.setTree(root);
  c.run(() => {
    if (root.kind !== language.root)
      c.report('repr.schema.root.kind', `The root must be a ${language.root}`, undefined, 'kind');
    c.node(language, root, undefined, []);
  });
  return c.issues;
}

/** Every issue of a value against a param type (a default, a value from elsewhere); slots resolve through `options`. */
export function validateValue(type: ParamType, value: Value, options: ValidateOptions = {}): Issue[] {
  const c = checker(undefined, options);
  // a value alone has no place: a relative ref's holder is where it is written (_spec/README.md "Addresses")
  c.run(() => c.ownPlace(() => c.value(type, value)));
  return c.issues;
}

/**
 * The member of a union validation reads a value by: a node by the member that takes its kind; else the first member of
 * its own type it fits quietly (`exactMember`), then the first it fits quietly that rounds no long integer in it, at any
 * depth (`keepsLong`), then the first it fits quietly; else, for a string, the union's ref (its spelling is then what is
 * wrong). Normalization and the passes over refs read a union the same way, so they never disagree with validation on
 * which member a value is.
 */
export function unionMember(of: readonly ParamType[], v: Value, options: ValidateOptions = {}): ParamType | undefined {
  if (isNode(v) && of.some((m) => m.type === 'node')) {
    const m = unionNodeMember(of, v.kind, (id) => options.languages?.(id));
    if (m) return m;
  }
  const quiet = { ...options, maxIssues: 1 };
  const fits = (m: ParamType) => validateValue(m, v, quiet).length === 0;
  // a member of the value's own type first (a symbol a symbol, a quantity a quantity or a number with a unit, a string
  // a string): a slot's lenient readings (a symbol as its name, a string as a symbol) only when none takes it as it is
  const own = of.find((m) => exactMember(m, v) && fits(m));
  if (own) return own;
  let rounds: ParamType | undefined;
  for (const m of of) {
    if (!fits(m)) continue;
    // an id kept whole before a number that rounds it (_spec/schema.md "Schema", A long integer)
    if (keepsLong(m, v, options)) return m;
    rounds ??= m;
  }
  if (rounds) return rounds;
  return typeof v === 'string' ? of.find((m) => m.type === 'ref') : undefined;
}

/** Whether a union's member takes a value as it is, with no conversion. */
function exactMember(m: ParamType, v: Value): boolean {
  if (typeof v === 'string') return m.type === 'string';
  if (isSym(v)) return m.type === 'symbol';
  if (isQuantity(v)) return m.type === 'quantity' || (m.type === 'number' && m.unit !== undefined);
  if (isAddressAtom(v)) return m.type === 'ref' && m.in === undefined;
  return false;
}

/** Whether a member a value fits rounds no integer past the exact range in it, at any depth: a measured slot does. */
function keepsLong(m: ParamType, v: Value, options: ValidateOptions): boolean {
  if (typeof v === 'bigint') {
    if (m.type === 'union') return keepsMember(m.of, v, options);
    return m.type !== 'number' || !isPastExact(v);
  }
  // only a plain list or record holds one a slot could round: a column fits a column of its own type alone
  if (typeof v !== 'object' || v === null || isColumn(v) || isNode(v) || isSym(v) || isQuantity(v) || isAddressAtom(v))
    return true;
  if (m.type === 'union') return keepsMember(m.of, v, options);
  if (Array.isArray(v)) {
    if (m.type === 'list') return v.every((x) => keepsLong(m.of, x, options));
    if (m.type === 'column' && (m.of === 'float32' || m.of === 'float64'))
      return !v.some((x) => typeof x === 'bigint' && isPastExact(x));
    return true;
  }
  const fields = m.type === 'record' ? m.fields : m.type === 'table' ? m.columns : undefined;
  if (!fields && m.type !== 'map') return true;
  const r = v as Readonly<Record<string, Value>>;
  return Object.keys(r).every((key) => {
    const t = m.type === 'map' ? m.of : Object.hasOwn(fields!, key) ? fields![key] : undefined;
    return !t || keepsLong(t, r[key], options);
  });
}

function keepsMember(of: readonly ParamType[], v: Value, options: ValidateOptions): boolean {
  const m = unionMember(of, v, options);
  return !m || keepsLong(m, v, options);
}
