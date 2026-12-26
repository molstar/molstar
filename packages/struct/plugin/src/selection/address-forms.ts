/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { Address, ScriptExpression, Target } from './types.js';

// What an address holds, and the MolScript expressions a target is made of.

/** A stable JSON key (typed arrays as arrays). */
export function stableKey(value: unknown): string {
  return JSON.stringify(value, (_, v) => (ArrayBuffer.isView(v) ? Array.from(v as unknown as ArrayLike<number>) : v));
}

/** MolQL's name of what `helix`, `ss H` and `structure H` read. */
export const SecondaryStructureSymbol = (MS.ammp('secondaryStructureFlags') as { head: { name: string } }).head.name;

/** `expression` with the selection's (`current`) replaced by `current`: v5's query of the selection, stored. */
export function withCurrent(expression: ScriptExpression, current: ScriptExpression): ScriptExpression {
  const name = (MS.internal.generator.current() as { head: { name: string } }).head.name;
  const walk = (e: unknown): unknown => {
    if (!e || typeof e !== 'object' || Array.isArray(e)) return e;
    const apply = e as { head?: { name?: string }; args?: unknown };
    if (!('head' in apply)) return e;
    if (apply.head?.name === name) return current;
    if (apply.args === undefined) return e;
    const args = Array.isArray(apply.args)
      ? apply.args.map(walk)
      : Object.fromEntries(Object.entries(apply.args as object).map(([k, v]) => [k, walk(v)]));
    return { ...apply, args };
  };
  return walk(expression) as ScriptExpression;
}

export function hasLive(a: Address): boolean {
  if ('selection' in a || 'live' in a || 'node' in a || 'bundle' in a) return true;
  if ('combine' in a) return a.of.some(hasLive);
  if ('around' in a) return hasLive(a.around);
  return false;
}

/** The address holds exact atoms somewhere (a bundle): a layer writes it as a query first (`asQuery`). */
export function holdsAtoms(a: Address): boolean {
  if ('bundle' in a) return true;
  if ('per' in a) return Object.values(a.per).some(holdsAtoms);
  if ('combine' in a) return a.of.some(holdsAtoms);
  if ('around' in a) return holdsAtoms(a.around);
  return false;
}

/** The address holds another part for each structure somewhere. */
export function holdsPer(a: Address): boolean {
  if ('per' in a) return true;
  if ('combine' in a) return a.of.some(holdsPer);
  return 'around' in a && holdsPer(a.around);
}

export const sameRefs = (a: Target['structures'], b: Target['structures']) => JSON.stringify(a) === JSON.stringify(b);

/** MolQL's empty selection: what a text that names other structures compiles to here. */
export const isNone = (e: ScriptExpression) =>
  (e as { head?: { name?: string } }).head?.name ===
  (MS.struct.generator.empty() as { head: { name: string } }).head.name;

export function isNothing(a: Address): boolean {
  return 'combine' in a && a.combine === 'union' && a.of.length === 0;
}
