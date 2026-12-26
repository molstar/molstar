/**
 * Copyright (c) 2018-2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { trustedArgs } from './regex.js';
import { nearest } from '@molstar/core/util/nearest';
import type { Expression } from './expression.js';
import type { MSymbol } from './symbol.js';
import { MolScriptSymbolTable as SymbolTable } from './symbol-table.js';

export namespace MolScriptBuilder {
  export const core = SymbolTable.core;
  export const struct = SymbolTable.structureQuery;
  export const internal = SymbolTable.internal;

  /** Atom-name constructor */
  export function atomName(s: string) {
    return struct.type.atomName([s]);
  }
  /** Element-symbol constructor */
  export function es(s: string) {
    return struct.type.elementSymbol([s]);
  }
  /** List constructor */
  export function list(...xs: Expression[]) {
    return core.type.list(xs);
  }
  /** Set constructor */
  export function set(...xs: Expression[]) {
    return core.type.set(xs);
  }
  /** A regular expression of your code's: JavaScript's own engine runs it (`regex.ts`), so none of somebody else's. */
  export function re(pattern: string, flags?: string) {
    return core.type.regex(trustedArgs(flags === undefined ? [pattern] : [pattern, flags]));
  }
  /** Function constructor */
  export function fn(x: Expression) {
    return core.ctrl.fn([x]);
  }
  export function evaluate(x: Expression) {
    return core.ctrl.eval([x]);
  }

  const _acp = struct.atomProperty.core,
    _ammp = struct.atomProperty.macromolecular,
    _atp = struct.atomProperty.topology;

  const Properties: { readonly [f: string]: object } = { acp: _acp, atp: _atp, ammp: _ammp };

  /** The symbol of a property; a name that is none is said, with where it is or what was meant. */
  function property(of: string, name: string): MSymbol<any> {
    const symbolOf = (table: object) => {
      const s = Object.hasOwn(table, name) ? (table as Record<string, unknown>)[name] : undefined;
      return typeof s === 'function' ? (s as MSymbol<any>) : undefined;
    };
    const symbol = symbolOf(Properties[of]);
    if (symbol) return symbol;
    const near = nearest(
      String(name),
      Object.keys(Properties[of]).filter((k) => k !== '@header'),
    );
    const elsewhere = Object.keys(Properties).find((f) => symbolOf(Properties[f]));
    throw new Error(
      `MS.${of} has no property '${String(name)}'.${elsewhere ? ` It is MS.${elsewhere}('${name}').` : near ? ` Did you mean '${near}'?` : ''}`,
    );
  }

  /** atom core property */
  export function acp(p: keyof typeof _acp) {
    return property('acp', p)();
  }

  /** atom topology property */
  export function atp(p: keyof typeof _atp) {
    return property('atp', p)();
  }

  /** atom macromolecular property */
  export function ammp(p: keyof typeof _ammp) {
    return property('ammp', p)();
  }

  const _aps = struct.atomSet.propertySet;
  /** atom core property set */
  export function acpSet(p: keyof typeof _acp) {
    return _aps([acp(p)]);
  }
  /** atom topology property set */
  export function atpSet(p: keyof typeof _atp) {
    return _aps([atp(p)]);
  }
  /** atom macromolecular property set */
  export function ammpSet(p: keyof typeof _ammp) {
    return _aps([ammp(p)]);
  }
}
