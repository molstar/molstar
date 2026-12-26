/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Expression } from '@molstar/struct-query-language/language/expression';
import { isTrusted } from '@molstar/struct-query-language/language/regex';
import { MolScriptSymbolTable as MolScript } from '@molstar/struct-query-language/language/symbol-table';

// A long selection is a list of alternatives (`chain A and resi 1 or chain A and resi 2 or …`), each a walk over the
// whole structure. Written another way, which selects the same, it is one walk that looks each residue up in a set.

type Apply = Expression.Apply;
type Args = { [name: string]: Expression };

const { core, structureQuery: struct } = MolScript;
const Merge = struct.combinator.merge.id;
const IntersectBy = struct.modifier.intersectBy.id;
const AtomGroups = struct.generator.atomGroups.id;
const Or = core.logic.or.id;
const And = core.logic.and.id;
const Eq = core.rel.eq.id;
const Has = core.set.has.id;
const SetOf = core.type.set.id;
/** From the finest; the only arguments of a group of atoms that is one test after the other. */
const Tests = ['atom-test', 'residue-test', 'chain-test', 'entity-test'];

const call = (id: string, args: Expression.Arguments): Apply => ({ head: { name: id }, args });
const nameOf = (e: Expression) => (Expression.isApply(e) ? (e.head as Expression.Symbol).name : undefined);
const listOf = (e: Expression) => (e as Apply).args as Expression[];
const isListOf = (e: Expression, id: string) => nameOf(e) === id && Array.isArray((e as Apply).args);

/** Every atom that passes the tests, each a set of its own. */
const isTested = (e: Expression) => {
  if (nameOf(e) !== AtomGroups) return false;
  const { args } = e as Apply;
  if (!args || Array.isArray(args)) return false;
  const keys = Object.keys(args);
  return keys.length > 0 && keys.every((k) => Tests.includes(k));
};
/** Whether a query gives atoms, each a set of its own: any order, grouping or repetition of these selects the same. */
const givesAtoms = (e: Expression): boolean =>
  isTested(e) ||
  (isListOf(e, Merge) && listOf(e).every(givesAtoms)) ||
  (nameOf(e) === IntersectBy && isOfBoth((e as Apply).args) && givesAtoms(((e as Apply).args as Args)[0]));
const isOfBoth = (args: Expression.Arguments | undefined) =>
  !!args && !Array.isArray(args) && 0 in args && 'by' in args;

/** `expression`, or one that selects the same with less work. */
export function simplify(expression: Expression): Expression {
  const done = new Map<object, Expression>();
  const keys = new Map<object, string>();

  /** The same for two expressions that say the same, whoever wrote their patterns. */
  const keyOf = (e: Expression | undefined): string => {
    if (typeof e !== 'object' || e === null) return JSON.stringify(e) ?? '';
    let key = keys.get(e);
    if (key === undefined) {
      if (Array.isArray(e)) key = JSON.stringify(e);
      else if (!Expression.isApply(e)) key = `:${(e as Expression.Symbol).name}`;
      else {
        const { args } = e;
        const said = Array.isArray(args)
          ? args.map(keyOf)
          : Object.keys(args ?? {}).map((k) => `${JSON.stringify(k)}=${keyOf((args as Args)[k])}`);
        key = `(${keyOf(e.head)}${isTrusted(args) ? '!' : ''} ${said.join(' ')})`;
      }
      keys.set(e, key);
    }
    return key;
  };

  /** What `xs` have alike, in the order they come. */
  const grouped = <T>(xs: readonly T[], by: (x: T) => string | undefined): T[][] => {
    const groups = new Map<string, T[]>();
    const out: T[][] = [];
    for (const x of xs) {
      const key = by(x);
      const group = key === undefined ? undefined : groups.get(key);
      if (group) group.push(x);
      else {
        const made = [x];
        out.push(made);
        if (key !== undefined) groups.set(key, made);
      }
    }
    return out;
  };

  /** `p = 1`, `p in {1 2}`: the value asked for and the constants it may be. */
  const oneOf = (e: Expression): { of: Expression; values: Expression[] } | undefined => {
    const { args } = e as Apply;
    if (!Array.isArray(args) || args.length !== 2) return undefined;
    const name = nameOf(e);
    if (name === Has) return isListOf(args[0], SetOf) ? { of: args[1], values: listOf(args[0]) } : undefined;
    if (name !== Eq) return undefined;
    // (a set finds what is not a number, which equals nothing)
    const isValue = (x: Expression) => Expression.isLiteral(x) && !Array.isArray(x) && !Number.isNaN(x as number);
    if (isValue(args[1]) && !isValue(args[0])) return { of: args[0], values: [args[1]] };
    if (isValue(args[0]) && !isValue(args[1])) return { of: args[1], values: [args[0]] };
    return undefined;
  };

  /** Any of `tests`: those that ask for the same value look it up in one set. */
  const anyOf = (tests: readonly Expression[]): Expression => {
    const flat = tests.flatMap((t) => (isListOf(t, Or) ? listOf(t) : [t]));
    const asked = new Map<Expression, { of: Expression; values: Expression[] }>();
    for (const t of flat) {
      const one = Expression.isApply(t) ? oneOf(t) : undefined;
      if (one) asked.set(t, one);
    }
    const parts = grouped(flat, (t) => (asked.has(t) ? keyOf(asked.get(t)!.of) : undefined)).map((group) =>
      group.length === 1
        ? group[0]
        : call(Has, [
            call(
              SetOf,
              group.flatMap((t) => asked.get(t)!.values),
            ),
            asked.get(group[0])!.of,
          ]),
    );
    return parts.length === 1 ? parts[0] : call(Or, parts);
  };

  /** Atoms of any of `queries`, each of which gives atoms: those that differ in one test are asked it at once. */
  const atomsOfAny = (queries: readonly Expression[]): Expression[] => {
    const finest = (e: Expression) => Tests.find((k) => k in (e as Apply).args!)!;
    const alike = (e: Expression) => {
      const args = (e as Apply).args as Args;
      if (isTested(e)) {
        const varied = finest(e);
        return `${varied} ${Tests.map((k) => (k === varied ? '' : k in args ? keyOf(args[k]) : '-')).join(' ')}`;
      }
      return nameOf(e) === IntersectBy ? `by ${keyOf(args.by)}` : undefined;
    };
    return grouped(queries, alike).map((group) => {
      if (group.length === 1) return group[0];
      const args = (group[0] as Apply).args as Args;
      if (isTested(group[0])) {
        const varied = finest(group[0]);
        return call(AtomGroups, { ...args, [varied]: anyOf(group.map((e) => ((e as Apply).args as Args)[varied])) });
      }
      return call(IntersectBy, { 0: merged(group.map((e) => ((e as Apply).args as Args)[0])), by: args.by });
    });
  };

  const merged = (queries: readonly Expression[]): Expression => {
    const flat = queries.flatMap((q) => (isListOf(q, Merge) ? listOf(q) : [q]));
    // (sets of more atoms keep their order, and are there once each)
    const parts = flat.length > 1 && flat.every(givesAtoms) ? atomsOfAny(flat) : flat;
    return parts.length === 1 ? parts[0] : call(Merge, parts);
  };

  /** Atoms that pass the tests of both; none where the tests of an atom would be asked of a coarse element in one alone. */
  const inBoth = (a: Args, b: Args): Expression | undefined => {
    const isOfAtoms = (x: Args) => 'atom-test' in x;
    const isAlone = (x: Args) => Object.keys(x).length === 1;
    if ((isOfAtoms(a) || isOfAtoms(b)) && !(isOfAtoms(a) && isOfAtoms(b) && isAlone(a) && isAlone(b))) return undefined;
    const args: Args = { ...a };
    for (const k of Object.keys(b)) args[k] = k in a ? call(And, [a[k], b[k]]) : b[k];
    return call(AtomGroups, args);
  };

  const read = (e: Expression): Expression => {
    if (!Expression.isApply(e) || !e.args) return e;
    const had = done.get(e);
    if (had !== undefined) return had;
    const made = write(e);
    done.set(e, made);
    return made;
  };

  const write = (e: Apply): Expression => {
    const args = e.args!;
    let next = e;
    if (Array.isArray(args)) {
      const parts = args.map(read);
      if (parts.some((x, i) => x !== args[i])) next = { head: e.head, args: parts };
    } else {
      let parts: Args | undefined;
      for (const k of Object.keys(args)) {
        const x = read(args[k]);
        if (x !== args[k]) (parts ??= { ...args })[k] = x;
      }
      if (parts) next = { head: e.head, args: parts };
    }
    if (isListOf(next, Merge) && listOf(next).length > 1) return merged(listOf(next));
    if (isListOf(next, Or) && listOf(next).length > 1) return anyOf(listOf(next));
    if (nameOf(next) === IntersectBy) {
      const { 0: of, by } = next.args as Args;
      if (of && by && isTested(of) && isTested(by))
        return inBoth((of as Apply).args as Args, (by as Apply).args as Args) ?? next;
    }
    return next;
  };

  return read(expression);
}
