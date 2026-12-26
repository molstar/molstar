/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Argument, MSymbol } from './symbol.js';
import type { Type } from './type.js';

type GetSymbol = (name: string) => MSymbol | undefined;

/** The kinds of values told apart, in words, with what to write for one. A kind not listed goes by its type's name. */
const Kinds: { readonly [kind: string]: readonly [words: string, example?: string] } = {
  test: ['a test', "MS.core.rel.eq([MS.ammp('auth_seq_id'), 45])"],
  number: ['a number', '5'],
  text: ['a text', "'CA'"],
  regex: ['a regular expression', "MS.re('^C')"],
  set: ['a set', 'MS.set(1, 2)'],
  list: ['a list', 'MS.list(1, 2)'],
  flags: ['flags', "MS.struct.type.bondFlags(['covalent'])"],
  selection: ['a selection', 'MS.struct.generator.all()'],
  SchemaItem: ['a row', "MS.struct.type.schemaItem({ auth_asym_id: 'A' })"],
};
const words = (kind: string) => Kinds[kind]?.[0] ?? kind;

/** What values of `type` are; none where that is not known for certain. */
function kindOf(type: Type): string | undefined {
  switch (type.kind) {
    case 'oneof':
      return type.name === 'Bool' ? 'test' : 'text';
    case 'value':
      if (type.namespace === '') return type.name === 'Number' ? 'number' : 'text';
      if (type.name === 'Regex') return 'regex';
      if (type.name === 'ElementSymbol' || type.name === 'AtomName') return 'text';
      // (the missing value stands anywhere)
      return type.name === 'Empty' ? undefined : type.name;
    case 'container':
      if (type.name === 'Fn') return type.alias === 'ElementSelectionQuery' ? 'selection' : undefined;
      return type.name.toLowerCase();
    default:
      return undefined;
  }
}

/** What `given`, an argument's value, is: a literal, or what the symbol it calls returns. */
function kindGiven(given: unknown, getSymbol: GetSymbol): string | undefined {
  if (typeof given === 'boolean') return 'test';
  if (typeof given === 'number') return 'number';
  if (typeof given === 'string') return 'text';
  if (Array.isArray(given)) return 'list';
  if (!given || typeof given !== 'object') return undefined;
  const { name, head } = given as { name?: unknown; head?: { name?: unknown } };
  if (typeof name === 'string') {
    const symbol = getSymbol(name);
    // (a bare name nothing has is a text)
    return symbol ? kindOf(symbol.type) : 'text';
  }
  const symbol = typeof head?.name === 'string' ? getSymbol(head.name) : undefined;
  return symbol && kindOf(symbol.type);
}

const Orders = new Set(['lt', 'lte', 'gr', 'gre', 'in-range'].map((n) => `core.rel.${n}`));

const same = (a: string, b: string) =>
  a === b || (a === 'flags' && b === 'number') || (a === 'number' && b === 'flags');

function accepts(type: Type, kind: string): boolean {
  if (type.kind === 'union') return type.types.some((t) => accepts(t, kind));
  // (a value of any type is still a value)
  if (type.kind === 'any-value') return kind !== 'selection';
  if (type.kind === 'variable') return accepts(type.type, kind);
  const declared = kindOf(type);
  return declared === undefined || same(declared, kind);
}

/** What the members of a set are, where all are the same. */
function kindOfMembers(given: unknown, getSymbol: GetSymbol): string | undefined {
  const { head, args } = (given ?? {}) as { head?: { name?: unknown }; args?: object };
  if (head?.name !== 'core.type.set' && head?.name !== 'structure-query.atom-set.property-set') return undefined;
  const kinds = new Set(Object.values(args ?? {}).map((v) => kindGiven(v, getSymbol)));
  return kinds.size === 1 ? [...kinds][0] : undefined;
}

/** The arguments of a call that are certainly of another type than declared, each with why and what to write. */
export function argumentTypeProblems(
  symbol: MSymbol,
  args: object,
  getSymbol: GetSymbol,
): [key: string, why: string][] {
  const problems: [string, string][] = [];
  /** The first argument of each type that several share (`rel.eq`'s two), with its kind. */
  const shared = new Map<string, { key: string; kind: string; isCall: boolean }>();
  // (texts have an order too, and a text that is a number is compared as one: `chain > "A"`)
  const isOrder = Orders.has(symbol.id);
  for (const [key, given] of Object.entries(args)) {
    const type =
      symbol.args.kind === 'list'
        ? symbol.args.type
        : (symbol.args.map as Record<string, Argument | undefined>)[key]?.type;
    if (!type) continue;
    const what = `Argument '${key}' of symbol '${symbol.id}'`;
    const kind = kindGiven(given, getSymbol);
    // (a property with several texts, `entityDescription`, is matched and joined as one)
    const isJoined = kind === 'list' && symbol.id.startsWith('core.str.') && accepts(type, 'text');
    if (kind !== undefined && !isJoined && !accepts(type, kind) && !(isOrder && kind === 'text')) {
      const of = type.kind === 'union' ? type.types[0] : type;
      const declared = kindOf(of) ?? 'a value';
      const example = Kinds[declared]?.[1];
      problems.push([key, `${what} is ${words(declared)}, not ${words(kind)}${example ? `: ${example}` : ''}.`]);
      continue;
    }
    const isSet = type.kind === 'container' && type.name === 'Set';
    const variable = isSet ? type.child : type;
    if (variable.kind !== 'variable' || !variable.isConstraint) continue;
    const compared = isSet ? kindOfMembers(given, getSymbol) : kind;
    if (compared === undefined) continue;
    const other = shared.get(variable.name);
    // (two literals are what a language makes of a word it does not know)
    const isCall = typeof given === 'object';
    if (!other) shared.set(variable.name, { key, kind: compared, isCall });
    else if (!same(other.kind, compared) && (isCall || other.isCall))
      problems.push([
        key,
        `${what} is ${words(compared)} and '${other.key}' ${words(other.kind)}: they are never the same.`,
      ]);
  }
  return problems;
}
