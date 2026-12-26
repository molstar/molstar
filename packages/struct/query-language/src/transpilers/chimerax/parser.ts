/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as B } from '../../language/builder.js';
import type { Expression } from '../../language/expression.js';
import { backwardsRange } from '../../language/residue-range.js';
import { readQueryText } from '../../language/bounds.js';
import { escapeRegExp, everySelection, invertExpr } from '../helper.js';
import type { TranspileOptions, Transpiler } from '../transpiler.js';
import { isCompared, needsComparison, nearestWord, UnknownWordError, type WordComparison } from '../words.js';
import { and, Classes, element, eq, has, hasSS, Instead, isElement, not, NotRead, or, Words } from './keywords.js';

// ChimeraX's specifications, read by its documentation ("Command-Line Target Specification"; not compared with the
// program). `#1/A:45@CA`: a lower symbol narrows what is before it, one of the same or a higher level starts another
// group that keeps the levels above. A zone (`:<5`) binds the tightest, then `~`, then `&`, then `|`.

const atoms = B.struct.generator.atomGroups;

/** What another model's atoms are in this one; what is joined with it is written without it. */
const Nothing = B.struct.generator.empty();
const merge = (...of: Expression[]) => {
  const some = of.filter((e) => e !== Nothing);
  return some.length > 1 ? B.struct.combinator.merge(some) : (some[0] ?? Nothing);
};
const both = (a: Expression, by: Expression) =>
  a === Nothing || by === Nothing ? Nothing : B.struct.modifier.intersectBy({ 0: a, by });
const invert = (e: Expression) => (e === Nothing ? B.struct.generator.all() : invertExpr(e));

const { rel, str, type } = B.core;

/** The levels, by their symbols. */
const Symbols = '#/:@';
const Tests = ['entity-test', 'chain-test', 'residue-test', 'atom-test'] as const;

/** One specification of a level: a test of its atoms, or a query where no test says it. */
interface Spec {
  readonly level: number;
  readonly test?: Expression;
  readonly query?: Expression;
  /** Another model's atoms: none here. */
  readonly none?: boolean;
  readonly children: Spec[];
}

/** An added or an own attribute's operators, as a word's comparison. */
const Compared: Readonly<Record<string, WordComparison>> = { '==': '=', '!==': '!=' };
const Relations = { '=': rel.eq, '!=': rel.neq, '>': rel.gr, '<': rel.lt, '>=': rel.gre, '<=': rel.lte };

/** The attributes that are read, by level. */
interface Attribute {
  readonly of: () => Expression;
  readonly kind: 'number' | 'text' | 'flag';
}
const number = (of: () => Expression): Attribute => ({ of, kind: 'number' });
const text = (of: () => Expression): Attribute => ({ of, kind: 'text' });
const Attributes: readonly Readonly<Record<string, Attribute>>[] = [
  { name: text(() => B.acp('modelEntryId')) },
  { chain_id: text(() => B.ammp('auth_asym_id')) },
  {
    name: text(() => B.ammp('label_comp_id')),
    number: number(() => B.ammp('auth_seq_id')),
    insertion_code: text(() => B.ammp('pdbx_PDB_ins_code')),
    num_atoms: number(() => B.struct.atomSet.atomCount()),
    is_helix: { of: () => hasSS('helix'), kind: 'flag' },
    is_strand: { of: () => hasSS('beta'), kind: 'flag' },
  },
  {
    name: text(() => B.ammp('label_atom_id')),
    bfactor: number(() => B.ammp('B_iso_or_equiv')),
    occupancy: number(() => B.ammp('occupancy')),
    serial_number: number(() => B.ammp('id')),
    alt_loc: text(() => B.ammp('label_alt_id')),
  },
];

const isPattern = (s: string) => /[*?[\]]/.test(s);
/** `C*`, `G??`, `C[AB]`, `[*]`: the pattern of a whole name. */
function patternOf(s: string): string {
  return s.replace(/\[([^\]]*)\]|([*?])|([^[*?]+|\[)/g, (_, set, wild, plain) =>
    set !== undefined
      ? `[${set.replace(/[\\\]^]/g, '\\$&')}]`
      : wild
        ? wild === '*'
          ? '.*'
          : '.'
        : escapeRegExp(plain),
  );
}
const matches = (property: Expression, patterns: readonly string[], flags = 'i') =>
  str.match([type.regex([`^(${patterns.map(patternOf).join('|')})$`, flags]), type.str([property])]);

/** Names in any case, some of them patterns. */
function namesTest(property: Expression, names: readonly string[], value: (s: string) => unknown = (s) => s) {
  const tests: Expression[] = [];
  const plain = names.filter((n) => !isPattern(n));
  if (plain.length) tests.push(has([...new Set(plain.flatMap((n) => [n.toUpperCase(), n]))].map(value), property));
  const patterns = names.filter(isPattern);
  if (patterns.length) tests.push(matches(property, patterns));
  return tests.length === 1 ? tests[0] : or(tests);
}

/** Chains by their ids: in any case, but where a structure has ids in both cases, as typed. */
function chainTest(ids: readonly string[]): Expression {
  const chain = B.ammp('auth_asym_id');
  const other = [...new Set(ids.flatMap((i) => [i.toUpperCase(), i.toLowerCase()]))].filter((i) => !ids.includes(i));
  const typed = has(ids, chain);
  if (!other.length) return typed;
  const some = (letters: string) =>
    rel.gr([B.struct.atomSet.countQuery([atoms({ 'chain-test': str.match([type.regex([letters]), chain]) })]), 0]);
  return or([typed, and([has(other, chain), not([and([some('[A-Z]'), some('[a-z]')])])])]);
}

class Reader {
  private at = 0;
  /** The numbers of the models a text names. */
  private readonly named = new Set<number>();
  /** Those that each zone's reference names. */
  private readonly zones: ReadonlySet<number>[] = [];

  constructor(
    private readonly source: string,
    private readonly options: TranspileOptions,
  ) {}

  read(): Expression {
    this.space();
    const found = this.or();
    this.space();
    if (this.at < this.source.length) throw this.left();
    for (const zone of this.zones) {
      const other = zone.size && [...this.named].find((n) => !zone.has(n));
      if (other)
        throw new Error(
          `a distance between two structures is not measured here: the zone is around #${[...zone].join(',')}, and #${other} is another`,
        );
    }
    return found;
  }

  // --- combinations --------------------------------------------------------------------------------------------------

  private or(): Expression {
    const parts = [this.and()];
    while (this.take(/\s*\|\s*/y)) parts.push(this.and());
    return parts.length === 1 ? parts[0] : merge(...parts);
  }

  private and(): Expression {
    const parts = [this.not()];
    while (this.take(/\s*&\s*/y)) parts.push(this.not());
    return parts.includes(Nothing) ? Nothing : everySelection(parts);
  }

  private not(): Expression {
    if (this.take(/~\s*/y)) return invert(this.not());
    const before = new Set(this.named);
    this.named.clear();
    let found = this.one();
    for (let zone: RegExpExecArray | undefined; (zone = this.take(/\s*([#/:@])([<>])\s*/y)); ) {
      const distance = this.take(/(\d+(?:\.\d*)?|\.\d+)(?![\w.])/y);
      if (!distance) throw this.error(`'${zone[1]}${zone[2]}' needs a distance in Å: ligand ${zone[1]}${zone[2]}5`);
      this.zones.push(new Set(this.named));
      const within = this.within(found, zone[1], +distance[1]);
      found = zone[2] === '<' ? within : invert(within);
    }
    for (const n of before) this.named.add(n);
    return found;
  }

  /** What is within a distance of a selection, with the selection. */
  private within(of: Expression, symbol: string, radius: number): Expression {
    if (symbol === '#') throw this.error('a zone of whole models is not read here: write :<5, /<5 or @<5');
    if (of === Nothing) return of;
    const near = B.struct.modifier.includeSurroundings({ 0: of, radius, 'as-whole-residues': symbol === ':' });
    return symbol === '/' ? B.struct.modifier.expandProperty({ 0: near, property: B.ammp('chainKey') }) : near;
  }

  private one(): Expression {
    const open = this.at;
    if (this.take(/\(\s*/y)) {
      const found = this.or();
      this.space();
      if (!this.take(/\)/y)) throw this.at < this.source.length ? this.left() : this.error("a ')' is missing", open);
      return found;
    }
    const c = this.source[this.at];
    if (c === undefined) throw this.error("the selection ends too early: it reads like '/A:45-60 & ~@CA'");
    if (Symbols.includes(c)) return this.group();
    if (c === '=') throw this.error('bonds are not selected: leave out the =');
    return this.word();
  }

  // --- words ---------------------------------------------------------------------------------------------------------

  private word(): Expression {
    const at = this.at;
    const word = this.take(/[A-Za-z0-9_]+(?:-[A-Za-z0-9_]+)*(?:[+-](?![A-Za-z0-9_]))?/y)?.[0];
    if (!word) throw this.left();
    const lower = word.toLowerCase();
    const after = this.source.slice(this.at);
    // `A:45`: an address, or a chain without its symbol
    if (/^:-?\d/.test(after) && word.length <= 4 && !Object.hasOwn(Classes, lower))
      throw this.error(`a chain is written with /: /${word}${/^:[-\w]+/.exec(after)![0]}`, at);
    if (isElement(word)) return element(word);
    if (Object.hasOwn(Classes, lower)) return Classes[lower]();
    if (lower === 'sel' || lower === 'sel-residues') {
      const selection = this.options.selection?.();
      if (!selection) throw this.error('`sel` is the selection of a viewer: there is none here', at);
      return lower === 'sel' ? selection : B.struct.modifier.wholeResidues([selection]);
    }
    const { words } = this.options;
    const added = words?.get(word);
    if (added?.select) return added.select();
    if (added?.compare) throw needsComparison(`::${word}`);
    if (Object.hasOwn(NotRead, lower)) throw this.unknown(word, at);
    const named = this.options.resolveName?.(word);
    if (named) return named;
    throw this.unknown(word, at);
  }

  private unknown(word: string, at: number): Error {
    const lower = word.toLowerCase();
    if (Object.hasOwn(NotRead, lower)) return this.error(`\`${lower}\` is not read here. ${NotRead[lower]}`, at);
    if (Object.hasOwn(Instead, lower))
      return this.error(`'${word}' is not a word of ChimeraX: write ${Instead[lower]}`, at);
    const symbol = lower[0].toUpperCase() + lower.slice(1);
    if (isElement(symbol))
      return this.error(`an element is spelled ${symbol}; a chain is /${word}, an atom @${word}`, at);
    if (/^-?\d+$/.test(word)) return this.error(`a residue's number is written :${word}, a model's #${word}`, at);
    if (/^[A-Z][a-z]?(\d[+-]?|[+-]|ar|pl|ac)$/.test(word))
      return this.error(`\`${word}\` is an atom type, which is not assigned here: write atom names, @CG,CD1`, at);
    if (/^([A-Z]{3}|D[ACGT])$/.test(word)) return this.error(`a residue's name is written :${word}`, at);
    if (isCompared(this.source, word) && !this.options.words?.get(word)) {
      return new UnknownWordError(`a residue's value is written ::${word}, and nothing has it`, word, true);
    }
    const near = nearestWord(word, Words, this.options.words);
    return new UnknownWordError(
      `'${word}' is not a word of ChimeraX.${near ? ` Did you mean '${near}'?` : " A selection reads like '/A:45-60 & ~@CA'"}`,
      word,
      false,
    );
  }

  // --- #1/A:45@CA ----------------------------------------------------------------------------------------------------

  private group(): Expression {
    const root: Spec = { level: -1, children: [] };
    const path = [root];
    let compared = false;
    for (let start = this.at; ; start = this.at) {
      const symbol = this.take(/\s*([#/:@])(?![<>])/y)?.[1];
      if (!symbol) break;
      const level = Symbols.indexOf(symbol);
      const attribute = this.source[this.at] === symbol;
      if (attribute) this.at++;
      // `:asn::num_atoms>5`: whether it narrows or adds is not said, so neither is guessed
      if ((attribute || compared) && path.at(-1)!.level === level) {
        const [before, after] = [this.source.slice(0, start), this.source.slice(start)].map((x) => x.trim());
        throw this.error(`write a value apart from what it narrows: ${before} & ${after}`, start);
      }
      const spec: Spec = {
        level,
        ...(attribute ? this.attribute(level, symbol) : level ? { test: this.values(level) } : this.models()),
        children: [],
      };
      compared = attribute;
      while (path.at(-1)!.level >= level) path.pop();
      path.at(-1)!.children.push(spec);
      path.push(spec);
    }
    const found: Expression[] = [];
    const walk = (spec: Spec, above: readonly Spec[]) => {
      const all = spec === root ? above : [...above, spec];
      if (spec.children.length) for (const c of spec.children) walk(c, all);
      else found.push(allOf(all));
    };
    walk(root, []);
    return found.length === 1 ? found[0] : merge(...found);
  }

  private values(level: number): Expression | undefined {
    const items: string[] = [];
    const item = [
      /(?:\*|\d+(?:-(?:\d+|end|\*))?)/y,
      /(?:\*|[A-Za-z0-9]+(?:-[A-Za-z0-9]+)?)/y,
      /(?:(?:-?\d+|start|\*)-(?:-?\d+|end|\*)(?![\w-])|-(?=\d)[\w]+|(?:[\w*?']|\[[^\]]*\])+)/iy,
      /(?:[\w*?'"]|\[[^\]]*\])+/y,
    ][level];
    do {
      const v = this.take(item)?.[0];
      if (!v) {
        const example = ['', '/A,B', ':45-60', '@CA,CB'][level];
        throw this.error(`'${Symbols[level]}' needs ${['', 'a chain', 'a residue', 'an atom'][level]}: ${example}`);
      }
      items.push(v);
    } while (this.take(/,\s*/y));
    const rest = this.source.slice(this.at);
    if (/^\+/.test(rest)) throw this.error(`values are listed with commas: ${Symbols[level]}${items.join(',')},…`);
    if (/^-/.test(rest)) throw this.error('a range is of numbers: :45-60');
    if (items.includes('*')) return undefined;
    if (level === 1) return chainTest(items.flatMap((i) => this.chains(i)));
    if (level === 2) return this.residues(items);
    return namesTest(B.ammp('label_atom_id'), items, B.atomName);
  }

  private chains(item: string): string[] {
    const range = /^(.+)-(.+)$/.exec(item);
    if (!range) return [item];
    const [, from, to] = range;
    if (!/^([A-Z]-[A-Z]|[a-z]-[a-z]|\d-\d)$/.test(item))
      throw this.error('a range of chains is of single letters: /A-C');
    if (to < from) throw backwardsRange(from, to, '-');
    const [a, b] = [from.charCodeAt(0), to.charCodeAt(0)];
    return Array.from({ length: b - a + 1 }, (_, i) => String.fromCharCode(a + i));
  }

  private residues(items: readonly string[]): Expression {
    const seq = B.ammp('auth_seq_id');
    const tests: Expression[] = [];
    const numbers: number[] = [];
    const names: string[] = [];
    for (const i of items) {
      const range = /^(-?\d+|start|\*)-(-?\d+|end|\*)$/i.exec(i);
      const one = /^(-?\d+)([A-Za-z]?)$/.exec(i);
      if (range) {
        const [from, to] = [range[1], range[2]].map((x) => (/\d/.test(x) ? +x : undefined));
        if (from !== undefined && to !== undefined && to < from) throw backwardsRange(from, to, '-');
        if (from === undefined && to === undefined) tests.push(eq(1, 1));
        else if (from === undefined) tests.push(rel.lte([seq, to!]));
        else tests.push(to === undefined ? rel.gre([seq, from]) : rel.inRange([seq, from, to]));
      } else if (one && !one[2]) numbers.push(+one[1]);
      else if (/^-/.test(i)) throw this.error(`'${i}' is not a residue: :45, :45-60 or :HIS`);
      else {
        // `:52A`: the insertion code, and a residue of that name
        if (one) tests.push(and([eq(seq, +one[1]), eq(B.ammp('pdbx_PDB_ins_code'), one[2].toUpperCase())]));
        names.push(i);
      }
    }
    if (numbers.length) tests.unshift(has(numbers, seq));
    if (names.length) tests.push(namesTest(B.ammp('label_comp_id'), names));
    return tests.length === 1 ? tests[0] : or(tests);
  }

  /** `#1`, `#1,3-5`, `#1.2-end`: this structure or none; the second level is one of the models it was made of. */
  private models(): Pick<Spec, 'test' | 'none'> {
    const start = this.at - 1;
    const { models } = this.options;
    if (this.take(/!/y)) throw this.error('`#!` is not read here: write #1', start);
    const level = (): { from: number; to: number }[] => {
      const out: { from: number; to: number }[] = [];
      do {
        const v = this.take(/(?:\*|(\d+|start|\*)-(\d+|end|\*)|\d+)(?![\w])/y);
        if (!v) throw this.error("'#' needs a model's number: #1");
        const [from, to] = v[1] ? [v[1], v[2]] : [v[0], v[0]];
        out.push({ from: /\d/.test(from) ? +from : 1, to: /\d/.test(to) ? +to : Number.POSITIVE_INFINITY });
        if (out.at(-1)!.to < out.at(-1)!.from) throw backwardsRange(from, to, '-');
      } while (this.take(/,\s*/y));
      return out;
    };
    const top = level();
    const sub = this.take(/\./y) ? level() : undefined;
    if (this.take(/\./y)) throw this.error('a third level of models is not read here: write #1.2', start);
    if (!models) throw this.error('`#1` is a model of a viewer: there is none here', start);
    const isIn = (n: number, list: readonly { from: number; to: number }[]) =>
      list.some((r) => n >= r.from && n <= r.to);
    const open = models.list.map((m) => `#${m.number} ${m.name}`).join(', ');
    for (const { from, to } of top)
      if (from === to && !models.list.some((m) => m.number === from))
        throw this.error(`there is no model #${from}: ${open ? `there is ${open}` : 'nothing is loaded'}`, start);
    const chosen = models.list.filter((m) => isIn(m.number, top));
    for (const m of chosen) this.named.add(m.number);
    if (sub && chosen.length) {
      const has = chosen.filter((m) => m.submodels.size > 1 || m.areStructures);
      const one = chosen.find((m) => m.submodels.size === 1 && (m.of ?? 1) > 1);
      if (!has.length && one) {
        const [n, apart] = [
          one.number,
          models.apart ? `: ${models.apart} opens each as #${one.number}.1, #${one.number}.2` : '',
        ];
        throw this.error(`#${n} shows one of its ${one.of} models${apart}`, start);
      }
      if (!has.length)
        throw this.error(`#${chosen[0].number} has no models in it; a surface or a map has no number here`, start);
      for (const { from, to } of sub)
        if (from === to && !has.some((m) => m.submodels.has(from))) {
          const [{ number, submodels }] = has;
          const all = [...submodels].sort((x, y) => x - y);
          // (some of them may be gone)
          const isWhole = all.length > 1 && all.at(-1)! - all[0] === all.length - 1;
          const said = isWhole ? `${all[0]} to ${all.at(-1)}` : all.join(', ');
          throw this.error(`there is no model #${number}.${from}: #${number} has ${said}`, start);
        }
    }
    if (!chosen.some((m) => m.number === models.current)) return { none: true };
    if (!sub) return {};
    if (models.submodel !== undefined) return isIn(models.submodel, sub) ? {} : { none: true };
    const index = B.acp('modelIndex');
    const test = or(
      sub.map((r) => (Number.isFinite(r.to) ? rel.inRange([index, r.from, r.to]) : rel.gre([index, r.from]))),
    );
    return { test };
  }

  // --- attributes ----------------------------------------------------------------------------------------------------

  private attribute(level: number, symbol: string): Pick<Spec, 'test' | 'query'> {
    const at = this.at;
    const sign = symbol + symbol;
    if (this.take(/\^/y)) throw this.error(`\`${sign}^\` is not read here`, at);
    const name = this.take(/[A-Za-z_]\w*/y)?.[0];
    if (!name) throw this.error(`'${sign}' needs an attribute: ${sign}${Object.keys(Attributes[level])[0]}`, at);
    const op = this.take(/\s*(!==|==|!=|>=|<=|=|>|<)\s*/y)?.[1];
    const quoted = op && this.take(/"([^"]*)"|'([^']*)'/y);
    const value = quoted ? (quoted[1] ?? quoted[2]) : op && this.take(/(?:[^\s&|~()#:@/,<>=[\]]|\[[^\]]*\])+/y)?.[0];
    if (op && value === undefined) throw this.error(`'${sign}${name}${op}' needs a value`, at);
    const own = Object.hasOwn(Attributes[level], name) ? Attributes[level][name] : undefined;
    if (!own) return { query: this.addedValue(level, sign, name, op, value, at) };
    if (own.kind === 'flag') {
      if (op && !(/^(!?==?)$/.test(op) && /^(true|false)$/i.test(value!)))
        throw this.error(`\`${name}\` is true or false: ${sign}${name}`, at);
      const wanted = !op || op.startsWith('!') !== (value!.toLowerCase() === 'true');
      return { test: wanted ? own.of() : not([own.of()]) };
    }
    if (!op) throw this.error(`compare it: ${sign}${name}${own.kind === 'number' ? '>30' : '="A"'}`, at);
    if (own.kind === 'number') {
      if (!/^[-+]?(\d+(?:\.\d*)?|\.\d+)$/.test(value!)) throw this.error(`\`${name}\` is a number, not '${value}'`, at);
      const test = Relations[(Compared[op] ?? op) as WordComparison]([own.of(), +value!]);
      if (name !== 'num_atoms') return { test };
      return {
        query: B.struct.filter.pick({ 0: atoms({ 'group-by': B.ammp('residueKey') }), test }),
      };
    }
    if (!/=/.test(op) || /[<>]/.test(op)) throw this.error(`\`${name}\` is text: compare it with = or !=`, at);
    // `==` minds the case; a pattern is one only where it is not quoted
    const wild = !quoted && isPattern(value!);
    const exact = op.endsWith('==');
    const test =
      exact && !wild
        ? eq(type.str([own.of()]), value!)
        : wild
          ? matches(own.of(), [value!], exact ? '' : 'i')
          : matches(own.of(), [escaped(value!)]);
    return { test: op.startsWith('!') ? not([test]) : test };
  }

  private addedValue(
    level: number,
    sign: string,
    name: string,
    op: string | undefined,
    value: string | undefined,
    at: number,
  ) {
    const added = level >= 2 ? this.options.words?.get(name) : undefined;
    if (added && !op && added.select) return added.select();
    if (added?.compare) {
      if (!op) throw needsComparison(sign + name);
      return added.compare((Compared[op] ?? op) as WordComparison, [value!]);
    }
    const read = Object.keys(Attributes[level]).map((a) => sign + a);
    const message = `\`${sign}${name}\` is not read here; these are: ${read.join(', ')}`;
    if (level < 2) throw this.error(message, at);
    throw new UnknownWordError(message, name, !!op);
  }

  // --- the text ------------------------------------------------------------------------------------------------------

  /** What a sticky pattern matches here, passed over. */
  private take(re: RegExp): RegExpExecArray | undefined {
    re.lastIndex = this.at;
    const m = re.exec(this.source);
    if (!m) return undefined;
    this.at = re.lastIndex;
    return m;
  }

  private space() {
    this.take(/\s*/y);
  }

  /** An error at a place, said as the other languages' parsers do. */
  private error(message: string, at = this.at): Error {
    const before = this.source.slice(0, at).split('\n');
    return new Error(`${message} (line ${before.length} column ${before.at(-1)!.length + 1})`);
  }

  /** What is left where nothing more is due. */
  private left(): Error {
    const rest = this.source.slice(this.at).trimStart();
    const shown = rest.length > 24 ? `${rest.slice(0, 24)}…` : rest;
    const word = /^[a-z]+/i.exec(rest)?.[0].toLowerCase();
    if (word === 'and' || word === 'or' || word === 'not')
      return this.error(`'${word}' is written ${Instead[word]} in ChimeraX`);
    if (rest.startsWith(')')) return this.error("there is no '(' for this ')'");
    if (/^[#/:@~(\w]/.test(rest) && this.at > 0)
      return this.error(
        `cannot read '${shown}' after '${this.source.slice(0, this.at).trim()}': join the two with & or |`,
      );
    return this.error(`cannot read '${shown}'`);
  }
}

/** A quoted value as a pattern of itself. */
const escaped = (value: string) => value.replace(/[*?[]/g, '[$&]');

/** The atoms that every level of a path has. */
function allOf(path: readonly Spec[]): Expression {
  if (path.some((s) => s.none)) return Nothing;
  const tests: Record<string, Expression> = {};
  for (const { level, test } of path) if (test) tests[Tests[level]] = test;
  const queries = path.flatMap((s) => (s.query ? [s.query] : []));
  if (!queries.length) return atoms(tests);
  const first = Object.keys(tests).length ? atoms(tests) : queries.shift()!;
  return queries.reduce(both, first);
}

export const transpiler: Transpiler = (source, options = {}) =>
  readQueryText(
    source,
    () => new Reader(source, options).read(),
    (e) => e,
  );
