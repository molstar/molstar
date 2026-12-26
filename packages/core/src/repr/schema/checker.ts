/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The checker validation runs on (_spec/schema.md "Validation"): a node against its kind (its parent rule, its id, its
// params, its args, its children), a value against its param type, each issue reported at its path and address. Ids
// are local: unique among siblings. A slot's node is checked against the language the slot names, looked up when it is
// met, so languages that embed each other validate each other with no import between them. Definitions, uses and holes
// are validate-defs.ts's, called where a node or a value is one.

import {
  type CategoryColumn,
  type Column,
  columnMisfit,
  columnType,
  columnValues,
  IdPattern,
  integerId,
  type Issue,
  issueOf,
  isColumn,
  isNode,
  isRecord,
  kindNamespace,
  type Node,
  own,
  parseAddress,
  printAddress,
  TreeIssues,
  type Value,
} from '../tree/index.js';
import { isRelativeWord, quantityText, readQuantity } from '../tree/atoms.js';
import { isPastExact } from '../tree/ids.js';
import { isAddressAtom, isBytes, isQuantity, isSym, type Quantity } from '../tree/values.js';
import { addressValue, type DefResolver } from './definitions.js';
import { type Code, SchemaIssues } from './issues.js';
import type { ColumnSpec, DataSpec, Fields, KindSpec, Language, ParamType, TableSpec, UnitsHook } from './language.js';
import { isPatchLanguage, slotLanguage } from './ops.js';
import { columnHint, quoted, refHint, typeName, unknownName } from './type-names.js';
import { type Body, type DefsChecker, defsChecker } from './validate-defs.js';

export interface ValidateOptions {
  /** The languages slots may name, resolved late; the validated language itself is always known. */
  readonly languages?: (id: string) => Language | undefined;
  /** Stop after this many issues (default 100). */
  readonly maxIssues?: number;
  /** The tie to a units table; without it a number slot takes no quantity string. */
  readonly units?: UnitsHook;
  /**
   * Finds definitions outside the tree by address (a library's), for a use the tree holds no def for; absent: the
   * tree's defs only (_spec/schema.md "Definitions").
   */
  readonly resolve?: DefResolver;
}

class Limit extends Error {}

/** A param key in a namespace other than the language's (`ext:bundle`): an extension's, carried unchecked. */
export const foreignKey = (lang: string, key: unknown): boolean =>
  typeof key === 'string' && !!kindNamespace(key) && kindNamespace(key) !== lang;

/**
 * Whether a node's undeclared params are kept: its kind's `extensionParam` in a foreign namespace (an extension's), or
 * its `fallbackParam` given (a type this reader may lack, a newer built-in's).
 */
export const extensionNode = (lang: string, spec: KindSpec, n: Node): boolean =>
  (!!spec.extensionParam && foreignKey(lang, n.params?.[spec.extensionParam])) ||
  (!!spec.fallbackParam && n.params?.[spec.fallbackParam] !== undefined);

const infinite = (x: number) => x === Number.POSITIVE_INFINITY || x === Number.NEGATIVE_INFINITY;

/** The length of a table's column: a column's or a list's; undefined for anything else. */
function lengthOf(v: Value): number | undefined {
  if (isColumn(v)) return v.length;
  return Array.isArray(v) ? v.length : undefined;
}

export function checker(language: Language | undefined, options: ValidateOptions) {
  const issues: Issue[] = [];
  const max = options.maxIssues ?? 100;
  const path: (string | number)[] = [];
  /** The address of the node being checked, or undefined where it has none (a node without an id, a slot). */
  let address: string[] | undefined;

  const report = (
    code: Code | 'repr.tree.address.relative' | 'repr.patch.op',
    message: string,
    hint?: string,
    ...at: (string | number)[]
  ) => {
    if (issues.length === max) {
      issues.push({ code: 'repr.schema.limit_exceeded', severity: 'warning', message: `Stopped after ${max} issues` });
      throw new Limit();
    }
    const issue: { -readonly [K in keyof Issue]: Issue[K] } = {
      code,
      // a malformed override address is the patch work's code, an error there (_spec/definitions.md "The surface")
      severity:
        code === 'repr.patch.op'
          ? 'error'
          : code === 'repr.tree.address.relative'
            ? issueOf(TreeIssues, code, message).severity
            : SchemaIssues.codes[code].severity,
      message,
      path: [...path, ...at],
    };
    if (hint) issue.hint = hint;
    if (address) issue.address = printAddress(address);
    issues.push(issue);
  };
  const resolve = (id: string) => slotLanguage(id, language, options.languages);
  const list = (names: readonly string[]) => names.slice(0, 20).join(', ') + (names.length > 20 ? ', …' : '');
  /**
   * The value being read is a list's item (a union's members read it as one): its numbers are finite unless their type
   * says `infinite`. Set by a list per item, taken and cleared by `value` on entry.
   */
  let listItem = false;
  /** How many long integers the reading so far would make their nearest number: a measured slot counts each it takes. */
  let rounded = 0;
  /** What unions made of a value that rounds in one of them, by value and type, while the outermost is read. */
  let unions = 0;
  let known: Map<object, Map<ParamType, number>> | undefined;
  /** The tree validated (a use's def is found in it), the language of the node being checked, the body it is in. */
  let tree: Node | undefined;
  let current: Language | undefined;
  let body: Body | undefined;
  /** In a use's overrides' values: the instance's root (the use's address; undefined for a use with none). */
  let instance: { readonly root: readonly string[] | undefined } | undefined;
  /** In a patch's ops (a patch language's node and what it embeds): a relative ref there is from the node an op writes. */
  let inOps = false;
  const defsOf = new Map<Language, DefsChecker>();
  const defs = (lang: Language | undefined): DefsChecker | undefined => {
    if (!lang?.definitions) return undefined;
    let d = defsOf.get(lang);
    if (!d) defsOf.set(lang, (d = defsChecker(ctx, lang, lang.definitions)));
    return d;
  };

  function node(lang: Language, n: Node, parent: string | undefined, at: string[] | undefined) {
    const outer = address;
    const outerLang = current;
    const outerOps = inOps;
    address = at;
    current = lang;
    inOps ||= isPatchLanguage(lang);
    try {
      nodeIn(lang, n, parent);
    } finally {
      address = outer;
      current = outerLang;
      inOps = outerOps;
    }
  }

  function nodeIn(lang: Language, n: Node, parent: string | undefined) {
    const spec = own(lang.kinds, n.kind);
    const d = defs(lang);
    // a use is read as its def root's kind (_spec/schema.md "Definitions"): its checks are its own
    if (d && spec && n.kind === lang.definitions!.use) return d.use(n, parent, spec);
    if (!spec) {
      // an extension's kind (_spec/schema.md "Validation"): kept, reported, its params skipped; its children are the
      // language's, checked with no parent rule (what may sit under it is the extension's)
      if (kindNamespace(n.kind) !== undefined && kindNamespace(n.kind) !== lang.id)
        report('repr.schema.kind.extension', 'A kind of an extension this reader lacks', undefined, 'kind');
      else {
        const kinds = Object.keys(lang.kinds);
        report('repr.schema.kind.unknown', unknownName(n.kind, `a kind of ${lang.id}`, kinds), list(kinds), 'kind');
      }
      children(lang, n, undefined);
      return;
    }
    parentRule(n.kind, spec, parent);
    if (spec.data) {
      if (n.id !== undefined || n.children)
        report('repr.schema.args.shape', `${n.kind} is a data form: values, no id or children`, undefined);
    } else if (n.id !== undefined) {
      if (spec.ids === 'forbidden') report('repr.schema.id.forbidden', `${n.kind} takes no id`, undefined, 'id');
    } else if (spec.ids === 'required') report('repr.schema.id.missing', `${n.kind} needs an id`);
    if (n.args && !spec.data)
      report('repr.schema.args.shape', `${n.kind} takes no positional values`, undefined, 'args');
    // a def's body root carries `exposes` whatever its kind declares, read by its role; with a record kind, a def's
    // `parameters` are read by their role alone too (either spelling, one issue when malformed)
    const bodyRoot = !!d && body?.root === n;
    const ds = lang.definitions;
    const byRole = ds?.recordKind !== undefined && n.kind === ds.def;
    const role =
      bodyRoot || byRole
        ? [...(bodyRoot ? [ds!.keys.exposes] : []), ...(byRole ? [ds!.keys.parameters] : [])]
        : undefined;
    path.push('params');
    fields(spec.params ?? {}, n.params ?? {}, 'param', lang.id, extensionNode(lang.id, spec, n), role);
    path.pop();
    if (bodyRoot) d!.exposes(n);
    if (spec.data) args(spec.data, n.args ?? []);
    if (d && n.kind === lang.definitions!.def) return d.def(n);
    children(lang, n, n.kind);
  }

  function parentRule(kind: string, spec: KindSpec, parent: string | undefined) {
    if (parent !== undefined && !spec.parents.includes(parent)) {
      const where = spec.parents.length ? `under ${list(spec.parents)}` : 'only at the root';
      report('repr.schema.parent.invalid', `${kind} may not sit under ${parent}`, `${kind} sits ${where}`, 'kind');
    }
  }

  /** Runs `f` at a place in the tree, its step path and address (where `validateChanges` starts each check). */
  function at(prefix: readonly (string | number)[], where: readonly string[] | undefined, f: () => void) {
    const outer = address;
    const saved = path.length;
    path.push(...prefix);
    address = where ? [...where] : undefined;
    try {
      f();
    } finally {
      address = outer;
      path.length = saved;
    }
  }

  function children(lang: Language, n: Node, parent: string | undefined) {
    if (!n.children) return;
    path.push('children');
    // ids are local: unique among siblings, so a node's address (its ids from the root) is unique
    const seen = new Set<string>();
    for (let i = 0; i < n.children.length; i++) {
      path.push(i);
      const child = n.children[i];
      const id = child.id;
      if (id !== undefined) {
        if (seen.has(id)) report('repr.schema.id.duplicate', 'An earlier sibling has the same id', undefined, 'id');
        seen.add(id);
      }
      const childAddress = address && id !== undefined && IdPattern.test(id) ? [...address, id] : undefined;
      node(lang, child, parent, childAddress);
      path.pop();
    }
    path.pop();
  }

  function args(d: DataSpec, values: readonly Value[]) {
    const min = d.min ?? d.args.filter((a) => a.required).length;
    const max = d.max ?? d.args.length;
    const names = d.args.map((a) => a.name).join(' ') + (d.rest ? ' …' : '');
    if (values.length < min || values.length > max)
      report('repr.schema.args.count', `Expected ${min} to ${max} positional values`, names, 'args');
    path.push('args');
    for (let i = 0; i < Math.min(values.length, max); i++) {
      if (i >= d.args.length && !d.rest) break;
      const spec = d.args[Math.min(i, d.args.length - 1)];
      path.push(i);
      value(spec, values[i]);
      path.pop();
    }
    path.pop();
  }

  /**
   * `lang`: a node's params, where a key in a foreign namespace is an extension's, carried unchecked; `open`: the node
   * is an extension's (`KindSpec.extensionParam`), so every undeclared param is; `role`: a key of definitions read by
   * its role (validate-defs.ts), skipped here.
   */
  function fields(
    specs: Fields,
    values: Readonly<Record<string, Value>>,
    what: 'param' | 'field' | 'column',
    lang?: string,
    open = false,
    role?: readonly string[],
  ) {
    for (const key of Object.keys(values)) {
      if (values[key] === undefined || role?.includes(key)) continue;
      if (!own(specs, key)) {
        if (lang !== undefined && (open || foreignKey(lang, key))) continue;
        // a table's extra columns are its custom fields, checked by `table`
        if (what === 'column') continue;
        const names = Object.keys(specs);
        report('repr.schema.param.unknown', unknownName(key, `a ${what} it has`, names), list(names) || 'none', key);
      }
    }
    for (const [key, spec] of Object.entries(specs)) {
      if (role?.includes(key)) continue;
      const v = own(values, key);
      if (v === undefined) {
        if (spec.required) report('repr.schema.param.missing', `The ${what} "${key}" is required`, spec.doc, key);
        continue;
      }
      path.push(key);
      value(spec, v);
      path.pop();
    }
  }

  /** Reports and returns whether `v` is of type `t`. */
  function value(t: ParamType, v: Value): boolean {
    const item = listItem;
    listItem = false;
    const wrong = () => (report('repr.schema.param.type', `Expected ${typeName(t)}`, undefined), false);
    // a hole, `(<param> <name>)`, where a value goes (_spec/schema.md "Parameters inside a body")
    const d = defs(current);
    if (d && isNode(v) && v.kind === current!.definitions!.param) return d.hole(t, v);
    switch (t.type) {
      case 'any':
        if (d) d.scan(v);
        // an untyped value held at an address is link integrity's: only content with no address is read here
        else if (!address && !inOps) holderScan(v);
        return true;
      case 'string':
      case 'symbol': {
        // a symbol in a string slot is its name, a quantity its printing; a string in a symbol slot is a symbol: the
        // value normalization writes is checked
        const text =
          typeof v === 'string'
            ? v
            : isSym(v)
              ? v.name
              : isQuantity(v) && t.type === 'string'
                ? quantityText(v.value, v.unit)
                : // `.` and `..` read as address atoms under `typed`: their text, as normalization writes it
                  isAddressAtom(v) && (v.text === '.' || v.text === '..')
                  ? v.text
                  : undefined;
        if (text === undefined) {
          const hint = typeof v === 'bigint' ? 'quote it to write it as text' : undefined;
          return report('repr.schema.param.type', `Expected ${typeName(t)}`, hint), false;
        }
        if (t.enum && !t.enum.includes(text))
          return report('repr.schema.param.enum', unknownName(text, 'an allowed value', t.enum), list(t.enum)), false;
        if (t.pattern !== undefined && !pattern(t.pattern).test(text))
          return report('repr.schema.param.pattern', `Does not match ${t.pattern}`), false;
        return true;
      }
      case 'quantity':
        if (!isQuantity(v)) return wrong();
        return t.unit === undefined || accepts(v, t.unit);
      case 'bytes':
        if (!isBytes(v)) return wrong();
        return inRange(v.data.length, 0, t['max-length'], 'length');
      case 'number':
      case 'integer': {
        const finite = item && !t.infinite;
        if (isQuantity(v)) return quantityIn(t, v, finite);
        if (typeof v === 'string') {
          // a quantity string in a slot with a unit is the quantity normalization makes of it (the unit grammar)
          const q = t.unit !== undefined ? readQuantity(v) : undefined;
          return q ? quantityIn(t, q, finite) : quantity(t, v, finite);
        }
        if (t.type === 'integer') {
          if (typeof v === 'bigint' ? !t.long && !isPastExact(v) : !Number.isInteger(v)) return wrong();
          if (t.long) return longInteger(t, v as number | bigint);
          if (typeof v === 'bigint') return tooLarge();
        }
        // a measured value: a bigint is its nearest number, as normalization writes it
        if (typeof v === 'bigint') {
          if (isPastExact(v)) rounded++;
          v = Number(v);
        }
        if (typeof v !== 'number') return wrong();
        // a list's item is finite unless its type takes the infinities (NaN is the range's)
        if (finite && infinite(v)) return notFinite();
        return inRange(v, t.min, t.max, 'value');
      }
      case 'boolean':
        return typeof v === 'boolean' || wrong();
      case 'list': {
        if (!Array.isArray(v)) return wrong();
        let ok = inRange(v.length, t['min-length'], t['max-length'], 'length');
        for (let i = 0; i < v.length; i++) {
          path.push(i);
          listItem = true;
          ok = value(t.of, v[i]) && ok;
          path.pop();
        }
        return ok;
      }
      case 'record':
        if (!isRecord(v)) return wrong();
        fields(t.fields, v, 'field');
        return true;
      case 'map': {
        if (!isRecord(v)) return wrong();
        let keys = 0;
        if (t['max-keys'] !== undefined) for (const key in v) if (Object.hasOwn(v, key)) keys++;
        let ok = inRange(keys, 0, t['max-keys'], 'key count');
        for (const key in v) {
          if (!Object.hasOwn(v, key)) continue;
          path.push(key);
          ok = value(t.of, v[key]) && ok;
          path.pop();
        }
        return ok;
      }
      case 'union': {
        // its members read the value as it came: a list's item stays one
        const member = (m: ParamType) => ((listItem = item), value(m, v));
        // a node is read by the member that takes its kind, its issues its own
        if (isNode(v) && t.of.some((m) => m.type === 'node')) {
          const kind = kindOf(v);
          // a use whose def is found nowhere has no kind to read: its first slot checks it (and says why)
          const m =
            kind === undefined
              ? t.of.find((x): x is Extract<ParamType, { type: 'node' }> => x.type === 'node')
              : unionNodeMember(t.of, kind, resolve);
          if (m) return member(m);
          const kinds = t.of.flatMap((x) => (x.type === 'node' ? (x.kinds ?? []) : []));
          if (kinds.length && !t.of.some((x) => x.type === 'node' && !x.kinds))
            return report('repr.schema.slot.kind', 'Not a kind this slot takes', list(kinds)), false;
        }
        // a member it fits, checked quietly; else one issue for the union
        const n = leastRounded(t, v, item);
        if (n !== undefined) {
          rounded += n;
          return true;
        }
        // a string where a reference is taken: what a reference's spelling says helps more than "fits no member"
        const ref = typeof v === 'string' ? t.of.find((m) => m.type === 'ref') : undefined;
        if (ref) return member(ref);
        return wrong();
      }
      case 'ref': {
        // an address atom is an address by construction; never a bare id
        if (isAddressAtom(v))
          return t.in === undefined
            ? refPlace(v)
            : (report('repr.schema.ref.address', 'Expected an id', refHint(t)), false);
        // a bare id may be read as a symbol (the `typed` dialect): its name, as normalization writes it
        const r = t.in !== undefined && isSym(v) ? v.name : v;
        if (typeof r !== 'string') return wrong();
        // the spelling only: what it names is a resolve pass's
        const isAddress = (x: string) =>
          (x.startsWith('/') || isRelativeWord(x)) && parseAddress(x, { relative: true }).pattern !== undefined;
        if (t.in !== undefined ? IdPattern.test(r) : isAddress(r)) return t.in !== undefined || refPlace(v);
        const message = `${quoted(r)} is not ${t.in !== undefined ? 'an id' : 'an address'}`;
        return report('repr.schema.ref.address', message, refHint(t)), false;
      }
      case 'node': {
        if (!isNode(v)) return wrong();
        const lang = resolve(t.language);
        if (!lang) return report('repr.schema.slot.language', `No language "${t.language}" is registered`), false;
        // a use whose def is found nowhere is not read as a kind (its own check says why)
        const kind = kindOf(v, lang);
        if (t.kinds && kind !== undefined && !t.kinds.includes(kind))
          return report('repr.schema.slot.kind', 'Not a kind this slot takes', list(t.kinds)), false;
        node(lang, v, undefined, undefined);
        return true;
      }
      case 'column':
        return column(t, v);
      case 'table':
        return table(t, v);
    }
  }

  /** A typed array of the declared element type, or a plain array whose every item fits it. */
  function column(t: ColumnSpec, v: Value): boolean {
    const have = columnType(v);
    if (have === undefined && !Array.isArray(v))
      return report('repr.schema.param.type', `Expected ${typeName(t)}`), false;
    if (have !== undefined && have !== t.of) {
      report(
        'repr.schema.column.type',
        `Expected a ${t.of} column, not a ${have} one`,
        'a plain array, or its typed array',
      );
      return false;
    }
    const length = (v as Column | readonly Value[]).length;
    let ok = inRange(length, t['min-length'], t['max-length'], 'length');
    if (have === 'category' && !t.missing && (v as CategoryColumn).codes.includes(-1)) {
      report('repr.schema.column.type', 'A missing value where none is allowed', 'every value a string');
      ok = false;
    }
    if (have === undefined) {
      const i = columnMisfit(t.of, categoryNames(t, v as readonly Value[]), t.missing, (x) => {
        if (isPastExact(x)) rounded++;
      });
      if (i >= 0) {
        report(
          'repr.schema.column.type',
          `Not a ${t.of} value${t.of === 'category' && !t.missing ? ' (no missing)' : ''}`,
          columnHint(t),
          i,
        );
        ok = false;
      }
    }
    return ok;
  }

  function table(t: TableSpec, v: Value): boolean {
    if (!isRecord(v)) return report('repr.schema.param.type', `Expected ${typeName(t)}`), false;
    const before = issues.length;
    fields(t.columns, v, 'column');
    let rows: number | undefined;
    for (const key of Object.keys(v)) {
      const x = v[key];
      if (x === undefined) continue;
      const n = lengthOf(x);
      if (n === undefined) {
        // a declared column's type issue is said by `fields`; an extra one is a column or a list
        if (!own(t.columns, key))
          report('repr.schema.table.column', 'An extra column is a column or a list', undefined, key);
        continue;
      }
      if (rows === undefined) rows = n;
      else if (n !== rows)
        report('repr.schema.table.length', `Expected ${rows} rows, as the first column`, undefined, key);
    }
    if (t.key !== undefined && own(v, t.key) !== undefined) {
      const k = own(v, t.key)!;
      const values = isColumn(k) ? columnValues(k) : Array.isArray(k) ? k : [];
      const seen = new Set<unknown>();
      for (let i = 0; i < values.length; i++) {
        // a bigint in an id's one form: 5 and 5n are one key
        const x = typeof values[i] === 'bigint' ? (integerId(values[i]) ?? values[i]) : values[i];
        if (seen.has(x)) {
          report('repr.schema.table.key', 'A key value given twice', undefined, t.key, i);
          break;
        }
        seen.add(x);
      }
    }
    return issues.length === before;
  }

  /** A string in a number slot: a quantity the units hook reads, in the slot's range once in its unit. */
  function quantity(t: Extract<ParamType, { type: 'number' | 'integer' }>, v: string, finite: boolean): boolean {
    const q = options.units?.quantity(v, t.unit);
    if (q === undefined) return report('repr.schema.param.type', `Expected ${typeName(t)}`), false;
    if ('message' in q) return report('repr.schema.param.unit', q.message, q.hint), false;
    if (finite && infinite(q.value)) return notFinite();
    return Number.isNaN(q.value) || inRange(q.value, t.min, t.max, 'value');
  }

  /** A quantity object in a slot of `unit`: what the units hook accepts; any, without a hook. */
  function accepts(q: Quantity, unit: string): boolean {
    if (!options.units || options.units.accepts(q, unit)) return true;
    report('repr.schema.param.unit', `Not a quantity in ${unit}`, `a quantity in ${unit}`);
    return false;
  }

  /**
   * A quantity in a number slot: none where a pure number is; with a unit, one the hook accepts (any, without a hook),
   * its value range-checked (and finite as a list's item) when it is in the slot's unit or the hook converts it, else
   * not range-checked.
   */
  function quantityIn(t: Extract<ParamType, { type: 'number' | 'integer' }>, q: Quantity, finite: boolean): boolean {
    if (t.unit === undefined)
      return report('repr.schema.param.unit', 'A quantity where a pure number is', 'a number'), false;
    if (!accepts(q, t.unit)) return false;
    let value: number | undefined = q.unit === t.unit ? q.value : undefined;
    if (value === undefined && options.units) {
      const c = options.units.quantity(quantityText(q.value, q.unit), t.unit);
      if (c && 'value' in c) value = c.value;
    }
    if (value === undefined) return true;
    if (finite && infinite(value)) return notFinite();
    return Number.isNaN(value) || inRange(value, t.min, t.max, 'value');
  }

  /** An id (`integerId`): its range, then the type's own. */
  function longInteger(t: Extract<ParamType, { type: 'number' | 'integer' }>, v: number | bigint): boolean {
    const id = integerId(v);
    if (id !== undefined) return inRange(id, t.min, t.max, 'value');
    if (typeof v === 'number' && v > Number.MAX_SAFE_INTEGER)
      report(
        'repr.schema.param.range',
        'A number past 2^53 − 1 may be an id already rounded',
        'its digits, with no exponent',
      );
    else report('repr.schema.param.range', 'The value is outside [0, 2^64 − 1]');
    return false;
  }

  function tooLarge(): false {
    report('repr.schema.param.range', 'This integer is too large to be exact here (past 2^53 − 1)');
    return false;
  }

  function notFinite(): false {
    report('repr.schema.param.range', 'The value is not finite', 'a finite number');
    return false;
  }

  function inRange(v: number | bigint, min: number | undefined, max: number | undefined, what: string) {
    if ((min === undefined || v >= min) && (max === undefined || v <= max) && !Number.isNaN(v)) return true;
    report('repr.schema.param.range', `The ${what} is outside [${min ?? '-∞'}, ${max ?? '∞'}]`);
    return false;
  }

  /**
   * How many long integers a union rounds in a value: 0 by the first member it fits when that rounds none, else the
   * fewest of the members it fits (_spec/schema.md "Validation", A union); undefined when it fits none.
   */
  function leastRounded(t: Extract<ParamType, { type: 'union' }>, v: Value, item: boolean): number | undefined {
    const o = typeof v === 'object' && v !== null ? v : undefined;
    const before = o && known?.get(o)?.get(t);
    if (before !== undefined) return before;
    const outer = rounded;
    let best: number | undefined;
    let again = false;
    unions++;
    for (const m of t.of) {
      rounded = 0;
      listItem = item;
      if (!fits(m, v)) continue;
      if (best === undefined || rounded < best) best = rounded;
      if (best === 0) break;
      again = true;
    }
    unions--;
    rounded = outer;
    // a member of a union around this one may ask again: kept, or the work doubles a level
    if (!unions) known = undefined;
    else if (o && again) {
      let types = (known ??= new Map()).get(o);
      if (!types) known.set(o, (types = new Map()));
      types.set(t, best!);
    }
    return best;
  }

  /** Whether `v` fits `t`, reporting nothing. */
  function fits(t: ParamType, v: Value): boolean {
    const before = issues.length;
    const saved = path.length;
    try {
      value(t, v);
    } catch (e) {
      if (!(e instanceof Limit)) throw e;
    }
    const ok = issues.length === before;
    issues.length = before;
    path.length = saved;
    return ok;
  }

  /**
   * A relative ref in content with no address has no holder (_spec/README.md "Addresses", Relative addresses): false,
   * reported, when `v` is one; true otherwise.
   */
  const holderPlace = (v: Value) => {
    if (address || inOps || addressValue(v)?.up === undefined) return true;
    report('repr.tree.address.relative', 'A relative address in content with no address has no holder');
    return false;
  };

  /**
   * The relative atoms of an untyped value in content with no address (`holderPlace`), outside a patch's ops: none has
   * a holder, a node's in the value included. Each object read once a validation (the context is the same wherever it
   * is read: no address, no ops).
   */
  const unheld = new WeakSet<object>();
  const holderScan = (v: Value) => {
    if (v === null || typeof v !== 'object' || isColumn(v)) return;
    if (isAddressAtom(v)) return void holderPlace(v);
    if (isSym(v) || isQuantity(v) || isBytes(v) || unheld.has(v)) return;
    unheld.add(v);
    const step = (k: string | number, x: Value | undefined) => {
      if (x === undefined) return;
      path.push(k);
      holderScan(x);
      path.pop();
    };
    if (Array.isArray(v)) v.forEach((x, i) => step(i, x));
    else if (isNode(v)) {
      for (const where of ['params', 'args', 'children'] as const) {
        const r = v[where];
        if (!r) continue;
        path.push(where);
        if (Array.isArray(r)) r.forEach((x: Value, i: number) => step(i, x));
        else for (const k of Object.keys(r)) step(k, (r as Record<string, Value>)[k]);
        path.pop();
      }
    } else for (const k of Object.keys(v)) step(k, (v as Record<string, Value>)[k]);
  };

  /**
   * A ref's place: in content with no address a relative one has no holder; inside a body, a relative one stays in it
   * (validate-defs.ts).
   */
  const refPlace = (v: Value) => (!body && !instance ? holderPlace(v) : (defs(current)?.relativeRef(v) ?? true));

  /** A node's kind as a slot or a union reads it: a use's, its def root's (when found). */
  const kindOf = (v: Node, lang = current): string | undefined =>
    lang?.definitions && v.kind === lang.definitions.use ? defs(lang)!.kindOf(v) : v.kind;

  const run = (f: () => void) => {
    try {
      f();
    } catch (e) {
      if (!(e instanceof Limit)) throw e;
    }
  };
  const ctx = {
    issues,
    report,
    node,
    value,
    fields,
    children,
    run,
    at,
    parentRule,
    path,
    options,
    address: () => address,
    /** How many long integers what was read rounds (a measured slot's nearest number). */
    rounded: () => rounded,
    /** Whether in a patch's ops (a patch language's node and what it embeds). */
    inOps: () => inOps,
    holderPlace,
    tree: () => tree,
    setTree: (root: Node | undefined) => {
      tree = root;
    },
    body: () => body,
    /** Runs `f` with the body a node is in (undefined: outside every body). */
    inBody: (b: Body | undefined, f: () => void) => {
      const outer = body;
      body = b;
      try {
        f();
      } finally {
        body = outer;
      }
    },
    current: () => current,
    /** Runs `f` with `lang` the language of what it reads (a node's params checked outside `node`: a hole read). */
    inLanguage: (lang: Language, f: () => void) => {
      const outer = current;
      current = lang;
      try {
        f();
      } finally {
        current = outer;
      }
    },
    /** Runs `f` with a relative ref's place judged by its caller, never here (a use's `def`: by the use). */
    ownPlace: (f: () => void) => {
      const outer = { body, instance, inOps };
      body = undefined;
      instance = undefined;
      inOps = true;
      try {
        f();
      } finally {
        ({ body, instance, inOps } = outer);
      }
    },
    /** The instance a use's overrides' values are in (a relative ref there stays inside it), or undefined. */
    instance: () => instance,
    inInstance: (root: readonly string[] | undefined, f: () => void) => {
      const outer = instance;
      instance = { root };
      try {
        f();
      } finally {
        instance = outer;
      }
    },
    defs,
  };
  return ctx;
}

export type Checker = ReturnType<typeof checker>;

/** The member of a union that holds a node of `kind`: the node member whose `kinds` name it, else whose language has it. */
export function unionNodeMember(
  of: readonly ParamType[],
  kind: string,
  resolve: (id: string) => Language | undefined,
): Extract<ParamType, { type: 'node' }> | undefined {
  const slots = of.filter((m): m is Extract<ParamType, { type: 'node' }> => m.type === 'node');
  return (
    slots.find((m) => m.kinds?.includes(kind)) ??
    slots.find((m) => !m.kinds && Object.hasOwn(resolve(m.language)?.kinds ?? {}, kind))
  );
}

/** A category column's plain list with its symbols as their names (the `typed` dialect's words), as normalized. */
export function categoryNames(t: ColumnSpec, v: readonly Value[]): readonly Value[] {
  return t.of === 'category' && v.some(isSym) ? v.map((x) => (isSym(x) ? x.name : x)) : v;
}

const Patterns = new Map<string, RegExp>();
function pattern(source: string) {
  let re = Patterns.get(source);
  if (!re) Patterns.set(source, (re = new RegExp(source)));
  return re;
}
