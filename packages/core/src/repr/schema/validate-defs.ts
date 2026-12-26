/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Validation of definitions, uses and holes (_spec/schema.md "Definitions", "Parameters inside a body";
// _spec/definitions.md "The surface"), on the checker's primitives: a def's parameters as data and its body root; a
// use read as its def root's kind, its arguments by its def's parameters, its overrides on the surface; a hole by its
// parameter's type in the slot it is written in; relative refs inside a body kept inside it.

import {
  type Address,
  IdPattern,
  isAddressAtom,
  isColumn,
  isNode,
  isRecord,
  isReservedKey,
  type Node,
  own,
  resolveAddress,
  type Value,
} from '../tree/index.js';
import { childById } from '../tree/select.js';
import { isAtomObject } from '../tree/values.js';
import { checkLanguage } from './check.js';
import { type Checker, extensionNode } from './checker.js';
import {
  addressValue,
  bodyOf,
  defAbove,
  type DefinitionsSpec,
  keyRecord,
  maxNestingOf,
  maxNodesOf,
  nameOf,
  parametersOf,
  recordReading,
  paramSpecOf,
  typeFits,
} from './definitions.js';
import type { Fields, KindSpec, Language, ParamSpec, ParamType } from './language.js';
import { OpKinds, overrideForm, overrideLanguage, readIdOps } from './ops.js';
import { heldNodes, paramsNodes, slotsNodes, valueNodes } from './placed.js';
import { type SkeletonNode, Skeletons } from './skeleton.js';
import { typeName, unknownName } from './type-names.js';

/** The body a node is in: its def, its root, its parameters (undefined where one's shape is none), the root's address. */
export interface Body {
  readonly def: Node;
  readonly root: Node;
  readonly params: ReadonlyMap<string, ParamSpec | undefined>;
  readonly rootAddress: readonly string[] | undefined;
}

export interface DefsChecker {
  /** A def node's parameters and body (its own params and parent rule are the checker's). */
  def(n: Node): void;
  /** A def's parameters, as data; true when they alone place past the bound (said at the key). */
  parameters(n: Node): boolean;
  /** A def's own values (all its params, its custom data) against the bound, said at the def. */
  values(n: Node): void;
  /** A use: read as its def root's kind, its arguments, its overrides. */
  use(n: Node, parent: string | undefined, spec: KindSpec): void;
  /** A body root's exposed names. */
  exposes(n: Node): void;
  /** A hole where a value of type `t` goes. */
  hole(t: ParamType, v: Node): boolean;
  /** The holes and relative refs of an untyped value. */
  scan(v: Value): void;
  /** A ref inside a body: a relative one stays inside it (true when it does, or the ref is no relative one). */
  relativeRef(v: Value): boolean;
  /** A use's kind as read where it sits: its def root's, when found. */
  kindOf(v: Node): string | undefined;
}

const AnyType: ParamType = { type: 'any' };

/** The code of an issue of a use's override. */
const IssueCodes = {
  surface: 'repr.schema.def.surface',
  op: 'repr.patch.op',
  cycle: 'repr.schema.def.cycle',
  reach: 'repr.schema.def.cycle',
  nesting: 'repr.schema.def.nesting',
  nodes: 'repr.schema.def.nodes',
} as const;

export function defsChecker(c: Checker, lang: Language, d: DefinitionsSpec): DefsChecker {
  let skeletons: Skeletons | undefined;
  const sk = () => (skeletons ??= new Skeletons(lang, d, c.tree(), c.options.resolve));
  /** Runs `f` with `steps` pushed on the path. */
  const at = (steps: readonly (string | number)[], f: () => void) => {
    const saved = c.path.length;
    c.path.push(...steps);
    try {
      f();
    } finally {
      c.path.length = saved;
    }
  };

  /**
   * A def's parameters, read by the one reader (_spec/schema.md "Definitions", Record kinds): a record or a node of the
   * record kind, else one issue at the key. With a record kind the key is read by its role alone, so its holes and
   * refs are scanned here, as an untyped value's.
   */
  function parameters(n: Node): boolean {
    const key = d.keys.parameters;
    const read = keyRecord(lang, n, key);
    if (read === undefined) return false;
    if (d.recordKind !== undefined) at(['params', key], () => scan(n.params![key]));
    if (read === 'malformed') {
      c.report(
        'repr.schema.def.parameter',
        'Parameters are a record from a name to a param type',
        undefined,
        'params',
        key,
      );
      return false;
    }
    // bounded before they are read as types (expansion's count of them): a type held at many places is never walked
    // at each (_spec/schema.md "Definitions", Placed values are bounded)
    const reading = recordReading(lang);
    const placed = reading ? (heldNodes(reading, n, key, false) ?? 0) : valueNodes(read.record);
    if (placed > maxNodesOf(d)) {
      c.report(
        'repr.schema.def.nodes',
        'Its parameters place more values (nodes, list items, record fields) than the bound',
        `at most ${maxNodesOf(d)}`,
        'params',
        key,
      );
      return true;
    }
    const r = read.record;
    const base = read.node ? ['params', key, 'params'] : ['params', key];
    for (const name of Object.keys(r)) {
      if (r[name] === undefined) continue;
      at([...base, name], () => {
        if (!IdPattern.test(name) || isReservedKey(name))
          return c.report('repr.schema.def.parameter', 'A parameter is named by an id');
        const spec = paramSpecOf(r[name], d);
        if (!spec) return c.report('repr.schema.def.parameter', 'Not a param type: a type and its fields');
        // the type's own consistency, as a language's param's
        const probe = {
          id: 'def',
          version: '0',
          doc: '',
          root: 'k',
          kinds: { k: { doc: '', parents: [], params: { p: spec } } },
        };
        for (const i of checkLanguage(probe, { units: c.options.units }))
          c.report(
            i.code === 'repr.schema.language.default' ? 'repr.schema.def.default' : 'repr.schema.def.parameter',
            i.message,
            i.hint,
          );
      });
    }
    return false;
  }

  /**
   * A def's own values as expansion counts them before keying it: all its params (its parameters among them) and its
   * custom data (_spec/schema.md "Definitions", Placed values are bounded); once a def, read at it and at each use.
   */
  const ownCounts = new WeakMap<Node, boolean>();
  function ownPast(n: Node): boolean {
    let past = ownCounts.get(n);
    if (past === undefined) {
      const reading = recordReading(lang);
      const own = (n.params ? paramsNodes(n, reading) : 0) + (n.custom ? slotsNodes(n.custom, reading) : 0);
      ownCounts.set(n, (past = own > maxNodesOf(d)));
    }
    return past;
  }

  function values(n: Node) {
    if (ownPast(n))
      c.report(
        'repr.schema.def.nodes',
        'Its parameters and its other values place more values (nodes, list items, record fields) than the bound',
        `at most ${maxNodesOf(d)}`,
      );
  }

  function def(n: Node) {
    if (!parameters(n)) values(n);
    const kids = n.children ?? [];
    if (!bodyOf(n))
      c.report('repr.schema.def.body', 'A definition holds one body root, with an id', undefined, 'children');
    // every def is bounded, used or not: its instance's placed values (_spec/schema.md "Definitions", Placed values
    // are bounded)
    else if (sk().def(n) === 'nodes')
      c.report(
        'repr.schema.def.nodes',
        'Its instance places more values (nodes, list items, record fields) than the bound',
        `at most ${maxNodesOf(d)}`,
      );
    const params = parametersOf(lang, n);
    const address = c.address();
    kids.forEach((k, i) =>
      at(['children', i], () => {
        const a = address && k.id !== undefined && IdPattern.test(k.id) ? [...address, k.id] : undefined;
        // the body root's parent rule is read at each use
        c.inBody({ def: n, root: k, params, rootAddress: a }, () => c.node(lang, k, undefined, a));
      }),
    );
  }

  function exposes(n: Node) {
    const key = d.keys.exposes;
    const read = keyRecord(lang, n, key);
    if (read === undefined) return;
    at(['params', key], () => {
      if (read === 'malformed')
        return c.report('repr.schema.param.type', 'Expected a record from a name to a relative address');
      const v = read.record;
      // a node of the record kind: its names are its params
      at(read.node ? ['params'] : [], () => {
        for (const name of Object.keys(v)) {
          if (v[name] === undefined) continue;
          const p = addressValue(v[name]);
          if (!p || p.up === undefined)
            c.report('repr.schema.ref.address', 'Expected a relative address from the body root', './a/b', name);
          else if (p.up > 0)
            c.report('repr.schema.def.outward', 'An exposed name stays inside the body', undefined, name);
        }
        // read in the skeleton: an address it cannot read, or a node off a nested use's surface
        const b = c.body();
        const ds = b?.root === n ? sk().def(b.def) : undefined;
        if (ds && typeof ds !== 'string')
          for (const [name, message] of ds.exposeIssues) c.report('repr.schema.def.surface', message, undefined, name);
      });
    });
  }

  function hole(t: ParamType, v: Node): boolean {
    // its own shape: a data form of one positional, the name
    c.node(lang, v, undefined, undefined);
    const name = nameOf(v);
    if (name === undefined) return false;
    const b = c.body();
    if (!b) return c.report('repr.schema.def.hole_outside', "A hole outside a definition's body"), false;
    if (!b.params.has(name))
      return c.report('repr.schema.def.hole_unknown', 'Not a parameter of its definition', undefined, 'args', 0), false;
    const spec = b.params.get(name);
    if (!spec) return true;
    if (!typeFits(spec, t)) {
      c.report('repr.schema.def.hole_type', `A parameter of type ${typeName(spec)} where ${typeName(t)} goes`);
      return false;
    }
    return mayBeAbsent(spec, t);
  }

  /**
   * A hole of an optional parameter with no default in a required slot (_spec/schema.md "Parameters inside a body"):
   * an absent argument would leave the slot empty, so the def gives a default or makes it required.
   */
  function mayBeAbsent(spec: ParamSpec, slot: ParamType): boolean {
    if (!(slot as Partial<ParamSpec>).required || spec.required || spec.default !== undefined) return true;
    c.report(
      'repr.schema.def.hole_type',
      'An optional parameter with no default where a value is required',
      'give the parameter a default, or make it required',
    );
    return false;
  }

  /**
   * The holes and relative refs of an untyped value, each object read once a context (the body, the instance, the
   * holder's address and whether in a patch's ops: what its verdicts depend on), so a value held at many places in one
   * context costs its distinct objects (_spec/schema.md "Definitions", Placed values are bounded).
   */
  function scan(v: Value) {
    if (v === null || typeof v !== 'object' || isColumn(v)) return;
    if (isAddressAtom(v)) return void relativeRef(v);
    if (isAtomObject(v)) return;
    walk(v, {}, true);
  }

  /** The context an object was last read in by `scan`. */
  const readIn = new WeakMap<object, string>();
  const ids = new WeakMap<object, number>();
  let nextId = 1;
  const idOf = (o: object | undefined) => {
    if (!o) return 0;
    let x = ids.get(o);
    if (x === undefined) ids.set(o, (x = nextId++));
    return x;
  };
  /** The context's key, made when first needed. */
  const keyOf = (ctx: { key?: string }) => {
    if (ctx.key === undefined) {
      const a = c.address();
      ctx.key = `${idOf(c.body())} ${idOf(c.instance())} ${c.inOps() ? 1 : 0} ${a ? `/${a.join('\u0000')}` : ''}`;
    }
    return ctx.key;
  };
  /** Whether a list or record holds an object: one of scalars alone is read where it is, its places no doubling. */
  const holdsObject = (xs: readonly Value[]) => {
    for (const x of xs) if (x !== null && typeof x === 'object') return true;
    return false;
  };

  /** `top`: the value a holder holds, read once a place anyway (its holder's context is its place's). */
  function walk(v: Value, ctx: { key?: string }, top = false) {
    if (v === null || typeof v !== 'object' || isColumn(v)) return;
    if (isAddressAtom(v)) return void relativeRef(v);
    if (isAtomObject(v)) return;
    if (isNode(v)) {
      if (v.kind === d.param) return void hole(AnyType, v);
      // a node an override writes in a value has no address in the instance: a relative ref in it has no holder
      if (c.instance() && c.address()) return c.at([], undefined, () => scan(v));
      if (!top) {
        const key = keyOf(ctx);
        if (readIn.get(v) === key) return;
        readIn.set(v, key);
      }
      if (v.params) for (const k of Object.keys(v.params)) at(['params', k], () => walk(v.params![k], ctx));
      if (v.args) v.args.forEach((x, i) => at(['args', i], () => walk(x, ctx)));
      if (v.children) v.children.forEach((x, i) => at(['children', i], () => walk(x, ctx)));
      return;
    }
    const xs = Array.isArray(v) ? v : isRecord(v) ? Object.values(v) : undefined;
    if (!xs || !holdsObject(xs)) return;
    if (!top) {
      const key = keyOf(ctx);
      if (readIn.get(v) === key) return;
      readIn.set(v, key);
    }
    if (Array.isArray(v)) return v.forEach((x, i) => at([i], () => walk(x, ctx)));
    for (const k of Object.keys(v)) at([k], () => walk((v as Record<string, Value>)[k], ctx));
  }

  /**
   * A relative ref inside a body stays inside it; one in a use's overrides' values stays inside its instance, from the
   * node the op writes, inside a body or not (_spec/schema.md "Parameters inside a body", "Definitions": A use's
   * overrides); elsewhere, in content with no address, it has no holder (_spec/README.md "Addresses", Relative
   * addresses).
   */
  function relativeRef(v: Value): boolean {
    const inst = c.instance();
    const b = inst ? undefined : c.body();
    if (!b && !inst) return c.holderPlace(v);
    const p = addressValue(v);
    if (!p || p.up === undefined) return true;
    const holder = c.address();
    const root = inst ? inst.root : b!.rootAddress;
    if (!holder || !root) {
      c.report('repr.tree.address.relative', 'A relative address in content with no address has no holder');
      return false;
    }
    if (holder.length - p.up < root.length) {
      c.report(
        'repr.schema.def.outward',
        inst
          ? "A relative address in a use's overrides stays inside its instance"
          : 'A relative address inside a body stays inside it',
      );
      return false;
    }
    return true;
  }

  function kindOf(v: Node): string | undefined {
    if (v.kind !== d.use) return undefined;
    const found = sk().defOf(v, undefined, !!c.body());
    if (!('def' in found)) return undefined;
    const ds = sk().def(found.def);
    return typeof ds === 'string' ? undefined : ds.root.kind;
  }

  /** The params the roots of a def's chain write (the body root's, and its def's when it is a use). */
  function chainKeys(def: Node): Set<string> {
    const out = new Set<string>();
    const role = new Set([d.keys.def, d.keys.with, d.keys.set, d.keys.exposes]);
    let x: Node | undefined = def;
    for (let i = 0; x && i < maxNestingOf(d); i++) {
      const root = bodyOf(x);
      if (!root) break;
      for (const k of Object.keys(root.params ?? {})) if (!role.has(k)) out.add(k);
      if (root.kind !== d.use) break;
      const found = sk().defOf(root, undefined, true);
      x = 'def' in found ? found.def : undefined;
    }
    return out;
  }

  function args(n: Node, def: Node, holder: Address | undefined, inBody: boolean) {
    const params = parametersOf(lang, def);
    const key = d.keys.with;
    // read by the one reader (_spec/schema.md "Definitions", Record kinds): a node of the record kind, its params
    const read = keyRecord(lang, n, key);
    const given = read !== undefined && read !== 'malformed' ? read.record : {};
    at(['params', key], () => {
      if (read === 'malformed') c.report('repr.schema.param.type', 'Expected a record of arguments by name');
      at(read !== undefined && read !== 'malformed' && read.node ? ['params'] : [], () => {
        for (const name of Object.keys(given)) {
          const v = given[name];
          if (v === undefined) continue;
          at([name], () => {
            if (!params.has(name)) {
              c.report('repr.schema.def.arg_unknown', 'Not a parameter of its definition');
              return scan(v);
            }
            const spec = params.get(name);
            if (spec) arg(spec, v, holder, inBody);
            else scan(v);
          });
        }
        for (const [name, spec] of params)
          if (spec?.required && own(given, name) === undefined)
            c.report('repr.schema.def.arg_missing', 'A required argument is missing', spec.doc || undefined, name);
      });
    });
  }

  /** An argument against its parameter: a hole of an enclosing def by its type, a ref by its place, else its value. */
  function arg(spec: ParamSpec, v: Value, holder: Address | undefined, inBody: boolean) {
    if (isNode(v) && v.kind === d.param) {
      const name = nameOf(v);
      const b = c.body();
      if (!b || name === undefined || !b.params.has(name)) return void hole(AnyType, v);
      const outer = b.params.get(name);
      if (outer && !typeFits(outer, spec))
        c.report('repr.schema.def.hole_type', `A parameter of type ${typeName(outer)} where ${typeName(spec)} goes`);
      else if (outer) mayBeAbsent(outer, spec);
      return;
    }
    const p = spec.type === 'ref' || spec.type === 'union' ? addressValue(v) : undefined;
    if (p?.up !== undefined) {
      // a relative ref argument is resolved against the use: inside a body it would name another node at each place
      if (inBody)
        return c.report('repr.schema.def.outward', 'A ref argument inside a body is an address from the root');
      if (!holder)
        return c.report('repr.tree.address.relative', 'A relative address in content with no address has no holder');
    }
    c.value(spec, v);
  }

  function use(n: Node, parent: string | undefined, spec: KindSpec) {
    const holder = c.address();
    const b = c.body();
    const inBody = !!b;
    if (n.id !== undefined) {
      if (spec.ids === 'forbidden') c.report('repr.schema.id.forbidden', `${n.kind} takes no id`, undefined, 'id');
    } else if (spec.ids === 'required') c.report('repr.schema.id.missing', `${n.kind} needs an id`);
    if (n.args) c.report('repr.schema.args.shape', `${n.kind} takes no positional values`, undefined, 'args');
    // its own keys by its kind's declaration (`with` by its def's parameters); the rest are its def root's
    const declared: Fields = spec.params ?? {};
    const role: Record<string, Value> = {};
    const other: Record<string, Value> = {};
    for (const k of Object.keys(n.params ?? {})) {
      const v = n.params![k];
      if (v === undefined || k === d.keys.with || (k === d.keys.exposes && b?.root === n)) continue;
      (own(declared, k) ? role : other)[k] = v;
    }
    const roleSpecs: Record<string, ParamSpec> = { ...declared };
    delete roleSpecs[d.keys.with];
    const setSpec = roleSpecs[d.keys.set];
    const setValue = role[d.keys.set];
    delete roleSpecs[d.keys.set];
    delete role[d.keys.set];
    // its `def` by its spelling here, by its place below (a relative one inside a body is refused whatever it names,
    // one with no holder said once, there)
    const { [d.keys.def]: defSpec, ...restSpecs } = roleSpecs;
    const { [d.keys.def]: defValue, ...restValues } = role;
    at(['params'], () => {
      c.ownPlace(() =>
        c.fields(
          defSpec ? { [d.keys.def]: defSpec } : {},
          defValue !== undefined ? { [d.keys.def]: defValue } : {},
          'param',
        ),
      );
      c.fields(restSpecs, restValues, 'param', lang.id);
    });
    if (b?.root === n) exposes(n);
    // its content is its overrides
    n.children?.forEach((_, i) =>
      c.report(
        'repr.schema.parent.invalid',
        'A use has no children: its overrides are its content',
        undefined,
        'children',
        i,
        'kind',
      ),
    );
    const found = sk().defOf(n, holder, inBody);
    const ds = 'def' in found ? sk().def(found.def) : undefined;
    overrides(setSpec, setValue, holder, ds && typeof ds !== 'string' ? { ...ds.root, id: n.id } : undefined);
    if (!('def' in found)) {
      const where = ['params', d.keys.def];
      if (found.problem === 'outward')
        c.report(
          'repr.schema.def.outward',
          'A use inside a body names its definition from the root',
          undefined,
          ...where,
        );
      else if (found.problem === 'relative')
        c.report(
          'repr.tree.address.relative',
          'A relative address in content with no address has no holder',
          undefined,
          ...where,
        );
      else if (found.problem === 'form')
        c.report('repr.schema.ref.address', 'A def is named by a plain address of one node', '/defs/g', ...where);
      else if (found.problem === 'unresolved')
        c.report('repr.schema.def.unresolved', 'Its definition is found nowhere', undefined, ...where);
      return;
    }
    if (ds === 'cycle')
      return c.report('repr.schema.def.cycle', 'Its definition uses itself', undefined, 'params', d.keys.def);
    // a def that only reaches a cycle: said once, at a use outside every body, never at each use on the way
    if (ds === 'reach')
      return inBody
        ? undefined
        : c.report(
            'repr.schema.def.cycle',
            'Its definition reaches a cycle of definitions',
            undefined,
            'params',
            d.keys.def,
          );
    if (ds === 'nodes')
      return c.report(
        'repr.schema.def.nodes',
        'Its instances place more values (nodes, list items, record fields) than the bound',
        `at most ${maxNodesOf(d)}`,
        'params',
        d.keys.def,
      );
    // its def's own values past the bound (said at the def too): expansion refuses the use, as it keys the def
    const tree = c.tree();
    if (tree && resolveAddress(tree, found.address) === found.def && ownPast(found.def))
      return c.report(
        'repr.schema.def.nodes',
        "Its definition's parameters and other values place more values (nodes, list items, record fields) than the bound",
        `at most ${maxNodesOf(d)}`,
        'params',
        d.keys.def,
      );
    if (ds === 'nesting')
      return c.report(
        'repr.schema.def.nesting',
        'Its uses nest past the bound',
        `at most ${maxNestingOf(d)}`,
        'params',
        d.keys.def,
      );
    if (ds === 'body' || ds === undefined) return; // said at the def
    const kind = ds.root.kind;
    const rootSpec = own(lang.kinds, kind);
    if (rootSpec) {
      c.parentRule(kind, rootSpec, parent);
      // a param the chain's roots write is no longer required of the use
      const written = chainKeys(found.def);
      const specs: Record<string, ParamSpec> = {};
      for (const [k, p] of Object.entries(rootSpec.params ?? {}))
        specs[k] = p.required && written.has(k) ? { ...p, required: false } : p;
      const open = extensionNode(lang.id, rootSpec, n);
      at(['params'], () => c.fields(specs, other, 'param', lang.id, open));
    }
    args(n, found.def, holder, inBody);
    let atOp = false;
    const placed = sk().place(n, holder, inBody, undefined, (index, key, issue, message) => {
      // a malformed address is said by its form, with or without an instance (overrides)
      if (issue === 'op') return;
      if (issue === 'nodes') atOp = true;
      c.report(
        IssueCodes[issue],
        message,
        issue === 'nodes' ? `at most ${maxNodesOf(d)}` : undefined,
        'params',
        d.keys.set,
        'children',
        index,
        'params',
        key,
      );
    });
    // its arguments or its overrides place more values than the bound (_spec/schema.md "Definitions")
    if (placed === 'nodes' && !atOp)
      c.report(
        'repr.schema.def.nodes',
        'Its instance places more values (nodes, list items, record fields) than the bound',
        `at most ${maxNodesOf(d)}`,
      );
  }

  /** A use's address of a node its op writes (`at` or `parent`), from the instance before the `set`; or none. */
  function opHolder(op: Node, key: string, holder: Address | undefined, inst: SkeletonNode | undefined) {
    const text = op.params ? own(op.params, key) : undefined;
    const p = typeof text === 'string' || isAddressAtom(text) ? addressValue(String(text)) : undefined;
    if (!holder || !p || p.up !== 0) return undefined;
    if (p.segments.every((x) => typeof x === 'string')) return [...holder, ...(p.segments as string[])];
    const t = inst && sk().target(inst, p);
    return t && 'path' in t ? [...holder, ...t.path] : undefined;
  }

  /**
   * A use's overrides (_spec/schema.md "Definitions", A use's overrides): the patch and its ops by the override
   * language, their values and embedded nodes by this one, each at the node it writes (holes in a body's parameters,
   * relative refs kept inside the body), their addresses by their form (a malformed one `repr.patch.op`:
   * _spec/definitions.md "The surface", A `set` on the surface), an instance or none.
   */
  function overrides(
    spec: ParamSpec | undefined,
    set: Value | undefined,
    holder: Address | undefined,
    inst?: SkeletonNode,
  ) {
    if (set === undefined) return;
    at(['params', d.keys.set], () => {
      if (!isNode(set) || !spec) {
        if (spec) c.value(spec, set);
        return;
      }
      const o = overrideLanguage(lang);
      if (set.kind !== 'patch') return c.report('repr.schema.slot.kind', 'Not a kind this slot takes', 'patch', 'kind');
      if (set.id !== undefined) c.report('repr.schema.id.forbidden', 'patch takes no id', undefined, 'id');
      at(['params'], () => c.fields({}, set.params ?? {}, 'param', o.id));
      // the ops' addresses by their form: it needs no instance, so an unresolved use's are read too
      const read = new Map(readIdOps(set).map((o) => [o.index, o]));
      (set.children ?? []).forEach((op, i) =>
        at(['children', i], () => {
          const kind = own(o.kinds, op.kind);
          if (!kind || op.kind === 'patch')
            return c.report(
              'repr.schema.kind.unknown',
              unknownName(op.kind, `a kind of ${o.id}`, OpKinds),
              OpKinds.join(', '),
              'kind',
            );
          if (op.id !== undefined) c.report('repr.schema.id.forbidden', `${op.kind} takes no id`, undefined, 'id');
          op.children?.forEach((_, j) =>
            c.report('repr.schema.parent.invalid', 'An op holds no children', undefined, 'children', j, 'kind'),
          );
          const params = op.params ?? {};
          const specs: Record<string, ParamSpec> = { ...kind.params };
          const rest: Record<string, Value> = { ...params };
          const value = own(params, 'value');
          const node = own(params, 'node');
          if (value !== undefined) delete specs.value, delete rest.value;
          if (isNode(node)) delete specs.node, delete rest.node;
          at(['params'], () => c.fields(specs, rest, 'param', o.id));
          // the values and nodes are inside the instance: a relative ref there stays in it
          c.inInstance(holder, () => {
            if (value !== undefined) c.at(['params', 'value'], opHolder(op, 'at', holder, inst), () => scan(value));
            if (isNode(node)) {
              const base = opHolder(op, op.kind === 'insert' ? 'parent' : 'at', holder, inst);
              const a =
                base &&
                (op.kind === 'insert' ? node.id !== undefined && IdPattern.test(node.id) && [...base, node.id] : base);
              c.at(['params', 'node'], undefined, () => c.node(lang, node, undefined, a || undefined));
            }
          });
          const ids = read.get(i);
          for (const key of ['at', 'parent'] as const) {
            const p = ids?.[key];
            const f = p && overrideForm(d.exposed, p);
            if (f && 'malformed' in f) c.report('repr.patch.op', f.malformed, undefined, 'params', key);
          }
        }),
      );
    });
  }

  return { def, parameters, values, use, exposes, hole, scan, relativeRef, kindOf };
}

/**
 * The body a node at `address` is in (the nearest def above it whose child is on the way), or undefined: where
 * `validateChanges` starts a check inside a body.
 */
export function bodyAt(language: Language, root: Node, address: Address): Body | undefined {
  const d = language.definitions;
  const found = d && defAbove(d, root, address);
  const body = found && childById(found.def, address[found.at.length]);
  return (
    body && {
      def: found.def,
      root: body,
      params: parametersOf(language, found.def),
      rootAddress: [...found.at, body.id!],
    }
  );
}
