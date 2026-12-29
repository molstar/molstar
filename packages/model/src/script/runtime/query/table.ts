/**
 * Copyright (c) 2018-2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import { MolScriptSymbolTable as MolScript } from '@molstar/struct-query-language/language/symbol-table';
import { DefaultQueryRuntimeTable, QuerySymbolRuntime, QueryRuntimeArguments } from './base.js';
import {
  Queries,
  StructureProperties,
  StructureElement,
  type QueryContext,
  StructureQuery,
  StructureSelection,
  UnitRing,
  Unit,
} from '@molstar/model/model/structure';
import { ElementSymbol, BondType, SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import { isTrusted } from '@molstar/struct-query-language/language/regex';
import { Pattern } from '@molstar/core/util/pattern';
import { SetUtils } from '@molstar/core/util/set';
import { upperCaseAny } from '@molstar/core/util/string';
import { VdwRadius, AtomWeight } from '@molstar/model/model/structure/model/properties/atomic';
import { cantorPairing, invertCantorPairing, sortedCantorPairing } from '@molstar/core/data/util/hash-functions';
import { bundleElementImpl, bundleGenerator } from '@molstar/model/model/structure/query/queries/internal';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { arrayEqual } from '@molstar/core/util/array';
import type { SchemaItem } from '@molstar/model/model/structure/structure/element/schema';
import {
  isRowsOfSchemaItem,
  schemaItemsFromFields,
} from '@molstar/model/model/structure/structure/element/schema-selection/fields';

const C = QuerySymbolRuntime.Const;
const D = QuerySymbolRuntime.Dynamic;

/** A text that was put together, what it took counted. */
function joined(ctx: QueryContext, text: string): string {
  if (text.length > 7) ctx.spend(text.length >> 3);
  return text;
}

/** A longer text is no name: comparing it counts, a step for 32 letters. */
const LongCompared = 64;
function spendCompared(ctx: QueryContext, a: string, b: unknown): void {
  if (typeof b === 'string') ctx.spend(Math.min(a.length, b.length) >> 5);
}

/** `query`, whose sets are then made and looked at one by one: a set for each atom, where it gives atoms. */
const eachSet = (query: unknown, stepsOfAtom = 100): StructureQuery =>
  StructureQuery.then(query as StructureQuery, (ctx, sets) => {
    const isAtoms = StructureSelection.isSingleton(sets);
    ctx.foresee(StructureSelection.structureCount(sets) * (isAtoms ? stepsOfAtom : 20));
  });

/** `query`, the surroundings of whose atoms are then looked up: about as many as are packed in so large a sphere. */
const around = (query: unknown, radius: number): StructureQuery =>
  StructureQuery.then(query as StructureQuery, (ctx, sets) => {
    const near = Math.min(0.4 * Math.max(radius, 0) ** 3, ctx.inputStructure.elementCount);
    let atoms = 0;
    if (StructureSelection.isSingleton(sets)) atoms = sets.structure.elementCount;
    else for (const s of sets.structures) atoms += s.elementCount;
    ctx.foresee(atoms * (150 + near));
  });

type Regex = RegExp | Pattern;
/** Code's own pattern is JavaScript's; any other core's, which ends (`struct-query-language`'s `language/regex.ts`). */
const regexWith = (make: (ctx: QueryContext, source: string, flags: string) => Regex) =>
  C(MolScript.core.type.regex, function core_type_regex(ctx, v) {
    // without `g` and `y`: one with them matches from where its last match, of another atom, ended
    return make(ctx, `${v[0](ctx)}`, `${(v[1] && v[1](ctx)) || ''}`.replace(/[gy]/g, ''));
  });
const TrustedRegex = regexWith((_, source, flags) => new RegExp(source, flags));
const BoundedRegex = regexWith((ctx, source, flags) => {
  // (it may be another for each atom; one of many queries is read once)
  return ctx.answers.get(`${flags}/${source}`, () => new Pattern(source, flags, ctx));
});
const RegexRuntime: QuerySymbolRuntime = {
  symbol: MolScript.core.type.regex,
  compile: (ctx, args) => (isTrusted(args) ? TrustedRegex : BoundedRegex).compile(ctx, args),
};

const symbols = [
  // ============= TYPES =============

  C(MolScript.core.type.bool, function core_type_bool(ctx, v) {
    return !!v[0](ctx);
  }),
  C(MolScript.core.type.num, function core_type_num(ctx, v) {
    return +v[0](ctx);
  }),
  C(MolScript.core.type.str, function core_type_str(ctx, v) {
    return joined(ctx, '' + v[0](ctx));
  }),
  C(MolScript.core.type.empty, function core_type_empty() {
    return undefined;
  }),
  C(MolScript.core.type.list, function core_type_list(ctx, xs) {
    return QueryRuntimeArguments.forEachEval(xs, ctx, (v, i, list) => (list[i] = v), [] as any[]);
  }),
  C(MolScript.core.type.set, function core_type_set(ctx, xs) {
    return QueryRuntimeArguments.forEachEval(
      xs,
      ctx,
      function core_type_set_argEval(v, i, set) {
        return set.add(v);
      },
      new Set<any>(),
    );
  }),
  RegexRuntime,
  C(MolScript.core.type.bitflags, function core_type_bitflags(ctx, v) {
    return +v[0](ctx);
  }),
  C(MolScript.core.type.compositeKey, function core_type_compositeKey(ctx, xs) {
    return joined(
      ctx,
      QueryRuntimeArguments.forEachEval(xs, ctx, (v, i, list) => (list[i] = '' + v), [] as string[]).join('-'),
    );
  }),

  // ============= LOGIC ================
  C(MolScript.core.logic.not, (ctx, v) => !v[0](ctx)),
  C(MolScript.core.logic.and, (ctx, xs) => {
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) if (!xs[i](ctx)) return false;
    } else {
      for (const k of Object.keys(xs)) if (!xs[k](ctx)) return false;
    }
    return true;
  }),
  C(MolScript.core.logic.or, (ctx, xs) => {
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) if (xs[i](ctx)) return true;
    } else {
      for (const k of Object.keys(xs)) if (xs[k](ctx)) return true;
    }
    return false;
  }),

  // ============= RELATIONAL ================
  C(MolScript.core.rel.eq, (ctx, v) => {
    const a: unknown = v[0](ctx);
    const b: unknown = v[1](ctx);
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a === b;
  }),
  C(MolScript.core.rel.neq, (ctx, v) => {
    const a: unknown = v[0](ctx);
    const b: unknown = v[1](ctx);
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a !== b;
  }),
  C(MolScript.core.rel.lt, (ctx, v) => {
    const a = v[0](ctx) as unknown as number | string;
    const b = v[1](ctx) as unknown as number | string;
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a < b;
  }),
  C(MolScript.core.rel.lte, (ctx, v) => {
    const a = v[0](ctx) as unknown as number | string;
    const b = v[1](ctx) as unknown as number | string;
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a <= b;
  }),
  C(MolScript.core.rel.gr, (ctx, v) => {
    const a = v[0](ctx) as unknown as number | string;
    const b = v[1](ctx) as unknown as number | string;
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a > b;
  }),
  C(MolScript.core.rel.gre, (ctx, v) => {
    const a = v[0](ctx) as unknown as number | string;
    const b = v[1](ctx) as unknown as number | string;
    if (typeof a === 'string' && a.length > LongCompared) spendCompared(ctx, a, b);
    return a >= b;
  }),
  C(MolScript.core.rel.inRange, (ctx, v) => {
    const x = v[0](ctx) as unknown as number | string;
    const from = v[1](ctx) as unknown as number | string;
    const to = v[2](ctx) as unknown as number | string;
    if (typeof x === 'string' && x.length > LongCompared) {
      spendCompared(ctx, x, from);
      spendCompared(ctx, x, to);
    }
    return x >= from && x <= to;
  }),

  // ============= ARITHMETIC ================
  C(MolScript.core.math.add, (ctx, xs) => {
    let ret = 0;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret += xs[i](ctx);
    } else {
      for (const k of Object.keys(xs)) ret += xs[k](ctx);
    }
    return ret;
  }),
  C(MolScript.core.math.sub, (ctx, xs) => {
    let ret = 0;
    if (typeof xs.length === 'number') {
      if (xs.length === 1) return -xs[0](ctx);
      ret = xs[0](ctx) || 0;
      for (let i = 1, _i = xs.length; i < _i; i++) ret -= xs[i](ctx);
    } else {
      const keys = Object.keys(xs);
      if (keys.length === 1) return -xs[keys[0]](ctx);
      ret = xs[keys[0]](ctx) || 0;
      for (let i = 1, _i = keys.length; i < _i; i++) ret -= xs[keys[i]](ctx);
    }
    return ret;
  }),
  C(MolScript.core.math.mult, (ctx, xs) => {
    let ret = 1;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret *= xs[i](ctx);
    } else {
      for (const k of Object.keys(xs)) ret *= xs[k](ctx);
    }
    return ret;
  }),
  C(MolScript.core.math.div, (ctx, v) => v[0](ctx) / v[1](ctx)),
  C(MolScript.core.math.pow, (ctx, v) => Math.pow(v[0](ctx), v[1](ctx))),
  C(MolScript.core.math.mod, (ctx, v) => v[0](ctx) % v[1](ctx)),

  C(MolScript.core.math.min, (ctx, xs) => {
    let ret = Number.POSITIVE_INFINITY;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret = Math.min(xs[i](ctx), ret);
    } else {
      for (const k of Object.keys(xs)) ret = Math.min(xs[k](ctx), ret);
    }
    return ret;
  }),
  C(MolScript.core.math.max, (ctx, xs) => {
    let ret = Number.NEGATIVE_INFINITY;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret = Math.max(xs[i](ctx), ret);
    } else {
      for (const k of Object.keys(xs)) ret = Math.max(xs[k](ctx), ret);
    }
    return ret;
  }),

  C(MolScript.core.math.cantorPairing, (ctx, v) => cantorPairing(v[0](ctx), v[1](ctx))),
  C(MolScript.core.math.sortedCantorPairing, (ctx, v) => sortedCantorPairing(v[0](ctx), v[1](ctx))),
  C(MolScript.core.math.invertCantorPairing, (ctx, v) => invertCantorPairing([0, 0], v[0](ctx))),

  C(MolScript.core.math.floor, (ctx, v) => Math.floor(v[0](ctx))),
  C(MolScript.core.math.ceil, (ctx, v) => Math.ceil(v[0](ctx))),
  C(MolScript.core.math.roundInt, (ctx, v) => Math.round(v[0](ctx))),
  C(MolScript.core.math.trunc, (ctx, v) => Math.trunc(v[0](ctx))),
  C(MolScript.core.math.abs, (ctx, v) => Math.abs(v[0](ctx))),
  C(MolScript.core.math.sign, (ctx, v) => Math.sign(v[0](ctx))),
  C(MolScript.core.math.sqrt, (ctx, v) => Math.sqrt(v[0](ctx))),
  C(MolScript.core.math.cbrt, (ctx, v) => Math.cbrt(v[0](ctx))),
  C(MolScript.core.math.sin, (ctx, v) => Math.sin(v[0](ctx))),
  C(MolScript.core.math.cos, (ctx, v) => Math.cos(v[0](ctx))),
  C(MolScript.core.math.tan, (ctx, v) => Math.tan(v[0](ctx))),
  C(MolScript.core.math.asin, (ctx, v) => Math.asin(v[0](ctx))),
  C(MolScript.core.math.acos, (ctx, v) => Math.acos(v[0](ctx))),
  C(MolScript.core.math.atan, (ctx, v) => Math.atan(v[0](ctx))),
  C(MolScript.core.math.sinh, (ctx, v) => Math.sinh(v[0](ctx))),
  C(MolScript.core.math.cosh, (ctx, v) => Math.cosh(v[0](ctx))),
  C(MolScript.core.math.tanh, (ctx, v) => Math.tanh(v[0](ctx))),
  C(MolScript.core.math.exp, (ctx, v) => Math.exp(v[0](ctx))),
  C(MolScript.core.math.log, (ctx, v) => Math.log(v[0](ctx))),
  C(MolScript.core.math.log10, (ctx, v) => Math.log10(v[0](ctx))),
  C(MolScript.core.math.atan2, (ctx, v) => Math.atan2(v[0](ctx), v[1](ctx))),

  // ============= STRING ================
  C(MolScript.core.str.match, (ctx, v) => matches(ctx, v[0](ctx), v[1](ctx))),
  C(MolScript.core.str.concat, (ctx, xs) => {
    const ret: string[] = [];
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret.push(xs[i](ctx).toString());
    } else {
      for (const k of Object.keys(xs)) ret.push(xs[k](ctx).toString());
    }
    return joined(ctx, ret.join(''));
  }),

  // ============= LIST ================
  C(MolScript.core.list.getAt, (ctx, v) => v[0](ctx)[v[1](ctx)]),
  C(MolScript.core.list.equal, (ctx, v) => arrayEqual(v[0](ctx), v[1](ctx))),

  // ============= SET ================
  C(MolScript.core.set.has, function core_set_has(ctx, v) {
    const x = v[1](ctx);
    if (typeof x === 'string' && x.length > LongCompared) spendCompared(ctx, x, x);
    return v[0](ctx).has(x);
  }),
  C(MolScript.core.set.isSubset, function core_set_isSubset(ctx, v) {
    return SetUtils.isSuperset(v[1](ctx) as Set<any>, v[0](ctx) as Set<any>);
  }),

  // ============= FLAGS ================
  C(MolScript.core.flags.hasAny, (ctx, v) => {
    const test = v[1](ctx);
    const tested = v[0](ctx);
    if (!test) return !!tested;
    return (tested & test) !== 0;
  }),
  C(MolScript.core.flags.hasAll, (ctx, v) => {
    const test = v[1](ctx);
    const tested = v[0](ctx);
    if (!test) return !tested;
    return (tested & test) === test;
  }),

  // Structure

  // ============= TYPES ================
  C(MolScript.structureQuery.type.elementSymbol, (ctx, v) => ElementSymbol(v[0](ctx))),
  C(MolScript.structureQuery.type.atomName, (ctx, v) => upperCaseAny(v[0](ctx))),
  C(MolScript.structureQuery.type.bondFlags, (ctx, xs) => {
    let ret: BondType = BondType.Flag.None;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret = bondFlag(ret, xs[i](ctx));
    } else {
      for (const k of Object.keys(xs)) ret = bondFlag(ret, xs[k](ctx));
    }
    return ret;
  }),
  C(MolScript.structureQuery.type.ringFingerprint, (ctx, xs) => UnitRing.elementFingerprint(getArray(ctx, xs))),
  C(MolScript.structureQuery.type.secondaryStructureFlags, (ctx, xs) => {
    let ret: SecondaryStructureType = SecondaryStructureType.Flag.None;
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) ret = secondaryStructureFlag(ret, xs[i](ctx));
    } else {
      for (const k of Object.keys(xs)) ret = secondaryStructureFlag(ret, xs[k](ctx));
    }
    return ret;
  }),

  // TODO:

  // C(MolScript.structureQuery.type.entityType, (ctx, v) => StructureRuntime.Common.entityType(v[0](ctx))),
  // C(MolScript.structureQuery.type.authResidueId, (ctx, v) => ResidueIdentifier.auth(v[0](ctx), v[1](ctx), v[2] && v[2](ctx))),
  // C(MolScript.structureQuery.type.labelResidueId, (ctx, v) => ResidueIdentifier.label(v[0](ctx), v[1](ctx), v[2](ctx), v[3] && v[3](ctx))),

  // ============= SLOTS ================
  // TODO: slots might not be needed after all: reducer simply pushes/pops current element
  // C(MolScript.structureQuery.slot.element, (ctx, _) => ctx_.element),
  // C(MolScript.structureQuery.slot.elementSetReduce, (ctx, _) => ctx_.element),

  // ============= FILTERS ================
  D(MolScript.structureQuery.filter.pick, (ctx, xs) => Queries.filters.pick(eachSet(xs[0]), xs['test'])),
  D(MolScript.structureQuery.filter.first, (ctx, xs) => Queries.filters.first(xs[0] as any)),
  D(MolScript.structureQuery.filter.withSameAtomProperties, (ctx, xs) =>
    Queries.filters.withSameAtomProperties(eachSet(xs[0]), eachSet(xs['source']), xs['property']),
  ),
  D(MolScript.structureQuery.filter.intersectedBy, (ctx, xs) =>
    Queries.filters.areIntersectedBy(eachSet(xs[0]), xs['by'] as any),
  ),
  D(MolScript.structureQuery.filter.within, (ctx, xs) =>
    Queries.filters.within({
      query: eachSet(xs[0], 15),
      target: eachSet(xs['target'], 30),
      minRadius: xs['min-radius']?.(ctx) as any,
      maxRadius: xs['max-radius']?.(ctx) as any,
      elementRadius: xs['atom-radius'] as any,
      invert: xs['invert']?.(ctx) as any,
    }),
  ),
  D(MolScript.structureQuery.filter.isConnectedTo, (ctx, xs) =>
    Queries.filters.isConnectedTo({
      query: eachSet(xs[0]),
      target: xs['target'] as any,
      disjunct: xs['disjunct']?.(ctx) as any,
      invert: xs['invert']?.(ctx) as any,
      bondTest: xs['bond-test'],
    }),
  ),

  C(MolScript.structureQuery.type.schemaItem, function structureQuery_type_schemaItem(ctx, xs) {
    const fields: { [name: string]: unknown } = {};
    for (const name of Object.keys(xs ?? {})) fields[name] = (xs as any)[name](ctx);
    return schemaItemsFromFields(fields);
  }),

  // ============= GENERATORS ================
  D(MolScript.structureQuery.generator.atomGroups, function structureQuery_generator_atomGroups(ctx, xs) {
    const made = Queries.generators.atoms({
      entityTest: xs['entity-test'],
      chainTest: xs['chain-test'],
      residueTest: xs['residue-test'],
      atomTest: xs['atom-test'],
      groupBy: xs['group-by'],
    });
    if (!xs['group-by']) return made;
    return StructureQuery.then(made, (_, sets) => ctx.foresee(StructureSelection.structureCount(sets) * 30));
  }),

  D(MolScript.structureQuery.generator.all, function structureQuery_generator_all(ctx) {
    return Queries.generators.all;
  }),
  D(MolScript.structureQuery.generator.empty, function structureQuery_generator_empty(ctx) {
    return Queries.generators.none;
  }),
  D(MolScript.structureQuery.generator.elementSchema, function structureQuery_generator_elementSchema(ctx, xs) {
    const rows: SchemaItem[] = [];
    if (xs) {
      QueryRuntimeArguments.forEachEval(
        xs,
        ctx,
        (items: unknown) => {
          // (a value of another kind, e.g. a list or a string, would be a row which has no criteria: everything)
          if (!isRowsOfSchemaItem(items))
            throw new Error('ArgumentError: the arguments of element-schema must be schema-item.');
          for (const item of items) rows.push(item);
        },
        undefined,
      );
    }
    return Queries.generators.elementSchema(rows);
  }),
  D(MolScript.structureQuery.generator.bondedAtomicPairs, function structureQuery_generator_bondedAtomicPairs(ctx, xs) {
    return Queries.generators.bondedAtomicPairs(xs && xs[0]);
  }),
  D(MolScript.structureQuery.generator.rings, function structureQuery_generator_rings(ctx, xs) {
    return Queries.generators.rings(xs?.['fingerprint']?.(ctx) as any, xs?.['only-aromatic']?.(ctx));
  }),
  D(MolScript.structureQuery.generator.queryInSelection, function structureQuery_generator_queryInSelection(ctx, xs) {
    return Queries.generators.querySelection(xs[0] as any, xs['query'] as any, xs['in-complement']?.(ctx) as any);
  }),

  // ============= MODIFIERS ================

  D(
    MolScript.structureQuery.modifier.includeSurroundings,
    function structureQuery_modifier_includeSurroundings(ctx, xs) {
      const radius = xs['radius'](ctx);
      return Queries.modifiers.includeSurroundings(around(xs[0], radius), {
        radius,
        wholeResidues: !!(xs['as-whole-residues'] && xs['as-whole-residues'](ctx)),
        elementRadius: xs['atom-radius'],
      });
    },
  ),
  D(
    MolScript.structureQuery.modifier.surroundingLigands,
    function structureQuery_modifier_includeSurroundingLigands(ctx, xs) {
      return Queries.modifiers.surroundingLigands({
        query: xs[0] as any,
        radius: xs['radius'](ctx),
        includeWater: !!(xs['include-water'] && xs['include-water'](ctx)),
      });
    },
  ),
  D(MolScript.structureQuery.modifier.wholeResidues, function structureQuery_modifier_wholeResidues(ctx, xs) {
    return Queries.modifiers.wholeResidues(xs[0] as any);
  }),
  D(MolScript.structureQuery.modifier.union, function structureQuery_modifier_union(ctx, xs) {
    return Queries.modifiers.union(xs[0] as any);
  }),
  D(MolScript.structureQuery.modifier.expandProperty, function structureQuery_modifier_expandProperty(ctx, xs) {
    ctx.foresee(ctx.inputStructure.elementCount * 10);
    return Queries.modifiers.expandProperty(eachSet(xs[0]), xs['property']);
  }),
  D(MolScript.structureQuery.modifier.exceptBy, function structureQuery_modifier_exceptBy(ctx, xs) {
    return Queries.modifiers.exceptBy(xs[0] as any, xs['by'] as any);
  }),
  D(MolScript.structureQuery.modifier.includeConnected, function structureQuery_modifier_includeConnected(ctx, xs) {
    return Queries.modifiers.includeConnected({
      query: eachSet(xs[0]),
      bondTest: xs['bond-test'],
      wholeResidues: !!(xs['as-whole-residues'] && xs['as-whole-residues'](ctx)),
      layerCount: (xs['layer-count'] && xs['layer-count'](ctx)) || 1,
      fixedPoint: xs['fixed-point']?.(ctx) ?? false,
    });
  }),
  D(MolScript.structureQuery.modifier.intersectBy, function structureQuery_modifier_intersectBy(ctx, xs) {
    return Queries.modifiers.intersectBy(xs[0] as any, xs['by'] as any);
  }),

  // ============= COMBINATORS ================

  D(MolScript.structureQuery.combinator.merge, (ctx, xs) => Queries.combinators.merge(xs as any)),

  // ============= ATOM PROPERTIES ================

  // ~~~ CORE ~~~
  D(MolScript.structureQuery.atomProperty.core.elementSymbol, atomProp(StructureProperties.atom.type_symbol), {
    atom: (a) => a.type_symbol,
  }),
  D(MolScript.structureQuery.atomProperty.core.vdw, (ctx, xs) =>
    VdwRadius(StructureProperties.atom.type_symbol((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element)),
  ),
  D(MolScript.structureQuery.atomProperty.core.mass, (ctx, xs) =>
    AtomWeight(StructureProperties.atom.type_symbol((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element)),
  ),
  D(MolScript.structureQuery.atomProperty.core.atomicNumber, (ctx, xs) =>
    StructureProperties.atom.atomic_number((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element),
  ),
  D(MolScript.structureQuery.atomProperty.core.x, atomProp(StructureProperties.atom.x)),
  D(MolScript.structureQuery.atomProperty.core.y, atomProp(StructureProperties.atom.y)),
  D(MolScript.structureQuery.atomProperty.core.z, atomProp(StructureProperties.atom.z)),
  D(MolScript.structureQuery.atomProperty.core.sourceIndex, atomProp(StructureProperties.atom.sourceIndex)),
  D(MolScript.structureQuery.atomProperty.core.operatorName, atomProp(StructureProperties.unit.operator_name)),
  D(MolScript.structureQuery.atomProperty.core.instanceId, atomProp(StructureProperties.unit.instance_id)),
  D(MolScript.structureQuery.atomProperty.core.operatorKey, atomProp(StructureProperties.unit.operator_key)),
  D(MolScript.structureQuery.atomProperty.core.modelIndex, atomProp(StructureProperties.unit.model_index)),
  D(MolScript.structureQuery.atomProperty.core.modelLabel, atomProp(StructureProperties.unit.model_label)),
  D(MolScript.structureQuery.atomProperty.core.modelEntryId, atomProp(StructureProperties.unit.model_entry_id)),
  D(MolScript.structureQuery.atomProperty.core.atomKey, (ctx, xs) => {
    const e = (xs && xs[0] && (xs[0](ctx) as any)) || ctx.element;
    return cantorPairing(e.unit.id, e.element);
  }),

  D(MolScript.structureQuery.atomProperty.core.bondCount, (ctx, xs) =>
    bondCount(
      (xs && xs[0] && (xs[0](ctx) as any)) || ctx.element,
      xs && xs.flags ? (xs.flags(ctx) as BondType) : BondType.Flag.Covalent,
    ),
  ),

  // ~~~ TOPOLOGY ~~~

  // TODO

  // ~~~ MACROMOLECULAR ~~~

  // TODO:
  // // identifiers
  // labelResidueId: prop((env, v) => ResidueIdentifier.labelOfResidueIndex(env.context.model, getAddress(env, v).residue)),
  // authResidueId: prop((env, v) => ResidueIdentifier.authOfResidueIndex(env.context.model, getAddress(env, v).residue)),

  // keys
  D(MolScript.structureQuery.atomProperty.macromolecular.residueKey, (ctx, xs) =>
    StructureElement.residueIndex((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element),
  ),
  D(MolScript.structureQuery.atomProperty.macromolecular.chainKey, (ctx, xs) =>
    StructureElement.chainIndex((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element),
  ),
  D(MolScript.structureQuery.atomProperty.macromolecular.entityKey, (ctx, xs) =>
    StructureElement.entityIndex((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element),
  ),

  // mmCIF
  D(MolScript.structureQuery.atomProperty.macromolecular.id, atomProp(StructureProperties.atom.id)),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.isHet,
    (ctx, xs) => StructureProperties.residue.group_PDB((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element) !== 'ATOM',
  ),

  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_atom_id,
    atomProp(StructureProperties.atom.label_atom_id),
    { atom: (a) => a.label_atom_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_alt_id,
    atomProp(StructureProperties.atom.label_alt_id),
    { atom: (a) => a.label_alt_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_comp_id,
    atomProp(StructureProperties.atom.label_comp_id),
    { atom: (a) => a.label_comp_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_seq_id,
    atomProp(StructureProperties.residue.label_seq_id),
    { residue: (r) => r.label_seq_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_asym_id,
    atomProp(StructureProperties.chain.label_asym_id),
    'chain',
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.label_entity_id,
    atomProp(StructureProperties.entity.id),
    'chain',
  ),

  D(
    MolScript.structureQuery.atomProperty.macromolecular.auth_atom_id,
    atomProp(StructureProperties.atom.auth_atom_id),
    { atom: (a) => a.auth_atom_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.auth_comp_id,
    atomProp(StructureProperties.atom.auth_comp_id),
    { atom: (a) => a.auth_comp_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.auth_seq_id,
    atomProp(StructureProperties.residue.auth_seq_id),
    { residue: (r) => r.auth_seq_id },
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.auth_asym_id,
    atomProp(StructureProperties.chain.auth_asym_id),
    'chain',
  ),

  D(
    MolScript.structureQuery.atomProperty.macromolecular.pdbx_PDB_ins_code,
    atomProp(StructureProperties.residue.pdbx_PDB_ins_code),
    'residue',
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.pdbx_formal_charge,
    atomProp(StructureProperties.atom.pdbx_formal_charge),
  ),
  D(MolScript.structureQuery.atomProperty.macromolecular.occupancy, atomProp(StructureProperties.atom.occupancy)),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.B_iso_or_equiv,
    atomProp(StructureProperties.atom.B_iso_or_equiv),
  ),

  D(
    MolScript.structureQuery.atomProperty.macromolecular.entityType,
    atomProp(StructureProperties.entity.type),
    'chain',
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.entitySubtype,
    atomProp(StructureProperties.entity.subtype),
    'chain',
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.entityPrdId,
    atomProp(StructureProperties.entity.prd_id),
    'chain',
  ),
  D(MolScript.structureQuery.atomProperty.macromolecular.entityDescription, atomProp(entityDescription), 'chain'),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.objectPrimitive,
    atomProp(StructureProperties.unit.object_primitive),
  ),

  D(
    MolScript.structureQuery.atomProperty.macromolecular.isNonStandard,
    atomProp(StructureProperties.residue.isNonStandard),
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.secondaryStructureKey,
    atomProp(StructureProperties.residue.secondary_structure_key),
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.secondaryStructureFlags,
    atomProp(StructureProperties.residue.secondary_structure_type),
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.chemCompType,
    atomProp(StructureProperties.residue.chem_comp_type),
  ),
  D(
    MolScript.structureQuery.atomProperty.macromolecular.residueSourceIndex,
    atomProp(StructureProperties.residue.residueSourceIndex),
    'residue',
  ),

  D(MolScript.structureQuery.atomProperty.ihm.hasSeqId, function structureQuery_atomProperty_ihm_hasSeqId(ctx, xs) {
    const current = ctx.element;
    const seqId = xs && xs[0] && (xs[0](ctx) as any);
    if (current.unit.kind === Unit.Kind.Atomic) {
      return seqId === StructureProperties.residue.label_seq_id(current);
    }
    return (
      seqId >= StructureProperties.coarse.seq_id_begin(current) &&
      seqId <= StructureProperties.coarse.seq_id_end(current)
    );
  }),

  D(
    MolScript.structureQuery.atomProperty.ihm.overlapsSeqIdRange,
    function structureQuery_atomProperty_ihm_hasSeqId(ctx, xs) {
      const current = ctx.element;
      const beg = (xs && xs.beg && (xs.beg(ctx) as any)) ?? -Number.MAX_VALUE;
      const end = (xs && xs.end && (xs.end(ctx) as any)) ?? Number.MAX_VALUE;
      if (current.unit.kind === Unit.Kind.Atomic) {
        const value = StructureProperties.residue.label_seq_id(current);
        return value >= beg && value <= end;
      }

      const a = StructureProperties.coarse.seq_id_begin(current);
      const b = StructureProperties.coarse.seq_id_end(current);

      return (a >= beg && a <= end) || (b >= beg && b <= end) || (a <= beg && b >= end);
    },
  ),

  // ============= ATOM SET ================

  D(MolScript.structureQuery.atomSet.atomCount, function structureQuery_atomset_atomCount(ctx, xs) {
    return Queries.atomset.atomCount(ctx);
  }),

  D(MolScript.structureQuery.atomSet.countQuery, function structureQuery_atomset_countQuery(ctx, xs) {
    return Queries.atomset.countQuery(xs[0] as any)(ctx);
  }),

  D(MolScript.structureQuery.atomSet.propertySet, function structureQuery_atomset_propertySet(ctx, xs) {
    return Queries.atomset.propertySet(xs[0] as any)(ctx);
  }),

  // ============= BOND PROPERTIES ================
  D(MolScript.structureQuery.bondProperty.order, (ctx, xs) => ctx.atomicBond.order),
  D(MolScript.structureQuery.bondProperty.flags, (ctx, xs) => ctx.atomicBond.type),
  D(MolScript.structureQuery.bondProperty.key, (ctx, xs) => ctx.atomicBond.key),
  D(MolScript.structureQuery.bondProperty.atomA, (ctx, xs) => ctx.atomicBond.a),
  D(MolScript.structureQuery.bondProperty.atomB, (ctx, xs) => ctx.atomicBond.b),
  D(MolScript.structureQuery.bondProperty.length, (ctx, xs) => ctx.atomicBond.length),

  // Internal
  D(MolScript.internal.generator.bundleElement, function internal_generator_bundleElement(ctx, xs) {
    return bundleElementImpl(xs.groupedUnits(ctx), xs.ranges(ctx), xs.set(ctx));
  }),
  D(MolScript.internal.generator.bundle, function internal_generator_bundle(ctx, xs) {
    return bundleGenerator(xs.elements(ctx))(ctx);
  }),
  D(MolScript.internal.generator.current, function internal_generator_current(ctx, xs) {
    return ctx.tryGetCurrentSelection();
  }),
];

/** A shorter text (an atom's name, its id) `RegExp` matches sooner than it is looked up. */
const LongText = 16;
/** A longer one a pattern that is not code's own does not look through. */
const MaxText = 100_000;

/** Whether `regex` matches: asked once of each text, for an entity's description is that of thousands of atoms. */
function matches(ctx: QueryContext, regex: Regex, value: unknown): boolean {
  const text = `${value}`;
  if (regex instanceof RegExp) {
    if (text.length < LongText) return regex.test(text);
    return ctx.answers.matches(regex, text, () => regex.test(text));
  }
  // (what finding its answer takes: the text is hashed and compared)
  if (text.length > 31) ctx.spend(text.length >> 5);
  if (text.length > MaxText)
    throw new Error(`A text of ${text.length} letters is too long for a pattern: ${MaxText} at most.`);
  return ctx.answers.matches(regex, text, () => regex.test(text, ctx));
}

const Descriptions = new WeakMap<object, string[][]>();
/** The names of an atom's entity; read once for each entity, for a file's text is taken apart at every read. */
function entityDescription(e: StructureElement.Location): string[] {
  const column = e.unit.model.entities.data.pdbx_description;
  let read = Descriptions.get(column);
  if (!read) Descriptions.set(column, (read = []));
  const row = StructureProperties.entity.key(e);
  return (read[row] ??= StructureProperties.entity.pdbx_description(e) as string[]);
}

function atomProp(p: (e: StructureElement.Location) => any): (ctx: QueryContext, xs: any) => any {
  return (ctx, xs) => p((xs && xs[0] && (xs[0](ctx) as any)) || ctx.element);
}

/** The bonds of an atom that have one of the flags; of any kind where no flag is given (`bondFlags()`). */
function bondCount(e: StructureElement.Location, flags: BondType) {
  if (!Unit.isAtomic(e.unit)) return 0;
  const { unit } = e;
  const index = SortedArray.indexOf(unit.elements, e.element) as StructureElement.UnitIndex;
  if (index < 0) return 0;
  const has = (flag: number) => !flags || (flag & flags) !== 0;
  let count = 0;
  const { offset, edgeProps } = unit.bonds;
  for (let i = offset[index], end = offset[index + 1]; i < end; i++) if (has(edgeProps.flags[i])) count++;
  const { interUnitBonds } = e.structure;
  for (const i of interUnitBonds.getEdgeIndices(index, unit.id)) if (has(interUnitBonds.edges[i].props.flag)) count++;
  return count;
}

/** MolQL's own names of the bond types that the model calls otherwise. */
const BondFlagAliases: Record<string, BondType.Names> = {
  metallic: 'metal-coordination',
  hydrogen: 'hydrogen-bond',
  sulfide: 'disulfide',
};

function bondFlag(current: BondType, f: string): BondType {
  const name = BondFlagAliases[f] ?? f;
  return current | (BondType.isName(name) ? BondType.fromName(name) : BondType.Flag.None);
}

function secondaryStructureFlag(current: SecondaryStructureType, f: string): SecondaryStructureType {
  switch (f.toLowerCase()) {
    case 'helix':
      return current | SecondaryStructureType.Flag.Helix;
    case 'alpha':
      return current | SecondaryStructureType.Flag.Helix | SecondaryStructureType.Flag.HelixAlpha;
    case 'pi':
      return current | SecondaryStructureType.Flag.Helix | SecondaryStructureType.Flag.HelixPi;
    case '3-10':
    case '310':
      return current | SecondaryStructureType.Flag.Helix | SecondaryStructureType.Flag.Helix3Ten;
    case 'beta':
      return current | SecondaryStructureType.Flag.Beta;
    case 'strand':
      return current | SecondaryStructureType.Flag.Beta | SecondaryStructureType.Flag.BetaStrand;
    case 'sheet':
      return current | SecondaryStructureType.Flag.Beta | SecondaryStructureType.Flag.BetaSheet;
    case 'turn':
      return current | SecondaryStructureType.Flag.Turn;
    case 'bend':
      return current | SecondaryStructureType.Flag.Bend;
    case 'coil':
      return current | SecondaryStructureType.Flag.NA;
    case 'none':
      return current;
    default:
      // ignored, it would be a set of no flags, which selects the opposite
      throw new Error(`'${f}' is not a secondary structure`);
  }
}

function getArray<T = any>(ctx: QueryContext, xs: any): T[] {
  const ret: T[] = [];
  if (!xs) return ret;
  if (typeof xs.length === 'number') {
    for (let i = 0, _i = xs.length; i < _i; i++) ret.push(xs[i](ctx));
  } else {
    const keys = Object.keys(xs);
    for (let i = 0, _i = keys.length; i < _i; i++) ret.push(xs[keys[i]](ctx));
  }
  return ret;
}

(function () {
  for (const s of symbols) {
    DefaultQueryRuntimeTable.addSymbol(s);
  }
})();
