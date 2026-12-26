/**
 * Copyright (c) 2018-2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Expression } from '@molstar/struct-query-language/language/expression';
import {
  QueryContext,
  type QueryFn,
  type QueryWork,
  Structure,
  StructureQuery,
  StructureSelection,
} from '@molstar/model/model/structure';
import { Type } from '@molstar/struct-query-language/language/type';
import { Types } from '@molstar/struct-query-language/language/symbol-table/structure-query';
import type { MSymbol } from '@molstar/struct-query-language/language/symbol';
import type { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { type Column, joinColumns, onceIn, rowsOf } from './columns.js';
import { simplify } from './simplify.js';

/**
 * Registrations are counted: the same runtime (or custom property descriptor) added again increments a count and
 * removal decrements it, taking effect at zero. `DefaultQueryRuntimeTable` is shared by every plugin on a page, so one
 * plugin unregistering must not remove symbols another plugin still uses. Removing something that is not registered is
 * a no-op.
 */
export class QueryRuntimeTable {
  private addedProps = new Map<string, { desc: CustomPropertyDescriptor<any>; count: number }>();
  private map = new Map<string, { runtime: QuerySymbolRuntime; count: number }>();

  removeSymbol(runtime: QuerySymbolRuntime) {
    const entry = this.map.get(runtime.symbol.id);
    if (!entry || entry.runtime !== runtime) return;
    if (--entry.count > 0) return;
    this.map.delete(runtime.symbol.id);
  }

  addSymbol(runtime: QuerySymbolRuntime) {
    const entry = this.map.get(runtime.symbol.id);
    if (entry) {
      if (entry.runtime === runtime) {
        entry.count++;
        return;
      }
      console.warn(
        `Symbol '${runtime.symbol.id}' already added with a different runtime. Call removeSymbol/removeCustomProp before re-adding the symbol.`,
      );
    }
    this.map.set(runtime.symbol.id, { runtime, count: 1 });
  }

  addCustomProp(desc: CustomPropertyDescriptor<any>) {
    const entry = this.addedProps.get(desc.name);
    if (entry) {
      if (entry.desc === desc) entry.count++;
      return;
    }
    this.addedProps.set(desc.name, { desc, count: 1 });

    if (!desc.symbols) return;

    for (const k of Object.keys(desc.symbols)) {
      this.addSymbol((desc.symbols as any)[k]);
    }
  }

  removeCustomProp(desc: CustomPropertyDescriptor<any>) {
    const entry = this.addedProps.get(desc.name);
    if (!entry || entry.desc !== desc) return;
    if (--entry.count > 0) return;
    this.addedProps.delete(desc.name);

    if (!desc.symbols) return;

    for (const k of Object.keys(desc.symbols)) {
      this.removeSymbol((desc.symbols as any)[k]);
    }
  }

  getRuntime(id: string) {
    return this.map.get(id)?.runtime;
  }
}

export const DefaultQueryRuntimeTable = new QueryRuntimeTable();

export class QueryCompilerCtx {
  /** What does not depend on the structure is computed here. */
  constQueryContext: QueryContext;
  /** What is done once the query has run. */
  readonly atEnd: (() => void)[] = [];

  constructor(
    public table: QueryRuntimeTable,
    work?: QueryWork,
  ) {
    this.constQueryContext = new QueryContext(Structure.Empty, { work });
  }
}

export type ConstQuerySymbolFn<S extends MSymbol = MSymbol> = (
  ctx: QueryContext,
  args: QueryRuntimeArguments<S>,
) => any;
export type QuerySymbolFn<S extends MSymbol = MSymbol> = (ctx: QueryContext, args: QueryRuntimeArguments<S>) => any;

export type QueryCompiledSymbolRuntime = { kind: 'const'; value: any } | { kind: 'dynamic'; runtime: QuerySymbolFn };

export type CompiledQueryFn<T = any> = {
  isConst: boolean;
  fn: QueryFn;
  /** What the value of an atom follows from: of a constant nothing (`null`); none: from more than one column. */
  over?: Column | null;
  /** It says yes or no, and asks something of the atom. */
  isTest?: boolean;
};

export namespace QueryCompiledSymbol {
  export function Const(value: any): QueryCompiledSymbolRuntime {
    return { kind: 'const', value };
  }

  export function Dynamic(runtime: QuerySymbolFn): QueryCompiledSymbolRuntime {
    return { kind: 'dynamic', runtime };
  }
}

export namespace CompiledQueryFn {
  export function Const(value: any): CompiledQueryFn {
    return {
      isConst: true,
      over: null,
      fn: function CompiledQueryFn_Const(ctx) {
        return value;
      },
    };
  }

  export function Dynamic(fn: QueryFn): CompiledQueryFn {
    return { isConst: false, fn };
  }
}

export interface QuerySymbolRuntime {
  symbol: MSymbol;
  compile(ctx: QueryCompilerCtx, args?: Expression.Arguments): CompiledQueryFn;
}

export type QueryRuntimeArguments<S extends MSymbol> = { length?: number } & {
  [P in keyof S['args']['@type']]: QueryFn<S['args']['@type'][P]>;
};

export namespace QueryRuntimeArguments {
  export function forEachEval<S extends MSymbol, Ctx>(
    xs: QueryRuntimeArguments<S>,
    queryCtx: QueryContext,
    f: (arg: any, i: number, ctx: Ctx) => void,
    ctx: Ctx,
  ): Ctx {
    if (typeof xs.length === 'number') {
      for (let i = 0, _i = xs.length; i < _i; i++) f((xs as any)[i](queryCtx), i, ctx);
    } else {
      let i = 0;
      for (const k of Object.keys(xs)) f((xs as any)[k](queryCtx), i++, ctx);
    }
    return ctx;
  }
}

export namespace QuerySymbolRuntime {
  export function Const<S extends MSymbol<any>>(symbol: S, fn: ConstQuerySymbolFn<S>): QuerySymbolRuntime {
    return new SymbolRuntimeImpl(symbol, fn, true);
  }

  /** `over`: what the value of the current atom (no argument given) follows from, where it is one column of its model. */
  export function Dynamic<S extends MSymbol<any>>(symbol: S, fn: QuerySymbolFn<S>, over?: Column): QuerySymbolRuntime {
    return new SymbolRuntimeImpl(symbol, fn, false, over);
  }
}

/** The logic that may not ask all its arguments. */
const AsksFirst = new Set(['core.logic.and', 'core.logic.or']);
/** Asked once of a chain or a residue as it is. */
const Asked: Record<string, readonly unknown[]> = {
  'entity-test': ['chain'],
  'chain-test': ['chain'],
  'residue-test': ['chain', 'residue'],
};
/** A call, in fourths of a step (`QueryContext.called`). */
const Call = 4;

class SymbolRuntimeImpl<S extends MSymbol> implements QuerySymbolRuntime {
  compile(ctx: QueryCompilerCtx, inputArgs?: Expression.Arguments): CompiledQueryFn {
    let args: any;
    const parts: { key: string | number; compiled: CompiledQueryFn }[] = [];
    // a symbol may be called with none (`bondFlags()`, `list()`): an empty list to each that reads them
    if (!inputArgs) args = [];
    else if (Expression.isArgumentsArray(inputArgs)) {
      args = [];
      for (let key = 0; key < inputArgs.length; key++) parts.push({ key, compiled: _compile(ctx, inputArgs[key]) });
    } else {
      args = Object.create(null);
      for (const key of Object.keys(inputArgs)) parts.push({ key, compiled: _compile(ctx, inputArgs[key]) });
    }
    const constArgs = parts.every((p) => p.compiled.isConst);
    let over: CompiledQueryFn['over'] = this.isConst ? null : parts.length ? undefined : this.over;
    if (this.isConst) for (const p of parts) over = joinColumns(over, p.compiled.over);
    for (const { key, compiled } of parts) {
      const column = compiled.over;
      // (what follows from one column with all around it is asked once with it)
      const isOnce = compiled.isTest && column && !over && !Asked[key]?.includes(column);
      args[key] = isOnce ? onceIn(column, compiled.fn, ctx.atEnd) : compiled.fn;
      if (isOnce) Object.assign(args[key], { least: 1, over: rowsOf(column) });
    }

    if (this.isConst && constArgs) return CompiledQueryFn.Const(this.fn(ctx.constQueryContext, args));

    const fn =
      this.symbol.type === Types.ElementSelectionQuery ? createQueryFn(this.fn, args) : createDynamicFn(this.fn, args);
    fn.least = Call;
    fn.over = rowsOf(over);
    if (this.isConst) {
      const asked = AsksFirst.has(this.symbol.id) ? parts.slice(0, 1) : parts;
      for (const { key } of asked) fn.least += args[key].least ?? 0;
    }
    return { isConst: false, fn, over, isTest: this.isConst && this.symbol.type === Type.Bool };
  }

  constructor(
    public symbol: S,
    private fn: QuerySymbolFn<S>,
    private isConst: boolean,
    private over?: Column,
  ) {}
}

/** With what is known of it (`QueryPredicate`). */
type Compiled = QueryFn & { least?: number; over?: 'chain' | 'residue' };

function createDynamicFn<S extends MSymbol>(fn: QuerySymbolFn<S>, args: any): Compiled {
  return function DynamicFn(ctx) {
    ctx.called(Call);
    return fn(ctx, args);
  };
}

/** What making the sets of a query takes, in steps: of atoms each its own, and of others. */
const AtomSteps = 0.5;
const SetSteps = 20;

/** The runtime of a symbol that gives sets says the query (run in parts where the one around it is), or its answer. */
function createQueryFn<S extends MSymbol>(fn: QuerySymbolFn<S>, args: any): Compiled {
  const query = (ctx: QueryContext): StructureQuery => {
    ctx.called(Call);
    const made = fn(ctx, args) as StructureQuery | StructureSelection;
    return typeof made === 'function' ? made : () => made;
  };
  const counted = (ctx: QueryContext, made: StructureSelection) => {
    if (!StructureSelection.isSingleton(made)) ctx.foresee(made.structures.length * SetSteps);
    else if (made.structure !== ctx.inputStructure) ctx.foresee(made.structure.elementCount * AtomSteps);
    return made;
  };
  return Object.assign((ctx: QueryContext) => counted(ctx, query(ctx)(ctx)), {
    inParts: function* QueryFn(ctx: QueryContext) {
      return counted(ctx, yield* StructureQuery.parts(query(ctx), ctx));
    },
  });
}

function _compile(ctx: QueryCompilerCtx, expression: Expression): CompiledQueryFn {
  if (Expression.isLiteral(expression)) {
    return CompiledQueryFn.Const(expression);
  }

  if (Expression.isSymbol(expression)) {
    const runtime = ctx.table.getRuntime(expression.name);
    if (!runtime) return CompiledQueryFn.Const(expression.name);

    return runtime.compile(ctx);
  }

  if (!Expression.isSymbol(expression.head)) {
    throw new Error('Can only apply symbols.');
  }

  const compiler = ctx.table.getRuntime(expression.head.name);
  if (!compiler) {
    throw new Error(`Symbol '${expression.head.name}' is not implemented.`);
  }

  return compiler.compile(ctx, expression.args);
}

/** The query `expression` says. What it takes to read is part of `work`. */
export function compile<T = any>(expression: Expression, work?: QueryWork): QueryFn<T> {
  const ctx = new QueryCompilerCtx(DefaultQueryRuntimeTable, work);
  const { fn } = _compile(ctx, simplify(expression));
  const { atEnd } = ctx;
  if (!atEnd.length) return fn;
  const ended = () => {
    for (const end of atEnd) end();
  };
  const query = (ctx: QueryContext) => {
    try {
      return fn(ctx);
    } finally {
      ended();
    }
  };
  const { inParts } = fn as StructureQuery;
  if (!inParts) return query;
  return Object.assign(query, {
    inParts: function* (ctx: QueryContext) {
      try {
        return yield* inParts(ctx);
      } finally {
        ended();
      }
    },
  });
}
