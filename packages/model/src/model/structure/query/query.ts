/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Structure } from '../structure.js';
import { StructureSelection } from './selection.js';
import { QueryContext, type QueryFn, type QueryContextOptions } from './context.js';

/** Called, it runs through; `inParts`, where it has them, stops wherever the page is due its turn (`ctx.turns`). */
interface StructureQuery extends QueryFn<StructureSelection> {
  readonly inParts?: (ctx: QueryContext) => StructureQuery.Parts;
}
namespace StructureQuery {
  export type Parts<T = StructureSelection> = Generator<void, T, void>;

  /** The query whose parts end at each `yield`: `if (ctx.turns?.isDue) yield`, or by `tick` where no step is counted. */
  export function ofParts(inParts: (ctx: QueryContext) => Parts): StructureQuery {
    return Object.assign((ctx: QueryContext) => through(inParts(ctx)), { inParts });
  }

  export function through<T>(parts: Parts<T>): T {
    let part = parts.next();
    while (!part.done) part = parts.next();
    return part.value;
  }

  /** `query` within another's parts. */
  export function* parts(query: StructureQuery, ctx: QueryContext): Parts {
    return query.inParts ? yield* query.inParts(ctx) : query(ctx);
  }

  /** `query`, then `end` with what it found. */
  export function then(
    query: StructureQuery,
    end: (ctx: QueryContext, found: StructureSelection) => void,
  ): StructureQuery {
    const ended = (ctx: QueryContext, found: StructureSelection) => {
      end(ctx, found);
      return found;
    };
    return Object.assign((ctx: QueryContext) => ended(ctx, query(ctx)), {
      inParts: function* (ctx: QueryContext) {
        return ended(ctx, yield* parts(query, ctx));
      },
    });
  }

  export function run(query: StructureQuery, structure: Structure, options?: QueryContextOptions) {
    return query(new QueryContext(structure, options));
  }

  export function loci(query: StructureQuery, structure: Structure, options?: QueryContextOptions) {
    const sel = query(new QueryContext(structure, options));
    return StructureSelection.toLociWithSourceUnits(sel);
  }
}

export { StructureQuery };
