/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Expression } from '@molstar/struct-query-language/language/expression';
import {
  type QueryFn,
  type QueryWork,
  queryWorkOf,
  type QueryTurns,
  Structure,
  StructureQuery,
  StructureSelection as Sel,
  QueryContext,
} from '@molstar/model/model/structure';
import { Script } from '@molstar/model/script/script';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import type { PluginStateObject as SO } from '../objects.js';

export { StructureQueryHelper };
namespace StructureQueryHelper {
  /** The clock is looked at after a query is read, however short: a long one takes a tenth of a second. */
  const CreateSteps = 10_000;

  export interface CacheEntry {
    script?: Script;
    expression: Expression;
    compiled: QueryFn<Sel>;
    originalStructure: Structure;
    currentStructure: Structure;
  }

  export function isUnchanged(entry: CacheEntry, query: Script | Expression, structure: Structure) {
    if (entry.currentStructure !== structure) return false;
    if (Script.is(query)) {
      return !!entry.script && Script.areEqual(entry.script, query);
    }
    return entry.expression === query;
  }

  /** What reading and running it takes is part of `work`: by default the change being made to the scene it is in. */
  export function create(structure: Structure, query: Script | Expression, work = queryWorkOf(structure)): CacheEntry {
    const script = Script.is(query) ? query : void 0;
    if (script) work?.spendText(script.expression.length, structure.elementCount);
    const expression = Script.is(query) ? Script.toExpression(query) : query;
    const compiled = compile<Sel>(expression, work);

    return { script, expression, compiled, originalStructure: structure, currentStructure: structure };
  }

  export function run(entry: CacheEntry, structure: Structure, work: QueryWork | undefined = queryWorkOf(structure)) {
    return entry.compiled(new QueryContext(structure, { work }));
  }

  export function createAndRun(structure: Structure, query: Script | Expression, work?: QueryWork) {
    const entry = create(structure, query, work);
    return { entry, selection: run(entry, structure, work) };
  }

  export function updateStructure(entry: CacheEntry, structure: Structure) {
    entry.currentStructure = structure;
    return run(entry, structure);
  }

  /**
   * `createAndRun` in parts, for a transform (`QueryWorkMeter.run`): what is read of the text, made of it and asked of
   * the atoms. `turns`: those of the page; none: it runs through.
   */
  export function* createAndRunInParts(
    structure: Structure,
    query: Script | Expression,
    turns: QueryTurns | undefined,
    work = queryWorkOf(structure),
  ): StructureQuery.Parts<{ entry: CacheEntry; selection: Sel }> {
    if (turns?.isDue) yield;
    const entry = create(structure, query, work);
    if (turns?.tick(CreateSteps)) yield;
    return { entry, selection: yield* runInParts(entry, structure, turns, work) };
  }

  export function* runInParts(
    entry: CacheEntry,
    structure: Structure,
    turns: QueryTurns | undefined,
    work: QueryWork | undefined = queryWorkOf(structure),
  ): StructureQuery.Parts {
    if (turns?.isDue) yield;
    return yield* StructureQuery.parts(entry.compiled, new QueryContext(structure, { work, turns }));
  }

  export function* updateStructureInParts(
    entry: CacheEntry,
    structure: Structure,
    turns: QueryTurns | undefined,
  ): StructureQuery.Parts {
    entry.currentStructure = structure;
    return yield* runInParts(entry, structure, turns);
  }

  export function updateStructureObject(obj: SO.Molecule.Structure, selection: Sel, label?: string) {
    const s = Sel.unionStructure(selection);
    obj.label = `${label || 'Selection'}`;
    obj.description = Structure.elementDescription(s);
    obj.data = s;
  }
}
