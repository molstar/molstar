/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree's lazy part (plugin › Tools › State tree): what applies under a node, the forms' definitions, and
// what `state.apply` and `state.run-action` resolve their transformer or action and params by; v5's actions come with
// it. A chunk loaded at the first such run: the plugin's start carries none of it.

import { type StateAction, type StateObject, StateTransform, StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import { cellOf } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StateApplicable, StateParams } from './index.js';
import type { StateTreeModel } from './model.js';

export { addV5Actions } from './v5-actions.js';

/** What the part reads through: the engine, the model, and how a node is named (a ref or a selector). */
export interface StatePartsHost {
  readonly engine: PluginContext;
  model(): StateTreeModel;
  /** The node a ref or a selector of one names, `root` allowed. */
  parentOf(what: string): Ref;
}

const named = (d: { display: { name: string; description?: string } }, id: string): StateApplicable => ({
  id,
  name: d.display.name,
  ...(d.display.description ? { description: d.display.description } : {}),
});
const byName = (a: StateApplicable, b: StateApplicable) => a.name.localeCompare(b.name);

/** `params` checked against a definition (EC-246) and normalized over its defaults; wrong ones refused. */
export function normalizedParams(definition: PD.Params, defaults: object, params: object | undefined): object {
  const problem = params ? checkArgs(paramFields(definition), params, 'params.') : undefined;
  if (problem) {
    throw codedError('struct.state.bad-params', problem.message, undefined, undefined, {
      field: problem.field,
      allowed: problem.allowed,
    });
  }
  return PD.normalizeParams(definition, { ...defaults, ...params }, 'all');
}

export function stateParts(h: StatePartsHost) {
  const { engine } = h;
  const state = () => engine.state.data;
  const actionsUnder = (parent: Ref): StateAction[] => {
    const cell = cellOf(engine, parent);
    return cell.obj ? [...state().actions.fromCell(cell, engine)] : [];
  };
  const actionsOf = (ref: Ref) => actionsUnder(ref).map((a) => a.definition.display.name);
  const transformersUnder = (parent: Ref) => {
    const obj = cellOf(engine, parent).obj;
    if (!obj) return [];
    return StateTransformer.getAll().filter(
      (t) => t.definition.from.some((f) => f.is(obj)) && (t.definition.isApplicable?.(obj, engine) ?? true),
    );
  };
  const findTransformer = (id: string) => {
    const transformer = StateTransformer.getAll().find((t) => t.id === id);
    if (!transformer) {
      throw codedError('struct.state.no-transformer', `No transformer '${id}'`, undefined, undefined, {
        transformers: StateTransformer.getAll().map((t) => t.id),
      });
    }
    return transformer;
  };
  const findAction = (ref: Ref, action: string) => {
    const found = actionsUnder(ref).find((a) => a.definition.display.name === action || a.id === action);
    if (!found) {
      throw codedError(
        'struct.state.no-action',
        `'${action}' does not apply to '${h.model().get(ref)?.label ?? ref}'`,
        undefined,
        undefined,
        { actions: actionsOf(ref) },
      );
    }
    return found;
  };
  /** A transformer's params under `parent` (none: no params). */
  const paramsUnder = (transformer: StateTransformer, parent: Ref): PD.Params => {
    const obj = cellOf(engine, parent).obj;
    try {
      return (transformer.definition.params?.(obj as StateObject, engine) as PD.Params) ?? {};
    } catch (e) {
      // a parent that failed has no object, and some definitions read it: no form until it builds
      if (!obj) return {};
      throw e;
    }
  };

  return {
    actionsOf,
    /**
     * `params` checked against the definition the run would use (EC-246): `invalid` before anything runs; a node,
     * transformer or action that is not there is the run's to say.
     */
    paramsProblem(kind: 'transformer' | 'action', where: string, id: string, params: object | undefined) {
      if (!params) return undefined;
      let definition: PD.Params;
      try {
        const at = h.parentOf(where);
        definition =
          kind === 'transformer'
            ? paramsUnder(findTransformer(id), at)
            : ((findAction(at, id).definition.params?.(cellOf(engine, at).obj!, engine) as PD.Params) ?? {});
      } catch {
        return undefined;
      }
      const problem = checkArgs(paramFields(definition), params, 'params.');
      return problem ? { message: problem.message, field: problem.field, code: 'struct.state.bad-params' } : undefined;
    },
    /** What applies under `parent`; the actions only for an origin that may run them. */
    applicable(parent: Ref, actions: boolean) {
      return {
        actions: actions
          ? actionsUnder(parent)
              .map((a) => named(a.definition, a.id))
              .sort(byName)
          : [],
        transformers: transformersUnder(parent)
          .map((t) => named(t.definition, t.id))
          .sort(byName),
      };
    },
    readParams(args: { ref: string; transformer?: string; action?: string }, one: (what: string) => Ref): StateParams {
      if (args.action !== undefined) {
        const ref = h.parentOf(args.ref);
        const action = findAction(ref, args.action);
        const obj = cellOf(engine, ref).obj!;
        const definition = (action.definition.params?.(obj, engine) as PD.Params) ?? {};
        return { definition, values: action.createDefaultParams(obj, engine) as Record<string, unknown> };
      }
      if (args.transformer !== undefined) {
        const definition = paramsUnder(findTransformer(args.transformer), h.parentOf(args.ref));
        return { definition, values: PD.getDefaultValues(definition) as Record<string, unknown> };
      }
      const cell = cellOf(engine, one(args.ref));
      const definition = paramsUnder(cell.transform.transformer, cell.transform.parent);
      return { definition, values: (cell.transform.params ?? {}) as Record<string, unknown> };
    },
    /** `state.apply`'s transformer under `parent` and its params, checked and normalized. */
    applyPlan(parent: Ref, id: string, params: object | undefined) {
      const transformer = findTransformer(id);
      const parentCell = cellOf(engine, parent);
      if (parent !== StateTransform.RootRef && !transformer.definition.from.some((f) => f.is(parentCell.obj))) {
        throw codedError(
          'struct.state.no-transformer',
          `'${id}' does not apply to '${h.model().get(parent)?.label ?? parent}'`,
        );
      }
      const definition = paramsUnder(transformer, parent);
      return { transformer, params: normalizedParams(definition, PD.getDefaultValues(definition), params) };
    },
    /** `state.run-action`'s action on `ref` and its params, checked and normalized. */
    actionPlan(ref: Ref, name: string, params: object | undefined) {
      const action = findAction(ref, name);
      const obj = cellOf(engine, ref).obj!;
      const definition = (action.definition.params?.(obj, engine) as PD.Params) ?? {};
      return { action, params: normalizedParams(definition, action.createDefaultParams(obj, engine), params) };
    },
  };
}

export type StateParts = ReturnType<typeof stateParts>;
