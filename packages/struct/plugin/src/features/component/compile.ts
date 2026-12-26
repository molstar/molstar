/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A component's target compiled (plugin › Scene › Components as targets), with the target reader's forms.

import type { PluginContext } from '@molstar/engine/context';
import { EngineTransformers } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import {
  type Address,
  type ComponentType,
  compileAddress,
  componentTargetOf,
  drawnTargetOf,
  type ScriptExpression,
  type Target,
} from './target.js';

/** A component node's target: what it was made from, while that is what it draws (`drawnTargetOf`). */
export const drawnTarget = (ctx: StructFeatureContext, ref: Ref): Target | undefined =>
  drawnTargetOf(ctx.engine, ref, (a) => ctx.targets.compile(a, ctx.models.scene.structureOf(ref)));

/** A node's target compiled, or the component type of `address`; `other` compiles the target reader's forms. */
export function compileTarget(
  engine: PluginContext,
  address: Address,
  other?: (address: Address) => ScriptExpression,
): ComponentType {
  return compileAddress(
    address,
    (ref) => {
      const t = engine.state.data.cells.get(ref)?.transform.transformer.id;
      if (t === EngineTransformers.structureFromModel || t === EngineTransformers.structureFromTrajectory) {
        return 'structure';
      }
      return other ? drawnTargetOf(engine, ref, other) : componentTargetOf(engine, ref);
    },
    other,
  );
}

/** The target reader's compile, for what a component holds (addresses, other languages, extensions' keywords). */
export const readerCompile = (ctx: StructFeatureContext, structure?: Ref) => (address: Address) =>
  ctx.targets.compile(address, structure);
