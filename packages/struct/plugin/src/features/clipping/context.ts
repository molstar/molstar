/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the clipping commands share (plugin › Tools › Clipping): the cuts, the representations a cut can be on, the
// direction toward the viewer, a cut's params applied over it and the one commit a step writes. Its users: the commands
// (`index.ts`), the placement (`add.ts`) and the kept-whole part (`keep-whole.ts`).

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell } from '@molstar/core/state';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import type { CameraModel } from '../camera/model.js';
import { checkParams, type CutDrawing, type CutParams, draw, vec } from './params.js';
import {
  type Cut,
  type CutObject,
  clippableCells,
  coneScale,
  findCuts,
  reshape,
  rotated,
  shapeAxis,
  turnedTo,
  twisted,
  withObject,
} from './cuts.js';
import { afterRemoval, hasLayer, layerOf, structureOf, writeLayer } from './kept.js';

/**
 * Clipping's need: something loaded, a structure or a volume (plugin › Tools › Clipping: a cut is on representations,
 * a volume's too). Not `loaded-structure`: a map loaded alone is cut (Clip this… on its row).
 */
export function somethingLoaded(ctx: { models: object }): true | { message: string; code: string } {
  const roots = (ctx.models as { scene?: { roots: { value: readonly unknown[] } } }).scene?.roots.value;
  if (roots && !roots.length) {
    const code = 'struct.command.nothing-loaded';
    return { message: codeMessage(code), code };
  }
  return true;
}

/** The helpers every clipping command shares, over one plugin's engine and config. */
export function clipContext(ctx: StructFeatureContext) {
  const { engine, config } = ctx;
  const state = () => engine.state.data;
  const placement = () => config.clipping.placement;
  const camera = () => (ctx.models as { camera?: CameraModel }).camera;

  const cuts = (): Cut[] => findCuts(state(), engine.managers.structure.component.state.options.clipObjects.objects);
  const cutOf = (ref: Ref): Cut => {
    const cut = cuts().find((c) => c.ref === ref);
    if (!cut) {
      throw codedError('struct.clipping.not-found', `No cut '${ref}'`, undefined, undefined, {
        cuts: cuts().map((c) => c.ref),
      });
    }
    return cut;
  };
  const cell = (ref: Ref) => state().cells.get(ref)!;

  /** The representation cells a list of refs names; each must be clippable. */
  const clippable = (refs: readonly Ref[]): StateObjectCell[] =>
    refs.map((ref) => {
      const c = state().cells.get(ref);
      if (!c || !RepresentationClip.isClippable(c)) {
        throw codedError('struct.clipping.no-representation', `'${ref}' is not a representation that can be cut`);
      }
      return c;
    });

  /** A representation's type (its params' `type.name`). */
  const typeOf = (c: StateObjectCell) =>
    (c.transform.params as { type?: { name?: string } } | undefined)?.type?.name ?? '';

  /** The clippable representations at or under a node (a component, a volume, a representation). */
  const underNode = (ref: Ref): StateObjectCell[] => {
    if (!state().cells.has(ref)) throw codedError('struct.scene.not-found', `No node '${ref}'`);
    return clippableCells(state()).filter((c) => {
      for (let t = c.transform; ; t = cell(t.parent).transform) {
        if (t.ref === ref) return true;
        if (t.parent === t.ref) return false;
      }
    });
  };

  /**
   * A drawn cut whose host (the representation its drawing hangs from) it left: drawn again under its first one, in
   * the same step (plugin › Tools › Clipping, Drawn: redrawing outside a step would leave two when the step is undone).
   */
  const followDrawing = async (before: Cut) => {
    if (!before.drawing || !before.object.tag) return;
    const host = state().tree.transforms.get(before.drawing)?.parent;
    const now = cuts().find((c) => c.ref === before.ref);
    if (!now || (host && now.targets.includes(host))) return;
    const b = engine.build();
    const kept = state().cells.get(before.drawing)?.transform.params as CutDrawing | undefined;
    if (state().cells.has(before.drawing)) b.delete(before.drawing);
    draw(b, now.targets[0], before.object.tag, kept);
    await b.commit();
  };

  /** The clippable representations under the given structures (by tree ancestry). */
  const underStructures = (structures: ReadonlySet<Ref>): StateObjectCell[] =>
    clippableCells(state()).filter((c) => {
      for (let t = c.transform; t.parent !== t.ref; t = cell(t.parent).transform) {
        if (structures.has(t.parent)) return true;
      }
      return false;
    });

  const under = { structures: underStructures, node: underNode };
  /** A cut placed from a target: a chunk of its own (`selected.ts`), loaded at the first such cut. */
  const selected = () => import('./selected.js');

  /** Toward the viewer: the attached camera's, else the configured. */
  const toward = (): Vec3 => {
    const c = camera()?.view().value;
    const v = c ? Vec3.sub(Vec3(), vec(c.position), vec(c.target)) : Vec3.create(...placement().direction);
    return Vec3.magnitude(v) > 0 ? v : Vec3.create(0, 0, 1);
  };

  /** Writes `objects` per representation as one commit: each cell's params and, where bits moved, its layer. */
  const write = async (edits: readonly { repr: StateObjectCell; previous?: CutObject; next?: CutObject }[]) => {
    // the variant is one for the scene (`clipping.settings`): a cut written takes the options'
    const variant = engine.managers.structure.component.state.options.clipObjects.variant;
    const b = engine.build();
    const s = state();
    for (const { repr, previous, next } of edits) {
      const params = withObject(repr.transform.params, previous, next, variant);
      // a removed object's index: the later objects' kept bits move up one (the layer keeps meaning its own cut)
      if (previous && !next && structureOf(repr) && hasLayer(s, repr)) {
        const at = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
          RepresentationClip.sameCut(o, previous),
        );
        if (at >= 0) writeLayer(s, b, repr, afterRemoval(layerOf(s, repr), at));
      }
      b.to(repr.transform.ref).update(params as never);
    }
    await b.commit();
  };

  /** The object with the changes of `p` over it: another shape first (keeping place, direction, twist, size), then each given value. */
  const changed = (object: CutObject, p: CutParams, sizeFrom: () => number): CutObject => {
    checkParams(p);
    let o = object;
    if (p.shape && p.shape !== o.type) o = reshape(o, p.shape, p.size ?? sizeFrom(), placement());
    const next: CutObject = { ...o, position: Vec3.clone(o.position), scale: Vec3.clone(o.scale) };
    if (p.invert !== undefined) next.invert = p.invert;
    if (p.position) next.position = vec(p.position);
    if (p.rotation) next.rotation = { axis: Vec3.normalize(Vec3(), vec(p.rotation.axis)), angle: p.rotation.angle };
    const normal = p.normal ?? p.direction;
    if (normal) next.rotation = turnedTo(next, vec(normal));
    if (p.twist !== undefined)
      next.rotation = twisted(next.type, rotated(next.rotation, shapeAxis(next.type)), p.twist);
    if (next.type === 'infiniteCone') {
      if (p.angle !== undefined) next.scale = coneScale(p.angle);
    } else if (next.type !== 'plane') {
      if (p.scale) next.scale = vec(p.scale);
      else if (p.size !== undefined)
        next.scale =
          next.type === 'cylinder' ? Vec3.create(p.size, next.scale[1], p.size) : Vec3.create(p.size, p.size, p.size);
    }
    return next;
  };

  return {
    state,
    placement,
    cuts,
    cutOf,
    cell,
    clippable,
    typeOf,
    underNode,
    followDrawing,
    under,
    selected,
    toward,
    write,
    changed,
  };
}

export type ClipContext = ReturnType<typeof clipContext>;
