/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import type { PluginContext } from '@molstar/engine/context';
import type { Representation } from '@molstar/graphics/repr/representation';
import type { StateObjectCell } from '@molstar/core/state';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';

export function registerDefault(ctx: PluginContext) {
  SyncRepresentationToCanvas(ctx);
  SyncStructureRepresentation3DState(ctx); // should be AFTER SyncRepresentationToCanvas
  UpdateRepresentationVisibility(ctx);
}

export function SyncRepresentationToCanvas(ctx: PluginContext) {
  const events = ctx.state.data.events;
  events.object.created.subscribe((e) => {
    if (!SO.isRepresentation3D(e.obj)) return;
    updateVisibility(e.state.cells.get(e.ref)!, e.obj.data.repr);
    e.obj.data.repr.setState({ syncManually: true });
    ctx.canvas3d?.add(e.obj.data.repr);
    updateMadeMeanwhile(ctx, e.ref);
  });
  events.object.updated.subscribe((e) => {
    if (e.oldObj && SO.isRepresentation3D(e.oldObj)) {
      ctx.canvas3d?.remove(e.oldObj.data.repr);
      e.oldObj.data.repr.destroy();
    }

    if (!SO.isRepresentation3D(e.obj)) {
      return;
    }

    updateVisibility(e.state.cells.get(e.ref)!, e.obj.data.repr);
    if (e.action === 'recreate') {
      e.obj.data.repr.setState({ syncManually: true });
    }
    ctx.canvas3d?.add(e.obj.data.repr);
    if (e.action === 'recreate') updateMadeMeanwhile(ctx, e.ref);
  });
  events.object.removed.subscribe((e) => {
    if (!SO.isRepresentation3D(e.obj)) return;
    ctx.canvas3d?.remove(e.obj.data.repr);

    e.obj.data.repr.destroy();
  });
}

export function SyncStructureRepresentation3DState(ctx: PluginContext) {
  // TODO: figure out how to do transform composition here?
  const events = ctx.state.data.events;
  events.object.created.subscribe((e) => {
    if (!SO.Molecule.Structure.Representation3DState.is(e.obj)) return;
    const data = e.obj.data as SO.Molecule.Structure.Representation3DStateData;
    data.repr.setState(data.state);
    ctx.canvas3d?.update(data.repr);
  });
  events.object.updated.subscribe((e) => {
    if (!SO.Molecule.Structure.Representation3DState.is(e.obj)) return;
    const data = e.obj.data as SO.Molecule.Structure.Representation3DStateData;
    data.repr.setState(data.state);
    ctx.canvas3d?.update(data.repr);
  });
  events.object.removed.subscribe((e) => {
    if (!SO.Molecule.Structure.Representation3DState.is(e.obj)) return;
    const data = e.obj.data as SO.Molecule.Structure.Representation3DStateData;
    data.repr.setState(data.initialState);
    ctx.canvas3d?.update(data.repr);
  });
}

/**
 * Adds the representations that exist to the plugin's canvas, as `SyncRepresentationToCanvas` and
 * `SyncStructureRepresentation3DState` add each when it is made: a canvas attached after a load draws the scene. Each is
 * then updated for the canvas's context: what was made without one lacks what is made for drawing (levels of detail).
 */
export function addRepresentationsToCanvas(ctx: PluginContext) {
  const canvas3d = ctx.canvas3d;
  if (!canvas3d) return;
  const states: SO.Molecule.Structure.Representation3DStateData[] = [];
  for (const cell of ctx.state.data.cells.values()) {
    const obj = cell.obj;
    if (SO.isRepresentation3D(obj)) {
      updateVisibility(cell, obj.data.repr);
      obj.data.repr.setState({ syncManually: true });
      canvas3d.add(obj.data.repr);
    } else if (obj && SO.Molecule.Structure.Representation3DState.is(obj)) {
      states.push(obj.data as SO.Molecule.Structure.Representation3DStateData);
    }
  }
  // after the representations, as the sync behaviors run (their transforms set on what was added)
  for (const data of states) {
    data.repr.setState(data.state);
    canvas3d.update(data.repr);
  }
  const making = new Set<string>();
  for (const cell of ctx.state.data.cells.values()) {
    if (cell.status === 'pending' || cell.status === 'processing') making.add(cell.transform.ref);
    updateForCanvas(ctx, cell);
  }
  MadeMeanwhile.set(ctx, making);
}

/** by plugin, the cells being made as its canvas was attached: maybe without the canvas's context */
const MadeMeanwhile = new WeakMap<PluginContext, Set<string>>();

function updateMadeMeanwhile(ctx: PluginContext, ref: string) {
  if (MadeMeanwhile.get(ctx)?.delete(ref)) updateForCanvas(ctx, ctx.state.data.cells.get(ref));
}

/** The representation of `cell` updated for the attached canvas's context, and added again */
function updateForCanvas(ctx: PluginContext, cell: StateObjectCell | undefined) {
  const { canvas3d } = ctx;
  const graphics = canvas3d?.graphics;
  if (!canvas3d || !graphics || !cell || !SO.isRepresentation3D(cell.obj)) return;
  const { repr } = cell.obj.data;
  if (!repr.setGraphics) return;
  repr.setGraphics(graphics);
  const updating = repr
    .createOrUpdate()
    .run()
    .then(() => {
      // not where it is gone or the canvas is another meanwhile
      if (ctx.canvas3d === canvas3d && SO.isRepresentation3D(cell.obj) && cell.obj.data.repr === repr) {
        canvas3d.add(repr);
      }
    })
    .catch((e) => console.error('Updating a representation for the attached canvas failed', e));
  graphics.resources.pending.track(updating, 'representation update for the attached canvas');
}

/** Removes the scene's representations from `canvas3d` (not destroyed: the scene stays), see `PluginContext.detachCanvas3d`. */
export function removeRepresentationsFromCanvas(ctx: PluginContext, canvas3d: Canvas3D) {
  for (const cell of ctx.state.data.cells.values()) {
    if (SO.isRepresentation3D(cell.obj)) canvas3d.remove(cell.obj.data.repr);
  }
  canvas3d.commit(true);
}

export function UpdateRepresentationVisibility(ctx: PluginContext) {
  ctx.state.data.events.cell.stateUpdated.subscribe((e) => {
    const cell = e.state.cells.get(e.ref)!;
    if (!SO.isRepresentation3D(cell.obj)) return;

    if (updateVisibility(cell, cell.obj.data.repr)) {
      ctx.canvas3d?.syncVisibility();
    }
  });
}

function updateVisibility(cell: StateObjectCell, r: Representation<any>) {
  if (r.state.visible === !!cell.state.isHidden) {
    r.setState({ visible: !cell.state.isHidden });
    return true;
  } else {
    return false;
  }
}
