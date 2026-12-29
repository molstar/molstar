/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Subject } from 'rxjs';
import { Task } from '@molstar/core/task';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { Theme } from '@molstar/graphics/theme/theme';
import { EmptyLoci, isEmptyLoci, type Loci } from '@molstar/model/model/loci';
import type { Structure } from '@molstar/model/model/structure';
import { Representation, type RepresentationContext, type RepresentationParamsGetter } from '../representation.js';
import type { ObjectSignature } from '@molstar/graphics/gl/precompile';
import type { SignatureContext } from '../signatures.js';
import type { LocationCallback } from '../util.js';
import type { StructureParams } from './params.js';
import { type StructureRepresentation, StructureRepresentationStateBuilder } from './representation.js';
import type { UnitsRepresentation } from './units-representation.js';
import { createLevelsOnDemand, type LevelsOnDemandKind } from '../levels-on-demand.js';
import { createMarkHistory } from '../mark-history.js';

/** What a units representation in levels reads of its kind of geometry (`UnitsLevelsRepresentation`) */
export interface UnitsLevels<P extends StructureParams> extends LevelsOnDemandKind {
  /**
   * the props of the levels of `props` for a structure, the finest first, each with the range it is drawn over; one:
   * no levels
   */
  getLevels(props: PD.Values<P>, data?: Structure): PD.Values<P>[];
  /** the levels' ranges (`LodLevelsValue.ranges`), as many: what a unit's level is told by as a view draws it */
  getViewLevels(levels: readonly PD.Values<P>[]): LodLevelsValue | undefined;
  /** what a unit's geometry of a level costs to make, about (a turn makes `TurnCost` at most) */
  getCost(props: PD.Values<P>): number;
  /** the MiB of the finer levels kept (0: all) */
  getMemory(props: PD.Values<P>): number;
}

/**
 * A units representation in levels of detail that are units representations of their own, of `create`: the coarsest
 * of every unit, a finer one of the units a view draws within its distances (`UnitsRepresentation.setUnits`), made
 * as a view draws them (the coarsest's objects' cull tells each unit's level, `setView`) and let go over the memory to
 * keep. Of a unit's levels one is drawn (`UnitsLevels.setDrawn`): the level of its distance once that and every
 * coarser one draw, till then the finest of the coarser ones that do, in its place; so a unit a level holds is held
 * by every coarser one. One level (`UnitsLevels.getLevels`): `create`'s representation as it is
 */
export function UnitsLevelsRepresentation<P extends StructureParams>(
  label: string,
  ctx: RepresentationContext,
  getParams: RepresentationParamsGetter<Structure, P>,
  create: (ctx: RepresentationContext, getParams: RepresentationParamsGetter<Structure, P>) => UnitsRepresentation<P>,
  levels: UnitsLevels<P>,
): StructureRepresentation<P> {
  let version = 0;
  const updated = new Subject<number>();
  const geometryState = new Representation.GeometryState();
  const serialize = Representation.createUpdateQueue();
  const currentState = StructureRepresentationStateBuilder.create();
  let currentTheme = Theme.createEmpty();
  let currentGraphics: GraphicsContext | undefined = ctx.graphics;
  let objectsChanged: (() => void) | undefined;
  let destroyed = false;

  let currentParams: P;
  let currentProps: PD.Values<P>;
  let currentData: Structure | undefined;
  /** the levels' props as last updated with */
  let levelProps: PD.Values<P>[] = [];

  const reprs: UnitsRepresentation<P>[] = [];
  /** the marks set, for the units a level is given later (made unmarked) */
  const marks = createMarkHistory();

  /**
   * the levels given the state before they had a structure: its layers bound to one (overpaint, transparency,
   * clipping, ...) are dropped then, so it is set again after their first update
   */
  const stateless = new Set<UnitsRepresentation<P>>();
  const add = () => {
    const repr = create(ctx, getParams);
    repr.setState(currentState);
    stateless.add(repr);
    repr.setTheme(currentTheme);
    if (currentGraphics) repr.setGraphics?.(currentGraphics);
    repr.setObjectsChanged?.(() => {
      markPartial();
      objectsChanged?.();
    });
    // the coarsest (of every unit) stays the last
    reprs.unshift(repr);
    return repr;
  };
  add();

  const coarsest = () => reprs.length - 1;

  /** the finer levels' objects hold units near the view the coarsest holds too: no new content a camera resets to */
  function markPartial() {
    for (let j = 0; j < coarsest(); ++j) for (const ro of reprs[j].renderObjects) ro.state.partial = true;
  }

  const told = () => {
    if (objectsChanged) objectsChanged();
    else updated.next(version++);
  };

  /** the finer levels' units as a view draws them: made a few a turn, let go over the memory to keep */
  const onDemand = createLevelsOnDemand(levels, {
    coarsest,
    getValues: (level, unit) => reprs[level]?.getUnitValues(unit),
    getCost: (level) => levels.getCost(levelProps[level]),
    getMemory: () => levels.getMemory(currentProps),
    async update(changed, added, runtime) {
      for (const j of changed) {
        reprs[j].setUnits(new Set(onDemand.getHeld(j)));
        await reprs[j].createOrUpdate(levelProps[j], currentData).runInContext(runtime);
        if (destroyed) return false;
        // the units given it since made unmarked
        if (added.some((a) => a.level === j)) marks.replay((l, a) => reprs[j].mark(l, a));
      }
      for (let j = 0; j < reprs.length; ++j) geometryState.add(j, reprs[j].geometryVersion);
      geometryState.snapshot();
      markPartial();
      return true;
    },
    written: (level) => reprs[level]?.valuesWritten(),
    told,
    retell() {
      const repr = reprs[coarsest()];
      repr.setView({ levels: levels.getViewLevels(levelProps)!, tell: onDemand.tell, whenMade, letGoAll, holdFinest });
      repr.valuesWritten();
      told();
    },
    run: (turn) => serialize(Task.create(`Updating '${label}' levels`, (runtime) => turn(runtime))).run(),
    isLive: () => !destroyed && !!currentData,
  });

  /** what the views told want made (`UnitsView.whenMade`): the finer levels' units, read as drawing */
  const whenMade = () => onDemand.whenSettled();
  const letGoAll = () => onDemand.letGoAll();
  /**
   * every unit at its finest level (`UnitsView.holdFinest`); none of a quality by the structure's size: its coarsest
   * is the grid the whole structure affords, what it is made at without levels
   */
  const holdFinest = () => onDemand.holdFinest(getHeldUnits());
  function getHeldUnits() {
    if ((currentProps as { quality?: string }).quality === 'auto' || !currentData) return [];
    const repr = reprs[coarsest()];
    return currentData.unitSymmetryGroups.map((g) => g.units[0].id).filter((id) => repr.getUnitValues(id));
  }

  return {
    label,
    updated,
    get groupCount() {
      return reprs[coarsest()].groupCount;
    },
    get renderObjects() {
      if (reprs.length === 1) return reprs[0].renderObjects;
      const renderObjects: GraphicsRenderObject[] = [];
      for (let i = 0, il = reprs.length; i < il; ++i) renderObjects.push(...reprs[i].renderObjects);
      return renderObjects;
    },
    get geometryVersion() {
      return geometryState.version;
    },
    get props() {
      return currentProps;
    },
    get params() {
      return currentParams;
    },
    createOrUpdate: (props: Partial<PD.Values<P>> = {}, data?: Structure) => {
      const newData = !!data && data !== currentData;
      if (data && newData) {
        currentParams = getParams(ctx, data);
        if (!currentProps) currentProps = PD.getDefaultValues(currentParams) as PD.Values<P>;
      }
      // the same object over its updates, as `createMulti`'s: what compares props by identity sees none changed
      Object.assign(currentProps, props);
      // without a context no view wants the finer levels: the props' own quality alone
      const next = currentGraphics ? levels.getLevels(currentProps, data ?? currentData) : [currentProps];

      const task = Task.create(`Creating or updating '${label}' representation`, async (runtime) => {
        if (data) currentData = data;
        // the coarsest level draws every unit whole while the levels are made again, one after another
        // (`levels-of-detail.md §1`)
        onDemand.setPaused(true);
        let removed = false;
        try {
          // other levels, or another structure (its units'): the finer levels' units as a view draws them, anew
          if (next.length !== reprs.length || newData) onDemand.reset();
          // the finest ones: the coarsest, of every unit, is kept as that
          while (reprs.length > next.length) {
            const dropped = reprs.shift()!;
            stateless.delete(dropped);
            dropped.destroy();
            removed = true;
          }
          while (reprs.length < next.length) add();
          onDemand.setCount(next.length - 1);
          levelProps = next;
          const c = coarsest();
          const view = c > 0 ? levels.getViewLevels(next) : undefined;
          for (let j = 0; j <= c; ++j) {
            const repr = reprs[j];
            repr.setUnits(j < c ? new Set(onDemand.getHeld(j)) : undefined);
            repr.setView(
              j === c && view ? { levels: view, tell: onDemand.tell, whenMade, letGoAll, holdFinest } : undefined,
            );
            await repr.createOrUpdate(next[j], currentData).runInContext(runtime);
            if (stateless.delete(repr) && currentData) repr.setState(currentState);
            geometryState.add(j, repr.geometryVersion);
          }
          geometryState.snapshot();
          markPartial();
        } finally {
          // also where an update threw: a level made again read anew before it draws (`refreshAll`)
          onDemand.setPaused(false);
          onDemand.refreshAll();
          // held while updated (an export's): the levels made anew at their finest too
          onDemand.holdAgain(getHeldUnits());
        }
        if (removed) objectsChanged?.();
        updated.next(version++);
      });
      return serialize(task);
    },
    get state() {
      return currentState;
    },
    get theme() {
      return currentTheme;
    },
    getLoci: (pickingId: PickingId) => {
      for (let i = 0, il = reprs.length; i < il; ++i) {
        const loci = reprs[i].getLoci(pickingId);
        if (!isEmptyLoci(loci)) return loci;
      }
      return EmptyLoci;
    },
    // of every unit: the coarsest level's
    getAllLoci: () => reprs[coarsest()].getAllLoci(),
    eachLocation: (cb: LocationCallback) => reprs[coarsest()].eachLocation(cb),
    mark: (loci: Loci, action: MarkerAction) => {
      // kept for the units a level is given later
      if (reprs.length > 1) marks.record(loci, action);
      let marked = false;
      for (let i = 0, il = reprs.length; i < il; ++i) marked = reprs[i].mark(loci, action) || marked;
      return marked;
    },
    setObjectsChanged: (changed) => {
      objectsChanged = changed;
    },
    getStructureRootHashes: () => reprs[coarsest()].getStructureRootHashes?.(),
    setState: (state) => {
      StructureRepresentationStateBuilder.update(currentState, state);
      for (let i = 0, il = reprs.length; i < il; ++i) reprs[i].setState(state);
      // a layer may regroup the units into other objects
      markPartial();
    },
    setTheme: (theme: Theme) => {
      currentTheme = theme;
      for (let i = 0, il = reprs.length; i < il; ++i) reprs[i].setTheme(theme);
    },
    setGraphics(graphics: GraphicsContext) {
      currentGraphics = graphics;
      for (let i = 0, il = reprs.length; i < il; ++i) reprs[i].setGraphics?.(graphics);
    },
    getSignatures(props: PD.Values<P>, ctx: SignatureContext) {
      const signatures: ObjectSignature[] = [];
      const next = levels.getLevels(props, currentData);
      for (let i = 0, il = next.length; i < il; ++i) {
        signatures.push(...((reprs[i] ?? reprs[0]).getSignatures?.(next[i], ctx) ?? []));
      }
      return signatures;
    },
    destroy() {
      destroyed = true;
      onDemand.dispose();
      for (let i = 0, il = reprs.length; i < il; ++i) reprs[i].destroy();
    },
  };
}
