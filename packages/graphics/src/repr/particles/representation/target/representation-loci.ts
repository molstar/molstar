/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { type MarkerAction, MarkerActions } from '@molstar/core/util/marker-action';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { EmptyLoci, EveryLoci, isEveryLoci, type Loci as ModelLoci } from '@molstar/model/model/loci';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import type { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import type { MarkHistory } from '../../../mark-history.js';
import { type MergedEntry, pickMergedLoci } from '../../../merged.js';
import type { Representation } from '../../../representation.js';
import type { LocationCallback } from '../../../util.js';
import type { TargetVisual } from './common.js';
import {
  type createExpandedMarkerState,
  getExpandedInstance,
  getLevelLoci,
  type TemplateCopyMarkers,
} from './expanded.js';
import type { TargetSlotsObject } from './paged-object.js';
import type { ExpandedVisual } from './representation-entries.js';

/** what the loci and marking read of the representation's state */
export interface TargetLociHost {
  readonly targetVisuals: ReadonlyMap<number, TargetVisual>;
  /** a list with templates drawn by its copies' poses: its templates' leaf targets' visuals, by target id */
  readonly expandedVisuals: ReadonlyMap<number, ExpandedVisual>;
  /** the marks set, for the visuals a level is given later */
  readonly levelMarks: MarkHistory;
  readonly copyMarkers: TemplateCopyMarkers;
  readonly expandedMarkers: ReturnType<typeof createExpandedMarkerState>;
  /** the list drawn */
  getParticles(): ParticleList | undefined;
  /** the list given */
  getList(): ParticleList | undefined;
  /** an untiled list drawn by the store: its copy ordered by tile */
  getReordered(): ParticleTiles.TileOrdered | undefined;
  /** what the visuals draw */
  getDrawn(): ParticleList | undefined;
  /** a slot list's object on GPU culling */
  getSlots(): TargetSlotsObject | undefined;
  getMergedByType(): ReadonlyMap<string, MergedEntry<TargetVisual>>;
  getState(): Representation.State;
  /** whether visuals are made later of what is drawn */
  keepsMarks(): boolean;
}

export type TargetLoci = ReturnType<typeof createTargetLoci>;

export function createTargetLoci(host: TargetLociHost) {
  const { targetVisuals, expandedVisuals, levelMarks, copyMarkers, expandedMarkers } = host;
  /** per particle of the given list its index in `reordered`'s */
  let reorderedRank: Int32Array | undefined;

  /** the particle of index `i` of what the visuals draw: a flattened slot list's its key (its slot) */
  function particleLoci(i: number) {
    const drawn = host.getDrawn();
    const _particles = host.getParticles();
    const index = drawn && drawn !== _particles && drawn.keys ? drawn.keys[i] : i;
    return Particle.Loci(_particles!, OrderedSet.ofSingleton(index));
  }

  function getMergedLoci(pickingId: PickingId): ModelLoci | undefined {
    const _particles = host.getParticles();
    if (!_particles) return undefined;
    return pickMergedLoci(host.getMergedByType(), pickingId, (visual, index, localInstanceId) => {
      const indices = visual.particleIndices;
      return !indices || localInstanceId < 0 || localInstanceId >= OrderedSet.size(indices)
        ? EmptyLoci
        : particleLoci(OrderedSet.getAt(indices, localInstanceId));
    });
  }

  /** a loci of the drawn list as the given list's (a flattened list's instances by path) */
  function toListLoci(loci: ModelLoci): ModelLoci {
    const _particles = host.getParticles();
    const _list = host.getList();
    const reordered = host.getReordered();
    if (reordered && _list && Particle.isLoci(loci) && loci.particles === _particles)
      return Particle.Loci(_list, mapIndices(loci.indices, reordered.order));
    if (!_list || _list === _particles || !Particle.isLoci(loci) || loci.particles !== _particles) return loci;
    return ParticleNesting.fromFlatIndices(_list, loci.indices);
  }

  function getLoci(pickingId: PickingId): ModelLoci {
    return toListLoci(getDrawnLoci(pickingId));
  }

  function getDrawnLoci(pickingId: PickingId): ModelLoci {
    const _particles = host.getParticles();
    const slots = host.getSlots();
    if (!_particles) return EmptyLoci;
    if (slots) {
      const loci = slots.getLoci(pickingId) ?? EmptyLoci;
      // a list drawn as its tiles' slot list (`ParticleTileView.ofWhole`): its slots its indices
      if (Particle.isLoci(loci) && loci.particles !== _particles) return Particle.Loci(_particles, loci.indices);
      return loci;
    }

    const mergedLoci = getMergedLoci(pickingId);
    if (mergedLoci !== undefined) return mergedLoci;

    // a template's leaf target: its draw slot the copy and the template particle (`getExpandedInstance`)
    for (const [targetId, e] of expandedVisuals) {
      const visual = targetVisuals.get(targetId);
      const ro = visual?.renderObject;
      if (!ro || ro.id !== pickingId.objectId || !visual!.particleIndices) continue;
      const instance = getExpandedInstance(
        ro,
        e.copies.tops,
        visual!.particleIndices,
        pickingId.instanceId,
        e.level?.indices,
      );
      return instance ? ParticleNesting.ofInstance(_particles, instance.top, instance.local) : EmptyLoci;
    }

    const { objectId, instanceId } = pickingId;
    for (const visual of targetVisuals.values()) {
      if (visual.renderObject && visual.renderObject.id === objectId) {
        // instanceId is local to this target visual; map to global particle index
        const indices = visual.particleIndices;
        if (!indices || instanceId < 0 || instanceId >= OrderedSet.size(indices)) return EmptyLoci;
        return particleLoci(OrderedSet.getAt(indices, instanceId));
      }
    }
    return EmptyLoci;
  }

  function getAllLoci(): ModelLoci[] {
    const _particles = host.getParticles();
    if (!_particles) return [];
    return [toListLoci(Particle.Loci(_particles, OrderedSet.ofRange(0, _particles.count - 1)))];
  }

  function eachLocation(cb: LocationCallback) {
    const _particles = host.getParticles();
    if (!_particles) return;
    const particles = _particles;
    const loc = Particle.Location(particles, 0);
    for (let i = 0; i < particles.count; i++) {
      loc.index = i;
      cb(loc, false);
    }
  }

  /** a loci of the given list as the drawn list's: an untiled list's in its copy ordered by tile (`reordered`) */
  function toDrawnLoci(loci: ModelLoci): ModelLoci {
    const _particles = host.getParticles();
    const _list = host.getList();
    const reordered = host.getReordered();
    if (!reordered || !_particles || !Particle.isLoci(loci) || loci.particles !== _list) return loci;
    if (!reorderedRank) {
      const { order } = reordered;
      reorderedRank = new Int32Array(order.length);
      for (let k = 0; k < order.length; ++k) reorderedRank[order[k]] = k;
    }
    return Particle.Loci(_particles, mapIndices(loci.indices, reorderedRank));
  }

  function mark(loci: ModelLoci, action: MarkerAction): boolean {
    const _particles = host.getParticles();
    const _list = host.getList();
    const reordered = host.getReordered();
    const slots = host.getSlots();
    const drawn = host.getDrawn();
    if (!_particles) return false;
    if (!MarkerActions.is(host.getState().markerActions, action)) return false;
    // a loci of the given list with templates marked as its flattened list's
    if (reordered) loci = toDrawnLoci(loci);
    else if (_list !== _particles && Particle.isLoci(loci) && loci.particles === _list)
      loci = ParticleNesting.toFlatLoci(loci);
    if (!isEveryLoci(loci) && (!Particle.isLoci(loci) || loci.particles !== _particles)) return false;
    // all of it: a list with templates' by its instances (a loci's size counts them), not its top particles
    const all = ParticleNesting.hasTemplates(_particles)
      ? ParticleNesting.getExpandedCount(_particles)
      : _particles.count;
    if (Particle.isLoci(loci) && Particle.lociSize(loci) === all) {
      // Change to `EveryLoci` to allow for downstream optimizations
      loci = EveryLoci;
    }
    if (slots) return slots.mark(loci, action);
    // a flattened slot list: its loci by slot, its visuals' by index
    if (drawn !== _particles) return false;
    if (expandedVisuals.size > 0) return markExpanded(_particles, loci, action);
    if (host.keepsMarks()) {
      // kept for the visuals made later (a level's, a target's sticks)
      levelMarks.record(loci, action);
    }
    let changed = false;
    for (const visual of targetVisuals.values()) changed = visual.mark(loci, action) || changed;
    return changed;
  }

  /**
   * A list with templates drawn by its copies: its copies' markers by copy (`TemplateCopyMarkers`), a template's
   * particles in every copy and every particle by its objects' own; its own leaves' visuals as a flat list's
   */
  function markExpanded(list: ParticleList, loci: ModelLoci, action: MarkerAction) {
    const { changed: copiesChanged, templateWide } = copyMarkers.mark(list, loci, action);
    const every = isEveryLoci(loci);
    let changed = copiesChanged;
    for (const [targetId, visual] of targetVisuals) {
      const e = expandedVisuals.get(targetId);
      const ro = visual.renderObject;
      if (!e || !ro) {
        changed = visual.mark(loci, action) || changed;
        continue;
      }
      // the image grown: another texture
      ValueCell.updateIfChanged((ro.values as any).tCopyMarkers, copyMarkers.image);
      expandedMarkers.restore(ro);
      const locals = templateWide.get(e.template);
      const own = every ? loci : locals && getLevelLoci(list, e.template, locals, e.level);
      if (own) changed = visual.mark(own, action) || changed;
      expandedMarkers.apply(ro, copyMarkers.isMarked(e.template, e.target));
    }
    return changed;
  }

  /** `reorderedRank` made again: another list ordered by tile */
  function clearRank() {
    reorderedRank = undefined;
  }

  return { getLoci, getAllLoci, eachLocation, toDrawnLoci, mark, clearRank };
}

/** `indices` each by `map` (`map[i]` an index's own), as a sorted set */
function mapIndices(indices: OrderedSet<number>, map: ArrayLike<number>): OrderedSet<number> {
  const out = new Int32Array(OrderedSet.size(indices));
  let k = 0;
  OrderedSet.forEach(indices, (i) => {
    out[k++] = map[i];
  });
  return SortedArray.ofUnsortedArray(out);
}
