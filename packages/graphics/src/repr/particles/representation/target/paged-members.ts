/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { type Loci as ModelLoci, isEveryLoci } from '@molstar/model/model/loci';
import {
  getParticleTargetGroups,
  Particle,
  type ParticleList,
  ParticleTarget,
} from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import { createObjectColor } from '@molstar/graphics/geo/geometry/color-data';
import { createEmptyOverpaint } from '@molstar/graphics/geo/geometry/overpaint-data';
import { createEmptyTransparency } from '@molstar/graphics/geo/geometry/transparency-data';
import { createEmptyEmissive } from '@molstar/graphics/geo/geometry/emissive-data';
import { createEmptySubstance } from '@molstar/graphics/geo/geometry/substance-data';
import { createEmptyClipping } from '@molstar/graphics/geo/geometry/clipping-data';
import { createEmptyWiggle } from '@molstar/graphics/geo/geometry/wiggle-data';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Visual } from '../../../visual.js';
import { createTargetLociApply, mapTargetLayers, setTargetLayers, type TargetLayers } from './layers.js';
import { createTargetLevelColors, type ListLevels } from './list-levels.js';
import type { TargetMember } from './member.js';
import { createTargetParticleTransform, isPosesGeometry } from './particle-transform.js';

/** What the members are read of: the store object's (`paged.ts`), as last updated */
export interface PagedMembersSource {
  readonly list: ParticleList;
  readonly targets: ReadonlyMap<number, ParticleTarget>;
  readonly theme: Theme;
  /** colors a target's (`ColorTheme.targetColor`), not a particle's */
  readonly byMember: boolean;
  /** the particles' colors by store index */
  readonly colors: DataArray<Uint8Array>;
  /** the levels of color by the list, and the particles' by those of a color a copy (a texel a level, by store index) */
  readonly listLevels: ListLevels;
  readonly copyColors: DataArray<Uint8Array>;
  /** the store index of a slot, -1 where none */
  readonly indexOf: (slot: number) => number;
  /** the store index of an instance of a list with templates by its path, -1 where none */
  readonly indexOfInstance: (top: number, local: number) => number;
  /** whether a loci is of what the store draws: another list's draws nothing */
  readonly isDrawn: (loci: Particle.Loci) => boolean;
  readonly layers: TargetLayers;
  readonly placement: Mat4;
  /** the transient transform, shared by the members: moved without reading them again */
  readonly preview: ValueCell<Mat4>;
  /** a target's member as the object read draws it, the finest made; undefined where another object draws it */
  readonly memberOf: (target: number) => TargetMember | undefined;
}

/**
 * A store object's targets as render objects of their own, each with its copies as instances (transforms, colors, layers)
 * as an object off the store has them: for what reads the instances on the CPU (`getMergedMembers`: geometry export,
 * debug helpers), not drawn. Every copy of the list is written out, of a list with templates its expansion too: made
 * when asked for
 */
export function createPagedMembers(object: GraphicsRenderObject, source: PagedMembersSource): GraphicsRenderObject[] {
  const { list, targets, theme, layers, placement } = source;
  const nested = ParticleNesting.hasTemplates(list);
  // a flat list of the same particles: a list drawn whole as it is (its indices the slots), else by slot (`keys`)
  const whole = ParticleTileView.getWholeList(list);
  const flat = nested ? ParticleNesting.flatten(list) : (whole ?? ParticleSlots.flatten(list));
  const slots = list.pages && !whole ? (flat.keys as Int32Array) : undefined;

  /** a loci of what the store draws as `flat`'s */
  const toFlat = (loci: ModelLoci): ModelLoci | undefined => {
    if (isEveryLoci(loci)) return loci;
    if (!Particle.isLoci(loci) || !source.isDrawn(loci)) return undefined;
    if (nested) return ParticleNesting.toFlatLoci(loci);
    if (!slots) return Particle.Loci(flat, loci.indices);
    const indices: number[] = [];
    OrderedSet.forEach(loci.indices, (slot) => {
      const i = SortedArray.indexOf(slots as unknown as SortedArray, slot);
      if (i >= 0) indices.push(i);
    });
    return Particle.Loci(flat, OrderedSet.ofSortedArray(indices));
  };
  const flatLayers = mapTargetLayers(layers, toFlat);

  function getInstanceColors(indices: OrderedSet<number>, count: number, data: DataArray<Uint8Array>, texels: number) {
    // the store's own, as drawn: a template particle's every copy's
    const out = createDataArray(count * texels, 4, Uint8Array);
    const from = data.array;
    const size = texels * 4;
    for (let k = 0; k < count; ++k) {
      const i = OrderedSet.getAt(indices, k);
      let index: number;
      if (nested) {
        const { top, local } = ParticleNesting.getPath(list, i, _path);
        index = source.indexOfInstance(top, local);
      } else {
        index = source.indexOf(slots ? slots[i] : i);
      }
      const at = index * size;
      if (at < 0) continue;
      for (let c = 0; c < size; ++c) out.array[k * size + c] = from[at + c];
    }
    return out;
  }

  const members: GraphicsRenderObject[] = [];
  const { targetIds, sets } = getParticleTargetGroups(flat);
  for (let g = 0; g < targetIds.length; ++g) {
    const target = targets.get(targetIds[g]);
    const member = target && source.memberOf(targetIds[g]);
    const count = OrderedSet.size(sets[g]);
    if (!member || count === 0) continue;
    const { type, values } = member.renderObject;
    const { geometry } = member;
    const own: { [k: string]: ValueCell<any> } = {
      ...createTargetParticleTransform(
        flat,
        sets[g],
        geometry.boundingSphere,
        // no grid of cells: not culled
        0,
        0,
        false,
        undefined,
        ParticleTarget.getCenter(target),
        false,
        isPosesGeometry(geometry.kind),
      ),
      uObjectTransform: source.preview,
      boundingSphere: ValueCell.create(Sphere3D()),
      ...getEmptyLayers(),
    };
    if (source.byMember) {
      const color = (theme.color as ColorTheme<any>).targetColor!(targetIds[g])!;
      const { tColor, colorType, dColorType } = createObjectColor(color) as unknown as typeof own;
      Object.assign(own, { tColor, colorType, dColorType });
    } else {
      own.tColor = ValueCell.create(getInstanceColors(sets[g], count, source.colors, 1));
    }
    const { target: targetLevels, copy: copyLevels } = source.listLevels;
    if (targetLevels.length > 0) {
      own.tTargetColor = ValueCell.create(createTargetLevelColors(source.listLevels, targetIds[g]));
    }
    if (copyLevels.length > 0) {
      own.tCopyColor = ValueCell.create(getInstanceColors(sets[g], count, source.copyColors, copyLevels.length));
    }
    // one surface, the finest made: not the levels the store draws of it
    if (type === 'texture-mesh' && 'lodLevels' in values) own.lodLevels = ValueCell.create([]);
    const o: GraphicsRenderObject = {
      id: object.id,
      type,
      values: Object.assign(Object.create(values), own),
      state: object.state,
      materialId: object.materialId,
    };
    // the bounds of the instances as placed
    Visual.setTransform(o, placement);
    setTargetLayers(o, flatLayers, createTargetLociApply(sets[g]));
    members.push(o);
  }
  return members;
}

const _path = { top: 0, local: 0 };

/** cells of no layers, a member's own (their strengths its target's member's) */
function getEmptyLayers() {
  const cells: { [k: string]: ValueCell<any> } = {
    ...createEmptyOverpaint(),
    ...createEmptyTransparency(),
    ...createEmptyEmissive(),
    ...createEmptySubstance(),
    ...createEmptyClipping(),
    ...createEmptyWiggle(),
  };
  for (const k of Object.keys(cells)) if (k.endsWith('Strength')) delete cells[k];
  return cells;
}
