/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  fillMergeRecord,
  type MergeableValues,
  type MergedInstanceSource,
} from '@molstar/graphics/gl/renderable/merged';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { VisualContext } from '../../../visual.js';
import { createParticleTargetPropsProvider, type ParticleTargetRepresentationProps } from './common.js';
import { createTargetMember, type TargetMember } from './member.js';
import type { StoreObject } from './paged-object.js';
import { hasTargetAtoms } from './target-parts.js';
import {
  getBallsBare,
  getBallsLevels,
  getSticksBytes,
  getTargetSticksProps,
  releaseTargetSticks,
  withPreparedSticks,
} from './sticks.js';
import { createSticksOnDemand } from './sticks-on-demand.js';

export interface StoreSticksHost {
  /** whether `target` is one of the list's */
  has(target: number): boolean;
  /** the sticks of `target`, none without bonds */
  make(target: number, runtime: RuntimeContext): Promise<TargetMember | undefined>;
  /** the targets whose sticks were made or let go: their records written again, their balls grown or not */
  written(targets: ReadonlySet<number>): void;
  /** the sticks of `target` let go */
  release(target: number): void;
  /** what is drawn changed */
  told(): void;
  /** `turn` run once the owner's updates before it are done, one at a time */
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  /** the bytes of the sticks kept (0: all) */
  getMemory(): number;
  isLive(): boolean;
}

/**
 * The sticks of a page store's ball & stick targets: made once a cull counts copies of a target's balls at their finest
 * level, its balls grown till then (`createSticksOnDemand`)
 */
export function createStoreSticks(host: StoreSticksHost) {
  let version = 0;
  function retell() {
    version += 1;
    host.told();
  }
  const sticks = createSticksOnDemand<TargetMember>({
    canMake: host.has,
    make: host.make,
    commit(targets) {
      host.written(targets);
      retell();
    },
    release: host.release,
    getBytes: (member) => getSticksBytes(member.renderObject),
    getMemory: host.getMemory,
    retell,
    run: host.run,
    isLive: host.isLive,
  });
  return {
    ...sticks,
    /** bumped where a view is to be told again (`MergedInstanceSource.paged.wants`) */
    get version() {
      return version;
    },
    dispose() {
      sticks.clearTimers();
      sticks.clear();
    },
  };
}

/** what the ball & stick targets read of the store's objects (`paged.ts`), and what they call back into */
export interface StoreBallAndStickHost {
  readonly graphics: GraphicsContext | undefined;
  readonly materialId: number;
  readonly objects: readonly StoreObject[];
  /** per pool member its object and its target, -1 none */
  readonly memberObject: readonly (StoreObject | undefined)[];
  readonly poolTargets: readonly number[];
  readonly poolMapping: number;
  /** by target its member: its balls */
  readonly members: ReadonlyMap<number, TargetMember>;
  readonly targets: ReadonlyMap<number, ParticleTarget> | undefined;
  readonly theme: Theme | undefined;
  readonly props: ParticleTargetRepresentationProps | undefined;
  /** those of the update running */
  readonly updatingProps: ParticleTargetRepresentationProps | undefined;
  readonly lodFirst: number;
  /** whether ball & stick targets have sticks */
  hasSticks(): boolean;
  isLive(): boolean;
  /** what the objects' members read changed */
  membersWritten(): void;
  fillExtra(o: StoreObject, m: number, by: TargetMember, of: StoreObject): void;
  clearExtra(o: StoreObject, m: number): void;
  createObject(
    key: string,
    like: TargetMember,
    props: ParticleTargetRepresentationProps,
    companionOf?: StoreObject,
  ): StoreObject;
  showMade(): void;
  told(): void;
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
}

/**
 * A page store's targets drawn as ball & stick: which have sticks, their balls by them, and the objects that draw them
 * beside the balls'
 */
export function createStoreBallAndStick(host: StoreBallAndStickHost) {
  /** what a cull tells of the copies of the balls of `o`: the targets of those at their finest level, their sticks' */
  function createSticksWants(o: StoreObject): NonNullable<MergedInstanceSource['paged']>['wants'] {
    return {
      get version() {
        return sticks.version;
      },
      get mapping() {
        return host.poolMapping;
      },
      withRaster: o.type === 'spheres',
      tell(records, _blocks, segments, stride) {
        const ids: number[] = [];
        const words = stride / 4;
        for (let m = 0; m < segments && m < host.poolTargets.length; ++m) {
          const t = host.poolTargets[m];
          if (host.memberObject[m] === o && t >= 0 && records[m * words + 1] > 0 && hasSticks(t)) ids.push(t);
        }
        sticks.tell(ids);
      },
      whenMade: sticks.whenMade,
      letGoAll: sticks.letGoAll,
      holdFinest: () => sticks.holdFinest(host.poolTargets.filter((t) => t >= 0 && hasSticks(t))),
    };
  }

  /** whether the targets are drawn as ball & stick, with sticks */
  const isBallAndStick = () =>
    host.hasSticks() && (host.updatingProps ?? host.props)?.structure.type === 'ball-and-stick';
  const getBalls = (target: number) =>
    (host.members.get(target)?.renderObject.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined)?.lodLevels;
  /** whether `target` has sticks to be made: of atoms (not a bead), a coarse read's not */
  function hasSticks(target: number) {
    const t = host.targets?.get(target);
    if (!t || (t.kind !== 'structure' && t.kind !== 'sites') || !isBallAndStick()) return false;
    return hasTargetAtoms(t) && !((getBalls(target)?.ref.value.base ?? 1) > 1);
  }
  /**
   * the sticks of the ball & stick targets (`paged-sticks.ts`): an object beside their balls' (`companionOf`), its
   * record of a member filled once its sticks are made
   */
  const sticks = createStoreSticks({
    has: (target) => !!host.targets?.has(target) && !!host.theme && !!host.props,
    make: (target, runtime) =>
      makeSticks(
        { graphics: host.graphics, runtime } as VisualContext,
        host.targets!.get(target)!,
        host.theme!,
        host.props!,
      ),
    release: (target) => releaseTargetSticks(host.targets?.get(target)),
    written(targets) {
      host.membersWritten();
      let made = false;
      for (const t of targets) setBalls(t);
      // of a member no page draws now too: as it is where one does again
      for (let m = 0; m < host.poolTargets.length; ++m) {
        const t = host.poolTargets[m];
        if (!targets.has(t) || !host.props) continue;
        const o = host.memberObject[m];
        const values = host.members.get(t)?.renderObject.values as unknown as MergeableValues | undefined;
        if (!o || !values) continue;
        fillMergeRecord(o.pool[m], values, ['lodLevels']);
        o.changedMembers.add(m);
        made = fillSticks(m, host.props) || made;
      }
      if (made) host.showMade();
    },
    told: host.told,
    run: host.run,
    getMemory: () => (host.props?.structure.stickMemory ?? 0) * 1024 * 1024,
    isLive: host.isLive,
  });
  async function makeSticks(
    ctx: VisualContext,
    t: ParticleTarget,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
  ) {
    const targetProps = getTargetSticksProps(createParticleTargetPropsProvider(props, host.lodFirst)(t));
    const member = await withPreparedSticks(t, host.graphics, () =>
      createTargetMember(ctx, t, theme, targetProps, host.graphics, host.materialId),
    );
    return (member.renderObject.values.drawCount.ref.value as number) > 0 ? member : undefined;
  }
  /** a target's balls at their finest level by its sticks: made, to be made or none */
  function setBalls(target: number) {
    const cell = getBalls(target);
    const value = cell?.ref.value;
    if (!cell || !value?.balls || value.length === 0) return;
    const bare = getBallsBare(sticks, target);
    if ((value.bare ?? false) !== bare) ValueCell.update(cell, getBallsLevels(value, bare));
  }
  /** member `m`'s record of sticks filled where they are made, else none's; whether an object was made for them */
  function fillSticks(m: number, props: ParticleTargetRepresentationProps) {
    const o = host.memberObject[m];
    if (!o || (o.type !== 'spheres' && o.type !== 'mesh')) return false;
    const member = sticks.get(host.poolTargets[m]);
    // an object of one kind of sizes and colors each: by type or by group
    const { siteTypes, dCylinderSites } = (member?.renderObject.values ?? {}) as {
      siteTypes?: ValueCell<boolean>;
      dCylinderSites?: ValueCell<boolean>;
    };
    // and between sites or not
    const key = `${o.key}|sticks|t:${!!siteTypes?.ref.value}|s:${!!dCylinderSites?.ref.value}`;
    for (const x of host.objects) {
      if (x.companionOf === o && x.extras.has(m) && (!member || x.key !== key)) host.clearExtra(x, m);
    }
    if (!member) return false;
    let beside = host.objects.find((x) => x.companionOf === o && x.key === key);
    const isNew = !beside;
    beside ??= host.createObject(key, member, props, o);
    if (beside.extras.get(m) !== member) host.fillExtra(beside, m, member, o);
    return isNew;
  }
  return { sticks, isBallAndStick, createSticksWants, makeSticks, setBalls, fillSticks };
}
