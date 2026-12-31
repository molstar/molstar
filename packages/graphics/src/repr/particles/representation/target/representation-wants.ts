/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import type { LevelsOnDemand } from '../../../levels-on-demand.js';
import type { MergeableEntry } from '../../../merged.js';
import type { TargetVisual } from './common.js';
import type { LevelWants, TargetEntry } from './representation-entries.js';
import { FarMakeAhead } from './far-levels.js';
import { type createTargetFarStage, FarGroup } from './representation-far.js';
import type { createTargetNearSlots } from './representation-near.js';
import { BallsGroup, type createTargetSticksStage } from './representation-sticks.js';
import type { createResidentSurfaceLevels } from './resident-levels.js';

/** the merged group of the targets whose GPU surfaces' levels their one member draws (`resident-levels.ts`) */
export const ResidentGroup = 'resident';

/** what the wants read of the representation's state, and what they call back into */
export interface TargetViewWantsHost {
  readonly levelWants: Map<string, LevelWants>;
  readonly levelsOf: Map<number, LodLevelsValue>;
  readonly residentRecords: ValueCell<number>;
  readonly onDemand: LevelsOnDemand;
  readonly resident: ReturnType<typeof createResidentSurfaceLevels>;
  readonly near: Pick<ReturnType<typeof createTargetNearSlots>, 'tellNearView' | 'whenLevelsMade'>;
  readonly far: Pick<ReturnType<typeof createTargetFarStage>, 'getFarWants'>;
  readonly sticks: Pick<ReturnType<typeof createTargetSticksStage>, 'getWants'>;
  getMemberLevels(id: number): LodLevelsValue | undefined;
  getLevelCount(): number;
  getViewLevels(): LodLevelsValue | undefined;
  getLevelGroup(level: number): string;
  isDestroyed(): boolean;
  levelWritten(level: number): void;
  groupWritten(group: string): void;
  told(): void;
}

/** What a view tells the merged objects of a flat list's targets of the levels it draws (`MergedWants`) */
export function createTargetViewWants(host: TargetViewWantsHost) {
  const { levelWants, levelsOf, residentRecords, onDemand, resident, near, far, sticks } = host;

  let lateTimer: ReturnType<typeof setTimeout> | undefined;
  /** a view not looked at for its wants (a moving one's once a while) told again, if no later one is */
  function retellSoon() {
    lateTimer ??= setTimeout(() => {
      lateTimer = undefined;
      const levelCount = host.getLevelCount();
      if (host.isDestroyed() || (levelCount < 2 && resident.size === 0)) return;
      for (const wants of levelWants.values()) wants.version += 1;
      if (levelCount > 1) host.levelWritten(levelCount - 1);
      if (resident.size > 0) host.groupWritten(ResidentGroup);
      host.told();
    }, MergedWantsTimes.retellMs);
  }

  function clearLate() {
    if (lateTimer !== undefined) clearTimeout(lateTimer);
    lateTimer = undefined;
  }

  /** the members of a merged object of resident surfaces told by a view (`resident-levels.ts`), as `getLevelWants` */
  function getResidentWants(key: string, entries: readonly MergeableEntry<TargetVisual>[]) {
    let wants = levelWants.get(key);
    if (!wants) {
      const ids: number[] = [];
      const items: number[] = [];
      wants = {
        finest: new Uint8Array(0),
        count: 0,
        version: 0,
        made: false,
        byInstance: true,
        ids,
        used: true,
        drawn: true,
        records: residentRecords,
        memberLevels: (i) => getResidentLevels(ids[i]),
        late: retellSoon,
        want(members, levels, distances) {
          clearLate();
          items.length = 0;
          for (let i = 0, il = members.length; i < il; ++i) items.push(ids[members[i]] ?? -1);
          resident.tell(items, levels, distances);
        },
        whenMade: () => resident.whenMade(),
        letGoAll: () => resident.letGoAll(),
        finestValues: (i) => resident.getFinestValues(ids[i]),
      };
      levelWants.set(key, wants);
    }
    const n = entries.length;
    wants.ids.length = 0;
    for (let i = 0; i < n; ++i) wants.ids.push((entries[i] as TargetEntry).id);
    if (wants.finest.length < n) wants.finest = new Uint8Array(n);
    wants.count = n;
    wants.levels = getResidentLevels(wants.ids[0]);
    wants.version += 1;
    wants.used = true;
    return wants;
  }
  function getResidentLevels(id: number) {
    let levels = levelsOf.get(id);
    if (!levels && (levels = resident.getWantedLevels(id, FarMakeAhead))) levelsOf.set(id, levels);
    return levels;
  }
  /**
   * The members of a coarsest level's merged object (of the group `key`) told by a view (`MergedWants`): every one it
   * draws a copy of and its level by the nearest, its finer levels objects of their own
   */
  function getLevelWants(key: string, entries: readonly MergeableEntry<TargetVisual>[]) {
    if (entries[0]?.group === FarGroup) return far.getFarWants(key, entries);
    if (entries[0]?.group === BallsGroup) return sticks.getWants(key, entries);
    if (entries[0]?.group === ResidentGroup) return getResidentWants(key, entries);
    const levelCount = host.getLevelCount();
    const viewLevels = host.getViewLevels();
    if (levelCount < 2 || !viewLevels || entries[0].group !== host.getLevelGroup(levelCount - 1)) return undefined;
    let wants = levelWants.get(key);
    if (!wants) {
      const ids: number[] = [];
      const items: number[] = [];
      wants = {
        finest: new Uint8Array(0),
        count: 0,
        version: 0,
        made: false,
        byInstance: true,
        ids,
        used: true,
        memberLevels: (i) => host.getMemberLevels(ids[i]),
        late: retellSoon,
        view: near.tellNearView,
        want(members, levels, distances) {
          clearLate();
          items.length = 0;
          for (let i = 0, il = members.length; i < il; ++i) items.push(ids[members[i]] ?? -1);
          onDemand.tell(items, levels, distances);
        },
        whenMade: near.whenLevelsMade,
        letGoAll: () => onDemand.letGoAll(),
      };
      levelWants.set(key, wants);
    }
    const n = entries.length;
    wants.ids.length = 0;
    for (let i = 0; i < n; ++i) wants.ids.push((entries[i] as TargetEntry).id);
    // every member told (its finer levels held elsewhere): none of its own
    if (wants.finest.length < n) wants.finest = new Uint8Array(n);
    wants.count = n;
    wants.levels = viewLevels;
    wants.version += 1;
    wants.used = true;
    return wants;
  }

  return { getLevelWants, clearLate };
}
