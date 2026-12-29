/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet } from '@molstar/core/data/int';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Loci as ModelLoci } from '@molstar/model/model/loci';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { MarkHistory } from '../../../mark-history.js';
import type { MergeableEntry } from '../../../merged.js';
import type { Representation } from '../../../representation.js';
import {
  createTargetVisual,
  type ParticleTargetProps,
  type ParticleTargetRepresentationProps,
  type TargetVisual,
} from './common.js';
import type { TargetLayers } from './layers.js';
import {
  applyState,
  getStateLayers,
  type LevelWants,
  type TargetEntry,
  type TargetUpdateQueue,
} from './representation-entries.js';
import {
  getBallsBare,
  getBallsLevels,
  getSticksBytes,
  getSticksEnd,
  getTargetSticksProps,
  withPreparedSticks,
  releaseTargetSticks,
} from './sticks.js';
import { createSticksChunks } from './sticks-chunks.js';
import { createSticksOnDemand } from './sticks-on-demand.js';

/** the merged group of the balls of targets drawn as ball & stick */
export const BallsGroup = 'balls';
/** the merged groups of their sticks once made, one a chunk (`createSticksChunks`) */
const SticksGroup = 'sticks';
export const isSticksGroup = (group: string | undefined) => group !== undefined && group.startsWith(SticksGroup);
/** how far before their end sticks are made: times that end */
const SticksMakeAhead = 1.2;
/** a copy's bytes with its target's sticks (its transform and its instance's data) */
const SticksCopyBytes = 80;

/** what the stage reads of the representation's state, and what it calls back into */
export interface TargetSticksStageHost {
  readonly materialId: number;
  readonly targetVisuals: Map<number, TargetVisual>;
  readonly levelWants: Map<string, LevelWants>;
  readonly levelMarks: MarkHistory;
  getGraphics(): GraphicsContext | undefined;
  getTheme(): Theme;
  getProps(): ParticleTargetRepresentationProps;
  getState(): Representation.State;
  getDrawn(): ParticleList | undefined;
  isDestroyed(): boolean;
  getLevelCount(): number;
  getBaseEntries(): TargetEntry[];
  setBaseEntries(entries: TargetEntry[]): void;
  commitLevels(): void;
  told(): void;
  serialize: TargetUpdateQueue;
  withClip(props: ParticleTargetProps): ParticleTargetProps;
  toVisualLayers(layers: TargetLayers): TargetLayers;
}

type SpheresLevels = { lodLevels?: ValueCell<LodLevelsValue> };

/**
 * The sticks of a flat list's ball & stick targets: a visual of its own a target (`sticksKey`), made once a view draws a
 * copy of its balls within `SticksMakeAhead` times where they end (`getSticksEnd`), its balls grown for them till then
 * (`LodChain.bare`). Kept within the memory of `stickMemory`; over it the ones no view drew for a while let go, the
 * longest ago first. Why: a cell's targets are far away but for a few, their bonds and sticks more data than their atoms
 */
export function createTargetSticksStage(host: TargetSticksStageHost) {
  const { targetVisuals, levelWants, levelMarks } = host;

  const targets = new Map<
    number,
    { target: ParticleTarget; indices: OrderedSet<number>; props: ParticleTargetProps }
  >();
  const chunks = createSticksChunks();
  let mapping: unknown;
  let lateTimer: ReturnType<typeof setTimeout> | undefined;

  const sticksKey = (id: number) => -1 - id;
  function getGroup(id: number) {
    return `${SticksGroup}${chunks.get(id, OrderedSet.size(targets.get(id)!.indices))}`;
  }

  /** a target's balls at their finest level by its sticks: drawn, to be made or none */
  function setBalls(id: number) {
    const values = targetVisuals.get(id)?.renderObject?.values as SpheresLevels | undefined;
    const value = values?.lodLevels?.ref.value;
    const info = targets.get(id);
    if (!info || !value?.balls || value.length === 0) return;
    const bare = getBallsBare(sticks, id);
    // what the props say too: an update of them sets the levels again (`Spheres.updateValues`)
    if ((value.bare ?? false) === bare) return;
    ValueCell.update(values!.lodLevels!, getBallsLevels(value, bare));
  }

  /** the sticks of a target as its second visual, entered with the others'; none: without bonds */
  async function makeEntry(runtime: RuntimeContext, list: ParticleList, id: number) {
    const info = targets.get(id);
    if (!info) return undefined;
    const key = sticksKey(id);
    const visual = await withPreparedSticks(info.target, host.getGraphics(), async () => {
      let v = targetVisuals.get(key);
      if (!v) {
        v = createTargetVisual(id, host.materialId, host.getGraphics());
        targetVisuals.set(key, v);
      }
      await v.createOrUpdate(
        { graphics: host.getGraphics(), runtime },
        host.getTheme(),
        host.withClip(getTargetSticksProps(info.props)),
        list,
        info.indices,
        info.target,
      );
      return v;
    });
    const ro = visual.renderObject;
    if (!ro) return undefined;
    if (ro.values.drawCount.ref.value === 0) {
      visual.destroy();
      targetVisuals.delete(key);
      return undefined;
    }
    applyState(ro, host.getState());
    visual.setTransform(host.getState().transform);
    return {
      visual,
      renderObject: ro,
      group: getGroup(id),
      // whatever their count, unless off: past their end or hidden a copy at a time. The CPU's cull draws a target of
      // few copies whole, the vertex stage dropping every stick (30 ms a frame of a thousand copies in view)
      gpuCulling: host.getProps().gpuCulling !== false,
      id,
      level: host.getLevelCount() - 1,
    } as TargetEntry;
  }

  const sticks = createSticksOnDemand<TargetEntry>({
    canMake: (id) => targets.has(id),
    async make(id, runtime) {
      const list = host.getDrawn();
      const entry = list && (await makeEntry(runtime, list, id));
      if (!entry || host.isDestroyed()) return undefined;
      levelMarks.replay((l, a) => entry.visual.mark(l as ModelLoci, a));
      const layers = getStateLayers(host.getState());
      if (layers) entry.visual.setLayers(host.toVisualLayers(layers));
      return entry;
    },
    commit(ids) {
      // in one: the balls at their own size with their sticks drawn, not a frame before
      const dropped = new Set<TargetEntry>();
      const made: TargetEntry[] = [];
      for (const id of ids) {
        setBalls(id);
        const entry = sticks.get(id);
        if (entry) made.push(entry);
        else drop(id);
      }
      for (const e of host.getBaseEntries()) if (ids.has(e.id!) && isSticksGroup(e.group)) dropped.add(e);
      host.setBaseEntries([...host.getBaseEntries().filter((e) => !dropped.has(e)), ...made]);
      host.commitLevels();
      host.told();
    },
    release(id) {
      releaseTargetSticks(targets.get(id)?.target);
    },
    getBytes: ({ renderObject }) =>
      getSticksBytes(renderObject) + renderObject.values.instanceCount.ref.value * SticksCopyBytes,
    getMemory: () => ((host.getProps().structure as { stickMemory?: number }).stickMemory ?? 0) * 1024 * 1024,
    retell,
    run: (turn) => host.serialize(Task.create('ParticleTargetRepresentation sticks', turn)).run(),
    isLive: () => !host.isDestroyed(),
  });

  /** a target's visual of sticks let go, its place in its chunk another's */
  function drop(id: number) {
    chunks.delete(id);
    const key = sticksKey(id);
    targetVisuals.get(key)?.destroy();
    targetVisuals.delete(key);
  }

  function retell() {
    for (const [key, wants] of levelWants) if (key.endsWith(`|${BallsGroup}`)) wants.version += 1;
    host.told();
  }
  function retellLater(ms: number) {
    lateTimer ??= setTimeout(() => {
      lateTimer = undefined;
      if (!host.isDestroyed()) retell();
    }, ms);
  }

  /** where a view wants a target's sticks (level 0) or its balls alone */
  function getLevels(id: number): LodLevelsValue | undefined {
    const info = targets.get(id);
    if (!info) return undefined;
    const p = info.props as unknown as { stickMinPixels: number; sticksUntil: number; lodPixelSize?: number };
    const end = getSticksEnd(p) * SticksMakeAhead;
    const value = [
      [0, end, 0, 1, 1],
      [end, Infinity, 0, 1, 1],
    ] as unknown as LodLevelsValue[0][];
    const pixelSize = end < Infinity ? p.lodPixelSize : 0;
    return Object.assign(value, { pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
  }

  function getWants(key: string, entries: readonly MergeableEntry<TargetVisual>[]) {
    let wants = levelWants.get(key);
    if (!wants) {
      const ids: number[] = [];
      wants = {
        finest: new Uint8Array(0),
        count: 0,
        version: 0,
        made: false,
        byInstance: true,
        ids,
        used: true,
        // the balls every copy in view is drawn by, at some level: no search of a cell's copies on the CPU
        drawn: true,
        late: () => retellLater(MergedWantsTimes.retellMs),
        want(members, levels) {
          const wanted: number[] = [];
          for (let i = 0; i < members.length; ++i) if (levels[i] === 0) wanted.push(ids[members[i]]);
          sticks.tell(wanted);
        },
        whenMade: sticks.whenMade,
        letGoAll: sticks.letGoAll,
        holdFinest: () => sticks.holdFinest(targets.keys()),
      };
      levelWants.set(key, wants);
    }
    const n = entries.length;
    wants.ids.length = 0;
    for (const e of entries) wants.ids.push((e as TargetEntry).id);
    if (wants.finest.length < n) wants.finest = new Uint8Array(n);
    for (let i = 0; i < n; ++i) wants.finest[i] = sticks.has(wants.ids[i]) ? 0 : 1;
    wants.count = n;
    wants.levels = getLevels(wants.ids[0]);
    wants.version += 1;
    wants.used = true;
    return wants.levels ? wants : undefined;
  }

  /** an update's start: the sticks forgotten for another mapping, the targets found again */
  function beginUpdate(of: unknown) {
    if (of !== mapping) {
      sticks.clear();
      chunks.clear();
      mapping = of;
    }
    targets.clear();
  }

  /** `id`'s sticks made again by an update, where they were made */
  async function update(runtime: RuntimeContext, list: ParticleList, id: number) {
    const entry = await makeEntry(runtime, list, id);
    sticks.set(id, entry);
    setBalls(id);
    return entry;
  }

  function clearTimers() {
    if (lateTimer !== undefined) clearTimeout(lateTimer);
    sticks.clearTimers();
  }

  return {
    targets,
    isMade: sticks.has,
    sticksKey,
    update,
    getWants,
    beginUpdate,
    setHeld: sticks.setHeld,
    clearTimers,
  };
}
