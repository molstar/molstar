/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.particles` (plugin › Particles): each list node with its facts (count, format, orientations, fibers,
// entities, compartments, attributes with their ranges, its cell), its targets, its representations, its frames and
// playing state, over the engine's cells. Read again only when an update touches a list's cells; a list's facts are
// computed once per list object (the attributes' ranges are the list's own: no pass over the particles).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StateObjectCell } from '@molstar/core/state';
import type { PluginContext } from '@molstar/plugin/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import { EngineObjectTypes, EngineTransformers, isParticlesNodeCell } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructIssue } from '../../reporting/log.js';

/** A target of a list: what stands for its particles (plugin › Particles). */
export interface ParticleTargetInfo {
  /** The format's target id. */
  readonly id: number;
  /** The entity or file name it was matched by. */
  readonly name: string;
  /** Where it is read from: the format's own (a file, an entry id or a URL once `set-targets` lands). */
  readonly source: { readonly kind: 'format' | 'file' | 'pdb' | 'url'; readonly label: string };
  readonly state: 'none' | 'loading' | 'ok' | 'failed';
  readonly error?: StructIssue;
  /** 'structure', 'sites', 'volume', 'shape', 'particles' (a nested list). */
  readonly kind?: string;
}

/** A row of `plugin.models.particles`. */
export interface ParticleListInfo {
  readonly ref: Ref;
  readonly label: string;
  /** The format's id: `star`, `tbl`, `ndjson`, `em`, `simularium`, `mmcif`, `mspk`. */
  readonly format: string;
  /** In the shown frame. */
  readonly count: number;
  readonly orientations: boolean;
  readonly fibers: number;
  readonly entities: number;
  readonly compartments: number;
  readonly attributes: readonly {
    readonly column: string;
    readonly label: string;
    readonly min: number;
    readonly max: number;
  }[];
  readonly cell?: { readonly size: readonly [number, number, number] };
  readonly targets: readonly ParticleTargetInfo[];
  readonly representations: readonly Ref[];
  /** Absent for a list without frames. */
  readonly frames?: { readonly index: number; readonly count: number; readonly playing: boolean };
  /** Read by tiles (a tiles view under it): what the tiles behavior follows the camera for. */
  readonly tiled: boolean;
}

/** The readers' transformers by the format they read. */
const Formats: Readonly<Record<string, string>> = {
  'ms-plugin.particle-list-from-relion-star': 'star',
  'ms-plugin.particle-list-from-dynamo-tbl': 'tbl',
  'ms-plugin.particle-list-from-cryoet-data-portal-ndjson': 'ndjson',
  'ms-plugin.particle-list-from-artiatomi-em': 'em',
  'ms-plugin.particle-list-from-mmcif-assembly': 'mmcif',
  'ms-plugin.particle-list-from-pack': 'mspk',
  'ms-plugin.particle-list-from-pack-stream': 'mspk',
  'ms-plugin.particle-trajectory-from-simularium': 'simularium',
};

/** What the model reads of the engine's list (its `ParticleList`). */
interface ListLike {
  readonly count: number;
  readonly rotations?: unknown;
  readonly fibers?: { readonly count: number };
  readonly entityInfo?: ReadonlyMap<number, unknown>;
  readonly compartmentInfo?: ReadonlyMap<number, unknown>;
  readonly attributes?: ReadonlyMap<string, { readonly label: string; readonly min: number; readonly max: number }>;
  readonly cell?: { readonly size: ArrayLike<number> };
  readonly targetInfo: ReadonlyMap<number, { readonly name?: string }>;
  readonly targetMapping?: ReadonlyMap<number, { readonly kind: string }>;
}

type Facts = Omit<ParticleListInfo, 'ref' | 'label' | 'format' | 'representations' | 'frames' | 'tiled'>;

/** A list's facts (plugin › Particles, Facts): from what the list holds, no pass over its particles. */
export function listFacts(list: ListLike): Facts {
  const targets: ParticleTargetInfo[] = [];
  for (const [id, info] of list.targetInfo) {
    const mapped = list.targetMapping?.get(id);
    targets.push({
      id,
      name: info.name ?? `${id}`,
      source: { kind: 'format', label: 'the file' },
      state: mapped ? 'ok' : 'none',
      ...(mapped ? { kind: mapped.kind } : {}),
    });
  }
  const size = list.cell?.size;
  return {
    count: list.count,
    orientations: !!list.rotations,
    fibers: list.fibers?.count ?? 0,
    entities: list.entityInfo?.size ?? 0,
    compartments: list.compartmentInfo?.size ?? 0,
    attributes: [...(list.attributes ?? [])].map(([column, a]) => ({ column, label: a.label, min: a.min, max: a.max })),
    ...(size ? { cell: { size: [size[0], size[1], size[2]] as const } } : {}),
    targets,
  };
}

export class ParticlesModel {
  readonly #state = new State<readonly ParticleListInfo[]>([]);
  /** A list's facts, by the list's object: computed once. */
  readonly #facts = new WeakMap<object, Facts>();

  constructor(
    private readonly engine: PluginContext,
    /** The list whose frames play, if any. */
    private readonly playing: () => Ref | undefined,
  ) {}

  get state(): ReadonlyState<readonly ParticleListInfo[]> {
    return this.#state.asReadonly;
  }

  /** An engine update: read again when it touched a list, a particle representation or a row listed now. */
  update(change: EngineDataChange) {
    const cells = this.engine.state.data.cells;
    const listed = this.#state.value;
    const touches = (ref: Ref) => {
      if (listed.some((v) => v.ref === ref || v.representations.includes(ref))) return true;
      const cell = cells.get(ref);
      return !!cell && isParticleCell(cell);
    };
    if (change.changed.some(touches) || change.removed.some(touches)) this.refresh();
  }

  /** Read again (the playing state changed). */
  refresh() {
    this.#state.set(this.read());
  }

  read(): ParticleListInfo[] {
    const state = this.engine.state.data;
    const out: ParticleListInfo[] = [];
    for (const [ref, cell] of state.cells) {
      if (!isParticlesNodeCell(cell)) continue;
      const list = cell.obj?.data as ListLike | undefined;
      if (!list) continue;
      let facts = this.#facts.get(list);
      if (!facts) {
        facts = listFacts(list);
        this.#facts.set(list, facts);
      }
      const representations: Ref[] = [];
      collectRepresentations(state, ref, representations);
      const frames = framesOf(this.engine, ref);
      out.push({
        ref,
        label: cell.obj?.label ?? ref,
        format: formatOf(this.engine, ref),
        ...facts,
        representations,
        ...(frames ? { frames: { ...frames, playing: this.playing() === ref } } : {}),
        tiled: hasTilesView(state, ref),
      });
    }
    return out;
  }

  dispose() {
    this.#state.set([]);
  }
}

function isParticleCell(cell: StateObjectCell): boolean {
  const type = cell.obj?.type.name;
  return (
    type === EngineObjectTypes.particleList ||
    type === EngineObjectTypes.particleRepresentation ||
    cell.transform.transformer.id === EngineTransformers.particlesRepresentation
  );
}

/** The format a list was read by: its reader's, the list's own or its trajectory's. */
export function formatOf(engine: PluginContext, ref: Ref): string {
  const cells = engine.state.data.cells;
  let t = cells.get(ref)?.transform;
  while (t) {
    const f = Formats[t.transformer.id];
    if (f) return f;
    if (t.parent === t.ref) break;
    t = cells.get(t.parent)?.transform;
  }
  return 'unknown';
}

/** A list read from a trajectory: its frame and the trajectory's frames. */
export function framesOf(engine: PluginContext, ref: Ref): { index: number; count: number } | undefined {
  const cell = engine.state.data.cells.get(ref);
  if (cell?.transform.transformer.id !== EngineTransformers.particlesFromTrajectory) return undefined;
  const trajectory = engine.state.data.cells.get(cell.transform.parent)?.obj?.data as
    | { frameCount?: number }
    | undefined;
  const index = (cell.transform.params as { frameIndex?: number }).frameIndex ?? 0;
  return { index, count: trajectory?.frameCount ?? 1 };
}

/** Whether a tiles view is the list or under it. */
function hasTilesView(state: PluginContext['state']['data'], ref: Ref): boolean {
  if (state.cells.get(ref)?.transform.transformer.id === EngineTransformers.particlesTilesView) return true;
  let found = false;
  state.tree.children.get(ref)?.forEach((c) => {
    if (!found) found = hasTilesView(state, c);
  });
  return found;
}

/** The particle representations under a list, through its decorators (targets, a transform). */
export function collectRepresentations(state: PluginContext['state']['data'], ref: Ref, out: Ref[]) {
  state.tree.children.get(ref)?.forEach((child) => {
    const cell = state.cells.get(child);
    if (!cell) return;
    if (cell.transform.transformer.id === EngineTransformers.particlesRepresentation) out.push(child);
    else if (cell.transform.transformer.definition.isDecorator) collectRepresentations(state, child, out);
  });
}
