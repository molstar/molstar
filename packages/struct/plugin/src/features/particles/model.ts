/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.particles` (plugin › Particles): each list node with its facts (count, format, orientations, fibers,
// entities, compartments, attributes with their ranges, its cell), its targets (their sources and states, plugin ›
// Particles › A list's targets), its representations, its frames and playing state, over the engine's cells. Read
// again only when an update touches a list's cells; a list's facts are computed once per list object (the attributes'
// ranges are the list's own: no pass over the particles).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StateObjectCell } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { DataConfig } from '../../load/config.js';
import { entryServers, fileOf, serverOf } from '../../load/entries.js';
import { decoratorOf, tipOf } from '../../models/scene-cells.js';
import { EngineObjectTypes, EngineTransformers, isParticlesNodeCell } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructIssue } from '../../reporting/log.js';
import { redactLocation, redactText } from '../../security/text.js';

/** A target of a list: what stands for its particles (plugin › Particles). */
export interface ParticleTargetInfo {
  /** The format's target id. */
  readonly id: number;
  /** The entity or file name it was matched by. */
  readonly name: string;
  /**
   * Where it is read from: the format's own, or what `particles.set-targets` gave (a file by its name, a PDB entry by
   * its id, a URL).
   */
  readonly source: { readonly kind: 'format' | 'file' | 'pdb' | 'url'; readonly label: string };
  /** `none`: nothing stands for it (its particles drawn as spheres); `failed`: its source was not read (EC-373). */
  readonly state: 'none' | 'loading' | 'ok' | 'failed';
  readonly error?: StructIssue;
  /** 'structure', 'sites', 'volume', 'shape', 'particles' (a nested list). */
  readonly kind?: string;
}

/** A representation of a list: its type, its color theme in words, its uniform color. */
export interface ParticleRepresentationInfo {
  readonly ref: Ref;
  /** The engine's type name (`spacefill`, `orientation`, `fibers`, `target`). */
  readonly type: string;
  readonly colorTheme: { readonly name: string; readonly label: string };
  /** The uniform theme's color (`0xrrggbb`); none for another theme. */
  readonly color?: number;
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
  /** Each representation's type and color theme, in the order of `representations`. */
  readonly representationInfo: readonly ParticleRepresentationInfo[];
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

type Facts = Omit<
  ParticleListInfo,
  'ref' | 'label' | 'format' | 'representations' | 'representationInfo' | 'frames' | 'tiled'
>;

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
    /** The PDB source's URL template: a target set by its PDB id named again by it. */
    private readonly pdbTemplate?: string,
    /** The log: a target said once each time it turns failed (EC-373), whatever turned it (a run, an undo, a session). */
    private readonly report?: (issue: StructIssue) => void,
  ) {}

  /** The failed targets last read (list, target, source): a new one is said once. */
  #failed = new Set<string>();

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
    const lists = this.read();
    const failed = new Set<string>();
    for (const l of lists) {
      for (const t of l.targets) {
        if (t.state !== 'failed' || !t.error) continue;
        const key = `${l.ref}\0${t.id}\0${t.source.label}`;
        failed.add(key);
        if (!this.#failed.has(key)) this.report?.(t.error);
      }
    }
    this.#failed = failed;
    this.#state.set(lists);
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
        label: redactText(cell.obj?.label ?? ref),
        format: formatOf(this.engine, ref),
        ...facts,
        targets: targetsOf(this.engine, ref, list, facts.targets, this.pdbTemplate),
        representations,
        representationInfo: representations.map((r) => representationInfo(this.engine, r)),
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

/** The targets decorator's transformer (plugin › Particles › A list's targets). */
export const TargetsTransformer = 'ms-plugin.particle-list-with-targets';

/** A target's source in the decorator's params, as the engine's param holds it. */
export type TargetSourceParam =
  | { name: 'url'; params: { url: string | { url: string }; format?: string; isBinary?: boolean } }
  | { name: 'file'; params: { file: { name: string } | null; format?: string } };

/** The decorator's params (`ParticleListWithTargets`). */
export interface TargetsParams {
  files: readonly unknown[];
  targets: readonly { targetId: number; source: TargetSourceParam }[];
  includeParent: boolean;
}

/**
 * The PDB entry a URL reads, by the template of the PDB's source `config.data` reads (`template`: its URL with
 * `{id}`, `{ID}` or `{id_lower}`), if any: how a target set by its PDB id is named again from the decorator's URL (a
 * session's).
 */
export function pdbOfUrl(url: string, template: string | undefined): string | undefined {
  if (!template) return undefined;
  const escaped = template.replace(/[.*+?^$()|[\]\\]/g, '\\$&');
  const pattern = escaped.replace(/\{(?:id|ID|id_lower)\}/g, '([0-9A-Za-z]{4})').replace(/\{[a-z_]+\}/g, '[^/]*');
  return new RegExp(`^${pattern}$`).exec(url)?.[1].toUpperCase();
}

/** The URL template of the configured PDB source (`config.data.providers.pdb`'s default file). */
export function pdbTemplate(config: DataConfig): string | undefined {
  const source = config.data.entries.pdb;
  if (!source) return undefined;
  const servers = entryServers(source);
  const name = serverOf(servers, undefined, config.data.providers.pdb);
  return name === undefined ? undefined : fileOf(servers[name], {})?.url;
}

/** Where a target given by `set-targets` is read from, in a row's words. */
function sourceOf(s: TargetSourceParam, template: string | undefined): ParticleTargetInfo['source'] {
  if (s.name === 'file') return { kind: 'file', label: s.params.file?.name ?? 'a file' };
  const url = typeof s.params.url === 'string' ? s.params.url : s.params.url.url;
  const pdb = pdbOfUrl(url, template);
  return pdb ? { kind: 'pdb', label: pdb } : { kind: 'url', label: url };
}

/**
 * The list's targets with what `set-targets` gave them (plugin › Particles › A list's targets): loading while the
 * decorator reads, `ok` when its own object stands for the target, `failed` when it gave none (the engine skips a
 * source it could not read, leaving the format's: EC-373).
 */
export function targetsOf(
  engine: PluginContext,
  ref: Ref,
  list: ListLike,
  own: readonly ParticleTargetInfo[],
  template: string | undefined,
): readonly ParticleTargetInfo[] {
  const cells = engine.state.data.cells;
  const deco = decoratorOf(engine, ref, TargetsTransformer);
  const cell = deco ? cells.get(deco) : undefined;
  if (!cell) return own;
  const given = new Map((cell.transform.params as TargetsParams).targets.map((t) => [t.targetId, t.source]));
  const busy = cell.status === 'pending' || cell.status === 'processing';
  const tip = (cells.get(tipOf(engine, ref))?.obj?.data as ListLike | undefined)?.targetMapping;
  return own.map((t) => {
    const s = given.get(t.id);
    if (!s) return t;
    const source = sourceOf(s, template);
    const { kind: _, error: __, ...rest } = t;
    if (busy) return { ...rest, source, state: 'loading' };
    const mine = tip?.get(t.id);
    if (cell.status === 'error' || !mine || mine === list.targetMapping?.get(t.id)) {
      // a load that failed (its catalog's code): the URL without credentials, query or fragment (the row keeps it whole)
      const code = 'struct.data.load-failed';
      const label =
        source.kind === 'pdb'
          ? `${source.label} (PDB)`
          : source.kind === 'url'
            ? redactLocation(source.label)
            : source.label;
      const error: StructIssue = {
        code,
        severity: 'warning',
        message: codeMessage(code, { message: `target '${t.name}' not read from ${label}` }),
        source: ref,
      };
      return { ...rest, source, state: 'failed', error };
    }
    return { ...rest, source, state: 'ok', kind: mine.kind };
  });
}

/** A representation's type and color theme (its words from the particles' theme registry). */
function representationInfo(engine: PluginContext, ref: Ref): ParticleRepresentationInfo {
  const p = engine.state.data.cells.get(ref)?.transform.params as
    | { type?: { name: string }; colorTheme?: { name: string; params?: { value?: unknown } } }
    | undefined;
  const theme = p?.colorTheme?.name ?? '';
  const label = engine.representation.particles.themes.colorThemeRegistry.get(theme)?.label ?? theme;
  const value = p?.colorTheme?.params?.value;
  return {
    ref,
    type: p?.type?.name ?? '',
    colorTheme: { name: theme, label },
    ...(theme === 'uniform' && typeof value === 'number' ? { color: value } : {}),
  };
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
