/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `particles` commands run (plugin › Particles), loaded at the first run: edits of a list's cells as desired
// state (the same write twice changes nothing, EC-9), its targets on a decorator, its frames through the playback, the
// camera on it, one pass of the tiles that follow the camera.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Asset } from '@molstar/core/util/assets';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { StateSelection } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import {
  isParticleTilesViewBehind,
  ParticleTilesView,
  setParticleTilesCameraChanged,
} from '@molstar/engine/state/transforms/particles/tiles';
import { TransformParticleList } from '@molstar/engine/state/transforms/particles/transform';
import { ParticleListUnitcell3D } from '@molstar/engine/state/transforms/particles/unitcell';
import type { StructCommandReturn } from '../../commands/types.js';
import { EngineTransformers } from '../../models/scene-kinds.js';
import {
  currentDefinition,
  Changed,
  cellOf,
  nodeOf,
  notFound,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  commitChecked,
  updateCellParams,
} from '../../models/scene-edit.js';
import { decoratorOf, ownChain, tipOf } from '../../models/scene-cells.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { PlaybackMode } from '../trajectory/index.js';
import type { StructRunOptions } from '../../commands/types.js';
import { entryLocation } from '../../load/entries.js';
import { checkFileSize, readRefusal } from '../../load/pipeline.js';
import { setPath } from '../representation/index.js';
import type {
  ColorInput,
  ParticleListForms,
  ParticleReprType,
  ParticlesHost,
  ParticleTargetSource,
  SetParticleRepresentationArgs,
} from './index.js';
import {
  framesOf,
  listFacts,
  pdbTemplate,
  TargetsTransformer,
  targetsOf,
  type TargetSourceParam,
  type TargetsParams,
} from './model.js';

type Return<R = unknown> = Promise<StructCommandReturn<R>>;
type Mapped = { name: string; params: Record<string, unknown> };
type ReprParams = { type: Mapped; colorTheme: Mapped; sizeTheme: Mapped };
/** A mapped param's definition, read for one name's group. */
type MappedDef = { map(name: string): { params: PD.Params } };

const listNode = (h: ParticlesHost, ref: Ref) => nodeOf(h.ctx.models.scene, ref, ['particles'], 'particle list');
const reprNode = (h: ParticlesHost, ref: Ref) =>
  nodeOf(h.ctx.models.scene, ref, ['particles-representation'], 'particle representation');
const anyNode = (h: ParticlesHost, ref: Ref) =>
  nodeOf(h.ctx.models.scene, ref, ['particles', 'particles-representation', 'particles-cell'], 'particle list');

/** The list `ref` shows now: its tip's (what its representations draw: after its targets and its transform). */
const listOf = (engine: PluginContext, ref: Ref) =>
  cellOf(engine, tipOf(engine, ref)).obj?.data as ParticleList | undefined;

/** The type param is a select of the four (an unknown one is `invalid` before the run): the engine's names. */
function checkType(_engine: PluginContext, type: string | undefined): string | undefined {
  return type;
}

/** `params` split into the type's and the themes (`colorTheme`, `sizeTheme`: `{ name, params? }`). */
function splitParams(params: object | undefined) {
  const { colorTheme, sizeTheme, ...type } = (params ?? {}) as Record<string, unknown> & {
    colorTheme?: { name: string; params?: object };
    sizeTheme?: { name: string; params?: object };
  };
  return { type, colorTheme, sizeTheme };
}

/** A representation's full params on the list `listRef` (its tip): `type` at its defaults under what is given. */
function reprParams(
  engine: PluginContext,
  listRef: Ref,
  type: string,
  given: object | undefined,
  current?: ReprParams,
): ReprParams {
  const all = ParticlesRepresentation3D.definition.params!(cellOf(engine, listRef).obj as never, engine);
  const defs = all as unknown as { type: MappedDef; colorTheme: MappedDef; sizeTheme: MappedDef };
  const groupDefaults = (m: MappedDef, name: string) =>
    PD.getDefaultValues(m.map(name).params) as Record<string, unknown>;
  const { type: typeParams, colorTheme, sizeTheme } = splitParams(given);
  const defaults = PD.getDefaultValues(all as PD.Params) as unknown as ReprParams;
  const typeDefaults = groupDefaults(defs.type, type);
  // a type change keeps what carries over: the params both types have
  const kept =
    current && current.type.name !== type
      ? Object.fromEntries(Object.entries(current.type.params).filter(([k]) => Object.hasOwn(typeDefaults, k)))
      : current?.type.params;
  const theme = (m: MappedDef, t: { name: string; params?: object } | undefined, now: Mapped) =>
    t ? { name: t.name, params: { ...groupDefaults(m, t.name), ...(t.params ?? {}) } } : now;
  const provider = engine.representation.particles.registry.get(type);
  const ownColor = provider.defaultColorTheme?.name;
  return {
    type: { name: type, params: { ...typeDefaults, ...kept, ...typeParams } },
    colorTheme: theme(
      defs.colorTheme,
      colorTheme,
      current?.colorTheme ??
        (ownColor ? { name: ownColor, params: groupDefaults(defs.colorTheme, ownColor) } : defaults.colorTheme),
    ),
    sizeTheme: theme(defs.sizeTheme, sizeTheme, current?.sizeTheme ?? defaults.sizeTheme),
  };
}

export async function addRepresentation(
  h: ParticlesHost,
  args: { list: Ref; type: ParticleReprType; params?: object },
): Return<{ ref: Ref }> {
  const { engine } = h.ctx;
  const node = listNode(h, args.list);
  const type = checkType(engine, args.type)!;
  const tip = tipOf(engine, node.id);
  const s = engine
    .build()
    .to(tip)
    .apply(ParticlesRepresentation3D, reprParams(engine, tip, type, args.params) as never);
  await commitChecked(engine, s, { created: [s.ref] });
  return { data: { ref: s.ref }, changed: true, undoable: true, message: `'${node.label}': ${args.type} added` };
}

export async function setRepresentation(h: ParticlesHost, args: SetParticleRepresentationArgs): Return {
  const { engine } = h.ctx;
  const node = reprNode(h, args.ref);
  const cell = cellOf(engine, node.id);
  const current = (cell.params?.values ?? cell.transform.params) as ReprParams;
  if (args.path) {
    // one param by its path, as `representation.update` (an inspector's form; a type's name resets its params)
    const next = setPath(current, currentDefinition(engine, node.id), args.path, args.value);
    if (!(await updateCellParams(engine, node.id, next))) return Unchanged(`'${node.label}' is so already`);
    return Changed(`'${node.label}' set`);
  }
  const type = checkType(engine, args.type) ?? current.type.name;
  const next = reprParams(engine, cell.transform.parent, type, args.params, current);
  if (!(await updateCellParams(engine, node.id, next))) return Unchanged(`'${node.label}' is so already`);
  return Changed(`'${node.label}' set`);
}

/** The cell a list's read params are on: the reader's (a list's, or a trajectory's for a list of its frames). */
function sourceCell(engine: PluginContext, ref: Ref): Ref {
  const cell = cellOf(engine, ref);
  return cell.transform.transformer.id === EngineTransformers.particlesFromTrajectory ? cell.transform.parent : ref;
}

export async function setSource(h: ParticlesHost, args: { ref: Ref; params: object }): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  const ref = sourceCell(engine, node.id);
  const current = cellOf(engine, ref).transform.params as object;
  // the list is read again in place: its node, representations and eye kept
  if (!(await updateCellParams(engine, ref, { ...current, ...args.params })))
    return Unchanged(`'${node.label}' is read so already`);
  return Changed(`'${node.label}' read again`);
}

/** Whether a tiles view is the list or under it: a list read by tiles. */
function tiled(engine: PluginContext, ref: Ref) {
  return tilesViewsOf(engine, ref).length > 0;
}

/** A target named by id or name: the list's id for it. */
function targetId(label: string, list: ParticleList, target: number | string): number {
  if (typeof target === 'number' && list.targetInfo.has(target)) return target;
  if (typeof target === 'string') {
    // by its name, or by its id as text (a target without a name is named by it, as `models.particles` says)
    for (const [id, info] of list.targetInfo) if ((info.name ?? `${id}`) === target) return id;
  }
  throw notFound(`target of '${label}'`, String(target));
}

/**
 * A source in the decorator's param: a PDB entry by the URL of the PDB's source `config.data` reads (its provider). A
 * URL is asked of the read policy first, as a load's (its own code and reason, nothing read); a file's size is bound
 * by `config.security.bounds.dataFileBytes` (plugin › Security › Bounds).
 */
function sourceParam(h: ParticlesHost, source: ParticleTargetSource, options: StructRunOptions): TargetSourceParam {
  const allowed = (url: string) => {
    const refused = readRefusal(h.ctx.config, options, url);
    if (refused) throw refused;
    return url;
  };
  if ('pdb' in source) {
    const pdb = h.ctx.config.data.entries.pdb;
    // the PDB's own URL for it (an id that would change its path refused: `struct.data.bad-id`)
    const at = pdb ? entryLocation(pdb, source.pdb.trim(), {}, h.ctx.config.data.providers.pdb) : undefined;
    if (!at) throw notFound('PDB source for', source.pdb);
    return { name: 'url', params: { url: allowed(at.url), format: pdb!.format ?? 'auto', isBinary: at.binary } };
  }
  if ('url' in source) return { name: 'url', params: { url: allowed(source.url), format: source.format ?? 'auto' } };
  checkFileSize(source.file.name, source.file.bytes.length, h.ctx.config.security.bounds.dataFileBytes);
  const file = Asset.File(new File([source.file.bytes as BlobPart], source.file.name));
  return { name: 'file', params: { file, format: source.format ?? 'auto' } };
}

/** The list's representations of `type`, and their params. */
function representationsOfType(engine: PluginContext, tip: Ref, type: string): { ref: Ref; params: ReprParams }[] {
  const out: { ref: Ref; params: ReprParams }[] = [];
  engine.state.data.tree.children.get(tip)?.forEach((c) => {
    const cell = engine.state.data.cells.get(c);
    if (cell?.transform.transformer.id !== EngineTransformers.particlesRepresentation) return;
    const params = cell.transform.params as ReprParams;
    if (params.type.name === type) out.push({ ref: c, params });
  });
  return out;
}

/**
 * The list's targets set (plugin › Particles › A list's targets): on its targets decorator, made, updated or removed
 * as one step. A list whose target now stands for its particles and that draws none gets a Target representation, its
 * spheres then drawing the rest only; a target whose source was not read is said once (EC-373).
 */
export async function setTargets(
  h: ParticlesHost,
  args: { ref: Ref; targets: readonly { target: number | string; source: ParticleTargetSource | null }[] },
  _signal: AbortSignal,
  options: StructRunOptions,
): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  if (tiled(engine, node.id)) {
    const code = 'struct.particles.targets-blocked';
    throw codedError(code, codeMessage(code, { label: `'${node.label}'` }));
  }
  const list = cellOf(engine, node.id).obj?.data as ParticleList | undefined;
  if (!list) return Unchanged(`'${node.label}' is not read yet`);
  const deco = decoratorOf(engine, node.id, TargetsTransformer);
  const current = deco ? (cellOf(engine, deco).transform.params as TargetsParams) : undefined;
  const next = new Map((current?.targets ?? []).map((t) => [t.targetId, t]));
  for (const t of args.targets) {
    const id = targetId(node.label, list, t.target);
    if (t.source === null) next.delete(id);
    else next.set(id, { targetId: id, source: sourceParam(h, t.source, options) });
  }
  const params: TargetsParams = { files: [], targets: [...next.values()], includeParent: true };
  if (deco && !next.size) await removeCell(engine, deco);
  else if (deco) {
    if (!(await updateCellParams(engine, deco, params)))
      return Unchanged(`'${node.label}': the targets are so already`);
  } else if (next.size) {
    await engine
      .build()
      .to(node.id)
      .apply(ParticleListWithTargets, params as never)
      .commit();
  } else return Unchanged(`'${node.label}' reads its targets from its file already`);
  const targets = targetsOf(engine, node.id, list, listFacts(list).targets, pdbTemplate(h.ctx.config));
  // a target now drawn: a Target representation if none draws it, the spheres then the rest only
  const tip = tipOf(engine, node.id);
  if (targets.some((t) => t.state === 'ok') && !representationsOfType(engine, tip, 'target').length) {
    const b = engine.build();
    b.to(tip).apply(ParticlesRepresentation3D, reprParams(engine, tip, 'target', undefined) as never);
    for (const s of representationsOfType(engine, tip, 'spacefill')) {
      if (s.params.type.params.excludeTargets === true) continue;
      b.to(s.ref).update({
        ...s.params,
        type: { ...s.params.type, params: { ...s.params.type.params, excludeTargets: true } },
      });
    }
    await b.commit();
  }
  // a failed target is said by `models.particles` once it turns failed (here, an undo's, a session's alike)
  const failed = targets.filter((t) => t.state === 'failed');
  const n = args.targets.length;
  return Changed(
    failed.length
      ? `'${node.label}': ${failed.length} of ${n} target${n === 1 ? '' : 's'} not read`
      : `'${node.label}': target${n === 1 ? '' : 's'} set`,
  );
}

/** A list's forms as they are now: the reader's params and definition, the tiles', the playback's. */
export async function readList(h: ParticlesHost, args: { ref: Ref }): Return<ParticleListForms> {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  const cell = cellOf(engine, sourceCell(engine, node.id));
  const source =
    cell.params?.definition && cell.transform.params
      ? { params: cell.transform.params as object, definition: cell.params.definition }
      : null;
  let tiles: ParticleListForms['tiles'];
  for (const ref of tilesViewsOf(engine, node.id)) {
    const p = cellOf(engine, ref).transform.params as TilesParams;
    if (p.tiles.name !== 'camera') continue;
    const t = p.tiles.params as { follow?: boolean; budget?: number; maxParticles?: number; occlusion?: boolean };
    tiles = {
      follow: t.follow ?? true,
      budget: t.budget ?? 0,
      maxParticles: t.maxParticles ?? 0,
      occlusion: t.occlusion ?? true,
    };
    break;
  }
  const { mode, secondsPerPass } = h.playback.state.value;
  return { data: { source, ...(tiles ? { tiles } : {}), playback: { mode, secondsPerPass } }, changed: false };
}

function framed(h: ParticlesHost, ref: Ref) {
  const node = listNode(h, ref);
  const f = framesOf(h.ctx.engine, node.id);
  if (!f || f.count < 2) {
    const code = 'struct.particles.no-frames';
    throw codedError(code, codeMessage(code, { label: `'${node.label}'` }));
  }
  return { node, f };
}

export async function setFrame(h: ParticlesHost, args: { ref: Ref; frame: number }): Return {
  const { node, f } = framed(h, args.ref);
  if (!Number.isInteger(args.frame) || args.frame < 0 || args.frame >= f.count) {
    const code = 'struct.particles.no-frame';
    throw codedError(
      code,
      codeMessage(code, { label: `'${node.label}'`, frame: args.frame + 1 }),
      `Frames 1 to ${f.count}`,
    );
  }
  if (f.index === args.frame) return Unchanged(`'${node.label}' shows frame ${args.frame + 1} already`);
  await h.playback.setFrame(node.id, args.frame);
  return { changed: true, message: `'${node.label}': frame ${args.frame + 1} of ${f.count}` };
}

export async function play(h: ParticlesHost, args: { ref: Ref }, signal: AbortSignal): Return {
  const { node } = framed(h, args.ref);
  if (h.playback.state.value.playing === node.id) return Unchanged(`'${node.label}' plays already`);
  // one player at a time: a structure's frames stop (F-TRAJ-2's rule)
  if (h.ctx.models.trajectory?.value.playing !== undefined) await h.ctx.commands.run('trajectory.stop', {}, { signal });
  h.playback.play(node.id);
  return { changed: true, message: `Playing '${node.label}'` };
}

export async function stop(h: ParticlesHost, args: { ref: Ref }): Return {
  const node = listNode(h, args.ref);
  if (h.playback.state.value.playing !== node.id) return Unchanged(`'${node.label}' does not play`);
  h.playback.stop();
  return { changed: true, message: 'Stopped' };
}

export async function setOptions(
  h: ParticlesHost,
  args: { ref: Ref; mode?: PlaybackMode; secondsPerPass?: number },
): Return {
  listNode(h, args.ref);
  const now = h.playback.state.value;
  if ((args.mode ?? now.mode) === now.mode && (args.secondsPerPass ?? now.secondsPerPass) === now.secondsPerPass)
    return Unchanged('The playback is set so already');
  h.playback.setOptions(args);
  return { changed: true, message: 'Playback options set' };
}

function colorOf(c: ColorInput): Color {
  return typeof c === 'number' ? Color(c) : Color.fromHexStyle(c);
}

export async function setUnitCell(
  h: ParticlesHost,
  args: { ref: Ref; visible?: boolean; color?: ColorInput; opacity?: number },
): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  const tip = tipOf(engine, node.id);
  let cellRef: Ref | undefined;
  engine.state.data.tree.children.get(tip)?.forEach((c) => {
    if (engine.state.data.cells.get(c)?.transform.transformer.id === EngineTransformers.particlesUnitCell) cellRef = c;
  });
  const patch = {
    ...(args.color !== undefined ? { cellColor: colorOf(args.color) } : {}),
    ...(args.opacity !== undefined ? { alpha: args.opacity } : {}),
  };
  if (!cellRef) {
    if (args.visible === false) return Unchanged(`'${node.label}' shows no cell`);
    if (!listOf(engine, node.id)?.cell) return Unchanged(`'${node.label}' has no cell`);
    await engine
      .build()
      .to(tip)
      .apply(ParticleListUnitcell3D, { attachment: 'center', ...patch } as never)
      .commit();
    return Changed(`'${node.label}': cell shown`);
  }
  const current = cellOf(engine, cellRef).transform.params as object;
  const params = await updateCellParams(engine, cellRef, { ...current, ...patch });
  const eye = args.visible !== undefined && setCellVisible(engine, cellRef, args.visible);
  if (!params && !eye) return Unchanged(`'${node.label}': the cell is so already`);
  return Changed(`'${node.label}': cell set`);
}

/** The tiles views of a list: the node itself, or under it. */
function tilesViewsOf(engine: PluginContext, ref: Ref): Ref[] {
  return engine.state.data
    .select(StateSelection.Generators.byRef(ref).subtree())
    .filter((c) => c.transform.transformer === ParticleTilesView)
    .map((c) => c.transform.ref);
}

type TilesParams = { tiles: { name: string; params: Record<string, unknown> }; frame: number };

export async function setTiles(
  h: ParticlesHost,
  args: { ref: Ref; follow?: boolean; budget?: number; maxParticles?: number; occlusion?: boolean },
): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  const views = tilesViewsOf(engine, node.id);
  if (!views.length) {
    const code = 'struct.particles.no-tiles';
    throw codedError(code, codeMessage(code, { label: `'${node.label}'` }));
  }
  const patch = Object.fromEntries(
    (['follow', 'budget', 'maxParticles', 'occlusion'] as const)
      .filter((k) => args[k] !== undefined)
      .map((k) => [k, args[k]]),
  );
  const b = engine.build();
  const changed: Ref[] = [];
  for (const ref of views) {
    const p = cellOf(engine, ref).transform.params as TilesParams;
    if (p.tiles.name !== 'camera') continue;
    const next = { ...p, tiles: { name: 'camera', params: { ...p.tiles.params, ...patch } } };
    if (sameValue(p, next)) continue;
    b.to(ref).update(next);
    changed.push(ref);
  }
  if (!changed.length) return Unchanged(`'${node.label}': the tiles are so already`);
  await commitChecked(engine, b, { updated: changed });
  return Changed(`'${node.label}': tiles set`);
}

/**
 * One pass of the tiles that follow the camera (the engine's tiles behavior's step, run by the plugin's behavior): a
 * following view behind what the camera picks updated a step. Without a view nothing is picked.
 */
export async function streamTiles(h: ParticlesHost, args: { view?: string }): Return {
  const { engine } = h.ctx;
  // the view asked for (the engine has one canvas: its camera is that view's)
  if (args.view && !h.ctx.views.value.some((v) => v.id === args.view)) return Unchanged(`No view '${args.view}'`);
  const camera = engine.canvas3d?.camera;
  if (!camera) return Unchanged('No view is attached');
  const state = engine.state.data;
  const cells = state.select(StateSelection.Generators.ofTransformer(ParticleTilesView));
  if (!cells.length) return Unchanged('No list is read by tiles');
  setParticleTilesCameraChanged(camera);
  const update = state.build();
  let stepped = 0;
  for (const cell of cells) {
    const params = cell.transform.params as TilesParams & { tiles: { params: { follow?: boolean; camera?: unknown } } };
    if (params.tiles.name !== 'camera' || !params.tiles.params.follow || params.tiles.params.camera || !cell.obj)
      continue;
    const parent = state.cells.get(cell.transform.parent)?.obj;
    if (!parent || !SO.Particle.TileSet.is(parent)) continue;
    if (!isParticleTilesViewBehind(parent.data, params as never, cell.obj.data as ParticleList, engine, cell.cache))
      continue;
    // the same params, a new object: the view applied again, a step toward what the camera picks now
    update.to(cell).update({ ...params, tiles: { ...params.tiles } } as never);
    stepped++;
  }
  if (!stepped) return Unchanged('The tiles are in view');
  await engine.runTask(state.updateTree(update, { doNotUpdateCurrent: true, doNotLogTiming: true }));
  return { changed: true, message: `${stepped} tile view${stepped === 1 ? '' : 's'} stepped` };
}

const tmp = Vec3();

export async function focus(h: ParticlesHost, args: { ref: Ref; particle?: number }, signal: AbortSignal): Return {
  const { engine, config } = h.ctx;
  const node = listNode(h, args.ref);
  const list = listOf(engine, node.id);
  if (!list) return Unchanged(`'${node.label}' has nothing to focus`);
  let target: Vec3;
  let radius: number;
  if (args.particle === undefined) {
    const sphere = Particle.getBoundary(list).sphere;
    target = Vec3.clone(sphere.center);
    radius = sphere.radius;
  } else {
    if (!Number.isInteger(args.particle) || args.particle < 0 || args.particle >= list.count) {
      const code = 'struct.particles.no-particle';
      throw codedError(code, codeMessage(code, { label: `'${node.label}'`, particle: args.particle }));
    }
    target = Vec3.clone(GridPositions.get(list.coordinates, args.particle, tmp));
    radius = config.particles.focusRadius;
  }
  // along the camera's current direction, at the distance that frames the radius
  const now = h.ctx.models.camera.view().value;
  const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), Vec3.create(...now.position), Vec3.create(...now.target)));
  if (Vec3.magnitude(dir) === 0) Vec3.set(dir, 0, 0, 1);
  const distance = radius / Math.sin(Math.max(now.fov, 1e-3) / 2);
  const position = Vec3.scaleAndAdd(Vec3(), target, dir, distance);
  const camera = {
    target: [target[0], target[1], target[2]] as const,
    position: [position[0], position[1], position[2]] as const,
    radius,
  };
  const r = await h.ctx.commands.run('camera.set', { camera }, { signal });
  if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
  return {
    changed: true,
    message: args.particle === undefined ? `'${node.label}' in view` : `Particle ${args.particle + 1} in view`,
  };
}

const TransformId = `ms-plugin.${TransformParticleList.definition.name}`;

export async function transform(h: ParticlesHost, args: { ref: Ref; matrix: readonly number[] }): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  if (args.matrix.length !== 16 || args.matrix.some((v) => !Number.isFinite(v))) {
    const code = 'struct.volume.bad-matrix';
    throw codedError(code, codeMessage(code, { count: args.matrix.length }), undefined, undefined, { field: 'matrix' });
  }
  const params = {
    transform: {
      name: 'matrix' as const,
      params: { data: Mat4.fromArray(Mat4(), args.matrix as number[], 0), transpose: false },
    },
  };
  const existing = decoratorOf(engine, node.id, TransformId);
  if (existing) {
    if (!(await updateCellParams(engine, existing, params))) return Unchanged(`'${node.label}' is placed so already`);
  } else {
    await engine.build().to(node.id).apply(TransformParticleList, params).commit();
  }
  return Changed(`'${node.label}' transformed`);
}

export async function resetTransform(h: ParticlesHost, args: { ref: Ref }): Return {
  const { engine } = h.ctx;
  const node = listNode(h, args.ref);
  const existing = decoratorOf(engine, node.id, TransformId);
  if (!existing) return Unchanged(`'${node.label}' is not transformed`);
  await removeCell(engine, existing);
  return Changed(`'${node.label}': transform reset`);
}

export async function setVisibility(h: ParticlesHost, args: { ref: Ref; visible: boolean }): Return {
  const node = anyNode(h, args.ref);
  if (!setCellVisible(h.ctx.engine, node.id, args.visible))
    return Unchanged(`'${node.label}' is ${args.visible ? 'shown' : 'hidden'} already`);
  return Changed(`'${node.label}' ${args.visible ? 'shown' : 'hidden'}`);
}

export async function remove(h: ParticlesHost, args: { ref: Ref }): Return {
  const { engine } = h.ctx;
  const node = anyNode(h, args.ref);
  if (h.playback.state.value.playing === node.id) h.playback.stop();
  await removeCell(engine, node.kind === 'particles' ? ownChain(engine, node.id) : node.id);
  return Changed(`'${node.label}' removed`);
}
