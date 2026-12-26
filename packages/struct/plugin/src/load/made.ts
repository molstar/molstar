/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a load made (plugin › Loading): the scene nodes new in the engine's tree since before it, by kind, and the
// event that says so (`loaded`, plugin › Behaviors › Events). Shared by every load, a session's open too.

import type { StateObjectCell } from '@molstar/core/state';
import { GoneModuleError, loadModule, PerhapsGoneModuleError } from '@molstar/core/util/load-module';
import type { PluginContext } from '@molstar/engine/context';
import { EngineObjectTypes, EngineTransformers, isParticlesNodeCell, isVolumeNodeCell } from '../models/scene-kinds.js';
import type { Ref } from '../models/scene-types.js';
import type { StructIssue } from '../reporting/log.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { LoadEvent, LoadResult } from './types.js';
import { redactText } from '../security/text.js';

/** The engine cells now, by ref: what a load made is what is new after it. */
export function cellRefs(engine: PluginContext): Set<Ref> {
  return new Set(engine.state.data.cells.keys());
}

/** The scene was empty: a load into it is the first (`LoadEvent.first`). A document's record is nothing in it. */
export function sceneEmpty(engine: PluginContext): boolean {
  const { tree } = engine.state.data;
  const top = tree.children.get(tree.root.ref)?.toArray() ?? [];
  return top.every((ref) => tree.transforms.get(ref).state.isGhost && !tree.children.get(ref)?.size);
}

/** A cell's scene kind as a load reports it; plumbing (data, parse, model) is none. */
export function kindOf(cell: StateObjectCell): string | undefined {
  const t = cell.transform.transformer.id;
  if (t === EngineTransformers.structureFromModel || t === EngineTransformers.structureFromTrajectory)
    return 'structure';
  if (t === EngineTransformers.component) return 'component';
  if (t === EngineTransformers.structureRepresentation) return 'representation';
  if (t === EngineTransformers.volumeRepresentation) return 'volume-representation';
  if (t === EngineTransformers.particlesUnitCell) return 'particles-cell';
  if (isVolumeNodeCell(cell)) return 'volume';
  if (isParticlesNodeCell(cell)) return 'particles';
  const type = cell.obj?.type.name;
  if (type === EngineObjectTypes.shapeRepresentation) return 'shape';
  if (type === EngineObjectTypes.particleRepresentation) return 'particles-representation';
  return undefined;
}

/** The scene nodes made since `before`, in the tree's order, and the structures among them. */
export function madeSince(engine: PluginContext, before: ReadonlySet<Ref>): Pick<LoadResult, 'made' | 'structures'> {
  const made: { ref: Ref; kind: string; label: string }[] = [];
  for (const [ref, cell] of engine.state.data.cells) {
    if (before.has(ref)) continue;
    const kind = kindOf(cell);
    if (kind)
      made.push({
        ref,
        kind,
        label: redactText(cell.obj?.label ?? cell.transform.transformer.definition.display.name),
      });
  }
  return { made, structures: made.filter((m) => m.kind === 'structure').map((m) => m.ref) };
}

/** The `loaded` event of a load's result. */
export function loadEvent(
  result: Pick<LoadResult, 'made' | 'structures' | 'skipped'> & { readonly issues: readonly StructIssue[] },
  o: Pick<LoadEvent, 'origin' | 'first' | 'camera' | 'outOfView'>,
): LoadEvent {
  return {
    ...o,
    made: result.made.map((m) => ({ ref: m.ref, kind: m.kind })),
    structures: result.structures,
    skipped: result.skipped,
    issues: result.issues,
  };
}

/** What a chunk's failure tells a program: `isGone`, only a reload of the page brings it, or perhaps (core's `loadModule`). */
export const goneData = (e: unknown): { readonly isGone: true | 'perhaps' } | undefined =>
  e instanceof GoneModuleError
    ? { isGone: true }
    : e instanceof PerhapsGoneModuleError
      ? { isGone: 'perhaps' }
      : undefined;

/**
 * A lazy chunk: loaded at its first use and kept; a failed load is `struct.data.chunk-failed` and is not kept, so the
 * next use fetches it again.
 */
export function lazyChunk<T>(load: () => Promise<T>): () => Promise<T> {
  let loaded: Promise<T> | undefined;
  return () =>
    (loaded ??= loadModule(load).catch((e: unknown) => {
      loaded = undefined;
      const code = 'struct.data.chunk-failed';
      const message = e instanceof Error ? e.message : String(e);
      throw codedError(code, codeMessage(code, { message }), undefined, e, goneData(e));
    }));
}

/** Each cell's transform version now: what a load that rebuilds cells in place (a MolViewSpec step) compares against. */
export function cellVersions(engine: PluginContext): Map<Ref, string> {
  const out = new Map<Ref, string>();
  for (const [ref, cell] of engine.state.data.cells) out.set(ref, cell.transform.version);
  return out;
}
