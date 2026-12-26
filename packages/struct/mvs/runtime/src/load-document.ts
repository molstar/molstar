/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type StateObjectCell, StateTransform } from '@molstar/core/state';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { ScratchMemory } from '@molstar/core/util/int-buffer';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { QueryWork, type Structure } from '@molstar/model/model/structure';
import { SchemaSelectionScratch } from '@molstar/model/model/structure/structure/element/schema-selection/scratch';
import type { MVSData, MVSData_State } from '@molstar/mvs-builder/mvs-data';
import { getChildren, type Tree, type TreeSchema } from '@molstar/mvs-builder/tree/generic/tree-schema';
import { treeValidationIssues } from '@molstar/mvs-builder/tree/generic/tree-validation';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { MVS_BEHAVIOR_ID } from './behavior-id.js';
import { cameraDigest, cameraDue, canLook, isAnythingDrawn, look } from './document/camera.js';
import { type CanvasOwners, type CanvasSaid, type CanvasUpdate, updateCanvas } from './document/canvas.js';
import { CellsUpdate, UpdateOptions, worthOfNodes } from './document/cells.js';
import { identify, type TwinGuess } from './document/identity.js';
import {
  CanvasRecordRef,
  type DocumentSaid,
  isCanvasDue,
  MVSDocumentRecord,
  mvsDocumentPrefix,
  OwnCanvasRecords,
  recordRef,
  type SaidCamera,
  shared,
} from './document/record.js';
import { loadTreeVirtual } from './load-generic.js';
import {
  BuiltinLoadingExtensions,
  MolstarLoadingActions,
  type MolstarLoadingExtension,
  MolstarLoadingContext,
} from './load.js';
import { molQLValidationIssues } from './runtime-validation.js';
import { checkSelectors, emptySelectors, type SelectorIssue } from './selectors.js';
import { convertMvsToMolstar } from './tree/molstar/conversion.js';
import { type MolstarTree, MolstarTreeSchema } from './tree/molstar/molstar-tree.js';

// A document of an app (`load.md §7`): one scene written again as the app changes, beside what others put into the
// plugin. Its record holds what it said last; an update writes what it says differently, and leaves everything else.

type Ref = StateTransform.Ref;

export { mvsDocumentPrefix } from './document/record.js';
export type { CanvasOwners } from './document/canvas.js';
export type { TwinGuess } from './document/identity.js';

export interface MVSDocumentOptions {
  /** The document's name in this plugin: loading under it again updates what it made. */
  document: string;
  /**
   * What the camera or focus it names does. Default: it is applied when the document says it differently from its last
   * load (so at the first). `apply` and `orientation` (only what it looks at) apply it now, `keep` never this one.
   */
  camera?: 'apply' | 'keep' | 'orientation';
  /** As `MVSLoadOptions.extensions`. */
  extensions?: MolstarLoadingExtension<any>[];
  /** As `MVSLoadOptions.sourceUrl`. */
  sourceUrl?: string;
  /** The page's own document: its patterns are run as code's are (`selectors.ts`). */
  isOwn?: boolean;
  /** Evaluate its failed nodes again (a download that failed); without, a failed node waits until it is said differently. */
  retry?: boolean;
  /** Its cells to evaluate again though it says them as before: what they read is not the caller's now (`load.md §7`, Trust). */
  again?: (cell: StateObjectCell) => boolean;
  /** The document as `checkMVSDocument` gave it, for the same data and `sourceUrl`: it is not converted again. */
  checked?: MVSDocumentTree;
  /**
   * Runs the writing, which reads: `says` tells whether what a cell evaluates is what the document says, or something
   * somebody else put under its name (`load.md §7`, Trust).
   */
  reading?: <T>(says: (cell: StateObjectCell) => boolean, write: () => Promise<T>) => Promise<T>;
  /** Whose the images of the canvas are (`load.md §7`, The canvas). */
  owners?: CanvasOwners;
  /** The background under the one an app shows over it: what comes back once no document says one (`load.md §7`). */
  background?: () => number | undefined;
  /** Its structures are told apart, those of one load too: a scene with no published look to keep (`State.UpdateOptions.isPublished`). */
  structuresApart?: boolean;
  /** Stops the update: what was there before it comes back. */
  signal?: AbortSignal;
}

export interface MVSDocumentResult {
  /** The document's cells that fail now; the rest is there. `isNew` (internal): it is not one a result told of before. */
  failed: { ref: Ref; message: string; isNew: boolean }[];
  /** Whether the update changed anything: a cell, the canvas or the camera. */
  changed: boolean;
  /** Whether it moved the camera. */
  camera: boolean;
  /** Whether something it says waits: for a canvas, or for something to look at. */
  due: boolean;
  /** Selectors with a field that there is not: they select nothing (`load.md §1`, Selectors). */
  selectors: readonly SelectorIssue[];
  /** Selectors that find no atom in their structure, as written. */
  empty: readonly string[];
  /** Twins (nodes that look alike) of which the wrong one may hold what others put on it: each needs a `ref`. */
  guesses: TwinGuess[];
}

/** The camera of each document, by plugin and name: outside the tree, as history does not restore the camera. */
interface Memory {
  readonly cameras: Map<string, SaidCamera & { readonly look?: () => Promise<boolean> }>;
  /** The records written here: one that is not came with a session, whose camera is the saved one. */
  readonly written: WeakSet<object>;
  /** The updates, one after another. */
  last: Promise<unknown>;
}
const Memories = new WeakMap<PluginContext, Memory>();
function memoryOf(plugin: PluginContext): Memory {
  let m = Memories.get(plugin);
  if (!m) Memories.set(plugin, (m = { cameras: new Map(), written: new WeakSet(), last: Promise.resolve() }));
  return m;
}

function inTurn<T>(plugin: PluginContext, work: (ctx: RuntimeContext) => Promise<T>): Promise<T> {
  const memory = memoryOf(plugin);
  const run = memory.last.then(() => plugin.runTask(Task.create('Load MVS', work)));
  memory.last = run.catch(() => {});
  return run;
}

/** Words of other programs for a param's value, by the param: what a page writes first. */
const Words: Readonly<Record<string, Readonly<Record<string, string>>>> = {
  format: { cif: 'mmcif', mcif: 'mmcif', pdbx: 'mmcif', binarycif: 'bcif', ent: 'pdb', ccp4: 'map', mrc: 'map' },
  type: {
    sticks: 'ball_and_stick',
    stick: 'ball_and_stick',
    licorice: 'ball_and_stick',
    spheres: 'spacefill',
    sphere: 'spacefill',
    vdw: 'spacefill',
    ribbon: 'cartoon',
    lines: 'line',
    mesh: 'surface',
  },
};

/** The value to write for one that is another program's word, or this one's with other separators. */
function wordFor({ params }: Tree): string | undefined {
  for (const [param, words] of Object.entries(Words)) {
    const value = (params as Record<string, unknown> | undefined)?.[param];
    if (typeof value !== 'string') continue;
    const said = value.toLowerCase().replace(/[-&\s]+/g, '_');
    const right = words[said] ?? (said !== value && /^[a-z_]+$/.test(said) ? said : undefined);
    if (right && right !== value) return `there is no ${param} '${value.slice(0, 40)}'; write '${right}'`;
  }
  return undefined;
}

/** The node that is not valid, by the kinds above it, and it. */
function whereIs(schema: TreeSchema, tree: Tree): { readonly path: string; readonly node: Tree } {
  const path: string[] = [];
  for (let at = tree; ; ) {
    const bad = getChildren(at).find((c) =>
      treeValidationIssues(schema, c, { noExtra: true, anyRoot: true, parent: at.kind }),
    );
    if (!bad) return { path: path.join(' › ') || 'root', node: at };
    path.push(bad.ref ? `${bad.kind} '${bad.ref}'` : String(bad.kind));
    at = bad;
  }
}

/** What is wrong and where, in the error alone: the caller says it (`load.md §7`). */
function check(schema: TreeSchema, tree: Tree): void {
  const issues = treeValidationIssues(schema, tree, { noExtra: true });
  if (!issues) return;
  const { path, node } = whereIs(schema, tree);
  const text = wordFor(node) ?? issues.map((line) => line.trim()).join(' ');
  throw new Error(`${path}: ${text.length > 400 ? `${text.slice(0, 400)}…` : text}`);
}

/** `data` checked and converted: throws when it is not valid, or a story. */
function parse(data: MVSData, sourceUrl: string | undefined, isOwn?: boolean): ParsedDocument {
  if (data.kind === 'multiple') throw new Error('A document of an app is one scene, not a story of several.');
  const said = (data as MVSData_State).root;
  check(MVSTreeSchema, said);
  const work = QueryWork.ofCheck();
  const { root, issues } = checkSelectors(said, isOwn, work);
  const queries = molQLValidationIssues(root, work);
  if (queries) throw new Error(queries.slice(0, 3).join('; '));
  const tree = convertMvsToMolstar(root, sourceUrl);
  check(MolstarTreeSchema, tree);
  return { tree, selectors: issues };
}

interface ParsedDocument extends MVSDocumentTree {
  readonly tree: MolstarTree;
}

/** A document checked and converted: opaque, for `MVSDocumentOptions.checked`. */
export interface MVSDocumentTree {
  readonly tree: object;
  readonly selectors: readonly SelectorIssue[];
}

/** The document ready to load. Throws when `data` is no document of an app (`loadMVSDocument`): not valid, or a story. */
export function checkMVSDocument(
  plugin: PluginContext,
  data: MVSData,
  sourceUrl?: string,
  isOwn?: boolean,
): MVSDocumentTree {
  try {
    return parse(data, sourceUrl, isOwn);
  } finally {
    plugin.errorContext.clear('mvs');
  }
}

/**
 * Load, or update, the document of an app (`load.md §7`). One that is not valid throws and changes nothing; so does one
 * that is stopped, but for what a transaction around it takes back, and the canvas, whose look its keeper takes back.
 */
export function loadMVSDocument(
  plugin: PluginContext,
  data: MVSData,
  options: MVSDocumentOptions,
): Promise<MVSDocumentResult> {
  return inTurn(plugin, (ctx) => load(ctx, plugin, data, options));
}

function saidIn<T>(plugin: PluginContext, ref: Ref): T | undefined {
  const cell = plugin.state.data.cells.get(ref);
  return (cell?.transform.params as { said?: T } | undefined)?.said;
}

const record = (ref: Ref, said: object) =>
  MVSDocumentRecord.apply(StateTransform.RootRef, { said: said as DocumentSaid }, { ref, state: { isGhost: true } });

async function load(
  ctx: RuntimeContext,
  plugin: PluginContext,
  data: MVSData,
  options: MVSDocumentOptions,
): Promise<MVSDocumentResult> {
  if (!plugin.state.hasBehavior(MVS_BEHAVIOR_ID)) throw new Error('MolViewSpec extension is not loaded.');
  options.signal?.throwIfAborted();
  const state = plugin.state.data;
  const memory = memoryOf(plugin);
  const { document } = options;
  try {
    const { tree, selectors } =
      (options.checked as ParsedDocument | undefined) ?? parse(data, options.sourceUrl, options.isOwn);
    const prefix = mvsDocumentPrefix(document);
    const saidRef = recordRef(prefix);
    const owns = (ref: Ref) => ref !== saidRef && ref.startsWith(prefix);
    const last = saidIn<DocumentSaid>(plugin, saidRef);
    const isOwn = !last || memory.written.has(last);

    const worth = worthOfNodes(state.tree, owns, last?.cells ?? [], new Map(last?.nodes.map((n) => [n.id, n.parent])));
    const makes = (kind: string) => !!(MolstarLoadingActions as Record<string, unknown>)[kind];
    const { ids, nodes, guesses } = identify(tree, last?.nodes ?? [], makes, worth);
    const nodeOf = new Map<Ref, string>();
    const context = MolstarLoadingContext.create();
    const snapshot = loadTreeVirtual(plugin, tree, MolstarLoadingActions, context, {
      replaceExisting: true,
      extensions: options.extensions ?? BuiltinLoadingExtensions,
      document: { prefix, idOf: (node) => ids.get(node)!, nodes: nodeOf },
    });
    const serialized = snapshot.data!.tree;
    const update = new CellsUpdate(state, owns, serialized, nodeOf, last?.cells, isOwn);

    // the camera
    const digest = cameraDigest(context, serialized);
    const before = last && isOwn ? (memory.cameras.get(document) ?? last.camera) : last?.camera;
    const waiting = cameraDue(before, digest, options.camera);
    const wasEmpty = !isAnythingDrawn(plugin);

    // the records: the document's, and the canvas's, which all have
    const now = state.tree;
    const said = (camera: SaidCamera | undefined): DocumentSaid | undefined => {
      const next: DocumentSaid = {
        nodes: shared(last?.nodes, nodes, (n) => n.id),
        cells: update.said,
        ...(camera ? { camera } : {}),
      };
      if (!next.nodes.length && !camera && !context.canvas) return undefined;
      if (
        last &&
        next.nodes === last.nodes &&
        next.cells === last.cells &&
        last.camera?.digest === camera?.digest &&
        last.camera?.due === camera?.due
      )
        return last;
      memory.written.add(next);
      return next;
    };
    const transformOf = (ref: Ref, was: object | undefined, next: object | undefined) =>
      next && (next === was ? state.tree.transforms.get(ref) : record(ref, next));
    const looks = (is: How | undefined): SaidCamera | undefined =>
      digest ? { digest, ...(is ? { due: is } : {}) } : undefined;
    let canvas: CanvasUpdate | undefined;
    const records = () => {
      const old = saidIn<CanvasSaid>(plugin, CanvasRecordRef);
      canvas = updateCanvas(plugin, old, document, context.canvas, options.owners, options.background);
      return new Map([
        [saidRef, transformOf(saidRef, last, said(looks(plugin.canvas3d ? undefined : waiting)))],
        [CanvasRecordRef, transformOf(CanvasRecordRef, old, sameCanvas(old, canvas.said) ? old : canvas.said)],
      ]);
    };
    const write = () =>
      update.run(
        ctx,
        {
          retry: !!options.retry,
          signal: options.signal,
          ...(options.again ? { again: options.again } : {}),
          isPublished: !options.structuresApart,
        },
        records,
      );
    let changed: boolean;
    // (what the queries are to make room for, their stop among it: `QueryWorkMeter`)
    const { signal } = options;
    const heard = signal && plugin.queryWork.stopsBy(() => [signal]);
    try {
      changed = await (options.reading ? options.reading((cell) => update.says(cell), write) : write());
    } catch (e) {
      heard?.();
      // (a transaction around it takes the tree back itself, by reads this stop does not end)
      if (!state.withinTransaction) await state.updateTree(now, UpdateOptions).runInContext(ctx);
      throw e;
    }
    heard?.();

    const structureOf = (node: object) => {
      const id = ids.get(node as never);
      let of: Structure | undefined;
      // (the last of its cells: with its transforms and its copies)
      for (const [ref, n] of nodeOf) {
        const obj = n === id ? state.cells.get(ref)?.obj : undefined;
        if (PluginStateObject.Molecule.Structure.is(obj)) of = obj.data;
      }
      return of;
    };

    // (what comes into an empty scene is seen from it, not framed)
    const due = waiting ?? (digest && wasEmpty && options.camera !== 'keep' ? 'apply' : undefined);
    const applied = !!due && canLook(plugin, context);
    if (applied) await look(plugin, context, due);
    const left = applied ? undefined : waiting;
    if (digest) {
      memory.cameras.set(document, {
        digest,
        ...(left
          ? { due: left, look: async () => canLook(plugin, context) && (await look(plugin, context, left), true) }
          : {}),
      });
    } else memory.cameras.delete(document);
    const work = plugin.queryWork.current;
    const empty = await plugin.queryWork.runIn(ctx, (turns) =>
      emptySelectors(tree, structureOf, work ?? new QueryWork(turns), turns),
    );
    return {
      failed: update.failed(),
      changed: changed || !!canvas?.changed || applied,
      camera: applied,
      due: !!left || isCanvasDue(canvas?.said),
      selectors,
      empty,
      guesses,
    };
  } finally {
    // (`loadTreeVirtual`'s actions add to it; here a failed cell is the result's)
    plugin.errorContext.clear('mvs');
    ScratchMemory.release(SchemaSelectionScratch);
  }
}
type How = 'apply' | 'orientation';

const sameCanvas = (a: CanvasSaid | undefined, b: CanvasSaid | undefined) =>
  a === b || (!!a && !!b && OwnCanvasRecords.has(a) && JSON.stringify(a) === JSON.stringify(b));

/**
 * For a caller that keeps what it loaded last: whether the plugin still holds the record written then, no cell of the
 * document fails and nothing said of the canvas is due. Undefined: there is no record.
 */
export function shownMVSDocument(plugin: PluginContext, document: string): (() => boolean) | undefined {
  const prefix = mvsDocumentPrefix(document);
  const said = saidIn<DocumentSaid>(plugin, recordRef(prefix));
  if (!said) return undefined;
  return () => {
    if (saidIn(plugin, recordRef(prefix)) !== said) return false;
    if (isCanvasDue(saidIn<CanvasSaid>(plugin, CanvasRecordRef))) return false;
    if (memoryOf(plugin).cameras.get(document)?.due) return false;
    for (const [ref, cell] of plugin.state.data.cells)
      if (cell.status === 'error' && ref.startsWith(prefix)) return false;
    return true;
  };
}

/**
 * What the documents said of the canvas and the camera before there was a canvas, written to the one there is now
 * (`load.md §7`). Returns whether anything was due.
 */
export function applyDueMVSDocuments(
  plugin: PluginContext,
  owners?: CanvasOwners,
  background?: MVSDocumentOptions['background'],
): Promise<boolean> {
  return inTurn(plugin, async (ctx) => {
    if (!plugin.canvas3d) return false;
    const old = saidIn<CanvasSaid>(plugin, CanvasRecordRef);
    let any = false;
    if (isCanvasDue(old)) {
      any = true;
      const { said } = updateCanvas(plugin, old, undefined, undefined, owners, background);
      const tree = plugin.state.data.tree.asTransient();
      tree.remove(CanvasRecordRef);
      tree.add(record(CanvasRecordRef, said!));
      await plugin.state.data.updateTree(tree.asImmutable(), UpdateOptions).runInContext(ctx);
    }
    const { cameras } = memoryOf(plugin);
    for (const [document, camera] of [...cameras]) {
      if (!camera.look || !plugin.state.data.cells.has(recordRef(mvsDocumentPrefix(document)))) continue;
      if (!(await camera.look())) continue;
      any = true;
      cameras.set(document, { digest: camera.digest });
    }
    return any;
  });
}
