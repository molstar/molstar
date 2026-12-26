/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `mvs` feature (plugin › Loading › MolViewSpec): `.mvsj` and `.mvsx` as formats and `data.load-mvs`, which runs
// the MolViewSpec runtime on the wrapped engine; its snapshots are the story's (plugin › Session › Snapshots). The
// runtime and its engine part come with the first load (`load.ts`, a chunk of its own): the part registered through a
// registrar (plugin › Engine › Lazy parts), undone at the feature's disposal.

import type { CanvasSaid } from '@molstar/mvs/document/canvas';
import { CanvasRecordRef, isCanvasDue, isMVSDocumentRef, MVSDocumentRecord } from '@molstar/mvs/document/record';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { StateTransformer } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import { runOrigin, scopeRank } from '../../commands/run-scope.js';
import { loadSubject } from '../../load/subject.js';
import type { StructCommand, StructRunOptions } from '../../commands/types.js';
import type { MvsxArchives } from './archives.js';
import type { LazyEnginePart } from '../../extensions/lazy-part.js';
import { lazyChunk } from '../../load/made.js';
import type { LoadMvsArgs, LoadMvsResult, StructFormat } from '../../load/types.js';
import { optional } from '../../models/scene-edit.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { provideArchives } from '../../session/archives.js';
import { securityPartOf } from '../security/index.js';
import { DocumentUpdates } from './updates.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'data.load-mvs': Cmd<LoadMvsArgs, LoadMvsResult>;
  }
}

const loader = lazyChunk(() => import('./load.js'));

/** Each plugin's runtime part (by its composed config): made by the first load, undone at the feature's disposal. */
export interface MvsRuntimeSlot {
  part?: LazyEnginePart;
  /** The runtime's own transformers, once it is on the engine: a session's kinds. */
  transformers?: readonly StateTransformer[];
  /** The files of the archives opened: made by the first one. */
  archives?: MvsxArchives;
  /** The updates of an app's documents. */
  readonly updates: DocumentUpdates;
  /** The answer of an update that says what is shown already: from the first one on. */
  shown?(args: LoadMvsArgs): { changed: false; data: LoadMvsResult; message: string } | undefined;
  /** What it kept of a document whose record is gone. */
  forget?(record: string): void;
}
const Runtimes = new WeakMap<object, MvsRuntimeSlot>();

const ascii = (head: Uint8Array, n: number) => String.fromCharCode(...head.subarray(0, n));

/** `.mvsj` (JSON with a tree) and `.mvsx` (a zip holding `index.mvsj`). */
export const MvsFormats: readonly StructFormat[] = [
  {
    id: 'mvsj',
    label: 'MolViewSpec',
    category: 'mvs',
    extensions: ['mvsj'],
    binary: false,
    command: 'data.load-mvs',
    sniff: (h) => /^\s*\{[\s\S]*"(root|snapshots)"\s*:/.test(ascii(h, 4096)) && ascii(h, 4096).includes('"kind"'),
  },
  {
    id: 'mvsx',
    label: 'MolViewSpec archive',
    category: 'mvs',
    extensions: ['mvsx'],
    binary: true,
    command: 'data.load-mvs',
    sniff: (h) => ascii(h, 4) === 'PK\u0003\u0004' && ascii(h, 4096).includes('index.mvsj'),
  },
];

/** An option without the document it is for, or one a document does not take, and what to write. */
function documentProblem(args: LoadMvsArgs): { field: string; say: string } | undefined {
  if (args.document === undefined) {
    const field = (['readAs', 'retry', 'structuresApart'] as const).find((k) => args[k] !== undefined);
    return field && { field, say: `\`${field}\` is for a document an app updates: name it (\`document: 'main'\`)` };
  }
  if (!args.document)
    return { field: 'document', say: "`document` is empty: name it (`document: 'main'`), or leave it out" };
  const field = (['snapshots', 'firstSnapshot', 'copy', 'partial', 'background'] as const).find(
    (k) => args[k] !== undefined,
  );
  return (
    field && { field, say: `\`${field}\` is not for a \`document\`, which is one scene updated in place: leave it out` }
  );
}

/** Whether an app's document asks to be read as more than its run may. */
const readsTooMuch = ({ readAs }: LoadMvsArgs, options: StructRunOptions) =>
  !!readAs && scopeRank(readAs) > scopeRank(runOrigin(options));

export function checkReadAs(args: LoadMvsArgs, options: StructRunOptions): void {
  if (!readsTooMuch(args, options)) return;
  const code = 'struct.command.scope-widened';
  throw codedError(code, codeMessage(code, { from: runOrigin(options), to: args.readAs! }));
}

export function mvsCommands(ctx: StructFeatureContext): StructCommand[] {
  const load: StructCommand<LoadMvsArgs, LoadMvsResult> = {
    id: 'data.load-mvs',
    title: 'Load MolViewSpec',
    category: 'Data',
    effect: 'commit',
    reshapesScene: true,
    // (a document of an app has its own order)
    loads: (args) =>
      args.document ? undefined : args.url || args.file ? loadSubject(args, ctx.config) : 'MolViewSpec',
    // a page's updates under one gesture (a slider of the page) are one step
    coalesce: 'data.load-mvs',
    params: () => ({
      url: optional(PD.Text('')),
      data: optional(PD.Value<string | Uint8Array>('')),
      file: optional(PD.Value<object>({})),
      camera: optional(PD.Select('apply', PD.arrayToOptions(['apply', 'keep', 'orientation'] as const))),
      snapshots: optional(PD.Select('replace', PD.arrayToOptions(['replace', 'append'] as const))),
      firstSnapshot: optional(PD.Value<string | number>(0)),
      extensions: optional(PD.Boolean(true)),
      copy: optional(PD.Boolean(false)),
      partial: optional(PD.Boolean(false)),
      background: optional(PD.Color(Color(0xffffff))),
      document: optional(PD.Text('')),
      readAs: optional(PD.Select('host', PD.arrayToOptions(['url', 'person', 'host'] as const))),
      structuresApart: optional(PD.Boolean(false)),
      retry: optional(PD.Boolean(false)),
    }),
    // exactly one source (EC-244)
    check: ((args: LoadMvsArgs) => {
      const given = (['url', 'data', 'file'] as const).filter((k) => args[k] !== undefined && args[k] !== '');
      const problems = documentProblem(args);
      if (problems) {
        const code = 'struct.mvs.document-options';
        return { message: codeMessage(code, { problem: problems.say }), code, field: problems.field };
      }
      if (given.length === 1) return undefined;
      const problem = given.length ? `not ${given.join(' and ')}` : 'a URL, data or a file';
      return {
        message: codeMessage('struct.data.source', { problem }),
        code: 'struct.data.source',
        field: given[1] ?? 'url',
      };
    }) as unknown as NonNullable<StructCommand['check']>,
    async before(args, runCtx, signal, options) {
      if (!args.document)
        return (await loader()).beforeScene(ctx, args, Runtimes.get(ctx.config)!, {
          signal,
          options,
          ...(runCtx.assets ? { assets: runCtx.assets } : {}),
        });
      // its rights, then its number, in the call itself: what is sent last is shown last, whichever is read first
      checkReadAs(args, options);
      const slot = Runtimes.get(ctx.config)!;
      const turn = slot.updates.call(args.document, args);
      try {
        const run = { signal, options, ...(runCtx.assets ? { assets: runCtx.assets } : {}) };
        return await (await loader()).beforeMvs(ctx, args, slot, run, turn);
      } catch (e) {
        turn.end(false);
        throw e;
      }
    },
    unchanged: (args, options) =>
      args.document && !readsTooMuch(args, options) ? Runtimes.get(ctx.config)?.shown?.(args) : undefined,
    async run(args, runCtx, signal, options) {
      return (await loader()).loadMvs(ctx, args, Runtimes.get(ctx.config)!, {
        signal,
        options,
        ...(runCtx.assets ? { assets: runCtx.assets } : {}),
      });
    },
  };
  return [load];
}

export const Mvs: StructFeature = {
  id: 'mvs',
  title: 'MolViewSpec',
  depends: ['data-loads', 'snapshots'],
  formats: MvsFormats,
  commands: mvsCommands,
  // (what a document said last goes with its cells)
  session: {
    transformers: [MVSDocumentRecord],
    keepsFailed: isMVSDocumentRef,
    // a scene MolViewSpec made (its primitives, its annotations' components) needs the runtime to open again
    late: {
      likely: (kind) => /^mvs[.:]/.test(kind),
      load: async (ctx) => (await loader()).ensureRuntime(ctx.engine, Runtimes.get(ctx.config)!),
      loaded: (ctx) => Runtimes.get(ctx.config)?.transformers,
    },
  },
  init(ctx) {
    const slot: MvsRuntimeSlot = { updates: new DocumentUpdates() };
    Runtimes.set(ctx.config, slot);
    const offDue = followDue(ctx, slot);
    // no part of the document: what a step's archives hold counts with its other bytes (plugin › History, Bounds)
    const offBytes = ctx.checkpoint.add({
      id: 'mvsx-files',
      revision: () => 0,
      checkpoint: () => undefined,
      restore: () => {},
      boundHeld: (bytes) => slot.archives?.bound(bytes) ?? 0,
    });
    const offArchives = provideArchives(ctx.engine, {
      hold: async (files) => (await import('./archives.js')).archivesOf(ctx, slot).hold(files),
    });
    const gone = ctx.engine.state.data.events.cell.removed.subscribe(({ ref }) => {
      if (isMVSDocumentRef(ref)) slot.forget?.(ref);
    });
    return async () => {
      offDue();
      offBytes();
      offArchives();
      gone.unsubscribe();
      Runtimes.delete(ctx.config);
      slot.archives?.dispose();
      await slot.part?.undo();
    };
  },
};

/**
 * What an app's documents said of the canvas and the camera while there was no canvas, written once there is one, or
 * once an undo or a session brings a record from before that (plugin › Loading › MolViewSpec › A document of an app): no step, for nobody did it.
 */
function followDue(ctx: StructFeatureContext, slot: MvsRuntimeSlot): () => void {
  const { engine } = ctx;
  let pending = 0;
  const changed = new Set<() => void>();
  const apply = async () => {
    pending++;
    try {
      // after the canvas took the look the model has (its own first draw): what is read there is what comes back later
      const canvas = ctx.models.canvas as { drawn?: ReadonlyState<unknown> } | undefined;
      if (canvas?.drawn && !canvas.drawn.value) {
        await new Promise<void>((r) => {
          const s = canvas.drawn!.subscribe((v) => {
            if (!v && engine.canvas3d) return;
            queueMicrotask(() => s.unsubscribe());
            r();
          });
        });
      }
      await new Promise((r) => setTimeout(r, 0));
      const { applyDue, backgroundBehind } = await loader();
      // (nothing between the lane's end and this: an update that waits comes after it)
      await ctx.runs.idle();
      await applyDue(engine, securityPartOf(ctx.config)?.canvas, () => backgroundBehind(ctx));
    } catch (e) {
      ctx.report({
        code: 'struct.data.chunk-failed',
        severity: 'warning',
        message: codeMessage('struct.data.chunk-failed', { message: e instanceof Error ? e.message : String(e) }),
      });
    } finally {
      pending--;
      for (const fn of changed) fn();
    }
  };
  const isDue = () => {
    const params = engine.state.data.cells.get(CanvasRecordRef)?.transform.params as { said?: CanvasSaid } | undefined;
    return !!engine.canvas3d && isCanvasDue(params?.said);
  };
  // a background a document says is somebody's, whatever its color (plugin › Canvas › The shown background)
  const says = () => {
    const params = engine.state.data.cells.get(CanvasRecordRef)?.transform.params as { said?: CanvasSaid } | undefined;
    const canvas = ctx.models.canvas as typeof ctx.models.canvas | undefined;
    if (!canvas) return;
    const said = params?.said?.items?.color?.said.at(-1);
    // (the color the page shows over the look's already: the canvas had nothing to change, so the look never took it)
    const color = said?.wrote?.[0] as number | undefined;
    const look = canvas.committedLook().value;
    if (color !== undefined && canvas.shownBackground().value === color && look.background.color !== color)
      canvas.setLook(undefined, { ...look, background: { ...look.background, color } });
    canvas.documentBackground.set(!!said);
  };
  // the record came with an undo, a session or a rollback from when there was no canvas
  const recorded = ({ ref }: { ref: string }) => {
    if (ref !== CanvasRecordRef) return;
    says();
    if (isDue()) void apply();
  };
  const { created, updated, removed } = engine.state.data.events.object;
  let views = 0;
  const subs = [
    ctx.views.subscribe((v) => {
      // (a runtime that loaded nothing has no camera waiting)
      if (v.length > views && (slot.part || isDue())) void apply();
      views = v.length;
    }),
    created.subscribe(recorded),
    updated.subscribe(recorded),
    removed.subscribe(recorded),
  ];
  const offSettle = ctx.settle.add({
    collect: (out) => {
      if (pending) out.push({ kind: 'lazy', label: "mvs: a document's canvas" });
    },
    onChange: (fn) => {
      changed.add(fn);
      return () => changed.delete(fn);
    },
  });
  return () => {
    for (const s of subs) s.unsubscribe();
    offSettle();
  };
}
