/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `data.load-mvs`'s run (plugin › Loading › MolViewSpec), a chunk of its own: the source read through the run's own
// assets, an `.mvsx` unzipped with its entries held as `arcp:` assets (the read policy reads only an archive the
// plugin opened), every location the document reads asked once as a file's (`fileScope`), then the runtime's
// `loadMVS` under the file's scope (`runs.narrow`): it validates every snapshot before anything changes (EC-58), fills
// the engine's snapshot list (the story follows it) and shows the chosen step. One step; `loaded` says whether it set
// the camera.

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { MVSData } from '@molstar/mvs';
import { MolViewSpec } from '@molstar/mvs/behavior';
import { loadMVSX } from '@molstar/mvs/components/formats';
import { loadMVS } from '@molstar/mvs/load';
import { MVSRuntimeRegistry } from '@molstar/mvs/registry';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginSpec } from '@molstar/plugin/spec';
import type { RunScope, StructRunOptions } from '../../commands/types.js';
import { lazyEnginePart } from '../../extensions/lazy-part.js';
import { cellVersions, madeSince } from '../../load/made.js';
import { checkFileSize, fileBytes } from '../../load/pipeline.js';
import { asStep } from '../../load/runs.js';
import type { LoadMvsArgs, LoadResult } from '../../load/types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { redactText } from '../../security/text.js';
import type { StructFeatureContext } from '../../spec.js';
import { formatsOf } from '../data-loads/index.js';
import { ensureLookNames } from '../look/index.js';
import { securityPartOf } from '../security/index.js';
import type { MvsRuntimeSlot } from './index.js';
import { themeNamesOf } from './names.js';

const decoder = new TextDecoder();

/**
 * What the runtime needs on the engine, at the first load: the representations and themes a document names by
 * (`MVSRuntimeRegistry`: the surfaces, putty, backbone, the `physical` size theme; the ones the plugin has are the same
 * providers, so no conflict) and its engine behavior (its own themes, label representations, ref resolvers), one lazy
 * engine part (plugin › Engine › Lazy parts). Without the registry a document's sizes fall back and its surfaces are
 * not drawn.
 */
async function ensureRuntime(engine: PluginContext, slot: MvsRuntimeSlot) {
  slot.part ??= lazyEnginePart(engine, async () => ({
    registry: [MVSRuntimeRegistry],
    // a host's own composition may list the behavior already: then it is that one
    behaviors: engine.state.hasBehavior(MolViewSpec) ? [] : [PluginSpec.Behavior(MolViewSpec, { autoAttach: false })],
  }));
  await slot.part.ensure();
}

/** The source's bytes: a URL through the run's own assets (judged by its scope), a file or data its size checked. */
async function bytesOf(ctx: StructFeatureContext, args: LoadMvsArgs, assets: AssetManager | undefined) {
  const max = ctx.config.security.bounds.dataFileBytes;
  if (args.url) {
    const w = await ctx.engine.runTask((assets ?? ctx.engine.managers.asset).resolve(Asset.Url(args.url), 'binary'));
    const bytes = w.data;
    w.dispose();
    checkFileSize(args.url, bytes.length, max);
    return { bytes, name: args.url };
  }
  if (args.file) return fileBytes(args.file, max);
  const data = args.data!;
  checkFileSize('data', data.length, max);
  return { bytes: typeof data === 'string' ? new TextEncoder().encode(data) : data, name: undefined };
}

const isZip = (b: Uint8Array) => b[0] === 0x50 && b[1] === 0x4b && b[2] === 0x03 && b[3] === 0x04;

/** Every location a document's nodes read (`url` params), resolved against its source; an archive's own left out. */
function locationsOf(data: MVSData, sourceUrl: string | undefined): string[] {
  const out = new Set<string>();
  const visit = (node: { params?: Record<string, unknown>; children?: unknown[] } | undefined) => {
    if (!node) return;
    for (const key of ['url', 'uri']) {
      const v = node.params?.[key];
      if (typeof v !== 'string') continue;
      let at: string;
      try {
        at = new URL(v, sourceUrl).href;
      } catch {
        at = v;
      }
      if (!at.startsWith('arcp:')) out.add(at);
    }
    for (const c of node.children ?? []) visit(c as typeof node);
  };
  const states = data.kind === 'multiple' ? data.snapshots : [data];
  for (const s of states) visit(s.root as never);
  return [...out];
}

/** The step shown first: a snapshot's key or index; default the first. */
function firstIndex(data: MVSData, first: string | number | undefined): number | undefined {
  if (first === undefined) return undefined;
  if (typeof first === 'number') return first;
  const states = data.kind === 'multiple' ? data.snapshots : [data];
  const i = states.findIndex((s) => (s.metadata as { key?: string }).key === first);
  return i < 0 ? undefined : i;
}

export async function loadMvs(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  runtime: MvsRuntimeSlot,
  run: { signal: AbortSignal; options: StructRunOptions; assets?: AssetManager },
) {
  const { engine, config } = ctx;
  const formats = formatsOf(config)!;
  const camera = (args.camera ?? 'apply') !== 'keep';
  const label = args.url?.split(/[?#]/)[0].split('/').pop() || args.file?.name || 'MolViewSpec';
  return asStep(
    { ctx, formats },
    label,
    run.signal,
    run.options,
    async (): Promise<LoadResult> => {
      const { bytes, name } = await bytesOf(ctx, args, run.assets);
      await ensureRuntime(engine, runtime);
      const security = securityPartOf(config);
      let data: MVSData;
      let sourceUrl = args.url;
      if (isZip(bytes)) {
        const read = await engine.runTask(
          Task.create('Read MVSX', (rt) =>
            loadMVSX(engine, rt, bytes as Uint8Array<ArrayBuffer>, { doNotClearAssets: args.snapshots === 'append' }),
          ),
        );
        data = read.mvsData;
        sourceUrl = read.sourceUrl;
        // the archive's own entries read as the file's: this archive only, never another `arcp:`
        security?.archives.add(new URL(read.sourceUrl).host);
      } else {
        try {
          data = MVSData.fromMVSJ(decoder.decode(bytes));
        } catch (e) {
          throw codedError('struct.mvs.invalid', `Not a MolViewSpec: ${(e as Error).message}`);
        }
      }
      // every location asked once for the whole file, before anything changes (plugin › Security › Files)
      let scope: RunScope = { origin: 'file' };
      const locations = locationsOf(data, sourceUrl);
      if (security && locations.length) {
        const asked = await security.fileScope(
          locations.map((location) => ({ location, what: 'MolViewSpec' })),
          { ...(name ? { file: name } : {}), signal: run.signal },
        );
        if ('cancelled' in asked)
          throw codedError('struct.security.host-unconfirmed', 'Nothing opened: its hosts were not allowed');
        scope = asked;
      }
      // the themes it names by `molstar_color_theme_name`, which the runtime leaves to the app: registered through the
      // look before its snapshots are made (plugin › Themes › On demand), else the registry's default draws them
      const missing = await ensureLookNames(config, themeNamesOf(data));
      const before = cellVersions(engine);
      const index = firstIndex(data, args.firstSnapshot);
      const extensions = args.extensions ?? config.mvs.extensions;
      await ctx.runs.narrow(scope, () =>
        loadMVS(engine, data, {
          appendSnapshots: args.snapshots === 'append',
          keepCamera: args.camera === 'keep',
          keepCameraOrientation: args.camera === 'orientation',
          ...(extensions ? {} : { extensions: [] }),
          ...(sourceUrl ? { sourceUrl } : {}),
          ...(index !== undefined ? { defaultSnapshotIndex: index } : {}),
          doNotReportErrors: true,
        }),
      );
      // a cell the runtime could not make (a read the policy refused, a file that does not parse) fails the load:
      // nothing half-built (EC-51)
      for (const [ref, cell] of engine.state.data.cells) {
        if (before.get(ref) === cell.transform.version || cell.status !== 'error') continue;
        const code = 'struct.data.load-failed';
        throw codedError(code, codeMessage(code, { message: redactText(cell.errorText ?? 'a cell failed') }));
      }
      // the step shown is the whole scene (its refs are the document's, rebuilt in place): all of it is what it made
      // a name it could not register is drawn with the registry's default: said on the load
      const code = 'struct.mvs.names-missing' as const;
      const issues = missing.length
        ? [{ code, severity: 'warning' as const, message: codeMessage(code, { names: missing.join(', ') }) }]
        : [];
      return { ...madeSince(engine, new Set()), skipped: [], issues };
    },
    camera,
  );
}
