/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an extension's story is made of (the PAE and Assembly symmetry stories' frame, shared): the real plugin and the
// real viewer composed as the app composes them with the entry's parts (`extension-entries.ts`), a stand-in for the
// service the extension reads (the asset manager answering in its shape: no network), and the person's steps as plain
// functions over frames, never timers.

import { State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import type { AssetManagerProvider, StructPlugin, StructPluginConfigPatch } from '@molstar/struct-plugin';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  type StructViewer,
  type StructViewerSpec,
} from '@molstar/struct-viewer';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { StoryObj } from '@storybook/web-components-vite';
import { viewerHostStyle } from '../viewer/Viewer.stories.js';
import type { ExtensionEntry } from './extension-entries.js';
import { DesignNotes, mock } from './mock-frame.js';
import { createRealPlugin, type RealPlugin, ServedFixtureAssets } from './real-plugin.js';
import { RealRanStrip } from './real-stage.js';

export const frame = () => new Promise<void>((done) => requestAnimationFrame(() => done()));

/** Frames until `find` answers (60 at most), then its answer. */
export async function waitFor<T>(find: () => T | null | undefined): Promise<T | undefined> {
  for (let i = 0; i < 60; i++) {
    const found = find();
    if (found) return found;
    await frame();
  }
  return find() ?? undefined;
}

/** How a stand-in service answers: with its body, with a failure, or never (busy). */
export type ServiceMode = 'answers' | 'fails' | 'never';

/**
 * A stand-in service in the asset manager: the URLs `answer` knows (by their text) are read from its bodies as a
 * service would send them; fixtures and the other schemes go on as the stories' manager reads them, any other http(s) address fails.
 */
export function standInService(
  mode: ServiceMode,
  answer: (url: string) => string | Uint8Array | undefined,
  prefixes: readonly string[],
): AssetManagerProvider {
  class StandIn extends ServedFixtureAssets {
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
      if (!prefixes.some((p) => asset.url.startsWith(p))) {
        // a public address the stand-in does not serve is never read: a story reaches no network
        if (/^https?:/i.test(asset.url))
          return Task.create(`Read ${asset.url}`, async () => {
            throw new Error(`Not served: ${asset.url} (a story reaches no network)`);
          });
        return super.resolve(asset, type, options);
      }
      const url = asset.url;
      return Task.create(`Read ${url}`, async (rt) => {
        if (mode === 'never') await new Promise(() => {});
        if (mode === 'fails') throw new Error('503 Service Unavailable');
        const body = answer(url);
        if (body === undefined) throw new Error(`404 Not Found: ${url}`);
        return super.resolve(Asset.File(new File([body as BlobPart], 'answer')), type, options).runInContext(rt);
      });
    }
  }
  return () => ({ manager: new StandIn() });
}

/** What a story's steps hold: the plugin, the viewer, the host element, and a frame-driven settle. */
export interface ExtensionContext {
  readonly real: RealPlugin;
  readonly plugin: StructPlugin;
  readonly viewer: StructViewer;
  readonly host: HTMLElement;
  /** The plugin settled and two frames drawn. */
  tick(): Promise<void>;
  /** A scene row of the structure (by its key under it), in the Scene tab. */
  sceneRow(key: string): HTMLElement | undefined;
  /** The first structure's id. */
  structure(): string | undefined;
}

/** What loads first: a fixture, text in code, a file of `data/examples` (opened as a file the person gave), or bytes. */
export type ExtensionLoad =
  | { readonly fixture: Parameters<RealPlugin['loadFixture']>[0] }
  | { readonly data: string; readonly format: string; readonly extra?: object }
  | { readonly example: string }
  | { readonly file: { readonly name: string; readonly bytes: Uint8Array } };

/** Where the Storybook serves a file of the repository's `data/examples` (the fixtures' folder). */
export const exampleUrl = (name: string) => new URL(`../../../../../../data/examples/${name}`, import.meta.url).href;

/** The first load, as the person's file or the host's data. */
async function loadFirst(r: RealPlugin, load: ExtensionLoad) {
  if ('fixture' in load) return r.loadFixture(load.fixture);
  if ('data' in load)
    return r.plugin.api.data.loadData(
      { data: load.data, format: load.format as 'mmcif', ...load.extra },
      { origin: 'host' },
    );
  const file =
    'file' in load
      ? load.file
      : { name: load.example, bytes: new Uint8Array(await (await fetch(exampleUrl(load.example))).arrayBuffer()) };
  return r.plugin.api.data.loadFiles({ files: [file] }, { origin: 'host' });
}

export interface ExtensionStoryOptions {
  readonly entry: ExtensionEntry;
  /** Further entries composed (a story that shows two extensions' work together). */
  readonly alsoEntries?: readonly ExtensionEntry[];
  /** The assets: a stand-in service over the stories' fixtures (default: the fixtures). */
  readonly assets?: AssetManagerProvider;
  /** What loads first; none: nothing loaded. */
  readonly load?: ExtensionLoad;
  /** The viewer spec over the default one with the entry's viewer part. */
  readonly viewerSpec?: (base: StructViewerSpec) => StructViewerSpec;
  readonly config?: StructPluginConfigPatch;
  /** What the person does once loaded. */
  readonly steps?: (ctx: ExtensionContext) => Promise<void>;
  readonly width?: string;
  readonly height?: string;
}

/** The plugin parts and the viewer parts of the entries, as the app composes them. */
export function entryParts(entries: readonly ExtensionEntry[]) {
  return {
    plugin: entries.map((e) => e.plugin),
    viewer: entries.flatMap((e) => (e.viewer ? [e.viewer] : [])),
  };
}

/** A story of an extension's entry: the real plugin and viewer composed with its parts, `steps` run once loaded. */
export function extensionStory(options: ExtensionStoryOptions, notes: readonly string[]): StoryObj {
  const entries = [options.entry, ...(options.alsoEntries ?? [])];
  const parts = entryParts(entries);
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        // the plugin is disposed exactly once, whichever of the cleanup and the setup comes first: the setup disposes it
        // itself when the story went away before the viewer was made (cleanup leaves what is being built to it)
        let disposed = false;
        const disposePlugin = async () => {
          if (disposed || !made) return;
          disposed = true;
          await made.dispose();
        };
        onCleanup(() => {
          gone = true;
          if (viewer) void viewer.dispose().finally(disposePlugin);
        });
        const host = (<div data-real={options.entry.id} style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            // no stand-in given: the fixtures only, any public address refused (a story reaches no network)
            assets: options.assets ?? standInService('answers', () => undefined, []),
            ...(options.config ? { config: options.config } : {}),
            spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), ...parts.plugin] }),
          });
          made = r;
          if (gone) return void disposePlugin();
          const base = DefaultStructViewerSpec();
          const withParts = { ...base, extensions: [...(base.extensions ?? []), ...parts.viewer] };
          const spec = options.viewerSpec ? options.viewerSpec(withParts) : withParts;
          try {
            viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          } catch (e) {
            await disposePlugin();
            throw e;
          }
          if (gone) return void viewer.dispose().finally(disposePlugin);
          real.set(r);
          if (options.load) await loadFirst(r, options.load);
          await r.plugin.settle();
          const v = viewer;
          const tick = async () => {
            await r.plugin.settle();
            await frame();
            await frame();
          };
          const structure = () => r.plugin.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
          await options.steps?.({
            real: r,
            plugin: r.plugin,
            viewer: v,
            host,
            tick,
            structure,
            sceneRow: (key) =>
              host
                .querySelector(`[data-scene-key="${structure()}/${key}"]`)
                ?.closest<HTMLElement>('[role="treeitem"]') ?? undefined,
          });
        });
        return (
          <div style="display: grid; align-content: start;">
            {host}
            <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
            <DesignNotes notes={notes} />
          </div>
        );
      }),
  };
}

/**
 * The Scene tab opened, the structure's Other group unfolded, and the row of an extension's place (`place:<id>`) found:
 * what the person does to reach an extension's row.
 */
export async function revealOtherRow(ctx: ExtensionContext, placeId: string): Promise<HTMLElement | undefined> {
  await ctx.viewer.run('view.open', { view: 'scene' });
  await ctx.tick();
  // the tree draws in a frame of its own: the group's row waited for
  const group = await waitFor(() => ctx.sceneRow('other'));
  if (group?.getAttribute('aria-expanded') === 'false') group.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
  return waitFor(() => ctx.sceneRow(`place:${placeId}`));
}

/** The first button of `root` whose text is `text`. */
export const buttonNamed = (root: ParentNode | null | undefined, text: string) =>
  [...(root?.querySelectorAll<HTMLButtonElement>('button') ?? [])].find((b) => b.textContent?.trim() === text);
