/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Docs pages' live examples: each opens a viewer the way a host does, 1CBS loaded from the Storybook's files, and
// then does what its page talks about. An example is a function of its ports, so the story opens it on the page's
// (the DOM canvas, animation frames, served files) and the test headless (fixture files, a manual clock, no canvas).

import { onCleanup, Show } from '@molstar/ui/dom';
import { State } from '@molstar/core/reactive';
import type { AssetManagerProvider, CanvasHost, StructClock } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  type DomCanvasOptions,
  domCanvasHost,
  frameClock,
  type StructViewer,
} from '@molstar/struct-viewer';
import { createStructViewerHost } from '@molstar/struct-viewer/host';
import { mock } from '../support/mock-frame.js';
import { createRealPlugin, fixtureLocation, servedAssets, storySecurity } from '../support/real-plugin.js';
import { Hello, HelloViews } from './hello-extension.js';

/** What an example runs on: the page's ports in a story, the tests' in Node. */
export interface LivePorts {
  readonly assets: AssetManagerProvider;
  readonly clock: StructClock;
  /** The canvas; none headless. */
  readonly canvasHost?: (element: HTMLElement, device?: DomCanvasOptions) => CanvasHost;
}

/** An example opened: its viewer, and its disposal (the viewer, then the plugin). */
export interface LiveOpened {
  readonly viewer: StructViewer;
  dispose(): Promise<void>;
}

export type LiveExample = (host: HTMLElement, ports: LivePorts) => Promise<LiveOpened>;

/** The default plugin and viewer over the stories' read policy, 1CBS loaded, then `then`. */
function defaultViewer(
  options: { readonly extend?: boolean; readonly then?: (viewer: StructViewer) => Promise<unknown> } = {},
): LiveExample {
  return async (host, ports) => {
    const real = await createRealPlugin({
      assets: ports.assets,
      clock: ports.clock,
      ...(options.extend ? { spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), Hello] }) } : {}),
    });
    let viewer: StructViewer;
    try {
      const base = DefaultStructViewerSpec();
      viewer = await createStructViewer(
        real.plugin,
        host,
        options.extend ? { ...base, extensions: [...(base.extensions ?? []), HelloViews] } : base,
        ports.canvasHost ? { canvasHost: ports.canvasHost } : {},
      );
    } catch (e) {
      await real.dispose();
      throw e;
    }
    await real.loadFixture('1cbs_full.bcif');
    await options.then?.(viewer);
    return {
      viewer,
      dispose: async () => {
        await viewer.dispose();
        await real.dispose();
      },
    };
  };
}

/** The Docs pages' examples, by the live story that shows each. */
export const LiveExamples = {
  /** The default viewer, 1CBS loaded: the Introduction's. */
  viewer: defaultViewer(),
  /** Three commands and an undo, History open on them: Concepts' commands, steps and undo. */
  commandsAndUndo: defaultViewer({
    then: async (v) => {
      await v.run('representation.color-by', { target: 'all', theme: 'chain-id' });
      await v.run('representation.color-by', { target: 'polymer', theme: 'secondary-structure' });
      await v.run('representation.set', { target: 'ligand', type: 'spacefill' });
      await v.run('history.undo');
      await v.run('view.open', { view: 'core.tab.history' });
    },
  }),
  /** The minimal extension composed in both specs: Extending's. */
  helloExtension: defaultViewer({ extend: true }),
  /**
   * The embedding call (`createStructViewerHost`) with v5's options, the structure one of its loads: Embedding's. The
   * stories' read policy lets it read the Storybook's files (`fixture:`).
   */
  embedded: async (host, ports) => {
    const made = await createStructViewerHost(host, {
      pluginSpec: { ...DefaultStructPluginSpec(), config: storySecurity() },
      ports: { assets: ports.assets, clock: ports.clock },
      options: { embedded: true },
      loads: [{ kind: 'url', url: fixtureLocation('1cbs_full.bcif') }],
      canvasHost: ports.canvasHost ?? null,
    });
    await made.loaded;
    return { viewer: made.viewer, dispose: () => made.dispose() };
  },
} satisfies Record<string, LiveExample>;

/** A Storybook `render` result: the example on the page's ports in a box `height` high, its failure said. */
export function liveStory(example: LiveExample, height = '560px'): HTMLElement {
  const root = mock(() => {
    const failed = new State<string | undefined>(undefined);
    let opened: LiveOpened | undefined;
    let gone = false;
    onCleanup(() => {
      gone = true;
      void opened?.dispose();
    });
    const host = (<div style={`width: 100%; height: ${height}; display: flex;`} />) as HTMLElement;
    queueMicrotask(async () => {
      try {
        const o = await example(host, { assets: servedAssets, clock: frameClock(), canvasHost: domCanvasHost });
        if (gone) return void o.dispose();
        opened = o;
      } catch (e) {
        failed.set(e instanceof Error ? e.message : String(e));
      }
    });
    return (
      <div style="display: grid; align-content: start;">
        {host}
        <Show when={failed}>{(m) => <p role="alert">{`The example could not open: ${m}`}</p>}</Show>
      </div>
    );
  });
  // a docs page's block, not a page: as high as the example
  root.style.minHeight = '0';
  return root;
}
