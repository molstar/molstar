/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Volumes as the viewer builds them (viewer › Volume), over the real plugin: each map a node of Scene's tree with its
// representations under it, a representation's inspector (Show as, the swatches, Opacity, a slice's Axis and Position,
// the level over the histogram or a direct volume's transfer function, the full form), a structure's Density with its
// channels and streaming form. It replaced the `Mocks/Volume` design mock. The plugin reads fixtures only: the maps
// are made in code, and the density server is a recorded stream (its header and its answer, served here).

import { State } from '@molstar/core/reactive';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { Task } from '@molstar/core/task';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ccp4Map, densityServerCif, densityServerHeader } from '@molstar/struct-plugin/testing-maps';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin, ServedFixtureAssets } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Volume', parameters: { layout: 'fullscreen' } };
export default meta;

/** The recorded density server: 1CBS's header and, for any region, its answer (two channels, or EM's one). */
const Server = 'fixture:ds';

/** The fixtures, and the maps and the density stream made in code. */
class VolumeAssets extends ServedFixtureAssets {
  override resolve<T extends DataType>(asset: Asset, type: T, options?: boolean | AssetManager.ResolveOptions) {
    if (Asset.isUrl(asset)) {
      const body = served(asset.url);
      if (body !== undefined) {
        const name = asset.url.split(/[?#]/)[0].split('/').pop() || 'served';
        return super.resolve(Asset.File(new File([body as BlobPart], name)), type, options);
      }
      if (asset.url.startsWith(`${Server}/`))
        return Task.create(`Read ${asset.url}`, async () => {
          throw new Error(`Not recorded: ${asset.url}`);
        });
    }
    return super.resolve(asset, type, options);
  }
}

function served(url: string): Uint8Array | string | undefined {
  if (url === 'fixture:emd-1832.map') return ccp4Map('emd-1832.map', { n: 24, cell: 23 }).bytes;
  if (url === 'fixture:map.ccp4') return ccp4Map('map.ccp4', { n: 24, cell: 23 }).bytes;
  if (url === `${Server}/x-ray/1cbs`) return densityServerHeader();
  if (url.startsWith(`${Server}/x-ray/1cbs/`)) return densityServerCif();
  return undefined;
}

interface VolumeOptions {
  /** What is loaded, then picked. */
  readonly scene: 'map' | 'direct' | 'xray' | 'em';
  readonly width?: string;
  readonly height?: string;
}

type Run = (id: string, args: object) => Promise<{ ok: boolean; value?: unknown }>;

/** Loads the story's scene; returns the key of the row to pick. */
async function build(plugin: StructPlugin, scene: VolumeOptions['scene']): Promise<string | undefined> {
  const run: Run = (id, args) =>
    (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
      origin: 'host',
    });
  if (scene === 'xray') {
    const r = await plugin.api.data.loadUrl({ url: 'fixture:1cbs_full.bcif' }, { origin: 'host' });
    const structure = r.ok ? r.value!.structures[0] : undefined;
    if (!structure) return undefined;
    await run('volume.set-streaming', { structure, view: 'cell' });
    return `density:${structure}`;
  }
  const url = scene === 'em' ? 'fixture:emd-1832.map' : 'fixture:map.ccp4';
  const label = scene === 'em' ? 'EMD-1832' : 'map.ccp4';
  const r = await plugin.api.data.loadVolume({ url, format: 'ccp4', label }, { origin: 'host' });
  if (!r.ok) return undefined;
  const volume = r.value!.made.find((m) => m.kind === 'volume')!.ref;
  if (scene === 'direct') {
    const added = await run('volume.add-representation', { volume, type: 'direct-volume' });
    return (added.value as { ref: string } | undefined)?.ref;
  }
  const slice = await run('volume.add-representation', {
    volume,
    type: 'slice',
    params: { dimension: { name: 'z', params: 12 }, isoValue: { kind: 'relative', relativeValue: 0.5 } },
  });
  return (slice.value as { ref: string } | undefined)?.ref;
}

function volumeStory(options: VolumeOptions, notes: readonly string[]): StoryObj {
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        onCleanup(() => {
          gone = true;
          void viewer?.dispose().then(() => made?.dispose());
          if (!viewer) void made?.dispose();
        });
        const host = (
          <div data-real="volume" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            assets: () => ({ manager: new VolumeAssets() }),
            config: { volume: { streaming: { server: Server } } },
          });
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          // Scene open first: its panel laid out before the loads (the layout check measures once the runs settle)
          await viewer.run('view.open', { view: 'scene' });
          const key = await build(r.plugin, options.scene);
          await r.plugin.settle();
          // Other opened (a structure's Density is in it), then the row picked as the person picks: a click
          for (const t of host.querySelectorAll<HTMLElement>('[role="treeitem"][aria-expanded="false"]'))
            if (t.textContent?.startsWith('Other')) t.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
          await new Promise((done) => setTimeout(done, 50));
          if (key) host.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]')?.click();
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

const common = [
  'check: a volume is a node of Scene\'s tree under Volumes, its facts its grid and voxel size; each representation a node under it: its type\'s icon and name, its level in the shared unit (σ | map units, the histogram\'s switch), its color as a mark, the eye and "…" (Remove); the volume\'s "…" adds a representation (Isosurface, Direct volume, Slice, Dots).',
  'check: the inspector\'s title is the representation\'s type, "Representation" muted and the eye; Show as (Isosurface, Direct volume, Slice, Dot: icons, the picked one raised; a type change keeps the focus on the strip, EC-38), the swatches (Uniform, Volume Value) and Opacity; then the full form (Type, Color theme, Size theme, each with its params).',
];

/** A map with an isosurface and a slice, the slice inspected. */
export const MapWithSlice = volumeStory({ scene: 'map' }, [
  "check: map.ccp4 (a 24³ Gaussian blob) with Isosurface 1.50 σ and Slice 0.50 σ; the slice's inspector: Axis (X | Y | Z, Z picked) and Position (12 of 24, a slider and a field); another axis keeps its place along the grid; a drag of the position is one undo step.",
  "check: the level: the histogram (log counts), the slice's marker and the isosurface's quiet; drag a level: the marker and the row's field follow it live, the canvas redraws, one undo step at release; the level's row: the color tile (it opens the color picker in place), the type, the level in the other unit, the field in this one with σ (type a value: one undo step).",
  ...common,
]);

/** A direct volume, its transfer function inspected. */
export const DirectVolume = volumeStory({ scene: 'direct' }, [
  "check: the direct volume's inspector has no level: its transfer function over the histogram (the opacity axis logarithmic), Presets (the engine's: ramp, sharp surface, contours, projections) and the palettes; a point dragged moves at pointer rate, one undo step at release; once set, its colors color the volume (Volume Value until then) and its points are kept in the session.",
  ...common,
]);

/** 1CBS's X-ray density streamed (a recorded stream): the Density row, its channels, its form. */
export const StreamedXray = volumeStory({ scene: 'xray' }, [
  "check: under 1CBS's Other: Density (X-ray 1cbs, its eye on) with 2Fo-Fc (1.50 σ, blue), Fo-Fc(+ve) (3.00 σ, green) and Fo-Fc(−ve) (−3.00 σ, red), each with its color mark and eye; the Density row picked.",
  "check: the Density inspector: the eye in the pinned header (off stops streaming, the row stays offered); View, Radius (Å) and Detail (the server's levels by their words); the levels over 2Fo-Fc's and Fo-Fc's histograms (the region read now, drawn again as a new region arrives; Fo-Fc's two, the negative one below the mean: EC-115), a drag one run at release; under each, a row per channel: its color tile, name, level in the other unit and a field in this one (σ | abs), moving with its marker, a typed value one undo step; each channel's Shown, Level (σ), Color, Opacity, Wireframe (v5's).",
  'check: a changed radius keeps the shown density until the new arrives (EC-116); a failed stream marks the row (its facts say why) and its eye retries.',
]);

/** An EM map (EMD-1832's stand-in, made in code) with an isosurface and a slice. */
export const EmMap = volumeStory({ scene: 'em' }, [
  'check: EMD-1832 under Volumes with its isosurface and slice; the slice inspected as in MapWithSlice.',
  ...common,
]);

/** Narrow: the map with its slice at a phone's width. */
export const Narrow = volumeStory({ scene: 'map', width: '380px', height: '760px' }, [
  'check: below the compact width the viewer is a bottom sheet; the tree and the inspector stack; the histogram, the axis strip and the level row fit 380 px with nothing past its container.',
  ...common,
]);
