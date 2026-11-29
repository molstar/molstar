/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's Export output (the extension's `_spec`, Viewer part; viewer › Export, Outputs), over the real plugin
// with both parts lazy as the app composes them: Export › Image & animation on the Animation side, each task picked by
// `config.video.defaults` (the defaults are settings), the footer's states and the task in the busy overlay. The encoder
// is a stand-in (every frame taken, a small file made; one that never finishes for the overlay): no WebCodecs needed.

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { VideoRendererBackend } from '@molstar/video-export-extension/backend';
import { AnimationOutputId, type VideoExportArgs, videoExport } from '@molstar/video-export-extension/struct-plugin';
import { VideoExportViews } from '@molstar/video-export-extension/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Extensions/Video export', parameters: { layout: 'fullscreen' } };
export default meta;

/** A stand-in encoder: takes every frame and makes a small file; `hang` never finishes a frame (the overlay's story). */
function standInEncoder(hang = false): VideoRendererBackend {
  return {
    name: 'Stand-in',
    dimensionAlignment: 1,
    getParams: async () => ({}),
    validate: async () => undefined,
    async create() {
      let n = 0;
      return {
        addFrame: () => (hang && ++n > 1 ? new Promise<void>(() => {}) : undefined),
        finalize: () => ({ data: new Uint8Array(420_000), mimeType: 'video/mp4', extension: 'mp4' }),
        dispose: () => {},
      };
    },
  };
}

interface Options {
  /** The animation and its params, as `config.video.defaults` (what the form opens on). */
  readonly defaults?: VideoExportArgs;
  /** A story of two steps first (the Story task plays). */
  readonly story?: boolean;
  /** What happens once shown: Render pressed (`render`: to the end; `hang`: the overlay over it). */
  readonly then?: 'render' | 'hang';
  readonly width?: string;
  readonly height?: string;
}

const frame = () => new Promise<void>((done) => requestAnimationFrame(() => done()));

async function press(host: HTMLElement, label: string) {
  const find = () =>
    [...host.querySelectorAll<HTMLButtonElement>('[data-section="image"] button')].find(
      (b) => b.textContent?.trim() === label && b.getAttribute('aria-disabled') !== 'true' && !b.disabled,
    );
  for (let i = 0; i < 300 && !find(); i++) await frame();
  find()?.click();
}

function story(options: Options, notes: readonly string[]): StoryObj {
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
          <div data-real="video-export" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            spec: (base) => ({
              ...base,
              extensions: [
                ...(base.extensions ?? []),
                videoExport({ backend: standInEncoder(options.then === 'hang') }),
              ],
              config: { ...base.config, ...(options.defaults ? { video: { defaults: options.defaults } } : {}) },
            }),
            // the overlay at once (its wait is the viewer's: `busy.showAfterMs`)
            config: { reporting: { tasks: { showAfterMs: 0 } } },
          });
          if (gone) return void r.dispose();
          made = r;
          const spec = {
            ...DefaultStructViewerSpec(),
            extensions: [...(DefaultStructViewerSpec().extensions ?? []), VideoExportViews],
            busy: { showAfterMs: 0 },
          };
          viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await r.loadFixture('1cbs_full.bcif');
          await r.plugin.settle();
          if (options.story) await twoSteps(r.plugin);
          await viewer.run('view.export', { output: AnimationOutputId });
          await r.plugin.extensions.load('video-export');
          await r.plugin.settle();
          if (options.then) await press(host, 'Render');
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

/** A story of two steps, each 1.5 s. */
async function twoSteps(plugin: StructPlugin) {
  const commands = plugin.commands as unknown as { run(id: string, args: object): Promise<unknown> };
  const run = (id: string, args: object) => commands.run(id, args);
  await run('snapshot.add', { title: 'Whole' });
  await run('snapshot.add', { title: 'Again' });
  await run('snapshot.set-duration', { key: 'whole', ms: 1500 });
  await run('snapshot.set-duration', { key: 'again', ms: 1500 });
}

const common = [
  'check: the switch Image | Animation, Animation picked; above the Animation rows the shared frame: the preview with Auto-crop, Crop, Resolution, Axes, Scale, Legend (as on the Image side).',
  'check: the rows: Animation, the task\'s own rows, Frame rate "30 fps", Format "MP4", Quality "High", Encoding folded, Name; the footer: the output line and Render in the accent.',
];

/** Spin (a turntable): Turns, Length, Axis, Direction; the footer's line. */
export const Spin = story({ defaults: { animation: 'spin' } }, [
  ...common,
  'check: Turns 1, Length (s) 4, Axis Up, Direction Counter-clockwise; the line "… × … · 120 frames · 4.0 s".',
]);

/** Rock: Angle, Swings, Length, Axis. */
export const Rock = story({ defaults: { animation: 'rock' } }, [
  ...common,
  'check: Angle (±°) 10, Swings 1, Length (s) 4, Axis Up; no Turns nor Direction.',
]);

/** Story: the whole story, its length the steps' (3 s). */
export const Story = story({ story: true }, [
  ...common,
  'check: Animation "Story" (the default with a story); Steps "The whole story"; no Length row; the line "… · 90 frames · 3.0 s".',
]);

/** Trajectory with nothing that has frames: greyed with its reason (EC-392). */
export const TrajectoryGreyed = story({ defaults: { animation: 'trajectory' } }, [
  ...common,
  'check: the select says "Trajectory (No structure has more than one frame)"; Render greyed, its tooltip and the line the same reason.',
]);

/** Rendering: the task holds the app, the busy overlay with "Rendering frame 2 of 120" and Cancel. */
export const Rendering = story({ defaults: { animation: 'spin' }, then: 'hang' }, [
  'check: the busy overlay over the viewer: "Rendering frame 2 of 120", its progress, Cancel; Cancel ends it: the footer "Cancelled · nothing saved".',
]);

/** Saved: the file kept with Save again and ✕ (EC-400). */
export const Saved = story({ defaults: { animation: 'spin', length: 1 }, then: 'render' }, [
  'check: the footer "Saved 1cbs_spin.mp4 · 0.4 MB"; Save again and ✕ above it; ✕ returns to the output line.',
]);

/** Narrow: the sheet, the same form, the footer pinned. */
export const Narrow = story({ defaults: { animation: 'spin' }, width: '380px', height: '720px' }, [
  ...common,
  "check: at 380 px the shared frame, the rows and the footer fit; the selects on the form's columns; nothing overflows.",
]);
