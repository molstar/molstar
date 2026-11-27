/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export tab as the viewer builds it (viewer › Export), over the real plugin: the image's preview with the crop and
// Auto-crop, its options, Copy and Download; the camera's facts; the session and the state; the upload (greyed: no
// server); geometry (not here); the models. They replaced the `Mocks/Export` design mock. The plugin reads fixtures
// only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Export', parameters: { layout: 'fullscreen' } };
export default meta;

interface ExportOptions {
  readonly loaded?: readonly FixtureName[];
  readonly width?: string;
  readonly height?: string;
  /** What the story does once loaded: opens a section. */
  readonly then?: (viewer: StructViewer, real: RealPlugin) => Promise<void> | void;
}

function exportStory(options: ExportOptions, notes: readonly string[]): StoryObj {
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
          <div data-real="export" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (const f of options.loaded ?? ['1cbs_full.bcif']) await r.loadFixture(f);
          await r.plugin.settle();
          await viewer.run('view.export');
          await options.then?.(viewer, r);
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
  'check: every action is a command (the ran strip under the viewer); an export is no undo step.',
  "check: the tab is the panels' width; a section's header stays while its body scrolls.",
  'check: light and dark: the preview keeps the picture’s own background, the dimmed outside follows it.',
];

/** The image: the preview, its crop, the options, the footer. */
export const Image = exportStory({}, [
  'check: Image is open: the preview at the panel’s width with Auto-crop at its corner; Resolution (Viewport, HD, Full HD, 4K, 8K, Custom, Print), Format, Transparent, Axes, Scale, Legend, Name; the footer says "… × … px · PNG", Copy and Download.',
  'gesture: drag on the preview: a dashed crop box, the outside dimmed; arrows move it, Delete clears it; Auto-crop toggles the content box.',
  'gesture: Resolution 4K, then Download: a cropped 4K PNG (the status line says "Saved molstar-image.png").',
  'gesture: Resolution Print, 180 × 120 mm at 300 DPI: "2126 × 1417 px"; switch mm to in: 7.09 × 4.72, the same pixels.',
  'gesture: Copy: the image in the clipboard ("Copied the image"), or "Download instead" where the page has no clipboard for images.',
  ...common,
]);

/** The camera's facts, MolViewSpec's camera. */
export const Camera = exportStory({ then: (v) => void v.run('view.export', { section: 'camera' }) }, [
  'check: Camera: Position, FoV norm. position, Target, Direction, Up, Distance, Radius, Field of view, live as the structure turns; long values cut with an ellipsis, their title whole.',
  'gesture: Copy MVS camera: the camera as MolViewSpec JSON in the clipboard. No Save or Load viewport (the author’s).',
  ...common,
]);

/** The session and the state; the upload; geometry; the models. */
export const Files = exportStory({}, [
  'gesture: open Session & state, Save session: a .molsx with the data; Save state: a .molsj (mod+S stays).',
  'check: Upload to the state server: Upload greyed, its tooltip "No state server is set (config.session.stateServer)".',
  'check: Geometry: says the exporters are the geo-export extension’s (not in this viewer).',
  'gesture: Models: Format mmCIF, Export: 1CBS.cif; Format BinaryCIF: 1CBS.bcif; the Selection switch on with nothing selected: refused with "Nothing is selected".',
  ...common,
]);

/** A narrow viewer: the tab as the sheet. */
export const Narrow = exportStory({ width: '380px', height: '720px' }, [
  'check: at 380 px the preview, the form and the footer fit; nothing past the panel.',
  ...common,
]);
