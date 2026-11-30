/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The built viewer (`createStructViewer`) over the real plugin, its canvas the viewer's `domCanvasHost`: the default
// spec, at the sizes the Shell mock was played at (it replaced the mock). The panels are stand-ins until their lanes.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  type StructViewer,
  type StructViewerSpec,
} from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';

const meta: Meta = { title: 'Viewer/Viewer', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The story's box: the size it plays at, never wider than the pane (a 390 px phone in a 375 px pane would clip the
 * stage's right edge, its toolbar with it).
 */
/**
 * A host of a given width in px is a frame the layout check measures at that size (`data-layout-frame`: an embedded
 * host, a phone held sideways), never squeezed to the page.
 */
export function hostFrame(options: { width?: string }): '' | undefined {
  return options.width?.endsWith('px') ? '' : undefined;
}

export function viewerHostStyle(options: { width?: string; height?: string }): string {
  return `width: ${options.width ?? '100%'}; max-width: 100%; height: ${options.height ?? '720px'}; display: flex;`;
}

function viewerStory(
  options: {
    empty?: boolean;
    focus?: string;
    spec?: StructViewerSpec;
    width?: string;
    height?: string;
    /** A download that never ends: a long label with its progress (the status pill under the scale line). */
    download?: boolean;
  },
  notes: readonly string[],
): StoryObj {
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
          <div data-real="viewer" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, options.spec ?? DefaultStructViewerSpec(), {
            canvasHost: domCanvasHost,
          });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          if (!options.empty) await r.loadFixture('1cbs_full.bcif');
          if (options.focus && !gone) await viewer.run('focus.set', { target: options.focus });
          if (options.download && !gone)
            void r.plugin
              .runTask(
                'Download structure from a long address with a long name',
                (c) =>
                  new Promise<void>((resolve) => {
                    c.progress({ current: 12_000_000, max: 18_000_000 });
                    c.signal.addEventListener('abort', () => resolve());
                  }),
              )
              .catch(() => undefined);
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

/** The default viewer, 1CBS loaded. */
export const Default = viewerStory({}, [
  'check: the rail (Home, Scene, Selection, Snapshots; History, Settings, Help; Theme), a press on the open tab folds the panel; every move a view.* command in the strip.',
  'check: the pill at the bottom right (Interact | Select with its level, Reset camera, Expand (one click), then View options, a monitor with a cog, no heading: Spin, Measure, Illumination (and XR where the browser offers it) | Canvas settings, Export, Sequence (Scene at its row) | Fullscreen, Show controls, Controls › Panel and Display); Export opens its panel, Canvas settings from it gives Back.',
  'check: Escape closes the innermost (a card, then Expand), then clears the focus, then the selection; the status column at the bottom left (Undo after a load).',
]);

/** The ligand focused: Clear focus leads the pill. */
export const Focused = viewerStory({ focus: 'ligand' }, [
  'check: Clear focus (a crossed-out locate, "Clear focus (Esc)") leads the pill while REA is focused; a press clears the focus and it goes; Escape does the same.',
]);

/** The ligand focused on a phone: the pill folded, Clear focus one of its rows. */
export const FocusedCompact = viewerStory({ focus: 'ligand', width: '390px', height: '844px' }, [
  'check: the toolbar folded to one button; its menu leads with Clear focus, then the modes, Reset camera, Expand, and View options as a submenu.',
]);

/** Nothing loaded: Home open, the glass mark, no toolbar. */
export const Empty = viewerStory({ empty: true }, [
  'check: the glass mark after a moment; no toolbar; Home open; the rail keeps every tab.',
]);

/** Compact: under 720 px of the viewer's own width. */
export const Compact = viewerStory({ width: '390px', height: '844px' }, [
  'check: a bottom sheet with the compact tab bar; the toolbar folded to one button.',
]);

/** A landscape phone (the Shell mock's compact-height part, kept for slice-4's HOSTS). */
export const LandscapePhone = viewerStory({ width: '844px', height: '390px' }, [
  'gap: no compact height rule nor side sheet yet (slice-4, HOSTS): at 844 x 390 the viewer is desktop by width.',
]);

/** A long download: the pill keeps clear of the scale line and the toolbar; its label is cut first, its words whole. */
export const LongDownload = viewerStory({ download: true, width: '640px', height: '420px' }, [
  'check: after half a second the status pill at the bottom left reads "Download structure from a long a…" cut with a fade, then "67 %" whole, then its ✕; it ends before the scale line ("Å", bottom middle) and never reaches the toolbar.',
  'check: only the run’s label and its progress show in the pill: no engine step names.',
]);

/** Embedded by the host's option: the rail starts hidden, the star brings it back; nothing kept. */
export const Embedded = viewerStory(
  { spec: { ...DefaultStructViewerSpec(), layout: { mode: 'embedded' } }, width: '640px', height: '420px' },
  ['check: embedded by option only: the rail hidden, the star in the corner shows it.'],
);
