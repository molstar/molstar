/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock of the export card's image section (views.md, Export; canvas.md, The image path; F-EXPORT-1 to 12).
// Fake data, no engine: the preview is a drawn picture, the export a timer. Deleted when the built view lands.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { ExportCard } from './export-card.js';
import { ExportMock, type ExportMockOptions, Limits, ViewportSize } from './export-model.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Export' };
export default meta;

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-3); flex-wrap: wrap;';

/** What the mock stands in for beside the card: the canvas, and switches that make the edge cases happen. */
function Stage(props: { mock: ExportMock }) {
  const { mock: m } = props;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="display: grid; place-items: center; color: var(--msui-text-muted);">
        <span>
          Canvas ({ViewportSize.width} × {ViewportSize.height}, the Viewport size)
        </span>
      </div>
      <div
        style={`${rowStyle} padding: var(--msui-space-3); border-top: 1px solid var(--msui-line); font-size: var(--msui-text-xs);`}
        data-mock="controls"
      >
        <strong>Mock controls</strong>
        <Button size="sm" onClick={() => m.moveCamera()}>
          Move the camera
        </Button>
        <label>
          <input
            type="checkbox"
            checked={m.holdSettling}
            onChange={(e) => m.setHold((e.currentTarget as HTMLInputElement).checked)}
          />{' '}
          Keep settling
        </label>
        <label>
          <input
            type="checkbox"
            checked={m.noClipboard}
            onChange={(e) => m.noClipboard.set((e.currentTarget as HTMLInputElement).checked)}
          />{' '}
          No clipboard
        </label>
        <label>
          <input
            type="checkbox"
            checked={derive(m.queuePolicy, (q) => q === 'refuse')}
            onChange={(e) => m.queuePolicy.set((e.currentTarget as HTMLInputElement).checked ? 'refuse' : 'wait')}
          />{' '}
          config.export.queue: refuse
        </label>
        <span>previews rendered: {m.previews}</span>
      </div>
    </div>
  );
}

function story(options: ExportMockOptions, notes: readonly string[], narrow = false) {
  return mock(() => {
    const m = new ExportMock(options);
    onCleanup(() => m.dispose());
    return (
      <MockFrame plugin={m.plugin} height={narrow ? '720px' : '700px'} width={narrow ? '380px' : '100%'} notes={notes}>
        {narrow ? null : <Stage mock={m} />}
        <ExportCard mock={m} narrow={narrow} />
      </MockFrame>
    );
  });
}

const common = [
  `check: the card is in the panel's place at ${Limits.cardWidthPx} px (viewerSpec.export.cardWidthPx) while Image shows; the canvas keeps the rest. Every Download, Copy and preview runs a command (strip below).`,
  'check: the preview renders after a rest (250 ms), at most every 500 ms; "Move the camera" marks it stale ("settling") and Auto-crop claims no box until it settles (EC-195). Folding Image previews nothing.',
  "gap: models.export lacks the image settings, the preview state (settled, stale) and the export queue (running, waiting, tile progress): the mock keeps them in the story. The drafts say the settings are `export.image`'s params and the preview is view-only; a host's own UI or a headless test would need them as a read-only model.",
  'gap: commands.run is synchronous in the fake; a real export is long. Progress ("Rendering 4 of 9 tiles"), queueing and the result (name, size) have no typed shape in commands.md; the mock simulates them after an ok result.',
  "question: Cancel has no command in the drafts (canvas.md gives the request a `signal`); the mock registers a stand-in `export.cancel`. Is Cancel a command, or the view's abort of its own call?",
  'question: the card checks a request itself (range, maxPixels, tiles) with the same rules as `export.image` to disable Download and show the reason; commands run only on Download. A dry run (a `check` flag or `export.plan`) would keep one rule set in the plugin.',
  'question: views.md shows crop as [Auto|Box] and canvas.md has `crop: none`; the mock offers None, Auto, Box. Default is Auto (viewerSpec.export.image.default).',
];

export const Default: StoryObj = {
  render: () =>
    story({}, [
      ...common,
      'check: default = Viewport, PNG, Auto crop (viewerSpec.export.image.default); the size line says output size and format; the file name falls back to the loaded entry ("1cbs.png").',
      'check: Size, Format, Transparent (not for JPEG: disabled with its reason), Quality (JPEG, WebP), Axes, Scale, Legend, Crop and Name all redraw the preview; Download disables with the reason when a request is invalid.',
      'gap: views.md has no control for a custom size although F-EXPORT-3 names it; the mock adds "Custom" before "Print…" in the size row.',
    ]),
};

export const PrintSize: StoryObj = {
  render: () =>
    story({ params: { size: 'print', legend: true, scale: true } }, [
      ...common,
      `check: Print size 85 × 60 mm at 300 dpi = 1,004 × 709 px, converted at the DPI and then following the pixel rules. Try 841 × 1189 mm (A0) at 300 dpi: refused with the range (EC-191), and with the hint to lower the DPI.`,
      'check: switching mm and in keeps the numbers (no conversion); the readout follows.',
      'question: should switching the unit convert the number (85 mm becomes 3.35 in) instead of keeping it? The draft is silent; the mock keeps the number.',
      'gap: views.md\'s sketch shows Print as a row of its own under Size while "Print…" is a size choice; the mock shows the row only while Print is chosen.',
    ]),
};

export const CropDrag: StoryObj = {
  render: () =>
    story({ params: { crop: 'box', size: 'full-hd' } }, [
      ...common,
      'check: drag the box to move it, drag a handle (8) to resize it; the readout on the box is the output size in px of the chosen size (1920 × 1080 here); arrows move it, Shift+arrows resize it from the bottom-right (F-EXPORT-5). Nothing renders again while dragging: the crop is an overlay on the same preview.',
      'check: the size line says "cropped from 1,920 × 1,080 px"; Download saves the crop\'s size; switching Auto to Box starts the box where the auto-crop was.',
      'gap: no minimum crop is drafted; the mock refuses a crop under 32 px a side (EC-191) and stops the drag at 3% of the frame.',
      'gap: resizing by keys only works from the bottom-right corner; the drafts say "resized and moved by keys" without which edges. A modifier per edge may be needed.',
      'question: is the crop kept when the size or aspect changes (fractions of the frame, so yes in the mock)? The preview reflows to the new aspect.',
    ]),
};

export const Huge: StoryObj = {
  render: () =>
    story({ params: { size: '8k', crop: 'none' }, holdSettling: false }, [
      ...common,
      `check: 7,680 × 4,320 px is past this fake device's 4,096 px render-target limit: the card says it is rendered as 4 tiles (2 × 2) with the RGBA size, and that bloom and depth of field are off; Download shows "Rendering N of 4 tiles" (the busy state, canvas.md Defaults), with Cancel.`,
      'check: Custom 8192 × 8192 is exactly config.export.image.maxPixels (67,108,864): allowed, 9 tiles; 8192 × 8193, 9000 × 4000 and 12000 × 8000 are refused with the range or the bound (EC-191).',
      'check: a second Download while one runs waits ("1 waiting", config.export.queue: wait) or is refused as `blocked` with "An export is already running." (refuse); Copy is disabled while one runs (F-EXPORT-7).',
      'gap: canvas.md\'s example (12000 × 8000, "tiled") contradicts views.md (128–8192 px a side) and config.export.image.maxPixels (8,192² = 67 M px): 96 M px is refused by both. One of the three numbers has to move.',
      'gap: the tile count is computed here as ceil(side / (device limit − 2 × overlap)); the drafts do not say how many tiles a size makes, so the card cannot promise the number before the render.',
      'question: the tiled-render warning names what is turned off (bloom, depth of field, illumination accumulation). Should it list them from the effects actually on, rather than a fixed sentence? The result is said to carry one warning; the card would show it before the render.',
    ]),
};

export const Settling: StoryObj = {
  render: () =>
    story({ params: { crop: 'auto' }, holdSettling: true }, [
      ...common,
      'check: "Keep settling" holds the scene in motion (an animation, an illumination converging): the preview stays dimmed and marked "settling", Auto-crop draws no box and the size line says "crop waits for the preview" (EC-195). Untick it to settle; "Move the camera" settles again after the rest.',
      'check: Download is available while settling.',
      'question: Download with Auto crop while not settled uses the last settled preview\'s content box (canvas.md), which may be stale after the camera moved; the mock appends "crop from the last settled preview" to the result. Should Download wait for the preview to settle, or refuse Auto until then?',
      'question: a continuous settling never ends (animation playing); should the preview settle after a maximum wait (config)? Not drafted.',
    ]),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      {},
      [
        ...common,
        "check: narrow, the card is a sheet at the panel's width (380 px here): the preview first at a lower height, the size a select (views.md, Defaults).",
        "gap: no width is drafted below which the layout switches (the shell's viewerSpec.layout.compactBelowPx is the viewer's); the mock takes it as a prop.",
      ],
      true,
    ),
};
