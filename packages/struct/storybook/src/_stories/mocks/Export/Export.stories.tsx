/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock of the export card (views.md, Export; canvas.md, The image path; extensions.md, export output place;
// F-EXPORT-1 to 12). Fake data, no engine: the preview is a drawn picture, the export a timer. Deleted when the built
// view lands.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { StatusLine } from '@molstar/ui/status/status-line';
import { CanvasFrame } from './export-canvas.js';
import { ExportCard } from './export-card.js';
import { ExportMock, type ExportMockOptions } from './export-model.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Export' };
export default meta;

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap;';

/** What the mock stands in for beside the card: the canvas with the shared frame on it, and the switches that make the edge cases happen. */
function Stage(props: { mock: ExportMock }) {
  const { mock: m } = props;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="position: relative; min-height: 0;">
        <CanvasFrame mock={m} />
        {/* The stage's status line, bottom left: a finished Copy, Download or Render is a toast here, not a row; a failed
            one an error with its hint and Retry (visual-language.md B9). */}
        <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
          <StatusLine status={m.status} />
        </div>
      </div>
      <div
        style={`${rowStyle} padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);`}
        data-mock="controls"
      >
        <strong>Mock controls</strong>
        <Button size="xs" onClick={() => m.moveCamera()}>
          Move the camera
        </Button>
        <Button size="xs" pressed={m.holdSettling} onClick={() => m.setHold(!m.holdSettling.value)}>
          Keep settling
        </Button>
        <Button size="xs" pressed={m.noClipboard} onClick={() => m.noClipboard.set(!m.noClipboard.value)}>
          No clipboard
        </Button>
        <Button size="xs" pressed={m.saveFails} onClick={() => m.saveFails.set(!m.saveFails.value)}>
          Save fails
        </Button>
        <Button
          size="xs"
          pressed={derive(m.queuePolicy, (q) => q === 'refuse')}
          onClick={() => m.queuePolicy.set(m.queuePolicy.value === 'refuse' ? 'wait' : 'refuse')}
        >
          Queue: refuse
        </Button>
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
      <MockFrame plugin={m.plugin} height={narrow ? '720px' : '760px'} width={narrow ? '380px' : '100%'} notes={notes}>
        {narrow ? null : <Stage mock={m} />}
        <ExportCard mock={m} narrow={narrow} />
      </MockFrame>
    );
  });
}

const common = [
  "check: the card is in the panel's place; Image | Animation on top share one frame (size and aspect, crop), drawn on the canvas: the outside dimmed, the size over its corner, the crop box dragged on the canvas with its size readout. Every Download, Copy, Render and preview runs a command (strip below).",
  'check: the preview renders after a rest (250 ms), at most every 500 ms; "Move the camera" marks it stale (a "Settling" mark on the preview, never a row that moves the form) and Auto-crop claims no box until it settles (EC-195). Folding the well previews nothing.',
  "check: the Image | Animation strip and the preview sit on the text column (`.msui-block`). The canvas overlay (frame, dim, crop box) and the card's preview picture are drawn by the story in the picture's own ink, as the plugin's overlay will be.",
  'gap: ParamsForm cannot disable a switch with its reason: Transparent is hidden for JPEG and Quality for PNG (hideIf), where the earlier mock showed Transparent disabled with a tooltip.',
  "gap: models.export lacks the image and animation settings, the preview state (settled, stale) and the queue (running, waiting, tile and frame progress): the mock keeps them in the story. A host's own UI or a headless test would need them as a read-only model.",
  'gap: commands.run is synchronous in the fake; a real export is long. Progress ("Rendering 4 of 9 tiles", "Frame 12 of 180"), queueing and the result have no typed shape in commands.md; the mock simulates them after an ok result.',
  'check: "Save fails" (mock controls), then Download: the render runs and the save fails; the error is posted to the stage\'s status line ("Could not save …: the browser blocked the download.", its hint muted after it, Retry), staying until its ✕ (B9: a command\'s failure goes to the status line, never into the card; the card does not move). Retry downloads again; turn "Save fails" off first and it saves. A size or crop out of range is a check on what is typed: it stays in the card, Download refused there.',
  "question: Cancel has no command in the drafts (canvas.md gives the request a `signal`); the mock registers a stand-in `export.cancel`. Is Cancel a command, or the view's abort of its own call?",
  'question: the card checks a request itself with the same rules as `export.image` to disable Download and show the reason; a dry run (a `check` flag or `export.plan`) would keep one rule set in the plugin.',
  'question: the crop is None, Auto (the chip on the preview) or a Box (a drag of the box on the canvas); a way to start a box from None (a drag on the canvas) is not drafted.',
];

export const Image: StoryObj = {
  render: () =>
    story({}, [
      ...common,
      'check: default = Viewport, PNG, Auto-crop on (viewerSpec.export.image.default); the footer reads the output size and format; the file name falls back to the loaded entry ("1cbs.png"); Reset sets the output\'s options back, Copy and Download are the footer\'s.',
      'check: Format, Quality (JPEG, WebP), Transparent, Axes, Scale bar, Legend and File name redraw the preview; Download disables with the reason (a row in the well) when a request is invalid.',
    ]),
};

export const Animation: StoryObj = {
  render: () =>
    story({ kind: 'animation' }, [
      ...common,
      'check: Animation keeps the frame (size, crop) and swaps the options: the animation and its params (a select with its params button), duration, frame rate, format, quality; the footer is Reset, the size readout and Render. Render shows "Frame n of N" with Cancel; the result is a row with the name, size and length.',
      'gap: no encoder constraints are drafted (an even size for MP4, no alpha in MP4, a frame cap for GIF); the card would need them from the extension to refuse a request before Render.',
      "gap: the Auto-crop chip is Image's; an animation crops by the box only (a crop that follows the content per frame is not drafted).",
    ]),
};

export const PrintSize: StoryObj = {
  render: () =>
    story({ params: { size: 'print', legend: true, scale: true } }, [
      ...common,
      'check: Print size 85 × 60 mm at 300 dpi = 1,004 × 709 px, converted at the DPI and then following the pixel rules (the footer reads it). Try 841 × 1189 mm (A0) at 300 dpi: refused with the range (EC-191), and with the hint to lower the DPI.',
      'check: switching mm and in keeps the numbers (no conversion).',
      'question: should switching the unit convert the number (85 mm becomes 3.35 in) instead of keeping it? The draft is silent; the mock keeps the number.',
    ]),
};

export const CropOnTheCanvas: StoryObj = {
  render: () =>
    story({ params: { crop: 'box', size: 'full-hd' } }, [
      ...common,
      "check: drag the box on the canvas to move it, drag a handle (8) to resize it; the readout in the box is the output size in px of the chosen size (1920 × 1080 here); arrows move it, Shift+arrows resize it from the bottom-right (F-EXPORT-5). Nothing renders again while dragging: the crop is an overlay on the same preview, the card's preview outlines it.",
      "check: the footer reads the crop's size; Auto-crop on the preview puts the box back on the content.",
      'gap: no minimum crop is drafted; the mock refuses a crop under 32 px a side (EC-191) and stops the drag at 3% of the frame.',
      'gap: resizing by keys only works from the bottom-right corner; the drafts say "resized and moved by keys" without which edges.',
    ]),
};

export const Huge: StoryObj = {
  render: () =>
    story({ params: { size: '8k', crop: 'none' }, holdSettling: false }, [
      ...common,
      'check: 7,680 × 4,320 px is past this fake device\'s 4,096 px render-target limit: a row says it is rendered as 4 tiles (2 × 2) with the RGBA size, and that bloom and depth of field are off; Download shows "Rendering N of 4 tiles" in the footer, with Cancel.',
      'check: Custom 8192 × 8192 is exactly config.export.image.maxPixels (67,108,864): allowed, 9 tiles; 8192 × 8193, 9000 × 4000 and 12000 × 8000 are refused with the range or the bound (EC-191).',
      'check: a second Download while one runs waits ("1 waiting", config.export.queue: wait) or is refused as `blocked` (Queue: refuse: an error in the status line with its hint and Retry, not in the card); the footer shows only Cancel while one runs (F-EXPORT-7).',
      'gap: canvas.md\'s example (12000 × 8000, "tiled") contradicts views.md (128–8192 px a side) and config.export.image.maxPixels (8,192² = 67 M px): 96 M px is refused by both. One of the three numbers has to move.',
      'gap: the tile count is computed here as ceil(side / (device limit − 2 × overlap)); the drafts do not say how many tiles a size makes, so the card cannot promise the number before the render.',
    ]),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      {},
      [
        ...common,
        "check: narrow, the card is a sheet at the panel's width (380 px here): the preview first at a lower height; the frame is on the canvas behind the sheet in the product.",
        "gap: no width is drafted below which the layout switches (the shell's viewerSpec.layout.compactBelowPx is the viewer's); the mock takes it as a prop.",
      ],
      true,
    ),
};
