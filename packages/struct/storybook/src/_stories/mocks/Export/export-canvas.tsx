/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The export mock's fake canvas: the shared frame drawn on it (the outside dimmed, the frame's size, the crop box
// dragged on the canvas with its size readout) and the fake picture the frame and the card's preview show. In the
// product the canvas overlay is the plugin's; here it is drawn by the story, in the picture's own ink (data colors, a
// dim, ink on the picture), never in the UI's colors.

import { derive } from '@molstar/core/reactive';
import { drag, Show, watch } from '@molstar/ui/dom';
import { type Crop, contentBox, type ExportMock, frameSize, type ImageParams, sizeText } from './export-model.js';

// --- The fake picture ---

const chainA = '#4e79a7';
const chainB = '#f28e2b';
const ligand = '#59a14f';

/** The fake picture of the frame: its background, the structure in its content box, the overlays. */
export function pictureSvg(p: ImageParams, camera: number): string {
  const frame = frameSize(p);
  const W = 1000;
  const H = (1000 * frame.height) / frame.width;
  const box = contentBox(frame, camera);
  const s = (box.width * W) / 100;
  const bg = p.transparent
    ? `<defs><pattern id="chk" width="40" height="40" patternUnits="userSpaceOnUse"><rect width="40" height="40" fill="#e6e6e6"/><rect width="20" height="20" fill="#fff"/><rect x="20" y="20" width="20" height="20" fill="#fff"/></pattern></defs><rect width="${W}" height="${H}" fill="url(#chk)"/>`
    : `<rect width="${W}" height="${H}" fill="#fff"/>`;
  const structure = `<g transform="translate(${box.x * W} ${box.y * H}) scale(${s})" fill="none" stroke-linecap="round" stroke-linejoin="round">
    <path d="M8 62 C 20 8, 42 8, 50 40 S 80 74, 92 22" stroke="${chainA}" stroke-width="7"/>
    <path d="M10 22 q 7 -14 14 0 t 14 0 t 14 0 t 14 0 t 14 0" stroke="${chainB}" stroke-width="5"/>
    <circle cx="48" cy="60" r="4.5" fill="${ligand}" stroke="none"/><circle cx="57" cy="66" r="3.5" fill="${ligand}" stroke="none"/>
  </g>`;
  const fs = 22;
  const legend = p.legend
    ? `<g font-family="sans-serif" font-size="${fs}" fill="#222"><rect x="${W - 232}" y="16" width="216" height="92" rx="6" fill="#fff" stroke="#bbb"/>
        <text x="${W - 220}" y="44" font-weight="600">Chain ID</text>
        <rect x="${W - 220}" y="56" width="16" height="16" fill="${chainA}"/><text x="${W - 196}" y="70">A</text>
        <rect x="${W - 150}" y="56" width="16" height="16" fill="${chainB}"/><text x="${W - 126}" y="70">B</text>
        <rect x="${W - 220}" y="80" width="16" height="16" fill="${ligand}"/><text x="${W - 196}" y="94">Ligand</text></g>`
    : '';
  const axes = p.axes
    ? `<g transform="translate(40 ${H - 40})" stroke-width="4" stroke-linecap="round" font-family="sans-serif" font-size="${fs}"><path d="M0 0 L60 0" stroke="#d62728"/><path d="M0 0 L0 -60" stroke="#2ca02c"/><path d="M0 0 L-24 28" stroke="#1f77b4"/>
        <text x="66" y="8" fill="#d62728" stroke="none">x</text><text x="-6" y="-66" fill="#2ca02c" stroke="none">y</text></g>`
    : '';
  const scale = p.scale
    ? `<g transform="translate(${W - 200} ${H - 36})" font-family="sans-serif" font-size="${fs}" fill="#222"><path d="M0 0 H120 M0 -8 V8 M120 -8 V8" stroke="#222" stroke-width="3"/><text x="132" y="8">10 Å</text></g>`
    : '';
  return `${bg}${structure}${legend}${axes}${scale}`;
}

/** The picture as an SVG element that follows the params and the camera. */
export function Picture(props: { mock: ExportMock }) {
  const { mock } = props;
  const picture = (
    <svg
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      viewBox="0 0 1000 562"
      preserveAspectRatio="none"
    />
  ) as unknown as SVGElement;
  watch([mock.params, mock.camera], () => {
    const p = mock.params.value;
    const f = frameSize(p);
    picture.setAttribute('viewBox', `0 0 1000 ${Math.max(1, (1000 * f.height) / Math.max(1, f.width))}`);
    picture.innerHTML = pictureSvg(p, mock.camera.value);
  });
  return picture as unknown as HTMLElement;
}

// --- The crop box ---

const handles = ['nw', 'n', 'ne', 'e', 'se', 's', 'sw', 'w'] as const;
type Handle = (typeof handles)[number] | 'move';
const minFraction = 0.03;

const clamp = (v: number, lo: number, hi: number) => Math.min(hi, Math.max(lo, v));

/** The box a drag or a key makes: moved whole, or by the edges the handle holds. */
function resized(b: Crop, h: Handle, dx: number, dy: number): Crop {
  if (h === 'move') {
    return { ...b, x: clamp(b.x + dx, 0, 1 - b.width), y: clamp(b.y + dy, 0, 1 - b.height) };
  }
  let { x, y, width, height } = b;
  const right = x + width;
  const bottom = y + height;
  if (h.includes('w')) x = clamp(x + dx, 0, right - minFraction);
  if (h.includes('e')) width = clamp(width + dx, minFraction, 1 - b.x);
  if (h.includes('n')) y = clamp(y + dy, 0, bottom - minFraction);
  if (h.includes('s')) height = clamp(height + dy, minFraction, 1 - b.y);
  if (h.includes('w')) width = right - x;
  if (h.includes('n')) height = bottom - y;
  return { x, y, width, height };
}

export const pct = (v: number) => `${(v * 100).toFixed(2)}%`;

/** A box's place in the frame: the crop's and the auto-crop's outline share it. */
export const boxStyle = (c: Crop) =>
  `position: absolute; left: ${pct(c.x)}; top: ${pct(c.y)}; width: ${pct(c.width)}; height: ${pct(c.height)};`;

function CropBox(props: { mock: ExportMock; frameEl: () => HTMLElement }) {
  const { mock } = props;
  const box = derive(mock.params, (p) => p.box);
  const readout = derive([mock.params, box], (p, b) => {
    const f = frameSize(p);
    return `${Math.round(f.width * b.width)} × ${Math.round(f.height * b.height)} px`;
  });
  const set = (b: Crop) => mock.patch({ box: b });
  const body = (
    <div
      tabIndex={0}
      role="group"
      aria-label="Crop box: arrows move it, Shift and arrows resize it"
      data-mock="crop-box"
      style={derive(
        box,
        (b) =>
          `${boxStyle(b)} outline: 1.5px dashed currentColor; box-shadow: 0 0 0 9999px rgba(0 0 0 / 0.38); cursor: move; touch-action: none;`,
      )}
      onKeyDown={(e) => {
        const d = (e.shiftKey ? 0.05 : 0.01) * (e.altKey ? 0.2 : 1);
        const dir: Record<string, [number, number]> = {
          ArrowLeft: [-d, 0],
          ArrowRight: [d, 0],
          ArrowUp: [0, -d],
          ArrowDown: [0, d],
        };
        const v = dir[e.key];
        if (!v) return;
        e.preventDefault();
        // Shift resizes (the bottom-right corner), a plain arrow moves.
        set(resized(box.value, e.shiftKey ? 'se' : 'move', v[0], v[1]));
      }}
    >
      <span
        style="position: absolute; left: 4px; bottom: 4px; padding: 0 var(--msui-space-1); background: rgba(0 0 0 / 0.6); color: white; font-size: var(--msui-text-xs); pointer-events: none;"
        data-mock="crop-readout"
      >
        {readout}
      </span>
    </div>
  ) as HTMLElement;
  const attach = (target: Element, h: Handle) =>
    drag(target, {
      start: (e) => {
        e.stopPropagation();
        return { h, from: box.value, x: e.clientX, y: e.clientY, rect: props.frameEl().getBoundingClientRect() };
      },
      move: (e, s) => set(resized(s.from, s.h, (e.clientX - s.x) / s.rect.width, (e.clientY - s.y) / s.rect.height)),
    });
  attach(body, 'move');
  const pos: Record<string, string> = {
    nw: 'left:0;top:0',
    n: 'left:50%;top:0',
    ne: 'left:100%;top:0',
    e: 'left:100%;top:50%',
    se: 'left:100%;top:100%',
    s: 'left:50%;top:100%',
    sw: 'left:0;top:100%',
    w: 'left:0;top:50%',
  };
  const cursor: Record<string, string> = {
    nw: 'nwse',
    se: 'nwse',
    ne: 'nesw',
    sw: 'nesw',
    n: 'ns',
    s: 'ns',
    e: 'ew',
    w: 'ew',
  };
  for (const h of handles) {
    const el = (
      <span
        data-handle={h}
        style={`position: absolute; ${pos[h]}; width: 10px; height: 10px; margin: -5px 0 0 -5px; background: currentColor; cursor: ${cursor[h]}-resize; touch-action: none;`}
      />
    ) as HTMLElement;
    attach(el, h);
    body.append(el);
  }
  return body;
}

/** The auto-crop's claim: a dashed box where the content is, only when the preview has settled (EC-195). */
function AutoBox(props: { mock: ExportMock }) {
  const { mock } = props;
  return (
    <Show when={derive([mock.settled, mock.settledBox], (s, b) => (s ? b : undefined))}>
      {() => (
        <div
          data-mock="auto-crop"
          style={derive(
            mock.settledBox,
            () =>
              `${boxStyle(mock.autoBox()!)} outline: 1.5px dashed currentColor; box-shadow: 0 0 0 9999px rgba(0 0 0 / 0.2); pointer-events: none;`,
          )}
        />
      )}
    </Show>
  );
}

/** The crop in effect as a dashed outline only (the card's preview): the box, or what auto-crop claims. */
export function CropOutline(props: { mock: ExportMock }) {
  const { mock } = props;
  const crop = derive([mock.params, mock.settledBox, mock.settled], (p, _b, settled) =>
    p.crop === 'box' ? p.box : p.crop === 'auto' && settled ? mock.autoBox() : undefined,
  );
  return (
    <Show when={crop}>
      {(c) => (
        <div style={`${boxStyle(c)} outline: 1px dashed currentColor; outline-offset: -1px; pointer-events: none;`} />
      )}
    </Show>
  );
}

// --- The canvas ---

/**
 * The frame on the canvas, the same for Image and Animation: its aspect and size from the size row, the outside
 * dimmed, the crop box on it (draggable when it is a box), the size over its corner.
 */
export function CanvasFrame(props: { mock: ExportMock }) {
  const { mock } = props;
  const params = mock.params;
  const frame = derive(params, frameSize);
  const stale = derive(mock.settled, (s) => !s);
  let frameEl!: HTMLElement;
  return (
    <div
      style="position: absolute; inset: 0; container-type: size; display: grid; place-items: center; overflow: hidden;"
      data-mock="canvas"
    >
      <div
        ref={(el: HTMLElement) => (frameEl = el)}
        data-mock="frame"
        data-stale={derive(stale, (s) => String(s))}
        style={derive(frame, (f) => {
          const aspect = f.width / Math.max(1, f.height);
          return `position: relative; width: min(88cqw, calc(84cqh * ${aspect})); aspect-ratio: ${aspect}; box-shadow: 0 0 0 9999px rgba(0 0 0 / 0.45); color: black;`;
        })}
      >
        <div style="position: absolute; inset: 0; overflow: hidden;">
          <Picture mock={mock} />
          <div
            style={derive(
              stale,
              (s) =>
                `position: absolute; inset: 0; background: rgba(128 128 128 / ${s ? 0.35 : 0}); transition: background 150ms; pointer-events: none;`,
            )}
          />
          <Show when={derive(params, (p) => p.crop === 'auto')}>{() => <AutoBox mock={mock} />}</Show>
          <Show when={derive(params, (p) => p.crop === 'box')}>
            {() => <CropBox mock={mock} frameEl={() => frameEl} />}
          </Show>
        </div>
        <span
          data-mock="frame-size"
          style="position: absolute; left: 0; bottom: 100%; margin-bottom: var(--msui-space-1); color: var(--msui-text); font-size: var(--msui-text-xs); white-space: nowrap;"
        >
          {derive(frame, sizeText)}
        </span>
      </div>
    </div>
  );
}
