/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The export card, a mock: the image section (a live preview, size, print size, format, overlays, crop, name, Copy and
// Download) in the panel's place, wider while Image shows (views.md, Export). Every Copy and Download runs a command; the
// preview runs the same command at preview size. Crude on purpose.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { formatNumber, NumberInput, setValue } from '@molstar/ui/components/params/number-input';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Select } from '@molstar/ui/components/select/select';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, drag, Show, watch } from '@molstar/ui/dom';
import {
  type Crop,
  contentBox,
  DeviceMaxSide,
  type ExportMock,
  fileName,
  frameSize,
  type ImageParams,
  Limits,
  printToPx,
  presets,
  sizeText,
  bytesText,
} from './export-model.js';

// --- The fake picture ---

const chainA = '#4e79a7';
const chainB = '#f28e2b';
const ligand = '#59a14f';

/** The fake picture of the frame: its background, the structure in its content box, the overlays. */
function pictureSvg(p: ImageParams, camera: number): string {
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

// --- The crop over the preview ---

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

const pct = (v: number) => `${(v * 100).toFixed(2)}%`;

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
      class="crop-box"
      tabIndex={0}
      role="group"
      aria-label="Crop box: arrows move it, Shift and arrows resize it"
      style={derive(
        box,
        (b) =>
          `position: absolute; left: ${pct(b.x)}; top: ${pct(b.y)}; width: ${pct(b.width)}; height: ${pct(b.height)}; outline: 1.5px dashed var(--msui-accent); box-shadow: 0 0 0 9999px rgba(0 0 0 / 0.38); cursor: move; touch-action: none;`,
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
        style="position: absolute; left: 4px; bottom: 4px; padding: 0 var(--msui-space-1); background: var(--msui-accent); color: var(--msui-accent-contrast, #fff); font-size: var(--msui-text-xs); border-radius: 2px; pointer-events: none;"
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
        style={`position: absolute; ${pos[h]}; width: 10px; height: 10px; margin: -5px 0 0 -5px; background: var(--msui-bg); border: 1.5px solid var(--msui-accent); border-radius: 2px; cursor: ${cursor[h]}-resize; touch-action: none;`}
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
      {(content) => {
        const b = derive(mock.settledBox, (c) => (c ? mock.autoBox()! : content));
        return (
          <div
            data-mock="auto-crop"
            style={derive(
              b,
              (c) =>
                `position: absolute; left: ${pct(c.x)}; top: ${pct(c.y)}; width: ${pct(c.width)}; height: ${pct(c.height)}; outline: 1.5px dashed var(--msui-accent); box-shadow: 0 0 0 9999px rgba(0 0 0 / 0.2); pointer-events: none;`,
            )}
          />
        );
      }}
    </Show>
  );
}

// --- Form pieces ---

/** A number field that commits on blur or Enter, held to its range. */
function Num(props: {
  value: ReadonlyState<number>;
  commit(v: number): void;
  min: number;
  max: number;
  step?: number;
  label: string;
  width?: string;
}) {
  const range = { min: props.min, max: props.max, step: props.step ?? 1 };
  const el = NumberInput({
    current: () => props.value.value,
    commit: props.commit,
    range,
    'aria-label': props.label,
  });
  el.style.cssText = `width: ${props.width ?? '72px'}; text-align: right;`;
  setValue(el, formatNumber(props.value.value, range.step));
  watch([props.value], () => setValue(el, formatNumber(props.value.value, range.step)));
  return el;
}

function Check(props: {
  label: Child;
  checked: ReadonlyState<boolean>;
  onChange(v: boolean): void;
  disabled?: ReadonlyState<string | undefined>;
  name?: string;
}) {
  return (
    <label style="display: inline-flex; gap: var(--msui-space-2); align-items: center;" data-tip={props.disabled}>
      <input
        type="checkbox"
        data-field={props.name}
        checked={props.checked}
        disabled={props.disabled ? derive(props.disabled, (d) => d !== undefined) : undefined}
        onChange={(e) => props.onChange((e.currentTarget as HTMLInputElement).checked)}
      />
      {props.label}
    </label>
  );
}

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap;';
const muted = 'color: var(--msui-text-muted); font-size: var(--msui-text-xs);';

// --- The card ---

export interface ExportCardProps {
  mock: ExportMock;
  /** Narrow (a sheet): the preview first, the size a select. */
  narrow?: boolean;
  onClose?(): void;
}

export function ExportCard(props: ExportCardProps) {
  const { mock, narrow } = props;
  const params = mock.params;
  const plan = derive([params, mock.settledBox], () => mock.plan());
  const frame = derive(params, frameSize);
  let frameEl!: HTMLElement;

  const sizeOptions = [
    ...Object.entries(presets).map(([value, p]) => ({ value: value as ImageParams['size'], label: p.label })),
    { value: 'custom' as const, label: 'Custom' },
    { value: 'print' as const, label: 'Print…' },
  ];

  const frameStyle = derive(frame, (f) => {
    const aspect = f.width / Math.max(1, f.height);
    const h = narrow ? 200 : 300;
    return `position: relative; width: min(100%, ${Math.round(h * aspect)}px); aspect-ratio: ${aspect}; max-height: ${h}px; overflow: hidden; margin: 0 auto; box-shadow: 0 0 0 1px var(--msui-line);`;
  });

  const picture = (
    <svg
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      viewBox="0 0 1000 562"
      preserveAspectRatio="none"
    />
  ) as unknown as SVGElement;
  watch([params, mock.camera], () => {
    const p = params.value;
    const f = frameSize(p);
    picture.setAttribute('viewBox', `0 0 1000 ${Math.max(1, (1000 * f.height) / Math.max(1, f.width))}`);
    picture.innerHTML = pictureSvg(p, mock.camera.value);
  });

  const stale = derive([mock.settled, mock.imageOpen], (s) => !s);

  const statusLine = derive([plan, params, mock.settled], (pl, p, settled) => {
    const f = p.format.toUpperCase();
    if (pl.problem) return `${sizeText(pl.frame)} · ${f}`;
    if (pl.crop) return `${sizeText(pl.output)} · ${f} · cropped from ${sizeText(pl.frame)}`;
    if (p.crop === 'auto' && !settled) return `${sizeText(pl.frame)} · ${f} · crop waits for the preview`;
    return `${sizeText(pl.frame)} · ${f}`;
  });

  const printPx = derive(params, (p) => printToPx(p.print));
  const printText = derive([params, printPx], (p, px) => {
    const dpi = p.print.dpi;
    return `= ${sizeText(px)} at ${dpi} dpi`;
  });

  const setSize = (size: string) => mock.patch({ size: size as ImageParams['size'] });

  return (
    <div
      style={`width: ${narrow ? '100%' : `${Limits.cardWidthPx}px`}; max-width: 100%; display: flex; flex-direction: column; min-height: 0; background: var(--msui-bg); border-left: 1px solid var(--msui-line);`}
      data-mock="export-card"
    >
      <header style="display: flex; align-items: center; justify-content: space-between; padding: var(--msui-space-2) var(--msui-space-3); border-bottom: 1px solid var(--msui-line);">
        <strong>Export</strong>
        <Button variant="ghost" size="sm" icon={<Icon name="x" />} title="Close" onClick={() => props.onClose?.()} />
      </header>
      <div style="overflow: auto; padding: var(--msui-space-3); display: grid; gap: var(--msui-space-3); align-content: start;">
        <ExpandableList>
          <Expandable title="Image" open={mock.imageOpen} onToggle={(o) => mock.setImageOpen(o)}>
            {() => (
              <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-2);">
                <div
                  style="display: grid; place-items: center; height: 304px; background: var(--msui-surface-sunken);"
                  data-mock="preview"
                >
                  <div
                    ref={(el: HTMLElement) => (frameEl = el)}
                    style={frameStyle}
                    data-stale={derive(stale, (s) => String(s))}
                  >
                    {picture as unknown as HTMLElement}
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
                </div>

                <div style={`${rowStyle} justify-content: space-between;`}>
                  <span data-mock="size-line">{statusLine}</span>
                  <Show when={stale}>
                    {() => (
                      <span style={muted} data-mock="settling" role="status">
                        <Icon name="refresh-cw" size={12} /> settling
                      </span>
                    )}
                  </Show>
                </div>

                <Show when={derive(plan, (pl) => pl.problem)}>
                  {(problem) => (
                    <div
                      role="alert"
                      data-mock="problem"
                      style="display: flex; gap: var(--msui-space-2); color: var(--msui-danger, #c62828);"
                    >
                      <Icon name="circle-alert" />
                      <span>
                        {problem.message} <span style={muted}>{problem.hint}</span>
                      </span>
                    </div>
                  )}
                </Show>
                <Show when={derive(plan, (pl) => (pl.problem ? undefined : pl.tiles))}>
                  {(tiles) => (
                    <div role="status" data-mock="tiled" style="display: flex; gap: var(--msui-space-2);">
                      <Icon name="triangle-alert" />
                      <span>
                        Past this device's {DeviceMaxSide.toLocaleString('en-US')} px limit: rendered as {tiles.count}{' '}
                        tiles ({tiles.cols} × {tiles.rows}), slower, about{' '}
                        {derive(plan, (pl) => bytesText(pl.rgbaBytes))} as RGBA.{' '}
                        <span style={muted}>Bloom and depth of field are off for a tiled render.</span>
                      </span>
                    </div>
                  )}
                </Show>

                <div class="msui-form">
                  <span class="msui-label">Size</span>
                  <span class="msui-value">
                    {narrow ? (
                      <Select
                        value={derive(params, (p) => p.size)}
                        onChange={setSize}
                        size="sm"
                        aria-label="Size"
                        options={sizeOptions.map((o) => [o.value, o.label] as const)}
                      />
                    ) : (
                      <Segmented
                        size="sm"
                        aria-label="Size"
                        options={sizeOptions}
                        value={derive(params, (p) => p.size)}
                        onChange={setSize}
                      />
                    )}
                  </span>

                  <Show when={derive(params, (p) => p.size === 'custom')}>
                    {() => (
                      <>
                        <span class="msui-label">Custom</span>
                        <span class="msui-value" style={rowStyle}>
                          <Num
                            label="Width"
                            value={derive(params, (p) => p.custom.width)}
                            min={1}
                            max={99999}
                            commit={(v) => mock.patch({ custom: { ...params.value.custom, width: v } })}
                          />
                          ×
                          <Num
                            label="Height"
                            value={derive(params, (p) => p.custom.height)}
                            min={1}
                            max={99999}
                            commit={(v) => mock.patch({ custom: { ...params.value.custom, height: v } })}
                          />
                          <span style={muted}>
                            px, {Limits.minSide}–{Limits.maxSide.toLocaleString('en-US')} a side
                          </span>
                        </span>
                      </>
                    )}
                  </Show>

                  <Show when={derive(params, (p) => p.size === 'print')}>
                    {() => (
                      <>
                        <span class="msui-label">Print</span>
                        <span class="msui-value" style={rowStyle}>
                          <Num
                            label="Print width"
                            value={derive(params, (p) => p.print.width)}
                            min={1}
                            max={9999}
                            step={0.1}
                            commit={(v) => mock.patch({ print: { ...params.value.print, width: v } })}
                            width="60px"
                          />
                          ×
                          <Num
                            label="Print height"
                            value={derive(params, (p) => p.print.height)}
                            min={1}
                            max={9999}
                            step={0.1}
                            commit={(v) => mock.patch({ print: { ...params.value.print, height: v } })}
                            width="60px"
                          />
                          <Select
                            size="sm"
                            aria-label="Unit"
                            value={derive(params, (p) => p.print.unit)}
                            onChange={(u) => mock.patch({ print: { ...params.value.print, unit: u as 'mm' | 'in' } })}
                            options={[
                              ['mm', 'mm'],
                              ['in', 'in'],
                            ]}
                          />
                          at
                          <Num
                            label="DPI"
                            value={derive(params, (p) => p.print.dpi)}
                            min={72}
                            max={1200}
                            commit={(v) => mock.patch({ print: { ...params.value.print, dpi: v } })}
                            width="56px"
                          />
                          <span data-mock="print-px" style={muted}>
                            {printText}
                          </span>
                        </span>
                      </>
                    )}
                  </Show>

                  <span class="msui-label">Format</span>
                  <span class="msui-value" style={rowStyle}>
                    <Segmented
                      size="sm"
                      aria-label="Format"
                      options={[
                        { value: 'png' as const, label: 'PNG' },
                        { value: 'jpeg' as const, label: 'JPEG' },
                        { value: 'webp' as const, label: 'WebP' },
                      ]}
                      value={derive(params, (p) => p.format)}
                      onChange={(format) =>
                        mock.patch({ format, transparent: format === 'jpeg' ? false : params.value.transparent })
                      }
                    />
                    <Check
                      name="transparent"
                      label="Transparent"
                      checked={derive(params, (p) => p.transparent)}
                      disabled={derive(params, (p) =>
                        p.format === 'jpeg' ? 'JPEG has no transparency: use PNG or WebP' : undefined,
                      )}
                      onChange={(transparent) => mock.patch({ transparent })}
                    />
                  </span>

                  <Show when={derive(params, (p) => p.format !== 'png')}>
                    {() => (
                      <>
                        <span class="msui-label">Quality</span>
                        <span class="msui-value" style={rowStyle}>
                          <Num
                            label="Quality"
                            value={derive(params, (p) => p.quality)}
                            min={1}
                            max={100}
                            commit={(quality) => mock.patch({ quality })}
                            width="56px"
                          />
                          <span style={muted}>1–100</span>
                        </span>
                      </>
                    )}
                  </Show>

                  <span class="msui-label">Overlays</span>
                  <span class="msui-value" style={rowStyle}>
                    <Check
                      name="axes"
                      label="Axes"
                      checked={derive(params, (p) => p.axes)}
                      onChange={(axes) => mock.patch({ axes })}
                    />
                    <Check
                      name="scale"
                      label="Scale"
                      checked={derive(params, (p) => p.scale)}
                      onChange={(scale) => mock.patch({ scale })}
                    />
                    <Check
                      name="legend"
                      label="Legend"
                      checked={derive(params, (p) => p.legend)}
                      onChange={(legend) => mock.patch({ legend })}
                    />
                  </span>

                  <span class="msui-label">Crop</span>
                  <span class="msui-value" style={rowStyle}>
                    <Segmented
                      size="sm"
                      aria-label="Crop"
                      options={[
                        { value: 'none' as const, label: 'None' },
                        { value: 'auto' as const, label: 'Auto' },
                        { value: 'box' as const, label: 'Box' },
                      ]}
                      value={derive(params, (p) => p.crop)}
                      onChange={(crop) => mock.patch({ crop })}
                    />
                    <span style={muted}>
                      {derive(params, (p) =>
                        p.crop === 'box'
                          ? 'Drag the box or its handles; arrows move, Shift+arrows resize'
                          : p.crop === 'auto'
                            ? 'To the content, once the preview settles'
                            : 'The whole frame',
                      )}
                    </span>
                  </span>

                  <span class="msui-label">Name</span>
                  <span class="msui-value" style={rowStyle}>
                    <TextInput
                      size="sm"
                      aria-label="File name"
                      placeholder="1cbs"
                      value={derive(params, (p) => p.name)}
                      onInput={(name) => mock.patch({ name })}
                    />
                    <span style={muted} data-mock="file-name">
                      {derive(params, (p) => fileName(p))}
                    </span>
                  </span>
                </div>

                <div style={`${rowStyle} justify-content: space-between;`}>
                  <Button
                    icon={<Icon name="copy" />}
                    disabled={derive([plan, mock.job], (pl, j) => !!pl.problem || !!j)}
                    onClick={() => mock.copy()}
                  >
                    Copy
                  </Button>
                  <span style={rowStyle}>
                    <Show when={mock.job}>
                      {(job) => (
                        <>
                          <span role="status" data-mock="busy" style={muted}>
                            {job.tiles > 1 ? `Rendering ${job.tile} of ${job.tiles} tiles` : 'Rendering…'}
                          </span>
                          <Button size="sm" variant="ghost" onClick={() => mock.plugin.commands.run('export.cancel')}>
                            Cancel
                          </Button>
                        </>
                      )}
                    </Show>
                    <Show when={derive(mock.waiting, (w) => w.length)}>
                      {(n) => (
                        <span style={muted} data-mock="queued">
                          {n} waiting
                        </span>
                      )}
                    </Show>
                    <Button
                      variant="primary"
                      icon={<Icon name="download" />}
                      title={derive(plan, (pl) => pl.problem?.message)}
                      disabled={derive(plan, (pl) => !!pl.problem)}
                      onClick={() => mock.download()}
                    >
                      Download
                    </Button>
                  </span>
                </div>

                <Show when={mock.outcome}>
                  {(o) => (
                    <div
                      role="status"
                      data-mock="outcome"
                      style={`display: flex; gap: var(--msui-space-2); ${o.ok ? '' : 'color: var(--msui-danger, #c62828);'}`}
                    >
                      <Icon name={o.ok ? 'download' : 'circle-alert'} />
                      <span>
                        {o.message} {o.hint ? <span style={muted}>{o.hint}</span> : null}
                      </span>
                    </div>
                  )}
                </Show>
              </div>
            )}
          </Expandable>
          <Expandable title="Camera">
            {() => <Placeholder>Position, target, direction, up, field of view (F-EXPORT-8).</Placeholder>}
          </Expandable>
          <Expandable title="Session & state">
            {() => <Placeholder>Save session, Save state, Open (F-SESS-2).</Placeholder>}
          </Expandable>
          <Expandable title="Video">
            {() => (
              <Placeholder>
                An extension's picture exporter: shares size, crop, axes and scale of the image section.
              </Placeholder>
            )}
          </Expandable>
        </ExpandableList>
      </div>
    </div>
  );
}

function Placeholder(props: { children: Child }) {
  return <div style={`padding: var(--msui-space-2); ${muted}`}>{props.children}</div>;
}
