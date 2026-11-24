/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane mock's views: the pane host (docked right or bottom, resizable, tabs, a sheet when compact), the PAE
// plot and a Ramachandran placeholder as the panes, and a fake canvas with a sequence strip that light the channels.
// Crude on purpose: nothing here is the built view.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, drag, For, frames, observeResize, on, onCleanup, Show } from '@molstar/ui/dom';
import {
  addressOf,
  type Box,
  CHAIN_LENGTH,
  chainOf,
  errorColor,
  type Interval,
  meanError,
  N,
  paeMatrix,
  rangesOf,
  residueName,
  residuesOf,
  type StageMock,
  summaryOf,
  targetOf,
  viewerSpec,
} from './stage-pane-model.js';

const chainColor = (i: number) => (chainOf(i) === 'A' ? '#4f8cff' : '#f2a03d');
const HIGHLIGHT = '#ff4fd8';
const SELECTED = '#38c172';
const MARKED = '#ffd23f';

// --- The pane host ---

export type Dock = 'right' | 'bottom' | 'sheet';
/** The place's context for a pane's view (gap: extensions.md names `View<{ view }>`, not what `view` holds). */
export interface PaneContext {
  dock: ReadonlyState<Dock>;
  /** The pane's body, in px. */
  box: ReadonlyState<{ w: number; h: number }>;
}
export interface PaneDef {
  id: string;
  title: string;
  icon: IconName;
  /** `when(plugin)`: the pane (and its toolbar button) exists while it holds. */
  when?: ReadonlyState<boolean>;
  view(ctx: PaneContext): Child;
}

const clamp = (v: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, v));

/** The canvas and the pane beside it; `canvas` is the stage, which keeps `minCanvasPx`. */
export function StageWithPane(props: {
  mock: StageMock;
  panes: readonly PaneDef[];
  canvas: (canvasBox: ReadonlyState<{ w: number; h: number }>) => Child;
  width: number;
  height: number;
}) {
  const { mock, panes } = props;
  const { plugin, pane } = mock;
  const spec = viewerSpec.stagePane;
  const frame = new State({ w: props.width, h: props.height });
  const canvasBox = new State({ w: props.width, h: props.height });
  const live = new State<number | undefined>(undefined);
  let root!: HTMLElement;
  let canvasEl!: HTMLElement;
  let bodyEl!: HTMLElement;

  const visible = derive(
    panes.map((p) => p.when ?? new State(true)),
    (...flags) => panes.filter((_, k) => flags[k]),
  );
  const activePane = derive([visible, pane.active], (list, id) => list.find((p) => p.id === id) ?? list[0]);
  // Open only while some pane exists: `when` turning false closes the pane (extensions.md, Lifecycle).
  const shown = derive([pane.open, visible], (open, list) => open && list.length > 0);

  const layout = derive([frame, pane.side, pane.sizes, live], (f, side, sizes, liveSize) => {
    if (f.w < viewerSpec.compactBelowPx) return { dock: 'sheet' as Dock, size: 0, forced: false };
    if (side === 'right') {
      const room = f.w - spec.minCanvasPx;
      if (room >= spec.minPanePx) {
        return { dock: 'right' as Dock, size: clamp(liveSize ?? sizes.right, spec.minPanePx, room), forced: false };
      }
    }
    const room = f.h - viewerSpec.stagePane.minCanvasHeightPx;
    return {
      dock: 'bottom' as Dock,
      size: clamp(liveSize ?? sizes.bottom, spec.minPaneHeightPx, Math.max(spec.minPaneHeightPx, room)),
      forced: side === 'right',
    };
  });
  const dock = derive(layout, (l) => l.dock);
  const bodyBox = new State({ w: 0, h: 0 });

  const rootStyle = derive(
    layout,
    (l) =>
      `position: relative; display: flex; flex-direction: ${l.dock === 'right' ? 'row' : 'column'}; width: 100%; height: 100%; overflow: hidden;`,
  );
  const paneStyle = derive([layout, shown], (l, on_) => {
    if (!on_) return 'display: none;';
    const base =
      'position: relative; display: flex; flex-direction: column; background: var(--msui-bg); border: 0 solid var(--msui-line); z-index: 2;';
    if (l.dock === 'right') return `${base} flex: none; width: ${l.size}px; border-left-width: 1px;`;
    if (l.dock === 'bottom') return `${base} flex: none; height: ${l.size}px; border-top-width: 1px;`;
    return `${base} position: absolute; left: 0; right: 0; bottom: 0; height: 72%; border-top-width: 1px; box-shadow: 0 -8px 24px rgba(0,0,0,0.25);`;
  });
  const handleStyle = derive(dock, (d) =>
    d === 'right'
      ? 'position: absolute; left: -4px; top: 0; bottom: 0; width: 8px; cursor: ew-resize; z-index: 3;'
      : d === 'bottom'
        ? 'position: absolute; top: -4px; left: 0; right: 0; height: 8px; cursor: ns-resize; z-index: 3;'
        : 'display: none;',
  );

  const open = (id: string) => plugin.commands.run('stage-pane.open', { id });

  const body = (
    <div
      style={rootStyle}
      ref={(el: HTMLElement) => {
        root = el;
      }}
    >
      <div
        ref={(el: HTMLElement) => {
          canvasEl = el;
        }}
        style="flex: 1 1 0; min-width: 0; min-height: 0; position: relative; display: flex; flex-direction: column;"
      >
        {props.canvas(canvasBox)}
        <div style="position: absolute; top: var(--msui-space-2); right: var(--msui-space-2); display: flex; gap: var(--msui-space-1); z-index: 1;">
          <For each={visible} by={(p) => p.id}>
            {(p) => (
              <Button
                size="sm"
                icon={<Icon name={p.icon} />}
                title={`${p.title} (stage pane)`}
                pressed={derive([shown, activePane], (s, a) => s && a?.id === p.id)}
                onClick={() =>
                  shown.value && activePane.value?.id === p.id ? plugin.commands.run('stage-pane.close') : open(p.id)
                }
              />
            )}
          </For>
        </div>
      </div>
      <div style={paneStyle}>
        <div style={handleStyle} ref={(el: HTMLElement) => resizeHandle(el)} data-mock="resize-handle" />
        <div style="display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-1) var(--msui-space-2); border-bottom: 1px solid var(--msui-line); min-height: 32px;">
          <Show
            when={derive(visible, (v) => v.length > 1)}
            fallback={() => (
              <strong style="flex: 1; display: flex; gap: var(--msui-space-2); align-items: center;">
                {derive(activePane, (p) => p?.title ?? '')}
              </strong>
            )}
          >
            {() => (
              <div style="flex: 1; min-width: 0;">
                <Segmented
                  size="md"
                  aria-label="Stage pane plots"
                  value={derive(activePane, (p) => p?.id ?? '')}
                  options={panes.map((p) => ({ value: p.id, label: p.title, icon: p.icon }))}
                  onChange={(id) => plugin.commands.run('stage-pane.show', { id })}
                />
              </div>
            )}
          </Show>
          <Show when={derive(dock, (d) => d !== 'sheet')}>
            {() => (
              <Show
                when={derive(pane.side, (s) => s === 'right')}
                fallback={() => (
                  <Button
                    variant="ghost"
                    size="sm"
                    icon={<Icon name="panel-right" />}
                    title="Dock at the right"
                    onClick={() => plugin.commands.run('stage-pane.dock', { side: 'right' })}
                  />
                )}
              >
                {() => (
                  <Button
                    variant="ghost"
                    size="sm"
                    icon={<Icon name="panel-bottom" />}
                    title="Dock at the bottom"
                    onClick={() => plugin.commands.run('stage-pane.dock', { side: 'bottom' })}
                  />
                )}
              </Show>
            )}
          </Show>
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="x" />}
            title="Close"
            onClick={() => plugin.commands.run('stage-pane.close')}
          />
        </div>
        <Show when={derive(layout, (l) => l.forced)}>
          {() => (
            <div style="padding: var(--msui-space-1) var(--msui-space-3); font-size: var(--msui-text-xs); color: var(--msui-text-muted); border-bottom: 1px solid var(--msui-line);">
              Not enough width beside the canvas ({viewerSpec.stagePane.minCanvasPx} px kept): docked at the bottom.
            </div>
          )}
        </Show>
        <div
          ref={(el: HTMLElement) => {
            bodyEl = el;
          }}
          style="flex: 1; min-height: 0; overflow: auto; padding: var(--msui-space-3);"
        >
          <Show when={derive([shown, activePane], (s, p) => (s ? p : undefined))}>
            {(p) => p.view({ dock, box: bodyBox })}
          </Show>
        </div>
      </div>
    </div>
  );

  observeResize(root, (entries) => {
    const r = entries[0].contentRect;
    frame.set({ w: Math.round(r.width), h: Math.round(r.height) });
  });
  observeResize(canvasEl, (entries) => {
    const r = entries[0].contentRect;
    canvasBox.set({ w: Math.round(r.width), h: Math.round(r.height) });
  });
  observeResize(bodyEl, (entries) => {
    const r = entries[0].contentRect;
    bodyBox.set({ w: Math.round(r.width), h: Math.round(r.height) });
  });
  // Escape closes the pane when focus is in it (a person's way out; ux-principles has no key for it: gap).
  on(root, 'keydown', (e: KeyboardEvent) => {
    if (e.key === 'Escape' && shown.value && (e.target as HTMLElement).closest('[data-mock="pane-body"]')) {
      plugin.commands.run('stage-pane.close');
    }
  });
  bodyEl.setAttribute('data-mock', 'pane-body');

  function resizeHandle(el: HTMLElement) {
    // Live while dragging (a local state), the command on release: one run, not one per frame.
    drag(el, {
      start: (e) =>
        e.button === 0 ? { x: e.clientX, y: e.clientY, base: layout.value.size, dock: layout.value.dock } : undefined,
      move: (e, s) => {
        if (s.dock === 'right') live.set(s.base - (e.clientX - s.x));
        else if (s.dock === 'bottom') live.set(s.base - (e.clientY - s.y));
      },
      end: (s, how) => {
        const size = layout.value.size;
        live.set(undefined);
        if (how === 'up' && (s.dock === 'right' || s.dock === 'bottom')) {
          plugin.commands.run('stage-pane.resize', { side: s.dock, size });
        }
      },
    });
  }

  return body;
}

// --- The PAE plot ---

const label = 'font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); color: var(--msui-text-muted);';

export function PaePane(props: { mock: StageMock; ctx: PaneContext }) {
  const { mock, ctx } = props;
  const { plugin, pae } = mock;
  return (
    <Show when={pae.status} fallback={() => null}>
      {(status) => {
        if (status === 'loaded') return <PaePlot mock={mock} ctx={ctx} />;
        const fetchButton = (text: string) => (
          <Button variant="primary" onClick={() => plugin.commands.run('pae.fetch')}>
            {text}
          </Button>
        );
        return (
          <div
            style="display: grid; gap: var(--msui-space-3); justify-items: start; padding: var(--msui-space-2);"
            data-mock="pae-empty"
          >
            {status === 'fetchable' ? (
              <>
                <span>This model has no predicted aligned error loaded. AlphaFold DB has one for it.</span>
                {fetchButton('Fetch PAE (AlphaFold DB)')}
              </>
            ) : status === 'fetching' ? (
              <span style="display: flex; gap: var(--msui-space-2); align-items: center;">
                <Icon name="refresh-cw" /> Fetching PAE from AlphaFold DB…
              </span>
            ) : (
              <>
                <strong>Could not fetch PAE</strong>
                <span>AlphaFold DB did not answer.</span>
                <span style={label}>Check the connection and try again.</span>
                {fetchButton('Try again')}
              </>
            )}
          </div>
        );
      }}
    </Show>
  );
}

function PaePlot(props: { mock: StageMock; ctx: PaneContext }) {
  const { mock, ctx } = props;
  const { plugin, pae, markBox } = mock;
  const m = paeMatrix();

  // The image: one canvas element, 80 x 80 pixels, scaled by CSS (EC-225: never an element per cell).
  const image = document.createElement('canvas');
  image.width = N;
  image.height = N;
  image.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; image-rendering: pixelated;';
  const g = image.getContext('2d');
  if (g) {
    const data = g.createImageData(N, N);
    for (let k = 0; k < N * N; k++) {
      const [r, gr, b] = errorColor(m[k]);
      data.data.set([r, gr, b, 255], k * 4);
    }
    g.putImageData(data, 0, 0);
  }

  const stripColors = Array.from({ length: N }, (_, j) => {
    let sum = 0;
    for (let i = 0; i < N; i++) sum += m[i * N + j];
    return errorColor(sum / N);
  });

  const side = derive([ctx.box, ctx.dock], (b, d) =>
    d === 'bottom' ? clamp(Math.min(b.h - 16, b.w * 0.5), 120, 520) : clamp(Math.min(b.w - 20, b.h - 150), 120, 520),
  );
  const outer = derive([ctx.dock], (d) =>
    d === 'bottom'
      ? 'display: flex; gap: var(--msui-space-4); align-items: flex-start;'
      : 'display: grid; gap: var(--msui-space-3); justify-items: start;',
  );
  const plotStyle = derive(
    side,
    (s) =>
      `position: relative; width: ${s}px; height: ${s}px; overflow: hidden; touch-action: none; cursor: crosshair; outline-offset: 2px;`,
  );
  const gridStyle = derive(
    side,
    (s) => `display: grid; grid-template-columns: 10px ${s}px; grid-template-rows: 10px ${s}px; gap: 2px;`,
  );

  const pct = (v: number) => `${(v / N) * 100}%`;
  const cross = derive([pae.hoverCell, plugin.models.hover], (cell, hover) => {
    if (cell) return cell;
    // Another surface's hover (the canvas, the sequence strip): one hover target for every 2D surface.
    const r = residuesOf(hover?.target)[0];
    return r === undefined ? undefined : { i: r, j: r };
  });
  const crossStyle = (axis: 'row' | 'col') =>
    derive(cross, (c) => {
      if (!c) return 'display: none;';
      return axis === 'row'
        ? `position: absolute; left: 0; right: 0; top: ${pct(c.i)}; height: ${100 / N}%; background: rgba(255,79,216,0.35); border-block: 1px solid ${HIGHLIGHT}; pointer-events: none;`
        : `position: absolute; top: 0; bottom: 0; left: ${pct(c.j)}; width: ${100 / N}%; background: rgba(255,79,216,0.35); border-inline: 1px solid ${HIGHLIGHT}; pointer-events: none;`;
    });

  const shownBox = derive([pae.drawing, markBox], (d, mk) => d ?? mk);
  const boxStyle = derive(shownBox, (b) =>
    b
      ? `position: absolute; left: ${pct(b.cols[0])}; width: ${((b.cols[1] - b.cols[0] + 1) / N) * 100}%; top: ${pct(b.rows[0])}; height: ${((b.rows[1] - b.rows[0] + 1) / N) * 100}%; border: 1.5px solid ${MARKED}; box-shadow: 0 0 0 9999px rgba(0,0,0,0.38); pointer-events: none; box-sizing: border-box;`
      : 'display: none;',
  );
  const handles = ['0 0', '100% 0', '0 100%', '100% 100%'];

  const readout = derive(pae.hoverCell, (c) =>
    c
      ? `Aligned on ${residueName(c.i)}, scored ${residueName(c.j)}: ${m[c.i * N + c.j].toFixed(1)} Å`
      : 'Point at a cell, or drag a box.',
  );

  let plot!: HTMLElement;
  const cellAt = (x: number, y: number) => {
    const r = plot.getBoundingClientRect();
    const cl = (v: number) => clamp(Math.floor(v * N), 0, N - 1);
    return { i: cl((y - r.top) / r.height), j: cl((x - r.left) / r.width) };
  };

  // Pointer events once a frame (EC-225): the move stores the latest position, the frame reads it.
  let pointer: { x: number; y: number } | undefined;
  let dragging = false;
  let shownPreview = false;
  const hoverFrame = frames(() => {
    if (dragging) return;
    if (!pointer) {
      pae.hoverCell.set(undefined);
      if (shownPreview) {
        shownPreview = false;
        plugin.commands.run('highlight.clear', { channel: 'preview' });
      }
      return;
    }
    const c = cellAt(pointer.x, pointer.y);
    const cur = pae.hoverCell.value;
    // The channel is written only when its target changes (interaction.md).
    if (cur && cur.i === c.i && cur.j === c.j) return;
    pae.hoverCell.set(c);
    shownPreview = true;
    plugin.commands.run('highlight.set', {
      channel: 'preview',
      target: targetOf([
        [c.i, c.i],
        [c.j, c.j],
      ]),
    });
  });
  const dragFrame = frames(() => {
    const d = dragState;
    if (!d || !pointer) return;
    const c = cellAt(pointer.x, pointer.y);
    pae.drawing.set(boxOf(d.i0, d.j0, c.i, c.j));
  });
  let dragState: { i0: number; j0: number; x: number; y: number } | undefined;
  const boxOf = (i0: number, j0: number, i1: number, j1: number): Box => {
    const rows: Interval = [Math.min(i0, i1), Math.max(i0, i1)];
    const cols: Interval = [Math.min(j0, j1), Math.max(j0, j1)];
    return { rows, cols, mean: meanError(rows, cols) };
  };

  const dist = 4; // the click slop (interaction.md: viewerSpec.interaction.clickSlopPx)
  const body = (
    <div style={outer} data-mock="pae">
      <div style="display: grid; gap: var(--msui-space-2);">
        <div style={gridStyle}>
          <div />
          <div style="display: flex; flex-direction: column; gap: 1px;">
            <div style="display: flex; height: 4px;">
              {Array.from({ length: N }, (_, j) => (
                <div style={`flex: 1; background: ${chainColor(j)};`} />
              ))}
            </div>
            <Show when={pae.strips}>
              {() => (
                <div style="display: flex; height: 4px;" title="Confidence strip">
                  {stripColors.map((c) => (
                    <div style={`flex: 1; background: rgb(${c[0]}, ${c[1]}, ${c[2]});`} />
                  ))}
                </div>
              )}
            </Show>
          </div>
          <div style="display: flex; flex-direction: column; width: 4px;">
            {Array.from({ length: N }, (_, i) => (
              <div style={`flex: 1; background: ${chainColor(i)};`} />
            ))}
          </div>
          <div
            style={plotStyle}
            tabIndex={0}
            aria-label="Predicted aligned error plot"
            ref={(el: HTMLElement) => {
              plot = el;
            }}
            on:pointermove={(ev: Event) => {
              const e = ev as PointerEvent;
              pointer = { x: e.clientX, y: e.clientY };
              if (dragging) dragFrame.request();
              else hoverFrame.request();
            }}
            on:pointerleave={() => {
              if (dragging) return;
              pointer = undefined;
              hoverFrame.request();
            }}
          >
            {image}
            <div style={crossStyle('row')} />
            <div style={crossStyle('col')} />
            <div style={boxStyle}>
              {handles.map((pos) => {
                const [x, y] = pos.split(' ');
                return (
                  <span
                    style={`position: absolute; left: ${x}; top: ${y}; width: 7px; height: 7px; margin: -3.5px; background: ${MARKED}; border-radius: 1px;`}
                  />
                );
              })}
            </div>
          </div>
        </div>
        <div style={label}>{readout}</div>
      </div>
      <div style="display: grid; gap: var(--msui-space-3); align-content: start; min-width: 0;">
        <div style="display: grid; gap: var(--msui-space-1);">
          <div style="height: 8px; border-radius: 2px; background: linear-gradient(to right, rgb(0,83,214), #fff); border: 1px solid var(--msui-line);" />
          <div style={`${label} display: flex; justify-content: space-between;`}>
            <span>0 Å</span>
            <span>Expected position error</span>
            <span>30 Å</span>
          </div>
        </div>
        <Button
          size="sm"
          pressed={pae.strips}
          onClick={() => plugin.commands.run('pae.set-strips', { on: !pae.strips.value })}
        >
          Confidence strips
        </Button>
        <Show when={markBox}>
          {(b) => (
            <div style="display: grid; gap: var(--msui-space-2);" data-mock="mark">
              <strong>
                Rows {addressOf([b.rows])} · columns {addressOf([b.cols])}
              </strong>
              <span style={label}>
                Mean error {b.mean.toFixed(1)} Å over {(b.rows[1] - b.rows[0] + 1) * (b.cols[1] - b.cols[0] + 1)} pairs.
                Both ranges are marked in 3D and in the sequence; your selection is unchanged.
              </span>
              <div style="display: flex; gap: var(--msui-space-2);">
                <Button
                  size="sm"
                  variant="primary"
                  onClick={() => plugin.commands.run('selection.set', { summary: setSummary([b.rows, b.cols]) })}
                >
                  Select these residues
                </Button>
                <Button size="sm" onClick={() => plugin.commands.run('highlight.clear', { owner: 'pae' })}>
                  Clear
                </Button>
              </div>
            </div>
          )}
        </Show>
      </div>
    </div>
  );

  function setSummary(ivs: readonly Interval[]) {
    return summaryOf(ivs);
  }

  drag(plot, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      plot.focus();
      const c = cellAt(e.clientX, e.clientY);
      dragging = true;
      dragState = { i0: c.i, j0: c.j, x: e.clientX, y: e.clientY };
      pointer = { x: e.clientX, y: e.clientY };
      return dragState;
    },
    move: (e) => {
      pointer = { x: e.clientX, y: e.clientY };
      dragFrame.request();
    },
    end: (s, how, e) => {
      dragging = false;
      dragState = undefined;
      const end = e ? { x: e.clientX, y: e.clientY } : { x: s.x, y: s.y };
      pae.drawing.set(undefined);
      if (how !== 'up') return;
      const c = cellAt(end.x, end.y);
      if (Math.hypot(end.x - s.x, end.y - s.y) < dist) {
        // A click selects the pair: an action, so it may replace the selection (selection.previous brings it back).
        plugin.commands.run('selection.set', {
          summary: summaryOf([
            [c.i, c.i],
            [c.j, c.j],
          ]),
        });
        return;
      }
      const box = boxOf(s.i0, s.j0, c.i, c.j);
      const r = plugin.commands.run('highlight.mark', { owner: 'pae', target: targetOf([box.rows, box.cols]) });
      if (r.ok) markBox.set(box);
    },
  });
  // Escape in the plot clears its own mark first (the pane's Escape closes it after).
  on(plot, 'keydown', (e: KeyboardEvent) => {
    if (e.key === 'Escape' && markBox.value) {
      e.stopPropagation();
      plugin.commands.run('highlight.clear', { owner: 'pae' });
    }
  });
  onCleanup(() => {
    // The pane unmounting ends its preview (the channel's clear: "the preview ending").
    if (shownPreview) plugin.commands.run('highlight.clear', { channel: 'preview' });
    pae.hoverCell.set(undefined);
  });
  return body;
}

// --- A second plot, a placeholder ---

export function RamachandranPane() {
  const dots = Array.from({ length: 140 }, (_, k) => {
    const a = Math.abs(Math.sin(k * 12.9898) * 43758.5453) % 1;
    const b = Math.abs(Math.sin(k * 78.233) * 43758.5453) % 1;
    return k % 3 === 0 ? [0.1 + a * 0.25, 0.6 + b * 0.3] : [0.15 + a * 0.2, 0.05 + b * 0.35];
  });
  return (
    <div style="display: grid; gap: var(--msui-space-2); justify-items: start;" data-mock="rama">
      <svg
        viewBox="0 0 100 100"
        style="width: min(100%, 280px); aspect-ratio: 1; border: 1px solid var(--msui-line); background: var(--msui-surface);"
      >
        <line x1="50" y1="0" x2="50" y2="100" stroke="var(--msui-line)" />
        <line x1="0" y1="50" x2="100" y2="50" stroke="var(--msui-line)" />
        {dots.map(([x, y]) => (
          <circle cx={x * 100} cy={y * 100} r="1.6" fill="var(--msui-accent)" opacity="0.7" />
        ))}
      </svg>
      <span style={label}>Placeholder plot: φ against ψ, one point per residue.</span>
    </div>
  );
}

// --- The fake canvas and the sequence strip ---

/** What each channel lights: the canvas draws one highlight (hover over preview), 2D surfaces draw every channel. */
function channels(mock: StageMock) {
  const { plugin, preview, mark } = mock;
  return derive([plugin.models.hover, preview, mark, plugin.models.selection], (hover, pv, mk, sel) => ({
    hover: new Set(residuesOf(hover?.target)),
    preview: new Set(pv),
    mark: new Set(mk),
    selected: new Set(rangesOf(sel).flatMap(([a, b]) => Array.from({ length: b - a + 1 }, (_, k) => a + k))),
  }));
}

const position = (i: number): [number, number] => {
  const c = i < CHAIN_LENGTH ? 0 : 1;
  const k = i % CHAIN_LENGTH;
  const t = k * 0.42;
  return c === 0
    ? [70 + 46 * Math.cos(t) + k * 1.5, 40 + 54 * Math.sin(t) * 0.5 + k * 4.4]
    : [210 + 46 * Math.cos(t + 1) - k * 1.4, 40 + 54 * Math.sin(t + 1) * 0.5 + k * 4.4];
};

export function FakeCanvas(props: { mock: StageMock; box: ReadonlyState<{ w: number; h: number }> }) {
  const { mock } = props;
  const { plugin, hasModel } = mock;
  const lit = channels(mock);
  const hoverAt = (i: number | undefined, surface: string) =>
    plugin.commands.run(
      'hover.set',
      i === undefined ? { target: null } : { surface, label: residueName(i), target: targetOf([[i, i]]) },
    );

  return (
    <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;" data-mock="canvas">
      <div style="display: flex; gap: var(--msui-space-2); align-items: center; padding: var(--msui-space-2); flex-wrap: wrap; padding-right: 88px;">
        <Button size="sm" onClick={() => plugin.commands.run('selection.clear')}>
          Clear selection
        </Button>
        <Button size="sm" onClick={() => plugin.commands.run('selection.previous')}>
          Restore
        </Button>
        <Button size="sm" onClick={() => plugin.commands.run('structure.set-open', { open: !hasModel.value })}>
          {derive(hasModel, (h) => (h ? 'Close structure' : 'Open structure'))}
        </Button>
        <span style={label}>
          {derive([props.box, plugin.models.selection], (b, s) => `canvas ${b.w} × ${b.h} px · selection: ${s.label}`)}
        </span>
      </div>
      <Show
        when={hasModel}
        fallback={() => (
          <div style="flex: 1; display: grid; place-items: center; color: var(--msui-text-muted);">No structure</div>
        )}
      >
        {() => (
          <svg viewBox="0 0 280 230" preserveAspectRatio="xMidYMid meet" style="flex: 1; min-height: 0; width: 100%;">
            {Array.from({ length: N }, (_, i) => {
              const [x, y] = position(i);
              const fill = derive(lit, (l) => (l.selected.has(i) ? SELECTED : chainColor(i)));
              // One highlight mark in 3D: hover over preview over marks (the engine has one).
              const stroke = derive(lit, (l) =>
                l.hover.size
                  ? l.hover.has(i)
                    ? HIGHLIGHT
                    : 'none'
                  : l.preview.size
                    ? l.preview.has(i)
                      ? HIGHLIGHT
                      : l.mark.has(i)
                        ? MARKED
                        : 'none'
                    : l.mark.has(i)
                      ? MARKED
                      : 'none',
              );
              const r = derive(lit, (l) => (l.hover.has(i) || l.preview.has(i) ? 6.5 : 4.5));
              return (
                <circle
                  cx={x}
                  cy={y}
                  r={r}
                  fill={fill}
                  stroke={stroke}
                  stroke-width="2.5"
                  on:pointerenter={() => hoverAt(i, 'canvas')}
                  on:pointerleave={() => hoverAt(undefined, 'canvas')}
                />
              );
            })}
          </svg>
        )}
      </Show>
      <SequenceStrip mock={mock} lit={lit} hoverAt={hoverAt} />
    </div>
  );
}

function SequenceStrip(props: {
  mock: StageMock;
  lit: ReturnType<typeof channels>;
  hoverAt: (i: number | undefined, surface: string) => unknown;
}) {
  const { lit } = props;
  return (
    <div style="padding: var(--msui-space-2); display: grid; gap: var(--msui-space-1);" data-mock="strip">
      <div style="display: flex; gap: 1px;">
        {Array.from({ length: N }, (_, i) => {
          const style = derive(lit, (l) => {
            // Every channel on its own cue: hover fills, preview underlines, marks.pae outlines, selection tops.
            const bg = l.hover.has(i) ? HIGHLIGHT : l.selected.has(i) ? SELECTED : chainColor(i);
            const under = l.preview.has(i) ? `inset 0 -3px 0 ${HIGHLIGHT}` : 'none';
            const ring = l.mark.has(i) ? `inset 0 0 0 2px ${MARKED}` : 'none';
            return `flex: 1; height: 18px; min-width: 0; background: ${bg}; opacity: ${l.hover.has(i) ? 1 : 0.85}; box-shadow: ${l.mark.has(i) ? ring : under}; margin-left: ${i === CHAIN_LENGTH ? 6 : 0}px; ${l.preview.has(i) && l.mark.has(i) ? `box-shadow: ${ring}, ${under};` : ''}`;
          });
          return (
            <div
              style={style}
              title={residueName(i)}
              on:pointerenter={() => props.hoverAt(i, 'sequence')}
              on:pointerleave={() => props.hoverAt(undefined, 'sequence')}
            />
          );
        })}
      </div>
      <span style={label}>
        Sequence: magenta fill hover · underline preview · yellow ring marks.pae · green selection
      </span>
    </div>
  );
}
