/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane mock's views, on `@molstar/ui`'s shell: the pane is a view whose home is a card (in the rightmost
// panel's place, with Back to the panel) that pops out into a window over the canvas (movable, resizable, kept inside
// the stage by the shell) and docks back; a sheet when compact. The PAE plot and a Ramachandran placeholder are its
// plots, a fake canvas with a sequence band lights the channels. Crude on purpose: nothing here is the built view.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Caption } from '@molstar/ui/components/caption/caption';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import type { ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { type Child, domView, drag, effect, frames, observeResize, on, onCleanup, Show } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { ViewEmpty, ViewError, ViewFooter, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { GlassEmptyMark } from '@molstar/ui/stage/glass-empty-mark';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StageToolbar } from '@molstar/ui/stage/toolbar';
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

// Data colors: chains, the channels' cues, the error scale.
const chainColor = (i: number) => (chainOf(i) === 'A' ? '#4f8cff' : '#f2a03d');
const HIGHLIGHT = '#ff4fd8';
const SELECTED = '#38c172';
const MARKED = '#ffd23f';
const SCALE_LOW = '#0053d6';
const SCALE_HIGH = '#ffffff';

const clamp = (v: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, v));
const hex = (c: readonly [number, number, number]) => `#${c.map((v) => v.toString(16).padStart(2, '0')).join('')}`;

// --- The stage pane in the shell ---

export interface PaneDef {
  id: string;
  title: string;
  icon: IconName;
  view(box: ReadonlyState<{ w: number; h: number }>): Child;
}

export interface StagePaneMockOptions {
  width: number;
  height: number;
  /** Where the pane starts: in the panel's place, floating over the canvas, or closed. */
  start: 'panel' | 'floating' | 'closed';
}

/** The viewer's shell around a fake canvas, with the stage pane (extensions.md, place "Stage pane"). */
export function StagePaneMock(props: { mock: StageMock; options: StagePaneMockOptions; ramachandran: boolean }) {
  const { mock, options } = props;
  const { plugin, active, hasModel, mark, preview } = mock;
  const shell = new ShellModel({ compactWidth: viewerSpec.compactBelowPx });
  const stage = new StageModel({ empty: false });
  onCleanup(() => stage.dispose());
  let root!: HTMLElement;

  const panes: PaneDef[] = [
    {
      id: 'pae',
      title: 'Predicted aligned error',
      icon: 'layout-grid',
      view: (box) => <PaePane mock={mock} box={box} />,
    },
    ...(props.ramachandran
      ? [{ id: 'rama', title: 'Ramachandran', icon: 'chart-gantt' as IconName, view: () => <RamachandranPane /> }]
      : []),
  ];
  const several = panes.length > 1;
  const activeTitle = derive(active, (id) => panes.find((p) => p.id === id)?.title ?? panes[0].title);

  // Where the pane is: the card (in the panel's place, a sheet when compact) or a window over the canvas.
  const paneOpen = derive([shell.layout, shell.card], (l, c) => !!findView(l, 'stage-pane') || c?.ref === 'stage-pane');

  // gap: commands.md names no stage-pane commands: one per person action (open, show, close, pop out, dock).
  const ok = { ok: true as const, changed: true };
  plugin.register('stage-pane.open', (a: { id: string }) => {
    active.set(a.id);
    shell.show('stage-pane');
    return ok;
  });
  plugin.register('stage-pane.show', (a: { id: string }) => {
    active.set(a.id);
    return ok;
  });
  plugin.register('stage-pane.close', () => {
    shell.close('stage-pane');
    return ok;
  });
  plugin.register('stage-pane.pop-out', () => {
    // At `viewerSpec.stagePane.floating`: its size, the stage's top right, `inset` in (the shell keeps it inside).
    const f = viewerSpec.stagePane.floating;
    const area = root?.querySelector('[data-msui-stage-canvas]')?.getBoundingClientRect();
    shell.close('stage-pane');
    shell.show('stage-pane', {
      target: {
        kind: 'float',
        rect: {
          x: Math.max(0, (area?.width ?? 900) - f.width - f.inset),
          y: f.inset,
          width: f.width,
          height: f.height,
        },
      },
    });
    return ok;
  });
  plugin.register('stage-pane.dock', () => {
    shell.close('stage-pane');
    shell.show('stage-pane');
    return ok;
  });
  // A mark without its plot is a puzzle: the pane closing (any way: its ✕, Escape, a structure closing) ends it and the preview.
  const watchOpen = paneOpen.subscribe((open) => {
    if (open) return;
    if (mark.value.length) plugin.commands.run('highlight.clear', { owner: 'pae' });
    if (preview.value.length) plugin.commands.run('highlight.clear', { channel: 'preview' });
  });
  onCleanup(() => watchOpen.unsubscribe());
  effect(hasModel, (has) => {
    stage.setEmpty(!has);
    if (!has) shell.close('stage-pane');
  });

  const views: ShellViewDef[] = [
    {
      id: 'selection',
      title: 'Selection',
      icon: 'mouse-pointer-click',
      order: 1,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <div class="msui-list">
            <ViewRow
              icon="mouse-pointer-click"
              label={derive(plugin.models.selection, (s) => s.label)}
              description={derive(plugin.models.selection, (s) => (s.empty ? '' : 'AF-P12345'))}
            />
          </div>
          <ViewEmpty>The rightmost panel: the stage pane opens in its place, Back returns here.</ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'stage-pane',
      title: several ? 'Plots' : panes[0].title,
      icon: 'layout-grid',
      kind: several ? activeTitle : undefined,
      home: 'card',
      // A press on the canvas (a hover, a selection) must not close the pane.
      persistent: true,
      visible: hasModel,
      size: { width: viewerSpec.stagePane.floating.width, height: viewerSpec.stagePane.floating.height },
      minSize: { width: 280, height: 240 },
      actions: domView(({ ctx }) => (
        <>
          <Show when={derive(ctx.shell.mode, (m) => ctx.placement === 'card' && m !== 'compact')}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="app-window" />}
                title="Pop out over the canvas"
                onClick={() => plugin.commands.run('stage-pane.pop-out')}
              />
            )}
          </Show>
          <Show when={ctx.placement === 'window'}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="panel-right" />}
                title="Dock in the panel’s place"
                onClick={() => plugin.commands.run('stage-pane.dock')}
              />
            )}
          </Show>
          <Show when={ctx.placement !== 'window'}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-left" />}
                title="Back to the panel"
                onClick={() => plugin.commands.run('stage-pane.close')}
              />
            )}
          </Show>
        </>
      )),
      render: domView(() => <PaneBody mock={mock} panes={panes} />),
    },
  ];
  shell.registerViews(views);

  shell.show('selection');
  if (options.start === 'panel') plugin.commands.run('stage-pane.open', { id: 'pae' });
  if (options.start === 'floating') {
    // After the first layout: the window is placed against the measured stage.
    requestAnimationFrame(() => {
      active.set('pae');
      plugin.commands.run('stage-pane.pop-out');
    });
  }

  const toolbar: ToolbarGroup[] = [
    {
      id: 'plots',
      label: 'Plots',
      items: panes.map((p) => {
        const pressed = derive([paneOpen, active], (open, id) => open && id === p.id);
        return {
          id: p.id,
          icon: p.icon,
          title: p.title,
          pressed,
          visible: hasModel,
          run: () => plugin.commands.run(pressed.value ? 'stage-pane.close' : 'stage-pane.open', { id: p.id }),
        };
      }),
    },
  ];

  const cues = [
    { label: 'Hover', color: HIGHLIGHT },
    { label: 'Preview', color: HIGHLIGHT, glyph: 'line' as const },
    { label: 'Plot mark', color: MARKED },
    { label: 'Selection', color: SELECTED },
  ];

  return (
    <div
      ref={(el: HTMLElement) => {
        root = el;
      }}
      style={`width: ${options.width}px; height: ${options.height}px; display: flex;`}
    >
      <ShellView
        shell={shell}
        main={(m) => (
          <Stage
            model={stage}
            emptyMark={GlassEmptyMark}
            canvas={<FakeCanvas mock={mock} />}
            top={<SequenceBand mock={mock} />}
            lead={<CanvasTools mock={mock} />}
            chips={<Legend items={cues} />}
            corner={<StageToolbar groups={toolbar} stage={stage} />}
            insets={m.pane.insets}
          />
        )}
      />
    </div>
  );
}

/** The pane's body: the plots' tabs when several, the active plot. */
function PaneBody(props: { mock: StageMock; panes: readonly PaneDef[] }) {
  const { mock, panes } = props;
  const { plugin, active } = mock;
  const box = new State({ w: 0, h: 0 });
  let el!: HTMLElement;
  const current = derive(active, (id) => panes.find((p) => p.id === id) ?? panes[0]);
  const body = (
    <div
      ref={(e: HTMLElement) => {
        el = e;
      }}
      style="min-width: 0;"
    >
      <ViewStack>
        <Show when={panes.length > 1}>
          {() => (
            <div class="msui-block">
              <Segmented
                options={panes.map((p) => ({ value: p.id, label: p.title, icon: p.icon }))}
                value={derive(current, (p) => p.id)}
                onChange={(id) => plugin.commands.run('stage-pane.show', { id })}
                aria-label="Plot"
              />
            </div>
          )}
        </Show>
        <Show when={current}>{(p) => p.view(box)}</Show>
      </ViewStack>
    </div>
  );
  // The column's width and the height the view's body has (the plot is square: the width, capped by the height).
  const bodyOf = () => el.closest('[data-view-body]') ?? el;
  const measure = () => box.set({ w: Math.round(el.clientWidth), h: Math.round(bodyOf().clientHeight) });
  observeResize(el, measure);
  const bodyObserver = new ResizeObserver(measure);
  onCleanup(() => bodyObserver.disconnect());
  queueMicrotask(() => {
    measure();
    bodyObserver.observe(bodyOf());
  });
  return body;
}

// --- The PAE plot ---

const noPaeSelect = (mock: StageMock) => mock.plugin.commands.run('pae.fetch');

export function PaePane(props: { mock: StageMock; box: ReadonlyState<{ w: number; h: number }> }) {
  const { mock, box } = props;
  const { pae } = mock;
  return (
    <Show when={pae.status}>
      {(status) => {
        if (status === 'loaded') return <PaePlot mock={mock} box={box} />;
        if (status === 'fetchable') {
          return (
            <ViewEmpty
              action={
                <Button variant="primary" onClick={() => noPaeSelect(mock)}>
                  Fetch PAE (AlphaFold DB)
                </Button>
              }
            >
              This model has no predicted aligned error loaded. AlphaFold DB has one for it.
            </ViewEmpty>
          );
        }
        if (status === 'fetching') {
          return (
            <div class="msui-list">
              <ViewRow icon="refresh-cw" label="Fetching PAE from AlphaFold DB…" />
            </div>
          );
        }
        return (
          <ViewError
            action={
              <Button size="sm" onClick={() => noPaeSelect(mock)}>
                Try again
              </Button>
            }
          >
            Could not fetch PAE: AlphaFold DB did not answer. Check the connection and try again.
          </ViewError>
        );
      }}
    </Show>
  );
}

/** A strip of data colors, one cell per residue (`vertical`: down the plot's left edge). */
function Bar(props: { colors: readonly string[]; vertical?: boolean }) {
  const v = props.vertical;
  return (
    <svg
      viewBox={v ? `0 0 1 ${N}` : `0 0 ${N} 1`}
      preserveAspectRatio="none"
      style={v ? 'width: 4px; height: 100%; display: block;' : 'width: 100%; height: 4px; display: block;'}
    >
      {props.colors.map((c, k) => (
        <rect x={v ? 0 : k} y={v ? k : 0} width={v ? 1 : 1} height={1} fill={c} />
      ))}
    </svg>
  );
}

function PaePlot(props: { mock: StageMock; box: ReadonlyState<{ w: number; h: number }> }) {
  const { mock, box } = props;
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
  const confidence = Array.from({ length: N }, (_, j) => {
    let sum = 0;
    for (let i = 0; i < N; i++) sum += m[i * N + j];
    return hex(errorColor(sum / N));
  });
  const chains = Array.from({ length: N }, (_, i) => chainColor(i));

  // The width less the bar and its gap (6) and the block's inset each side (`.msui-block`, 2 × 8).
  const side = derive(box, (b) => clamp(Math.min(b.w - 6 - 16, b.h - 190), 140, 640));
  const frame = derive(side, (s) => `display: grid; grid-template-columns: 4px ${s}px; gap: 2px; width: max-content;`);
  const plotStyle = derive(
    side,
    (s) => `position: relative; width: ${s}px; height: ${s}px; touch-action: none; cursor: crosshair;`,
  );

  const cross = derive([pae.hoverCell, plugin.models.hover], (cell, hover) => {
    if (cell) return cell;
    // Another surface's hover (the canvas, the sequence band): one hover target for every 2D surface.
    const r = residuesOf(hover?.target)[0];
    return r === undefined ? undefined : { i: r, j: r };
  });
  const shown = (on_: boolean) => (on_ ? 'visible' : 'hidden');
  const shownBox = derive([pae.drawing, markBox], (d, mk) => d ?? mk);
  // The dimmed outside of the dragged box: the plot's square with the box cut out.
  const dim = derive(shownBox, (b) =>
    b
      ? `M0 0H${N}V${N}H0Z M${b.cols[0]} ${b.rows[0]}h${b.cols[1] - b.cols[0] + 1}v${b.rows[1] - b.rows[0] + 1}h${-(b.cols[1] - b.cols[0] + 1)}Z`
      : '',
  );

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
  const boxOf = (i0: number, j0: number, i1: number, j1: number): Box => {
    const rows: Interval = [Math.min(i0, i1), Math.max(i0, i1)];
    const cols: Interval = [Math.min(j0, j1), Math.max(j0, j1)];
    return { rows, cols, mean: meanError(rows, cols) };
  };

  // Pointer events once a frame (EC-225): the move stores the latest position, the frame reads it.
  let pointer: { x: number; y: number } | undefined;
  let dragging = false;
  let shownPreview = false;
  let dragState: { i0: number; j0: number; x: number; y: number } | undefined;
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

  const dist = 4; // the click slop (interaction.md: viewerSpec.interaction.clickSlopPx)
  const handles = [
    [0, 0],
    [1, 0],
    [0, 1],
    [1, 1],
  ];
  const body = (
    <>
      <div class="msui-block">
        <Caption label="Pair" value={readout} />
      </div>
      <div class="msui-block">
        <div style={frame}>
          <div />
          <div style="display: grid; gap: 1px;">
            <Bar colors={chains} />
            <Show when={pae.strips}>{() => <Bar colors={confidence} />}</Show>
          </div>
          <Bar colors={chains} vertical />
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
            <svg
              viewBox={`0 0 ${N} ${N}`}
              preserveAspectRatio="none"
              style="position: absolute; inset: 0; width: 100%; height: 100%; pointer-events: none;"
            >
              <rect
                x={0}
                width={N}
                height={1}
                y={derive(cross, (c) => c?.i ?? 0)}
                visibility={derive(cross, (c) => shown(!!c))}
                fill={HIGHLIGHT}
                fill-opacity="0.35"
              />
              <rect
                y={0}
                height={N}
                width={1}
                x={derive(cross, (c) => c?.j ?? 0)}
                visibility={derive(cross, (c) => shown(!!c))}
                fill={HIGHLIGHT}
                fill-opacity="0.35"
              />
              <path d={dim} fill-rule="evenodd" fill="#000000" fill-opacity="0.38" />
              <rect
                x={derive(shownBox, (b) => b?.cols[0] ?? 0)}
                y={derive(shownBox, (b) => b?.rows[0] ?? 0)}
                width={derive(shownBox, (b) => (b ? b.cols[1] - b.cols[0] + 1 : 0))}
                height={derive(shownBox, (b) => (b ? b.rows[1] - b.rows[0] + 1 : 0))}
                visibility={derive(shownBox, (b) => shown(!!b))}
                fill="none"
                stroke={MARKED}
                stroke-width="1.5"
                vector-effect="non-scaling-stroke"
              />
              {handles.map(([hx, hy]) => (
                <rect
                  width={1.2}
                  height={1.2}
                  x={derive(shownBox, (b) => (b ? (hx ? b.cols[1] + 1 : b.cols[0]) - 0.6 : 0))}
                  y={derive(shownBox, (b) => (b ? (hy ? b.rows[1] + 1 : b.rows[0]) - 0.6 : 0))}
                  visibility={derive(shownBox, (b) => shown(!!b))}
                  fill={MARKED}
                />
              ))}
            </svg>
          </div>
        </div>
      </div>
      <div class="msui-block">
        <Legend
          ramps={[
            {
              stops: [
                { t: 0, color: SCALE_LOW },
                { t: 1, color: SCALE_HIGH },
              ],
              lo: '0 Å',
              hi: '30 Å',
              caption: 'Expected position error',
            },
          ]}
        />
      </div>
      <div class="msui-block">
        <Button
          size="sm"
          icon={<Icon name="layers" />}
          pressed={pae.strips}
          onClick={() => plugin.commands.run('pae.set-strips', { on: !pae.strips.value })}
        >
          Confidence strips
        </Button>
      </div>
      <Show when={markBox}>
        {(b) => (
          <>
            <div class="msui-list" data-mock="mark">
              <ViewRow icon="crop" label={`Rows ${addressOf([b.rows])}`} description={`${b.mean.toFixed(1)} Å mean`} />
              <ViewRow icon="crop" label={`Columns ${addressOf([b.cols])}`} />
              <ViewRow icon="info" label="Your selection is unchanged" description="marked in 3D" />
            </div>
            <ViewFooter>
              <ActionFooter
                label="Select these residues"
                onApply={() => plugin.commands.run('selection.set', { summary: summaryOf([b.rows, b.cols]) })}
                secondary={{ label: 'Clear', onClick: () => plugin.commands.run('highlight.clear', { owner: 'pae' }) }}
              />
            </ViewFooter>
          </>
        )}
      </Show>
    </>
  );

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
    <>
      <div class="msui-block">
        <Caption label="Placeholder" value="φ against ψ, one point per residue" />
      </div>
      <div class="msui-block">
        <svg viewBox="0 0 100 100" style="display: block; width: 100%; aspect-ratio: 1;" data-mock="rama">
          <line x1="50" y1="0" x2="50" y2="100" stroke="currentColor" stroke-opacity="0.3" />
          <line x1="0" y1="50" x2="100" y2="50" stroke="currentColor" stroke-opacity="0.3" />
          {dots.map(([x, y]) => (
            <circle cx={x * 100} cy={y * 100} r="1.6" fill="currentColor" opacity="0.6" />
          ))}
        </svg>
      </div>
    </>
  );
}

// --- The fake canvas, its tools and the sequence band ---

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

const hoverAt = (mock: StageMock, i: number | undefined, surface: string) =>
  mock.plugin.commands.run(
    'hover.set',
    i === undefined ? { target: null } : { surface, label: residueName(i), target: targetOf([[i, i]]) },
  );

function FakeCanvas(props: { mock: StageMock }) {
  const { mock } = props;
  const lit = channels(mock);
  return (
    <svg
      viewBox="0 0 280 230"
      preserveAspectRatio="xMidYMid meet"
      style="position: absolute; inset: 0; width: 100%; height: 100%;"
      data-msui-stage-canvas=""
      data-mock="canvas"
    >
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
            on:pointerenter={() => hoverAt(mock, i, 'canvas')}
            on:pointerleave={() => hoverAt(mock, undefined, 'canvas')}
          />
        );
      })}
    </svg>
  );
}

/** The mock's own tools over the canvas (not the design): the actions the stories play with. */
function CanvasTools(props: { mock: StageMock }) {
  const { plugin, hasModel } = props.mock;
  return (
    <ViewToolbar label="Mock tools">
      <Button size="sm" onClick={() => plugin.commands.run('selection.clear')}>
        Clear selection
      </Button>
      <Button size="sm" onClick={() => plugin.commands.run('selection.previous')}>
        Restore
      </Button>
      <Button size="sm" onClick={() => plugin.commands.run('structure.set-open', { open: !hasModel.value })}>
        {derive(hasModel, (h) => (h ? 'Close structure' : 'Open structure'))}
      </Button>
    </ViewToolbar>
  );
}

/** The sequence band: a cue per channel (hover fills, preview underlines, the plot's mark outlines, selection greens). */
function SequenceBand(props: { mock: StageMock }) {
  const { mock } = props;
  const lit = channels(mock);
  const x = (i: number) => i + (i >= CHAIN_LENGTH ? 1 : 0);
  return (
    <svg
      viewBox={`0 0 ${N + 1} 6`}
      preserveAspectRatio="none"
      style="width: 100%; height: 28px; display: block;"
      data-mock="strip"
      data-msui-hover-source=""
    >
      {Array.from({ length: N }, (_, i) => (
        <g
          on:pointerenter={() => hoverAt(mock, i, 'sequence')}
          on:pointerleave={() => hoverAt(mock, undefined, 'sequence')}
        >
          <rect
            x={x(i) + 0.05}
            y={0}
            width={0.9}
            height={4}
            fill={derive(lit, (l) => (l.hover.has(i) ? HIGHLIGHT : l.selected.has(i) ? SELECTED : chainColor(i)))}
          />
          <rect
            x={x(i) + 0.05}
            y={0}
            width={0.9}
            height={4}
            fill="none"
            stroke={MARKED}
            stroke-width="2"
            vector-effect="non-scaling-stroke"
            visibility={derive(lit, (l) => (l.mark.has(i) ? 'visible' : 'hidden'))}
          />
          <rect
            x={x(i) + 0.05}
            y={4.3}
            width={0.9}
            height={1.4}
            fill={HIGHLIGHT}
            visibility={derive(lit, (l) => (l.preview.has(i) ? 'visible' : 'hidden'))}
          />
        </g>
      ))}
    </svg>
  );
}
