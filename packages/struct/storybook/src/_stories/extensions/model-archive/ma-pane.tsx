/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane "Predicted aligned error" (the extension's view in the place "Stage pane"): the structure picker when
// several, the heat map with its chain bands and confidence strips, the crosshair, a click selecting the pair, a
// dragged box marking both ranges (the rest dimmed) with its mean error and Clear; the empty state with its Fetch.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Caption } from '@molstar/ui/components/caption/caption';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { drag, frames, observeResize, on, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewFooter, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import {
  boxMean,
  chainColor,
  HOVER,
  type MaStructure,
  MARKED,
  PaeHigh,
  PaeLow,
  PlddtBands,
  paeRgba,
  plddtColor,
  rangeLabel,
  residueName,
  targetOf,
} from './ma-data.js';
import type { MaMock, PaeBox, Range } from './ma-model.js';

const clamp = (v: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, v));

/** The pane's body: the picker when several, then the shown structure's plot, its empty state or its fetch. */
export function PaePane(props: { mock: MaMock }) {
  const { mock } = props;
  const { plugin } = mock;
  const box = new State({ w: 0, h: 0 });
  let el!: HTMLElement;
  const several = mock.structures.length > 1;
  const picker = several
    ? new ParamsFormModel(
        {
          structure: PD.Select(
            mock.shown.value,
            mock.structures.map((s) => [s.id, s.label] as [string, string]),
          ),
        },
        { structure: mock.shown.value },
        { onChange: (v) => plugin.commands.run('pae.show', { structure: v.structure }) },
      )
    : undefined;
  if (picker) watch([mock.shown], () => picker.load({ structure: mock.shown.value }));
  const body = (
    <div
      ref={(e: HTMLElement) => {
        el = e;
      }}
      style="min-width: 0;"
    >
      <ViewStack>
        {picker ? <ParamsForm form={picker} /> : null}
        <Show when={mock.shown}>
          {(id) => {
            const s = mock.structure(id)!;
            return (
              <Show when={mock.pae(id)}>
                {(st) =>
                  st === 'loaded' ? (
                    <PaePlot mock={mock} s={s} box={box} />
                  ) : st === 'fetchable' ? (
                    <ViewEmpty
                      action={
                        <Button
                          variant="primary"
                          icon={<Icon name="download" />}
                          onClick={() => plugin.commands.run('pae.fetch', { structure: s.id })}
                        >
                          Fetch PAE (AlphaFold DB)
                        </Button>
                      }
                    >
                      {`${s.label} has no PAE loaded. AlphaFold DB has one for it.`}
                    </ViewEmpty>
                  ) : (
                    <div class="msui-list">
                      <ViewRow icon="loader-circle" label="Fetching the PAE from AlphaFold DB…" />
                    </div>
                  )
                }
              </Show>
            );
          }}
        </Show>
      </ViewStack>
    </div>
  );
  // The column's width and the body's height: the plot is square, the width capped by the height.
  const bodyOf = () => el.closest('[data-view-body]') ?? el;
  const measure = () => box.set({ w: Math.round(el.clientWidth), h: Math.round(bodyOf().clientHeight) });
  observeResize(el, measure);
  const bodyObserver = observeResize(undefined, measure);
  queueMicrotask(() => {
    measure();
    bodyObserver?.observe(bodyOf());
  });
  return body;
}

/** A strip of data colors along an axis, one cell per residue. */
function Strip(props: { colors: readonly string[]; vertical?: ReadonlyState<number>; shown?: ReadonlyState<boolean> }) {
  const n = props.colors.length;
  const v = props.vertical;
  const shown = props.shown ?? new State(true);
  return (
    <svg
      viewBox={v ? `0 0 1 ${n}` : `0 0 ${n} 1`}
      preserveAspectRatio="none"
      // A vertical strip is the plot's height (its viewBox would make it as tall as it is wide otherwise).
      // Hidden, a strip keeps its place: toggling the strips moves nothing.
      style={derive([v ?? new State(0), shown], (px, on) =>
        v
          ? `width: 4px; height: ${px}px; display: block; visibility: ${on ? 'visible' : 'hidden'};`
          : `width: 100%; height: 4px; display: block; visibility: ${on ? 'visible' : 'hidden'};`,
      )}
      aria-hidden="true"
    >
      {props.colors.map((c, k) => (
        <rect x={v ? 0 : k} y={v ? k : 0} width={1} height={1} fill={c} />
      ))}
    </svg>
  );
}

function PaePlot(props: { mock: MaMock; s: MaStructure; box: ReadonlyState<{ w: number; h: number }> }) {
  const { mock, s } = props;
  const { plugin } = mock;
  const N = s.n;

  // The map as an image (EC-225): one canvas, one pixel a cell, scaled by CSS.
  const image = document.createElement('canvas');
  image.width = N;
  image.height = N;
  image.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; image-rendering: pixelated;';
  const g = image.getContext('2d');
  if (g) {
    const data = g.createImageData(N, N);
    for (let k = 0; k < N * N; k++) data.data.set([...paeRgba(s.pae[k], s.paeMax), 255], k * 4);
    g.putImageData(data, 0, 0);
  }
  const chains = Array.from({ length: N }, (_, i) => chainColor(s, i));
  const confidence = Array.from(s.plddt, (v) => plddtColor(v));

  // The width less the two strips and their gaps (12) and the block's inset each side (`.msui-block`, 2 × 8).
  const side = derive(props.box, (b) => clamp(Math.min(b.w - 12 - 16, b.h - 220), 140, 640));
  const grid = derive(
    side,
    (px) => `display: grid; grid-template-columns: 4px 4px ${px}px; gap: 2px; width: max-content;`,
  );
  const plotStyle = derive(
    side,
    (px) => `position: relative; width: ${px}px; height: ${px}px; touch-action: none; cursor: crosshair;`,
  );

  // The crosshair: the plot's own pointer, else a residue another surface hovers (one hover target), else a residue the
  // pane was asked to show (the atom menu's "Show in PAE").
  const cross = derive([mock.hoverCell, mock.hovered, mock.pinned], (cell, hovered, pinned) => {
    if (cell) return cell;
    for (const k of hovered) {
      if (!k.startsWith(`${s.id}:`)) continue;
      const i = Number(k.slice(s.id.length + 1));
      return { i, j: i };
    }
    return pinned === undefined ? undefined : { i: pinned, j: pinned };
  });
  const shown = (on: boolean) => (on ? 'visible' : 'hidden');
  const shownBox = derive([mock.drawing, mock.box], (d, b) => {
    const x = d ?? b;
    return x && x.structure === s.id ? x : undefined;
  });
  const dim = derive(shownBox, (b) =>
    b
      ? `M0 0H${N}V${N}H0Z M${b.cols[0]} ${b.rows[0]}h${b.cols[1] - b.cols[0] + 1}v${b.rows[1] - b.rows[0] + 1}h${-(b.cols[1] - b.cols[0] + 1)}Z`
      : '',
  );
  const readout = derive(cross, (c) =>
    c
      ? `${residueName(s, c.i)} · ${residueName(s, c.j)} · ${s.pae[c.i * N + c.j].toFixed(1)} Å`
      : 'Point at a cell; drag a box to compare two ranges.',
  );

  let plot!: HTMLElement;
  const cellAt = (x: number, y: number) => {
    const r = plot.getBoundingClientRect();
    const cl = (v: number) => clamp(Math.floor(v * N), 0, N - 1);
    return { i: cl((y - r.top) / r.height), j: cl((x - r.left) / r.width) };
  };
  const boxOf = (i0: number, j0: number, i1: number, j1: number): PaeBox => {
    const rows: Range = [Math.min(i0, i1), Math.max(i0, i1)];
    const cols: Range = [Math.min(j0, j1), Math.max(j0, j1)];
    return { structure: s.id, rows, cols, mean: boxMean(s, rows, cols) };
  };

  // Pointer events once a frame (EC-225); the channel written only when its cell changes.
  let pointer: { x: number; y: number } | undefined;
  let dragging = false;
  let previewing = false;
  let start: { i: number; j: number; x: number; y: number } | undefined;
  const hoverFrame = frames(() => {
    if (dragging) return;
    if (!pointer) {
      mock.hoverCell.set(undefined);
      if (previewing) {
        previewing = false;
        plugin.commands.run('highlight.clear', { channel: 'preview' });
      }
      return;
    }
    const c = cellAt(pointer.x, pointer.y);
    const cur = mock.hoverCell.value;
    if (cur && cur.i === c.i && cur.j === c.j) return;
    mock.hoverCell.set(c);
    mock.pinned.set(undefined);
    previewing = true;
    plugin.commands.run('highlight.set', {
      channel: 'preview',
      target: targetOf(s, [
        [c.i, c.i],
        [c.j, c.j],
      ]),
    });
  });
  const dragFrame = frames(() => {
    if (!start || !pointer) return;
    const c = cellAt(pointer.x, pointer.y);
    mock.drawing.set(boxOf(start.i, start.j, c.i, c.j));
  });

  const slop = 4; // the click slop (interaction.md: viewerSpec.interaction.clickSlopPx)
  const view = (
    <>
      <div class="msui-block">
        <Caption label="Pair" value={readout} />
      </div>
      <div class="msui-block">
        <div style={grid}>
          <span />
          <span />
          <div style="display: grid; gap: 2px;">
            <Strip colors={chains} />
            <Strip colors={confidence} shown={mock.strips} />
          </div>
          <Strip colors={chains} vertical={side} />
          <Strip colors={confidence} vertical={side} shown={mock.strips} />
          <div
            style={plotStyle}
            tabIndex={0}
            aria-label={`Predicted aligned error of ${s.label}`}
            ref={(e: HTMLElement) => {
              plot = e;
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
                fill={HOVER}
                fill-opacity="0.45"
              />
              <rect
                y={0}
                height={N}
                width={1}
                x={derive(cross, (c) => c?.j ?? 0)}
                visibility={derive(cross, (c) => shown(!!c))}
                fill={HOVER}
                fill-opacity="0.45"
              />
              <path d={dim} fill-rule="evenodd" fill="#000000" fill-opacity="0.45" />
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
            </svg>
          </div>
        </div>
      </div>
      <div class="msui-block">
        <Legend
          ramps={[
            {
              stops: [
                { t: 0, color: PaeLow },
                { t: 1, color: PaeHigh },
              ],
              lo: '0 Å',
              hi: `${s.paeMax} Å`,
              caption: 'Expected position error',
            },
          ]}
        />
      </div>
      <div class="msui-block">
        <Button
          size="sm"
          icon={<Icon name="layers" />}
          pressed={mock.strips}
          title="Show each residue's pLDDT along the axes"
          onClick={() => plugin.commands.run('pae.set-strips', { on: !mock.strips.value })}
        >
          Confidence strips
        </Button>
      </div>
      <Show when={mock.strips}>
        {() => (
          <div class="msui-block">
            <Legend items={PlddtBands.map((b) => ({ label: `${b.label} ${b.range}`, color: b.color }))} />
          </div>
        )}
      </Show>
      <Show when={derive(mock.box, (b) => (b?.structure === s.id ? b : undefined))}>
        {(b) => (
          <>
            <div class="msui-list" data-mock="box">
              <ViewRow plain label="Aligned" description={rangeLabel(s, b.rows[0], b.rows[1])} />
              <ViewRow plain label="Scored" description={rangeLabel(s, b.cols[0], b.cols[1])} />
              <ViewRow plain label="Mean error" description={`${b.mean.toFixed(1)} Å`} />
            </div>
            <ViewFooter>
              <ActionFooter label="Clear" onApply={() => plugin.commands.run('highlight.clear', { owner: 'pae' })} />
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
      start = { i: c.i, j: c.j, x: e.clientX, y: e.clientY };
      pointer = { x: e.clientX, y: e.clientY };
      return start;
    },
    move: (e) => {
      pointer = { x: e.clientX, y: e.clientY };
      dragFrame.request();
    },
    end: (st, how, e) => {
      dragging = false;
      start = undefined;
      mock.drawing.set(undefined);
      if (how !== 'up') return;
      const end = e ? { x: e.clientX, y: e.clientY } : { x: st.x, y: st.y };
      const c = cellAt(end.x, end.y);
      if (Math.hypot(end.x - st.x, end.y - st.y) < slop) {
        // A click selects the pair: an action, so it replaces the selection (selection.previous brings it back).
        plugin.commands.run('selection.set', {
          summary: mock.summaryOf(s, [
            [c.i, c.i],
            [c.j, c.j],
          ]),
        });
        return;
      }
      const b = boxOf(st.i, st.j, c.i, c.j);
      const r = plugin.commands.run('highlight.mark', { owner: 'pae', target: targetOf(s, [b.rows, b.cols]) });
      if (r.ok) mock.box.set(b);
    },
  });
  // Escape in the plot clears its box first.
  on(plot, 'keydown', (e: KeyboardEvent) => {
    if (e.key === 'Escape' && mock.box.value) {
      e.stopPropagation();
      plugin.commands.run('highlight.clear', { owner: 'pae' });
    }
  });
  onCleanup(() => {
    if (previewing) plugin.commands.run('highlight.clear', { channel: 'preview' });
    mock.hoverCell.set(undefined);
  });
  return view;
}
