/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../components/button/button.js';
import { Icon } from '../../../components/icon/icon.js';
import { Segmented } from '../../../components/segmented/segmented.js';
import { effect, on } from '../../../dom/index.js';
import { StandInBackground } from '../../../_stories/support.js';

// A mock, crude on purpose (nothing here is the shell): a pane placed beside the content, as long as its content across
// its side (`region.across: 'content'`), under `over` docking (the content under the parts). Today's pane (`whole`) and
// the proposal side by side, one plot size, one side.

type Side = 'right' | 'left' | 'bottom';
type Across = 'whole' | 'content';

/** The header's height and the body's padding (both ends), px. */
const HeaderPx = 32;
const PadPx = 16;
const MinAcrossPx = HeaderPx + 24;

/** Two regions side by side, today's pane and the proposal's; the plot's size and the side above them. */
export function BesideFitMock() {
  const plot = new State(240);
  const side = new State<Side>('right');
  const pressed = new State('Press the content: under the fitted pane, it is the content’s.');
  return (
    <div style="display: grid; grid-template-rows: auto auto 1fr; height: 100vh; gap: 8px; padding: 8px; box-sizing: border-box;">
      <div style="display: flex; flex-wrap: wrap; gap: 8px; align-items: end;">
        <Segmented
          label="Side"
          value={side}
          options={[
            { value: 'right', label: 'Right' },
            { value: 'left', label: 'Left' },
            { value: 'bottom', label: 'Bottom' },
          ]}
        />
        <Button size="sm" onClick={() => plot.set(Math.max(120, plot.value - 60))}>
          Plot smaller
        </Button>
        <Button size="sm" onClick={() => plot.set(Math.min(720, plot.value + 60))}>
          Plot larger
        </Button>
        <span style="color: var(--msui-text-muted);">{derive(plot, (p) => `The plot: ${p} × ${p} px`)}</span>
      </div>
      <div style="color: var(--msui-text-muted);" aria-live="polite">
        {pressed}
      </div>
      <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 8px; min-height: 0;">
        <Region across="whole" plot={plot} side={side} pressed={pressed} />
        <Region across="content" plot={plot} side={side} pressed={pressed} />
      </div>
    </div>
  );
}

function Region(props: {
  across: Across;
  plot: ReadonlyState<number>;
  side: ReadonlyState<Side>;
  pressed: State<string>;
}) {
  const { across, plot, side } = props;
  /** The pane's size along its side (px), and the length across the person keeps (none: fitted). */
  const along = new State(300);
  const kept = new State<number | undefined>(undefined);
  effect(side, () => kept.set(undefined));
  // across a side the header's height counts; along the bottom (across: the width) it does not
  const fit = derive([plot, side], (p, s) => (s === 'bottom' ? 0 : HeaderPx) + PadPx + p);
  const length = derive([fit, kept], (f, k) => (across === 'whole' ? undefined : (k ?? f)));
  const frame = derive([side, along, length], (s, a, l) => {
    const len = l === undefined ? '100%' : `min(${l}px, 100%)`;
    const at =
      s === 'bottom'
        ? `left: 0; bottom: 0; height: ${a}px; width: ${len};`
        : `${s}: 0; top: 0; width: ${a}px; height: ${len};`;
    return `position: absolute; ${at} display: flex; flex-direction: column; background: var(--msui-surface); box-shadow: var(--msui-shadow-float); z-index: 1;`;
  });

  /** A drag on a bar: `axis` the pointer's coordinate it follows, `set` given the change from the press. */
  const dragBar = (
    el: HTMLElement,
    axisOf: () => 'x' | 'y',
    sign: () => number,
    from: () => number,
    set: (px: number) => void,
  ) => {
    on<PointerEvent>(el, 'pointerdown', (e) => {
      e.preventDefault();
      const axis = axisOf();
      const start = axis === 'x' ? e.clientX : e.clientY;
      const at = from();
      const move = (m: PointerEvent) => set(at + sign() * ((axis === 'x' ? m.clientX : m.clientY) - start));
      const up = () => {
        window.removeEventListener('pointermove', move);
        window.removeEventListener('pointerup', up);
      };
      window.addEventListener('pointermove', move);
      window.addEventListener('pointerup', up);
    });
  };
  // the splitter along: on the frame's edge toward the content, as long as the frame
  const splitter = (el: HTMLElement) =>
    dragBar(
      el,
      () => (side.value === 'bottom' ? 'y' : 'x'),
      () => (side.value === 'left' ? 1 : -1),
      () => along.value,
      (px) => along.set(Math.max(160, Math.min(640, px))),
    );
  // the length across the person keeps: the frame's free end; a double-click fits again
  const endBar = (el: HTMLElement) => {
    dragBar(
      el,
      () => (side.value === 'bottom' ? 'x' : 'y'),
      () => 1,
      () => (side.value === 'bottom' ? el.parentElement!.offsetWidth : el.parentElement!.offsetHeight),
      (px) => kept.set(Math.max(MinAcrossPx, px)),
    );
    on(el, 'dblclick', () => kept.set(undefined));
  };
  const splitterStyle = derive(side, (s) =>
    s === 'bottom'
      ? 'position: absolute; left: 0; right: 0; top: -3px; height: 6px; cursor: row-resize;'
      : `position: absolute; top: 0; bottom: 0; ${s === 'right' ? 'left' : 'right'}: -3px; width: 6px; cursor: col-resize;`,
  );
  const endStyle = derive(side, (s) =>
    s === 'bottom'
      ? 'position: absolute; top: 0; bottom: 0; right: -3px; width: 6px; cursor: col-resize;'
      : 'position: absolute; left: 0; right: 0; bottom: -3px; height: 6px; cursor: row-resize;',
  );
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; min-height: 0; gap: 4px;">
      <strong>{across === 'whole' ? 'Today: the pane takes its side' : 'Proposal: region.across = content'}</strong>
      <div style="position: relative; overflow: hidden; border-radius: var(--msui-radius-lg); box-shadow: var(--msui-edge);">
        <button
          type="button"
          aria-label="The content"
          style={`all: unset; position: absolute; inset: 0; background: ${StandInBackground}; display: grid; place-items: center; color: var(--msui-text-subtle); cursor: crosshair;`}
          onClick={(e: MouseEvent) =>
            props.pressed.set(
              `The content pressed (${across === 'whole' ? 'today' : 'proposal'}) at ${e.offsetX}, ${e.offsetY}`,
            )
          }
        >
          The content (under the parts)
        </button>
        <div style={frame} role="region" aria-label="Plot">
          <div style="display: flex; align-items: center; gap: 6px; height: 32px; flex: none; padding: 0 8px; border-bottom: 1px solid var(--msui-line);">
            <Icon name="scan" size={14} /> Plot
            <span style="flex: 1;" />
            <span style="color: var(--msui-text-subtle);">
              {derive([kept, length], (k, l) => (l === undefined ? '' : k === undefined ? 'fitted' : 'kept'))}
            </span>
          </div>
          <div style="padding: 8px; overflow: auto; min-height: 0; flex: 1;">
            <div
              style={derive(
                plot,
                (p) =>
                  `width: ${p}px; height: ${p}px; border-radius: var(--msui-radius-sm); background: repeating-linear-gradient(45deg, var(--msui-accent-muted) 0 6px, transparent 6px 12px), var(--msui-surface-sunken);`,
              )}
            />
          </div>
          <div ref={splitter} role="separator" aria-label="Resize along" style={splitterStyle} />
          {across === 'content' ? (
            <div
              ref={endBar}
              role="separator"
              aria-label="Resize across (double-click fits)"
              title="Drag: keep a length; double-click: fit again"
              style={derive(endStyle, (s) => `${s} border-bottom: 2px solid var(--msui-line);`)}
            />
          ) : null}
        </div>
      </div>
    </div>
  );
}
