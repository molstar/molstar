/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Toolbar } from '../../../components/toolbar/toolbar.js';
import { SegmentedStrip } from '../../../components/segmented/strip.js';
import { drag, For, onCleanup } from '../../../dom/index.js';
import { demoGroups } from '../../../stage/_stories/demo.js';
import { classes } from '../../../stage/_generated/toolbar-line.module.css.js';
import { StageModel } from '../../../stage/stage-model.js';
import { StageToolbar } from '../../../stage/toolbar.js';
import { Frame, SomeShapes, Toggle } from './stage-support.js';

// Panes of one area, mocked as a plain grid; the shell's own region already splits and grids panes: what is played here
// is the label on each, the one toolbar and the link.

const Shows = ['Plan', 'Front', 'Side', 'Free view'] as const;

export function PanesMock() {
  const width = new State(1040);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const count = new State(4);
  const active = new State(0);
  const full = new State<number | undefined>(undefined);
  const linked = new State(true);
  const split = new State<{ x: number; y: number }>({ x: 0.5, y: 0.5 });
  const shows = Shows.map((s) => new State<string>(s));
  const pans = Shows.map(() => new State({ x: 0, y: 0 }));

  const cells = derive([count, full], (n, f) => (f !== undefined ? [f] : Array.from({ length: n }, (_, i) => i)));
  const columns = derive([count, full, split], (n, f, s) =>
    f !== undefined || n === 1 ? '1fr' : `${s.x}fr ${1 - s.x}fr`,
  );
  const rows = derive([count, full, split], (n, f, s) => (f !== undefined || n < 4 ? '1fr' : `${s.y}fr ${1 - s.y}fr`));

  const pane = (i: number) => (
    <div
      role="group"
      tabIndex={0}
      aria-label={shows[i]}
      data-pane={String(i)}
      onFocusIn={() => active.set(i)}
      onPointerDown={() => active.set(i)}
      style={derive(
        [active, count, full],
        (a, n, f) =>
          `position: relative; min-width: 0; min-height: 0; overflow: hidden; background: var(--msui-surface-sunken); outline: none; box-shadow: ${a === i && n > 1 && f === undefined ? 'inset 0 0 0 2px var(--msui-accent)' : 'none'};`,
      )}
    >
      <svg
        style="position: absolute; inset: 2px; width: calc(100% - 4px); height: calc(100% - 4px); touch-action: none; cursor: grab;"
        ref={(el: SVGElement) =>
          drag<{ x: number; y: number; from: { x: number; y: number }[] }>(el as unknown as HTMLElement, {
            start: (e) => (e.button === 0 ? { x: e.clientX, y: e.clientY, from: pans.map((p) => p.value) } : undefined),
            move: (e, s) =>
              pans.forEach((p, k) => {
                if (k === i || linked.value)
                  p.set({ x: s.from[k].x + e.clientX - s.x, y: s.from[k].y + e.clientY - s.y });
              }),
          })
        }
      >
        <g
          style={derive(
            pans[i],
            (p) => `transform: translate(${p.x}px, ${p.y}px) scale(${1 - i * 0.12}) skewX(${i * 8}deg);`,
          )}
        >
          {SomeShapes.map((s) => (
            <rect x={String(s.x)} y={String(s.y)} width={String(s.w)} height={String(s.h)} rx="4" fill={s.color} />
          ))}
        </g>
      </svg>
      <div
        style="position: absolute; top: var(--msui-space-2); left: var(--msui-space-2);"
        onDblClick={() => full.set(full.value === i ? undefined : i)}
      >
        <div class={classes.segment}>
          <Toolbar
            elevated
            grouping="separators"
            captions="beside"
            groups={[
              {
                id: 'label',
                items: [
                  {
                    id: 'shows',
                    icon: 'eye',
                    title: 'What this pane shows',
                    caption: shows[i],
                    menu: [
                      ...Shows.map((s) => ({
                        id: s,
                        label: s,
                        group: 'shows',
                        choice: true,
                        pressed: derive(shows[i], (v) => v === s),
                        run: () => shows[i].set(s),
                      })),
                      {
                        id: 'fill',
                        label: 'Fill the area',
                        group: 'area',
                        hint: 'double-click',
                        pressed: derive(full, (f) => f === i),
                        run: () => full.set(full.value === i ? undefined : i),
                      },
                    ],
                  },
                ],
              },
            ]}
            aria-label="Pane"
          />
        </div>
      </div>
      <div
        style={derive(
          [active, cells],
          (a, c) =>
            `position: absolute; right: var(--msui-space-2); bottom: var(--msui-space-2); transition: opacity 160ms; ${a === i || c.length === 1 ? '' : 'opacity: 0; visibility: hidden;'}`,
        )}
      >
        <StageToolbar
          groups={demoGroups()}
          collapsed={derive([width, cells], (w, c) => (c.length > 1 ? w / 2 : w) < 480)}
        />
      </div>
    </div>
  );

  const divider = (axis: 'x' | 'y') => (
    <div
      role="separator"
      aria-label={axis === 'x' ? 'Resize the columns' : 'Resize the rows'}
      style={derive([cells, split], (c, s) => {
        const shown = axis === 'x' ? c.length > 1 : c.length > 2;
        const at = `calc(${s[axis] * 100}% - 4px)`;
        return `position: absolute; touch-action: none; ${shown ? '' : 'display: none;'} ${
          axis === 'x'
            ? `left: ${at}; top: 0; bottom: 0; width: 8px; cursor: col-resize;`
            : `top: ${at}; left: 0; right: 0; height: 8px; cursor: row-resize;`
        }`;
      })}
      ref={(el: HTMLElement) =>
        drag<DOMRect>(el, {
          start: () => el.parentElement!.getBoundingClientRect(),
          move: (e, r) => {
            const v = axis === 'x' ? (e.clientX - r.left) / r.width : (e.clientY - r.top) / r.height;
            split.set({ ...split.value, [axis]: Math.max(0.2, Math.min(0.8, v)) });
          },
        })
      }
    />
  );

  return (
    <Frame
      width={width}
      height={520}
      stage={stage}
      controls={
        <>
          <SegmentedStrip
            aria-label="Panes"
            options={[
              { value: 1, label: '1' },
              { value: 2, label: '2' },
              { value: 4, label: '4' },
            ]}
            value={count}
            onChange={(n: number) => {
              full.set(undefined);
              count.set(n);
              if (active.value >= n) active.set(0);
            }}
          />
          <Toggle on={linked}>Linked</Toggle>
        </>
      }
    >
      <div
        style={derive(
          [columns, rows],
          (c, r) =>
            `position: relative; flex: 1; min-width: 0; display: grid; gap: 1px; background: var(--msui-line); grid-template-columns: ${c}; grid-template-rows: ${r};`,
        )}
      >
        <For each={cells} by={(i) => i}>
          {(i) => pane(i)}
        </For>
        {divider('x')}
        {divider('y')}
      </div>
    </Frame>
  );
}
