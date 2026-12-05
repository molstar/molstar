/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { For } from '../../../../dom/index.js';
import type { Edge } from './bands-model.js';
import { across } from './bands-model.js';

// What the stand-in bands show: a Track (rows of coloured cells under a ruler), a Scale (a ruler of ticks), a Colour
// bar (a gradient with its values). Plain DOM, fake data; each says what is under the pointer as hover lines
// (`data-hover`: "Cell 42 · Row 1"), which the demo hands to the stage's hover label.

export const TrackCells = 120;
const palette = ['#e4572e', '#f3a712', '#669bbc', '#a8c686', '#7b2cbf', '#2a9d8f', '#29335c', '#c1121f'];
/** A cell's colour: a fixed shuffle of the palette (fake data, the same on every render). */
export const cellColor = (row: number, i: number) => palette[(i * 7 + row * 3 + ((i * i) % 5)) % palette.length];

/** The Track's content: its ruler (18 px) and its rows (16 px each), the cells filling the width. */
export function TrackContent(props: { rows: ReadonlyState<number> }) {
  const rows = derive(props.rows, (n) => Array.from({ length: n }, (_, i) => i));
  return (
    <div data-track="" style="display: grid; gap: 0; padding: 2px 8px; min-width: 480px;">
      <div
        aria-hidden="true"
        style="position: relative; height: 18px; font: var(--msui-text-xs) / 18px var(--msui-font-mono); color: var(--msui-text-muted);"
      >
        {Array.from({ length: TrackCells / 10 }, (_, k) => (
          <span style={{ position: 'absolute', left: `${((k * 10) / TrackCells) * 100}%` }}>{String(k * 10 + 1)}</span>
        ))}
      </div>
      <For each={rows}>
        {(row) => (
          <div style={{ display: 'flex', height: '16px', gap: '1px', paddingBottom: '2px' }}>
            {Array.from({ length: TrackCells }, (_, i) => (
              <div
                data-cell={String(i + 1)}
                data-hover={`Cell ${i + 1}|Row ${row + 1}`}
                style={{ flex: '1 1 0', minWidth: '3px', background: cellColor(row, i), borderRadius: '1px' }}
              />
            ))}
          </div>
        )}
      </For>
    </div>
  );
}

/** The Scale: a ruler 0..100, across or upright as its edge says. */
export function ScaleContent(props: { edge: ReadonlyState<Edge> }) {
  const ticks = Array.from({ length: 11 }, (_, k) => k * 10);
  return (
    <div
      data-scale=""
      style={{
        position: 'relative',
        width: '100%',
        height: '100%',
        font: 'var(--msui-text-xs) / 1 var(--msui-font-mono)',
        color: 'var(--msui-text-muted)',
      }}
    >
      {ticks.map((t) => (
        <div
          data-hover={`Position ${t}`}
          style={derive(props.edge, (e) => {
            const pos = `${4 + t * 0.92}%`;
            return across(e)
              ? `position: absolute; left: ${pos}; top: 4px; height: 22px; border-left: 1px solid var(--msui-text-muted); padding-left: 2px;`
              : `position: absolute; top: ${pos}; left: 4px; width: 40px; border-top: 1px solid var(--msui-text-muted); padding-top: 2px;`;
          })}
        >
          {String(t)}
        </div>
      ))}
    </div>
  );
}

/** The Colour bar: a gradient from low to high, its values beside it. */
export function ColourBarContent() {
  const stops = [0, 0.25, 0.5, 0.75, 1];
  return (
    <div data-colour-bar="" style="display: flex; gap: 4px; height: 100%; padding: 8px 6px; box-sizing: border-box;">
      <div style="position: relative; width: 12px; border-radius: 2px; background: linear-gradient(to top, #29335c, #669bbc, #a8c686, #f3a712, #e4572e);">
        {stops.map((v) => (
          <div
            data-hover={`Value ${v.toFixed(2)}`}
            style={{ position: 'absolute', left: '0', right: '0', bottom: `${v * 100 - 10}%`, height: '20%' }}
          />
        ))}
      </div>
      <div style="position: relative; flex: 1; font: var(--msui-text-xs) / 1 var(--msui-font-mono); color: var(--msui-text-muted);">
        {stops.map((v) => (
          <span style={{ position: 'absolute', bottom: `calc(${v * 100}% - 5px)` }}>{v.toFixed(2)}</span>
        ))}
      </div>
    </div>
  );
}
