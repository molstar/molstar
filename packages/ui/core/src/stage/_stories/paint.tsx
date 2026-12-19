/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { Segmented } from '../../components/segmented/segmented.js';
import { For, onCleanup } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type StagePoint, type StagePressTool, stageTools } from '../stage-tools.js';
import { StageBox } from './demo.js';

// A stroke laid from a claim's moves (stage §3.4, A move's samples): each move lands its samples as one batch. Drawn
// from the moves' points alone, a fast curve is cut into chords and starts past the slop.

interface Stroke {
  /** Every sample, from the press on. */
  readonly samples: readonly StagePoint[];
  /** The moves' own points, from the press on. */
  readonly moves: readonly StagePoint[];
}

const pathOf = (ps: readonly StagePoint[]) => ps.map((p, i) => `${i ? 'L' : 'M'}${p.x} ${p.y}`).join(' ');

/** A paint tool always on: a drag lays a stroke; Escape in mid drag leaves nothing. */
export function PaintDemo() {
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const strokes = new State<readonly Stroke[]>([]);
  const draft = new State<Stroke | undefined>(undefined);
  const from = new State<'samples' | 'moves'>('samples');
  const counts = new State({ moves: 0, samples: 0 });
  const paint: StagePressTool = {
    id: 'paint',
    keyboard: 'No keys paint',
    cursor: 'crosshair',
    down(press) {
      const start = { x: press.x, y: press.y };
      draft.set({ samples: [start], moves: [start] });
      counts.set({ moves: 0, samples: 0 });
      return {
        move(at) {
          const d = draft.value!;
          // one batch a move
          draft.set({ samples: [...d.samples, ...at.samples], moves: [...d.moves, { x: at.x, y: at.y }] });
          const c = counts.value;
          counts.set({ moves: c.moves + 1, samples: c.samples + at.samples.length });
        },
        up() {
          const d = draft.value;
          draft.set(undefined);
          if (d) strokes.set([...strokes.value, d]);
        },
        cancel: () => draft.set(undefined),
      };
    },
  };
  const tool = new State<StagePressTool | undefined>(paint);
  const shown = derive([strokes, draft], (s, d) => (d ? [...s, d] : s));
  const canvas = (
    <svg aria-hidden="true" style="position: absolute; inset: 0; width: 100%; height: 100%; touch-action: none;">
      <For each={shown}>
        {(s) => (
          <path
            d={derive(from, (f) => pathOf(f === 'samples' ? s.samples : s.moves))}
            fill="none"
            stroke="var(--msui-accent)"
            stroke-width="3"
            stroke-linejoin="round"
            stroke-linecap="round"
          />
        )}
      </For>
    </svg>
  );
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; height: 100vh;">
      <div style="display: flex; gap: 12px; align-items: center; padding: 8px 16px 0;">
        <Segmented
          label="Draw from"
          value={from}
          options={[
            { value: 'samples', label: 'Samples' },
            { value: 'moves', label: 'Moves only' },
          ]}
        />
        <span data-testid="paint-counts">
          {derive(counts, (c) => `Last stroke: ${c.moves} moves, ${c.samples} samples`)}
        </span>
        <Button size="sm" onClick={() => strokes.set([])}>
          Clear
        </Button>
      </div>
      <StageBox height="calc(100% - 2 * var(--msui-space-4))">
        <Stage model={stage} canvas={canvas} canvasLabel="Paint" canvasRole="canvas" tools={stageTools({ tool })} />
      </StageBox>
    </div>
  );
}
