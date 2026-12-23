/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { onCleanup } from '../../dom/index.js';
import { Stage, ToolChip } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type StagePressTool, type StageSample, stageTools } from '../stage-tools.js';
import { Drawing, DrawingCanvas, type Shape } from './drawing.js';
import { StageBox } from './demo.js';

// A tool that draws on the canvas, whole (stage §3.4): what an app writes for a lasso.

/** A lasso: what lies inside the loop drawn is picked; a pen's stroke is as wide as it presses. */
export function lassoTool(pick: (inside: (x: number, y: number) => boolean) => void): StagePressTool {
  const loop = new State<readonly StageSample[]>([]);
  const path = derive(loop, (l) => (l.length ? `M${l.map((p) => `${p.x} ${p.y}`).join('L')}` : ''));
  return {
    id: 'lasso',
    keyboard: 'No keys draw a lasso: Pick all picks every shape',
    cursor: 'crosshair',
    down: (press) => {
      loop.set([press]);
      return {
        move: (at) => loop.set([...loop.value, ...at.samples]),
        up: (_, click) => {
          const l = loop.value;
          loop.set([]);
          if (!click) pick((x, y) => within(l, x, y));
        },
        cancel: () => loop.set([]),
      };
    },
    draw: () => (
      <path
        d={path}
        fill="var(--msui-focus)"
        fill-opacity="0.12"
        stroke="var(--msui-focus)"
        stroke-width={derive(loop, (l) => String(1 + 6 * (l.at(-1)?.pressure ?? 0)))}
        stroke-linejoin="round"
      />
    ),
  };
}

/** Whether a point lies inside a closed path: how many of its sides a line to the right crosses. */
function within(path: readonly StageSample[], x: number, y: number): boolean {
  let odd = false;
  for (let i = 0, j = path.length - 1; i < path.length; j = i++) {
    const [a, b] = [path[i], path[j]];
    if (a.y > y !== b.y > y && x < ((b.x - a.x) * (y - a.y)) / (b.y - a.y) + a.x) odd = !odd;
  }
  return odd;
}

/** The lasso over a drawing that pans by its own drag and picks by its own click. */
export function LassoDemo() {
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const drawing = new Drawing();
  const middle = (s: Shape) => [s.x + s.w / 2 + drawing.pan.value.x, s.y + s.h / 2 + drawing.pan.value.y] as const;
  const lasso = lassoTool((inside) =>
    drawing.picked.set(new Set(drawing.shapes.value.filter((s) => inside(...middle(s))).map((s) => s.id))),
  );
  const tool = new State<StagePressTool | undefined>(lasso);
  return (
    <div
      style="display: grid; grid-template-rows: auto 1fr; height: 100vh;"
      // the app's own: Escape ends the tool (in a drag it is the drag's, and never comes here)
      onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && tool.set(undefined)}
    >
      <div style="display: flex; gap: 12px; align-items: center; padding: 8px 16px 0;">
        <Button
          size="sm"
          aria-pressed={derive(tool, (t) => !!t)}
          onClick={() => tool.set(tool.value ? undefined : lasso)}
        >
          Lasso
        </Button>
        <Button size="sm" onClick={() => drawing.picked.set(new Set(drawing.shapes.value.map((s) => s.id)))}>
          Pick all
        </Button>
        <span data-testid="lasso-picked">{derive(drawing.picked, (p) => `${p.size} picked`)}</span>
      </div>
      <StageBox height="calc(100% - 2 * var(--msui-space-4))">
        <Stage
          model={stage}
          canvas={<DrawingCanvas drawing={drawing} />}
          canvasLabel="Shapes"
          canvasRole="canvas"
          tools={stageTools({ tool })}
          overlays={
            <ToolChip
              tool={derive(tool, (t) =>
                t ? { title: 'Lasso', hint: 'Draw a loop around shapes; Space moves the canvas' } : undefined,
              )}
              onDone={() => tool.set(undefined)}
            />
          }
        />
      </StageBox>
    </div>
  );
}
