/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { drag, For } from '../../dom/index.js';
import type { StageClaim, StagePoint, StagePressTool } from '../stage-tools.js';

// A drawing that stands in for an app's canvas in the stage's stories: it pans by its own drag and picks by its own
// click, and its tools take the press from it (stage §3.4).

export interface Shape {
  readonly id: number;
  readonly kind: 'box' | 'disc';
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
  readonly color: string;
}

const Colors = ['#f3a712', '#4f9dde', '#57b894', '#d9668f', '#9a7fd1'];
const Shapes: readonly Shape[] = Array.from({ length: 14 }, (_, i) => ({
  id: i + 1,
  kind: i % 3 === 0 ? 'disc' : 'box',
  x: 60 + ((i * 173) % 860),
  y: 70 + ((i * 97) % 190),
  w: 48 + ((i * 31) % 60),
  h: 36 + ((i * 23) % 44),
  color: Colors[i % Colors.length],
}));

/** The drawing's state: its shapes, the one being drawn, what is picked, where it is panned. */
export class Drawing {
  readonly shapes = new State<readonly Shape[]>(Shapes);
  readonly draft = new State<Shape | undefined>(undefined);
  readonly picked = new State<ReadonlySet<number>>(new Set());
  readonly pan = new State<StagePoint>({ x: 0, y: 0 });
  #next = 100;

  /** The shape at a point of the stage, the last drawn first. */
  at(p: StagePoint): Shape | undefined {
    const { x, y } = this.local(p);
    const all = this.shapes.value;
    for (let i = all.length - 1; i >= 0; i--) {
      const s = all[i];
      if (x >= s.x && x <= s.x + s.w && y >= s.y && y <= s.y + s.h) return s;
    }
    return undefined;
  }

  local(p: StagePoint): StagePoint {
    return { x: p.x - this.pan.value.x, y: p.y - this.pan.value.y };
  }

  between(a: StagePoint, b: StagePoint, kind: Shape['kind'], square: boolean): Shape {
    const id = this.#next;
    let w = Math.abs(b.x - a.x);
    let h = Math.abs(b.y - a.y);
    if (square) w = h = Math.max(w, h);
    const [x, y] = [b.x < a.x ? a.x - w : a.x, b.y < a.y ? a.y - h : a.y];
    return { id, kind, x, y, w, h, color: Colors[id % Colors.length] };
  }

  add(shape: Shape): void {
    this.#next++;
    this.shapes.set([...this.shapes.value, shape]);
  }
}

/** A drag draws a shape of the mode (Shift: as wide as high); Escape in mid drag leaves nothing. */
export const drawTool = (d: Drawing): StagePressTool<Shape> => ({
  id: 'draw',
  keyboard: 'No keys draw: Shift makes a shape as wide as high during a drag',
  cursor: 'crosshair',
  down(press, mode): StageClaim {
    const from = d.local(press);
    return {
      move: (at) => d.draft.set(d.between(from, d.local(at), mode === 'disc' ? 'disc' : 'box', at.shift)),
      up: () => {
        const s = d.draft.value;
        d.draft.set(undefined);
        if (s) d.add(s);
      },
      cancel: () => d.draft.set(undefined),
    };
  },
});

/** A drag removes the shapes it crosses; cancelled, they are back. */
export const eraseTool = (d: Drawing): StagePressTool<Shape> => ({
  id: 'erase',
  keyboard: 'No keys erase: select shapes and press Delete',
  cursor: 'cell',
  down(press): StageClaim {
    const before = d.shapes.value;
    const at = (p: StagePoint) => {
      const s = d.at(p);
      if (s) d.shapes.set(d.shapes.value.filter((x) => x !== s));
    };
    at(press);
    return { move: at, cancel: () => d.shapes.set(before) };
  },
});

/** The canvas: its own drag pans it, its own click picks a shape (Shift adds). */
export function DrawingCanvas(props: { drawing: Drawing }) {
  const { drawing: d } = props;
  const own = (el: Element) => {
    drag<{ x: number; y: number; from: StagePoint; moved: boolean }>(el, {
      start: (e) => (e.button === 0 ? { x: e.clientX, y: e.clientY, from: d.pan.value, moved: false } : undefined),
      move(e, s) {
        s.moved ||= Math.hypot(e.clientX - s.x, e.clientY - s.y) > 4;
        if (s.moved) d.pan.set({ x: s.from.x + e.clientX - s.x, y: s.from.y + e.clientY - s.y });
      },
      end(s, how, e) {
        if (how !== 'up' || s.moved || !e) return;
        const r = el.getBoundingClientRect();
        const hit = d.at({ x: e.clientX - r.left, y: e.clientY - r.top });
        const set = new Set(e.shiftKey ? d.picked.value : []);
        if (hit && !set.delete(hit.id)) set.add(hit.id);
        d.picked.set(set);
      },
    });
  };
  return (
    <svg
      ref={own}
      aria-hidden="true"
      style="position: absolute; inset: 0; width: 100%; height: 100%; touch-action: none; cursor: grab;"
    >
      <g style={derive(d.pan, (p) => `transform: translate(${p.x}px, ${p.y}px);`)}>
        <For each={derive([d.shapes, d.draft], (s, x) => (x ? [...s, x] : s))}>
          {(s) => (
            <rect
              data-shape={String(s.id)}
              x={String(s.x)}
              y={String(s.y)}
              width={String(s.w)}
              height={String(s.h)}
              rx={s.kind === 'box' ? '4' : String(Math.min(s.w, s.h) / 2)}
              fill={s.color}
              stroke="var(--msui-accent)"
              stroke-width={derive(d.picked, (p) => (p.has(s.id) ? '3' : '0'))}
            />
          )}
        </For>
      </g>
    </svg>
  );
}
