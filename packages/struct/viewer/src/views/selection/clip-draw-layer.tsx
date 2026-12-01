/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's draw gesture over the canvas (viewer › Selection › Clipping, Draw; the mock `clipping-cut--draw`): while
// the draw tool is on (`clip-draw`, armed by Cut's Draw) a layer over the stage takes the pointer, so the camera's drag
// is off; the cursor a crosshair. Press and drag: the shape's outline dashed (a box the rectangle, a sphere, a cylinder
// and a cone a circle from the press, a plane the line and an arrow to the side cut away), what will be cut away
// dimmed. Release: one `clipping.add` with `drawn` (the press and the release, CSS px of the canvas: the plugin takes
// the depth under the press), one step; the cut's handles after (the clip tool on it, which disarms Draw). A press
// without a drag (within the click slop, `config.interaction.clickSlopPx`; a box on either side) makes nothing and stays armed; Esc cancels a
// drag, a second ends the tool.

import { derive, State } from '@molstar/core/reactive';
import type { Child } from '@molstar/ui/dom';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';

type Point = readonly [number, number];

/** What the layer needs: the plugin (the tool), a run, the canvas element (the points are its CSS px). */
export interface ClipDrawHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object): Promise<StructResult>;
  canvas(): HTMLElement | undefined;
}

/** The gesture's state: the press and the pointer (the layer's CSS px), and the canvas's offset in the layer. */
interface Drag {
  readonly from: Point;
  readonly to: Point;
}

/**
 * The gesture's model: armed (the draw tool's args), the drag, and its release. Headless: a test presses, moves and
 * releases with points; the layer feeds it pointer events.
 */
export class ClipDrawModel {
  readonly #host: ClipDrawHost;
  /** The draw tool's args while it is on: the shape and what `clipping.add` takes besides `drawn`. */
  readonly armed;
  readonly drag = new State<Drag | undefined>(undefined);

  readonly #off: () => void;

  constructor(host: ClipDrawHost) {
    this.#host = host;
    this.armed = derive(host.plugin.models.tool, (t) =>
      t?.id === 'clip-draw'
        ? { shape: (t.args.shape as string | undefined) ?? 'plane', add: (t.args.add as object | undefined) ?? {} }
        : undefined,
    );
    // the tool ended or switched mid-drag (M, a command, an agent): the drag goes with it, so a re-arm starts clean
    const sub = this.armed.subscribe((a) => {
      if (!a) this.drag.set(undefined);
    });
    this.#off = () => sub.unsubscribe();
  }

  dispose() {
    this.#off();
    this.drag.set(undefined);
  }

  press(at: Point) {
    if (this.armed.value) this.drag.set({ from: at, to: at });
  }

  move(at: Point) {
    const d = this.drag.value;
    if (d) this.drag.set({ from: d.from, to: at });
  }

  /** Esc during a drag: the drag cancelled, the tool kept; whether there was one. */
  cancel(): boolean {
    if (!this.drag.value) return false;
    this.drag.set(undefined);
    return true;
  }

  /**
   * The release: a drag long enough adds the cut (one `clipping.add` with `drawn`, `offset` the canvas's top-left in
   * the points' frame) and shows its handles; a press without a drag makes nothing (armed still).
   */
  async release(at: Point, offset: Point = [0, 0]): Promise<StructResult | undefined> {
    const d = this.drag.value;
    const armed = this.armed.value;
    this.drag.set(undefined);
    const slop = this.#host.plugin.config.interaction.clickSlopPx.pointer;
    if (!d || !armed) return undefined;
    const dx = Math.abs(at[0] - d.from[0]);
    const dy = Math.abs(at[1] - d.from[1]);
    // a click, not a drag (a box needs both sides past the slop: a line is no box)
    if (armed.shape === 'cube' ? dx <= slop || dy <= slop : Math.hypot(dx, dy) <= slop) return undefined;
    const add = armed.add as { params?: object };
    const r = await this.#host.run('clipping.add', {
      ...add,
      params: { ...(add.params ?? {}), shape: armed.shape },
      drawn: {
        from: [d.from[0] - offset[0], d.from[1] - offset[1]],
        to: [at[0] - offset[0], at[1] - offset[1]],
      },
    });
    const ref = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
    // its handles (the clip tool on it, the draw tool ended: one cut a press of Draw); a refusal disarms too
    if (ref) await this.#host.run('tool.set', { tool: 'clip', args: { ref } });
    else await this.#host.run('tool.clear');
    return r;
  }
}

/** The outline of the shape being drawn and what will be cut away, dimmed (the mock's frames). */
function Outline(props: { shape: string; drag: Drag }): Child {
  const [x1, y1] = props.drag.from;
  const [x2, y2] = props.drag.to;
  const outline = { fill: 'none', stroke: 'var(--msui-text)', 'stroke-width': '2', 'stroke-dasharray': '6 4' };
  const dim = { fill: 'var(--msui-surface-sunken)', 'fill-rule': 'evenodd', opacity: '0.6' };
  const all = 'M-10000 -10000H10000V10000H-10000Z';
  if (props.shape === 'plane') {
    // the side the arrow points to is cut away: the normal is the line turned a quarter (`draw.ts`: line × toward)
    const dx = x2 - x1;
    const dy = y2 - y1;
    const len = Math.hypot(dx, dy) || 1;
    const nx = -dy / len;
    const ny = dx / len;
    const mx = (x1 + x2) / 2;
    const my = (y1 + y2) / 2;
    const far = 10000;
    const half = `M${x1 - dx * far} ${y1 - dy * far}L${x2 + dx * far} ${y2 + dy * far}l${nx * far} ${ny * far}L${x1 - dx * far + nx * far} ${y1 - dy * far + ny * far}Z`;
    return (
      <>
        <path d={half} {...dim} />
        <line x1={x1} y1={y1} x2={x2} y2={y2} {...outline} />
        <line x1={mx} y1={my} x2={mx + nx * 24} y2={my + ny * 24} stroke="var(--msui-focus)" stroke-width="2" />
      </>
    );
  }
  if (props.shape === 'cube') {
    const x = Math.min(x1, x2);
    const y = Math.min(y1, y2);
    const w = Math.abs(x2 - x1);
    const h = Math.abs(y2 - y1);
    return (
      <>
        <path d={`${all} M${x} ${y}v${h}h${w}v${-h}Z`} {...dim} />
        <rect x={x} y={y} width={w} height={h} rx="2" {...outline} />
      </>
    );
  }
  const r = Math.hypot(x2 - x1, y2 - y1);
  return (
    <>
      <path d={`${all} M${x1 - r} ${y1}a${r} ${r} 0 1 0 ${2 * r} 0a${r} ${r} 0 1 0 ${-2 * r} 0Z`} {...dim} />
      <circle cx={x1} cy={y1} r={r} {...outline} />
    </>
  );
}

/** The layer over the stage while Draw is armed: it takes the pointer (the camera's drag off) and draws the outline. */
export function ClipDrawLayer(props: { host: ClipDrawHost }): Child {
  const model = new ClipDrawModel(props.host);
  onCleanup(() => model.dispose());
  return (
    <Show when={model.armed}>
      {(armed) => {
        let el: HTMLElement | undefined;
        const local = (e: PointerEvent): Point => {
          const r = el!.getBoundingClientRect();
          return [e.clientX - r.left, e.clientY - r.top];
        };
        const offset = (): Point => {
          const c = props.host.canvas()?.getBoundingClientRect();
          const r = el!.getBoundingClientRect();
          return c ? [c.left - r.left, c.top - r.top] : [0, 0];
        };
        // Esc during a drag cancels it only (before the viewer's Escape ladder, which ends the tool)
        const onKey = (e: KeyboardEvent) => {
          if (e.key === 'Escape' && model.cancel()) {
            e.preventDefault();
            e.stopPropagation();
          }
        };
        window.addEventListener('keydown', onKey, true);
        onCleanup(() => window.removeEventListener('keydown', onKey, true));
        return (
          <div
            data-clip-draw=""
            ref={(e: HTMLElement) => {
              el = e;
              // the capture lost without a release (another window, the element gone): the drag ends with it
              e.addEventListener('lostpointercapture', () => model.cancel());
            }}
            style="position: absolute; inset: 0; cursor: crosshair; touch-action: none;"
            onPointerDown={(e: PointerEvent) => {
              if (e.button !== 0) return;
              (e.currentTarget as HTMLElement).setPointerCapture?.(e.pointerId);
              e.preventDefault();
              model.press(local(e));
            }}
            onPointerMove={(e: PointerEvent) => model.move(local(e))}
            onPointerUp={(e: PointerEvent) => void model.release(local(e), offset())}
            onPointerCancel={() => model.cancel()}
          >
            <svg width="100%" height="100%" style="position: absolute; inset: 0; overflow: hidden;" aria-hidden="true">
              <Show when={model.drag}>{(d) => <Outline shape={armed.shape} drag={d} />}</Show>
            </svg>
          </div>
        );
      }}
    </Show>
  );
}
