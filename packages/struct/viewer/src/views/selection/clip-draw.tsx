/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's draw gesture over the canvas (viewer › Selection › Clipping, Draw; the mock `clipping-cut--draw`), a tool
// of the stage (ui stage §3.4): while the draw tool is on (`clip-draw`, armed by Cut's Draw) a press is its, by mouse,
// finger or pen, and the camera's while Space is held; the cursor a crosshair. Press and drag: the shape's outline
// dashed (a box the rectangle, a sphere, a cylinder and a cone a circle from the press, a plane the line and an arrow to
// the side cut away), what will be cut away dimmed. Release: one `clipping.add` with `drawn` (the press and the
// release, CSS px of the canvas: the plugin takes the depth under the press), one step; the cut's handles after (the
// clip tool on it, which disarms Draw). A press without a drag (within the click slop,
// `config.interaction.clickSlopPx`; a box on either side) makes nothing and stays armed; Escape cancels a drag, a
// second ends the tool.

import { State } from '@molstar/core/reactive';
import type { Child } from '@molstar/ui/dom';
import { Show } from '@molstar/ui/dom';
import type { StagePressTool } from '@molstar/ui/stage/stage-tools';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';

type Point = readonly [number, number];

/** What the gesture needs: the plugin (the tool), a run, the canvas's top left in the stage's points. */
export interface ClipDrawHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object): Promise<StructResult>;
  offset(): Point;
}

/** The press and the pointer (the stage's points), and the shape between them. */
interface Drag {
  readonly shape: string;
  readonly from: Point;
  readonly to: Point;
}

/** The draw tool as the stage takes it. */
export function clipDrawTool(host: ClipDrawHost): StagePressTool {
  const drag = new State<Drag | undefined>(undefined);
  /** A drag long enough adds the cut and shows its handles; a press without one makes nothing (armed still). */
  const release = async ({ shape, from, to }: Drag, add: { params?: object }) => {
    const slop = host.plugin.config.interaction.clickSlopPx.pointer;
    const dx = Math.abs(to[0] - from[0]);
    const dy = Math.abs(to[1] - from[1]);
    // a click, not a drag (a box needs both sides past the slop: a line is no box)
    if (shape === 'cube' ? dx <= slop || dy <= slop : Math.hypot(dx, dy) <= slop) return;
    const [x, y] = host.offset();
    const r = await host.run('clipping.add', {
      ...add,
      params: { ...(add.params ?? {}), shape },
      drawn: { from: [from[0] - x, from[1] - y], to: [to[0] - x, to[1] - y] },
    });
    const ref = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
    // its handles (the clip tool on it, the draw tool ended: one cut a press of Draw); a refusal disarms too
    if (ref) await host.run('tool.set', { tool: 'clip', args: { ref } });
    else await host.run('tool.clear');
  };
  return {
    id: 'clip-draw',
    keyboard: 'No keys draw: Cut’s Through the middle and Around the selection place one, its fields move it',
    cursor: 'crosshair',
    down(press) {
      const t = host.plugin.models.tool.value;
      if (t?.id !== 'clip-draw') return undefined;
      const shape = (t.args.shape as string | undefined) ?? 'plane';
      const from: Point = [press.x, press.y];
      return {
        move: (at) => drag.set({ shape, from, to: [at.x, at.y] }),
        up(at) {
          drag.set(undefined);
          void release({ shape, from, to: [at.x, at.y] }, (t.args.add as { params?: object } | undefined) ?? {});
        },
        cancel: () => drag.set(undefined),
      };
    },
    draw: () => <Show when={drag}>{(d) => <Outline drag={d} />}</Show>,
  };
}

/** The outline of the shape being drawn and what will be cut away, dimmed (the mock's frames). */
function Outline(props: { drag: Drag }): Child {
  const [x1, y1] = props.drag.from;
  const [x2, y2] = props.drag.to;
  const outline = { fill: 'none', stroke: 'var(--msui-text)', 'stroke-width': '2', 'stroke-dasharray': '6 4' };
  const dim = { fill: 'var(--msui-surface-sunken)', 'fill-rule': 'evenodd', opacity: '0.6' };
  const all = 'M-10000 -10000H10000V10000H-10000Z';
  if (props.drag.shape === 'plane') {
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
  if (props.drag.shape === 'cube') {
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
