/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StageModel } from '../../../../stage/stage-model.js';

// The stand-in content: coloured shapes at a fixed scale from the box's top left (so a box that shrinks cuts them, and
// one that keeps its size keeps them put), each naming itself in the stage's hover label.

const shapes = [
  { name: 'Circle A', kind: 'circle', x: 110, y: 110, r: 42, fill: '#e4572e' },
  { name: 'Square B', kind: 'rect', x: 250, y: 70, w: 100, h: 76, fill: '#29335c' },
  { name: 'Circle C', kind: 'circle', x: 440, y: 190, r: 56, fill: '#f3a712' },
  { name: 'Square D', kind: 'rect', x: 150, y: 230, w: 84, h: 110, fill: '#669bbc' },
  { name: 'Circle E', kind: 'circle', x: 330, y: 300, r: 36, fill: '#a8c686' },
  { name: 'Square F', kind: 'rect', x: 500, y: 300, w: 120, h: 54, fill: '#c1121f' },
] as const;

export function ShapesCanvas(props: { stage: StageModel }) {
  const { stage } = props;
  return (
    <svg
      data-shapes=""
      width="100%"
      height="100%"
      style="display: block;"
      onPointerMove={(e: PointerEvent) => {
        const name = (e.target as Element).closest?.('[data-shape]')?.getAttribute('data-shape');
        stage.setHover(name ? [name, 'A shape'] : []);
      }}
      onPointerLeave={() => stage.setHover([])}
    >
      {shapes.map((s) =>
        s.kind === 'circle' ? (
          <circle data-shape={s.name} cx={String(s.x)} cy={String(s.y)} r={String(s.r)} fill={s.fill} />
        ) : (
          <rect
            data-shape={s.name}
            x={String(s.x)}
            y={String(s.y)}
            width={String(s.w)}
            height={String(s.h)}
            fill={s.fill}
          />
        ),
      )}
    </svg>
  );
}
