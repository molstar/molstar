/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Mock: Clipping's Cut and the draw gesture. The shape is chosen once, in Cut, when the cut is made (a strip under its
// caption), then where it goes (through the middle, around the selection, drawn on the canvas); an added cut keeps its
// shape (its row, no shape switch). The draw gesture as frames: armed, pressed, dragging, released, for a box, a plane
// and a sphere.

import { State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Segmented, type SegmentedOption } from '@molstar/ui/components/segmented/segmented';
import type { Child } from '@molstar/ui/dom';
import { ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import {
  ActionBar,
  ConciseFold,
  Docked,
  Hint,
  type MockAction,
  MockPage,
  Molecule,
  mocks,
  Place,
  Stage,
  View,
} from './support.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Clipping cut', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

type Shape = 'plane' | 'sphere' | 'box' | 'cylinder' | 'cone';

const shapes: SegmentedOption<Shape>[] = [
  { value: 'plane', label: 'Plane', icon: 'square' },
  { value: 'sphere', label: 'Sphere', icon: 'circle' },
  { value: 'box', label: 'Box', icon: 'box' },
  { value: 'cylinder', label: 'Cylinder', icon: 'cylinder' },
  { value: 'cone', label: 'Cone', icon: 'cone' },
];

const shapeIcon: Record<Shape, IconName> = {
  plane: 'square',
  sphere: 'circle',
  box: 'box',
  cylinder: 'cylinder',
  cone: 'cone',
};

const middleTip: Record<Shape, string> = {
  plane: 'A plane through the middle facing you: the front half away',
  sphere: 'A sphere 12 Å across at the middle',
  box: 'A slab 12 Å deep through the middle facing you',
  cylinder: 'A cylinder 12 Å across through the middle, along your view',
  cone: 'A cone from the middle, opening toward you',
};

const cutDecides = [
  'Cut picks the shape first (the strip under its caption: Plane, Sphere, Box, Cylinder, Cone), then where it goes, as actions: Through the middle, Around the selection, Draw; a press makes the cut.',
  'today’s presets are these pairs: Front away = Plane + Through the middle, Slab = Box + Through the middle, Around it = Sphere + Around the selection; each action’s tooltip says what it makes for the picked shape.',
  'an added cut keeps its shape: its row shows the shape’s icon and name, no shape switch; another shape is another cut.',
  'Around the selection is greyed with why: nothing selected, or a plane (it has no inside).',
  'Draw is a toggle (pressed while the gesture is armed); Esc or a second press disarms it.',
];

const drawDecides = [
  'armed (Draw pressed): the cursor a crosshair, a hint at the canvas’s top: what to drag, the modifiers, Esc cancels; the camera’s drag is off until the gesture ends.',
  'press and drag: a box spans from the press to the pointer in the screen’s plane, its depth Cut’s default (12 Å) centred on what is under the press; a sphere grows from the press outward; a plane is the line dragged, cutting away the side its arrow points to (Tab flips).',
  'while dragging: the shape’s outline dashed, what will be cut away dimmed, its size live by the pointer (“24 × 18 Å · 12 Å deep”); Shift keeps it square or round, Alt grows it from its centre.',
  'release: the cut made (one History step), its row added to Cuts and picked, its handles on; a toast says it with Undo; the gesture disarms (Draw again for another).',
  'a press without a drag (under 4 px) makes nothing and stays armed; Esc at any point cancels the drag, a second Esc disarms.',
];

const questions = [
  'Draw stays armed after a cut (several in a row) or disarms (the mock): disarming keeps the camera’s drag back sooner.',
  'a plane drawn as a line in the screen (the mock) or picked as a face of the structure under the press?',
];

function cutActions(shape: Shape, selected: boolean, armed: boolean): MockAction[] {
  const around = !selected
    ? 'Select something first'
    : shape === 'plane'
      ? 'A plane has no inside: pick a sphere, box, cylinder or cone'
      : undefined;
  return [
    { id: 'middle', label: 'Through the middle', icon: 'layers', tip: middleTip[shape] },
    {
      id: 'around',
      label: 'Around the selection',
      icon: 'scan',
      reason: around,
      tip: `A ${shape} around the selection, 6 Å out`,
    },
    {
      id: 'draw',
      label: 'Draw',
      icon: 'pencil',
      forced: armed ? 'pressed' : undefined,
      tip: 'Drag on the canvas to place it · Esc stops',
    },
  ];
}

interface CutRow {
  readonly shape: Shape;
  readonly name: string;
  readonly facts: string;
  readonly picked?: boolean;
}

function CutBody(props: { shape: Shape; selected?: boolean; armed?: boolean; cuts: readonly CutRow[] }) {
  const shape = new State<Shape>(props.shape);
  return (
    <ViewStack>
      <ViewHeading>Cut</ViewHeading>
      <Segmented size="lg" iconOnly label="Shape" options={shapes} value={shape} />
      <ActionBar wide label="Cut" actions={cutActions(props.shape, props.selected ?? true, !!props.armed)} />
      {props.armed ? <Hint text="Drag on the canvas to place it. Esc stops." /> : null}
      <ViewHeading>Cuts</ViewHeading>
      {props.cuts.length ? (
        <div>
          {props.cuts.map((c) => (
            <ViewRow
              icon={shapeIcon[c.shape]}
              label={c.name}
              description={c.facts}
              aria-selected={c.picked ? 'true' : undefined}
              trailing={
                <>
                  <Button variant="ghost" size="xs" icon="sliders-horizontal" title="Options" />
                  <Button variant="ghost" size="xs" icon="eye" title="Hide" />
                  <Button variant="ghost" size="xs" icon="ellipsis" title="More" />
                </>
              }
            />
          ))}
        </div>
      ) : (
        <Hint text="No cuts yet. Pick a shape and where it goes." />
      )}
      <ConciseFold title="New cuts" meta="All representations">
        {() => <Hint text="Representations, Keep whole: as today’s New cuts." />}
      </ConciseFold>
    </ViewStack>
  );
}

const clipping = (width: number, body: () => Child) => (
  <Docked width={width} height={520}>
    <View
      title="Selection"
      view={() => (
        <ExpandableList>
          <Expandable title="Clipping" open>
            {body}
          </Expandable>
        </ExpandableList>
      )}
    />
  </Docked>
);

export const Cut: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={cutDecides} questions={questions}>
        {() => (
          <>
            <Place label="Proposed: no cut yet, Plane picked">
              {clipping(280, () => (
                <CutBody shape="plane" cuts={[]} />
              ))}
            </Place>
            <Place label="Proposed: Box picked, cuts made">
              {clipping(280, () => (
                <CutBody
                  shape="box"
                  cuts={[
                    { shape: 'box', name: 'Box 1', facts: '4 representations', picked: true },
                    { shape: 'plane', name: 'Plane 2', facts: 'All representations' },
                  ]}
                />
              ))}
            </Place>
            <Place label="Proposed: nothing selected">
              {clipping(280, () => (
                <CutBody shape="sphere" selected={false} cuts={[]} />
              ))}
            </Place>
            <Place label="Proposed: Draw armed">
              {clipping(280, () => (
                <CutBody shape="box" armed cuts={[]} />
              ))}
            </Place>
            <Place label="Proposed: long names, narrowest (180)">
              {clipping(180, () => (
                <CutBody
                  shape="cylinder"
                  cuts={[
                    {
                      shape: 'cylinder',
                      name: 'Cylinder around HEM 501',
                      facts: 'Cartoon of Polymer, Ball & Stick of Ligand',
                    },
                  ]}
                />
              ))}
            </Place>
          </>
        )}
      </MockPage>
    )),
};

// ---------------------------------------------------------------------------------------------------------------------
// The draw gesture, frame by frame

const W = 420;
const H = 240;

/** The gesture's drawing over the stage: its outline, the dimmed part, the pointer, the readout. */
type Frame = {
  readonly hint?: string;
  readonly cursor?: [number, number];
  readonly press?: [number, number];
  /** What is drawn: a dashed outline while dragging, solid with handles once made. */
  readonly box?: { x: number; y: number; w: number; h: number; made?: boolean };
  readonly circle?: { cx: number; cy: number; r: number; made?: boolean };
  readonly line?: { x1: number; y1: number; x2: number; y2: number; made?: boolean };
  readonly readout?: string;
  readonly toast?: string;
};

function Crosshair(props: { at: [number, number] }) {
  const [x, y] = props.at;
  return (
    <g stroke="var(--msui-text)" stroke-width="1.5">
      <line x1={x - 8} y1={y} x2={x + 8} y2={y} />
      <line x1={x} y1={y - 8} x2={x} y2={y + 8} />
    </g>
  );
}

function Handles(props: { points: readonly [number, number][] }) {
  return (
    <g fill="var(--msui-surface-raised)" stroke="var(--msui-focus)" stroke-width="2">
      {props.points.map(([x, y]) => (
        <rect x={x - 4} y={y - 4} width="8" height="8" rx="2" />
      ))}
    </g>
  );
}

function GestureFrame(props: { frame: Frame }) {
  const f = props.frame;
  const dash = (made?: boolean) => (made ? undefined : '6 4');
  const outline = { fill: 'none', stroke: 'var(--msui-text)', 'stroke-width': '2' };
  let dim: Child = null;
  let shape: Child = null;
  let handles: [number, number][] = [];
  if (f.box) {
    const b = f.box;
    dim = (
      <path
        d={`M0 0H${W}V${H}H0Z M${b.x} ${b.y}v${b.h}h${b.w}v${-b.h}Z`}
        fill="var(--msui-surface-sunken)"
        fill-rule="evenodd"
        opacity="0.7"
      />
    );
    shape = <rect x={b.x} y={b.y} width={b.w} height={b.h} rx="2" {...outline} stroke-dasharray={dash(b.made)} />;
    if (b.made)
      handles = [
        [b.x, b.y],
        [b.x + b.w, b.y],
        [b.x, b.y + b.h],
        [b.x + b.w, b.y + b.h],
      ];
  }
  if (f.circle) {
    const c = f.circle;
    dim = (
      <path
        d={`M0 0H${W}V${H}H0Z M${c.cx - c.r} ${c.cy}a${c.r} ${c.r} 0 1 0 ${2 * c.r} 0a${c.r} ${c.r} 0 1 0 ${-2 * c.r} 0Z`}
        fill="var(--msui-surface-sunken)"
        fill-rule="evenodd"
        opacity="0.7"
      />
    );
    shape = <circle cx={c.cx} cy={c.cy} r={c.r} {...outline} stroke-dasharray={dash(c.made)} />;
    if (c.made) handles = [[c.cx + c.r, c.cy]];
  }
  if (f.line) {
    const l = f.line;
    // the side cut away: right of the line's direction, dimmed; the arrow points to it
    const dx = l.x2 - l.x1;
    const dy = l.y2 - l.y1;
    const len = Math.hypot(dx, dy);
    const nx = -dy / len;
    const ny = dx / len;
    const far = 1000;
    dim = (
      <path
        d={`M${l.x1 - (dx / len) * far} ${l.y1 - (dy / len) * far}L${l.x2 + (dx / len) * far} ${l.y2 + (dy / len) * far}L${l.x2 + (dx / len) * far + nx * far} ${l.y2 + (dy / len) * far + ny * far}L${l.x1 - (dx / len) * far + nx * far} ${l.y1 - (dy / len) * far + ny * far}Z`}
        fill="var(--msui-surface-sunken)"
        opacity="0.7"
      />
    );
    const mx = (l.x1 + l.x2) / 2;
    const my = (l.y1 + l.y2) / 2;
    shape = (
      <>
        <line x1={l.x1} y1={l.y1} x2={l.x2} y2={l.y2} {...outline} stroke-dasharray={dash(l.made)} />
        <line x1={mx} y1={my} x2={mx + nx * 22} y2={my + ny * 22} {...outline} />
        <path
          d={`M${mx + nx * 28} ${my + ny * 28}l${-nx * 8 + (dx / len) * 5} ${-ny * 8 + (dy / len) * 5}l${-(dx / len) * 10} ${-(dy / len) * 10}Z`}
          fill="var(--msui-text)"
        />
      </>
    );
    if (l.made) handles = [[mx, my]];
  }
  return (
    <div style="position: relative; display: grid; grid-template-columns: minmax(0, 1fr); gap: var(--msui-space-2); min-width: 0; max-width: 100%;">
      <Stage width={W} height={H}>
        <div style="flex: 1; display: grid; place-items: center;">
          <Molecule size={200} />
        </div>
        <svg
          viewBox={`0 0 ${W} ${H}`}
          preserveAspectRatio="xMidYMid slice"
          aria-hidden="true"
          style="position: absolute; inset: 0; width: 100%; height: 100%;"
        >
          {dim}
          {shape}
          {f.press ? <circle cx={f.press[0]} cy={f.press[1]} r="4" fill="var(--msui-focus)" /> : null}
          <Handles points={handles} />
          {f.cursor ? <Crosshair at={f.cursor} /> : null}
        </svg>
        {f.hint ? (
          <div style="position: absolute; inset-inline: var(--msui-space-3); top: var(--msui-space-3); display: flex; justify-content: center;">
            <div class="mk-toast" role="status">
              <span class="mk-toast-icon">
                <Icon name="pencil" />
              </span>
              <span class="mk-toast-text" data-tip-overflow="">
                {f.hint}
              </span>
              <Button variant="ghost" size="sm" icon="x" title="Stop drawing (Esc)" />
            </div>
          </div>
        ) : null}
        {f.readout && f.cursor ? (
          <span
            class="mk-toast"
            style={`position: absolute; left: min(${((f.cursor[0] + 12) / W) * 100}%, calc(100% - 9rem)); top: ${((f.cursor[1] + 12) / H) * 100}%; font-size: var(--msui-text-xs);`}
          >
            {f.readout}
          </span>
        ) : null}
        {f.toast ? (
          <div style="position: absolute; inset-inline: var(--msui-space-3); bottom: var(--msui-space-3); display: flex; justify-content: center;">
            <div class="mk-toast" role="status">
              <span class="mk-toast-icon">
                <Icon name={'scissors'} />
              </span>
              <span class="mk-toast-text">{f.toast}</span>
              <Button size="sm" icon="undo-2">
                Undo
              </Button>
              <span class="mk-toast-band" style="--mk-ms: 8000ms;" aria-hidden="true" />
            </div>
          </div>
        ) : null}
      </Stage>
    </div>
  );
}

const boxHint = 'Drag to place a box · Esc cancels';

const boxFrames: [string, Frame][] = [
  ['1 · armed: Draw pressed', { hint: boxHint, cursor: [150, 70] }],
  ['2 · pressed', { hint: boxHint, cursor: [150, 70], press: [150, 70] }],
  [
    '3 · dragging: outline, the rest dimmed, its size',
    {
      hint: boxHint,
      press: [150, 70],
      cursor: [262, 160],
      box: { x: 150, y: 70, w: 112, h: 90 },
      readout: '24 × 18 Å · 12 Å deep',
    },
  ],
  [
    '4 · released: the cut made, handles, Undo',
    { box: { x: 150, y: 70, w: 112, h: 90, made: true }, toast: 'Box 1 added' },
  ],
];

const planeHint = 'Drag a line · Tab flips · Esc cancels';

const planeFrames: [string, Frame][] = [
  ['1 · armed', { hint: planeHint, cursor: [140, 200] }],
  [
    '2 · dragging the line',
    {
      hint: planeHint,
      press: [140, 200],
      cursor: [260, 50],
      line: { x1: 140, y1: 200, x2: 260, y2: 50 },
      readout: 'Plane · 38°',
    },
  ],
  ['3 · released', { line: { x1: 140, y1: 200, x2: 260, y2: 50, made: true }, toast: 'Plane 2 added' }],
];

const sphereHint = 'Drag out from the centre · Esc cancels';

const sphereFrames: [string, Frame][] = [
  [
    '1 · dragging from the centre',
    {
      hint: sphereHint,
      press: [210, 120],
      cursor: [270, 120],
      circle: { cx: 210, cy: 120, r: 60 },
      readout: '13 Å across',
    },
  ],
  ['2 · released', { circle: { cx: 210, cy: 120, r: 60, made: true }, toast: 'Sphere 3 added' }],
];

export const Draw: Story = {
  render: () =>
    mocks(() => (
      <MockPage decides={drawDecides} questions={questions}>
        {() => (
          <>
            {boxFrames.map(([label, frame]) => (
              <Place label={`Box ${label}`}>
                <GestureFrame frame={frame} />
              </Place>
            ))}
            {planeFrames.map(([label, frame]) => (
              <Place label={`Plane ${label}`}>
                <GestureFrame frame={frame} />
              </Place>
            ))}
            {sphereFrames.map(([label, frame]) => (
              <Place label={`Sphere ${label}`}>
                <GestureFrame frame={frame} />
              </Place>
            ))}
          </>
        )}
      </MockPage>
    )),
};
