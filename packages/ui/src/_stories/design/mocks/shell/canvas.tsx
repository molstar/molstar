/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MaybeReactive } from '../../../../dom/index.js';
import type { Rect } from './frame.js';

// The stand-in content: a canvas of coloured shapes at a fixed scale (its shapes stay put while its box keeps its
// size), the press that focuses it (D1), and the marker at the free rectangle's centre.

const shapes = [
  { kind: 'circle', x: 140, y: 120, r: 46, fill: '#e4572e' },
  { kind: 'rect', x: 300, y: 80, w: 110, h: 80, fill: '#29335c' },
  { kind: 'circle', x: 520, y: 210, r: 60, fill: '#f3a712' },
  { kind: 'rect', x: 700, y: 140, w: 90, h: 130, fill: '#669bbc' },
  { kind: 'circle', x: 260, y: 330, r: 38, fill: '#a8c686' },
  { kind: 'rect', x: 420, y: 340, w: 150, h: 60, fill: '#c1121f' },
  { kind: 'circle', x: 860, y: 380, r: 44, fill: '#7b2cbf' },
  { kind: 'rect', x: 60, y: 380, w: 80, h: 70, fill: '#2a9d8f' },
] as const;

/** The canvas's focus, shared with its ring (drawn on the free rectangle: in `over` the canvas's edges are under the parts). */
export class CanvasFocus {
  readonly focused = new State(false);
  readonly lastKey = new State('');
}

export interface ShapesCanvasProps {
  focus: CanvasFocus;
  /** Whether a press moves the focus to it (D1: on in `over`, by `focusOnPress` in `beside`). */
  focusOnPress: MaybeReactive<boolean>;
  /** Dimmed (a view placed over it). */
  dim?: ReadonlyState<number>;
  /** Paused (a view replacing it): a word over it. */
  paused?: ReadonlyState<boolean>;
}

/** The canvas: shapes drawn at their own scale from the box's top left, so its box's size shows as what is cut. */
export function ShapesCanvas(props: ShapesCanvasProps) {
  const { focused, lastKey } = props.focus;
  const focusOnPress = typeof props.focusOnPress === 'boolean' ? new State(props.focusOnPress) : props.focusOnPress;
  return (
    <div
      data-canvas=""
      role="group"
      aria-roledescription="canvas"
      aria-label="Canvas"
      tabIndex={0}
      style={{
        position: 'relative',
        width: '100%',
        height: '100%',
        overflow: 'hidden',
        outline: 'none',
        background: 'var(--msui-surface-sunken)',
      }}
      onMouseDown={(e) => {
        // The press is the mock's (no focus by the browser): it focuses only where the draft says.
        e.preventDefault();
        if ((focusOnPress as ReadonlyState<boolean>).value)
          (e.currentTarget as HTMLElement).focus({ preventScroll: true });
      }}
      onFocusIn={() => focused.set(true)}
      onFocusOut={() => focused.set(false)}
      onKeyDown={(e) => lastKey.set(e.key)}
    >
      <svg
        width="960"
        height="480"
        viewBox="0 0 960 480"
        style="position: absolute; left: 0; top: 0;"
        aria-hidden="true"
      >
        <g style={{ opacity: props.dim ? derive(props.dim, (d) => String(d)) : '1' }}>
          {shapes.map((s) =>
            s.kind === 'circle' ? (
              <circle cx={s.x} cy={s.y} r={s.r} fill={s.fill} />
            ) : (
              <rect x={s.x} y={s.y} width={s.w} height={s.h} rx={6} fill={s.fill} />
            ),
          )}
        </g>
      </svg>
      {props.paused ? (
        <div
          data-paused=""
          style={{
            position: 'absolute',
            inset: '0',
            display: derive(props.paused, (p) => (p ? 'grid' : 'none')),
            placeItems: 'center',
            color: 'var(--msui-text-muted)',
          }}
        >
          Content paused
        </div>
      ) : null}
    </div>
  );
}

/** A marker at the centre of `rect` (the shell's coordinates), sliding there (200 ms, none under reduced motion). */
export function CentreMarker(props: { rect: ReadonlyState<Rect> }) {
  return (
    <div
      class="mock-slide"
      data-marker=""
      style={{
        position: 'absolute',
        left: '0',
        top: '0',
        width: '24px',
        height: '24px',
        margin: '-12px 0 0 -12px',
        transform: derive(props.rect, (r) => `translate(${r.x + r.width / 2}px, ${r.y + r.height / 2}px)`),
      }}
    >
      <svg width="24" height="24" viewBox="0 0 24 24" aria-hidden="true">
        <circle cx="12" cy="12" r="9" fill="none" stroke="var(--msui-accent)" stroke-width="2" />
        <path d="M12 0v8M12 16v8M0 12h8M16 12h8" stroke="var(--msui-accent)" stroke-width="2" />
      </svg>
    </div>
  );
}

/** The focused canvas's ring and the line "keys reach the canvas", on `rect` (the shell's coordinates). */
export function FocusRing(props: { focus: CanvasFocus; rect: ReadonlyState<Rect> }) {
  const { focused, lastKey } = props.focus;
  const r = props.rect;
  return (
    <div
      class="mock-box"
      data-focus-ring=""
      style={{
        position: 'absolute',
        left: derive(r, (x) => `${x.x}px`),
        top: derive(r, (x) => `${x.y}px`),
        width: derive(r, (x) => `${x.width}px`),
        height: derive(r, (x) => `${x.height}px`),
        boxShadow: 'inset 0 0 0 2px var(--msui-accent)',
        display: derive(focused, (f) => (f ? 'block' : 'none')),
      }}
    >
      <div
        data-keys-line=""
        style={{
          position: 'absolute',
          left: '50%',
          bottom: '12px',
          transform: 'translateX(-50%)',
          padding: '2px 8px',
          borderRadius: '10px',
          background: 'var(--msui-surface-raised)',
          color: 'var(--msui-text)',
          whiteSpace: 'nowrap',
        }}
      >
        {derive(lastKey, (k) => (k ? `keys reach the canvas · last: ${k}` : 'keys reach the canvas'))}
      </div>
    </div>
  );
}
