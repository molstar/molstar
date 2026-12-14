/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../components/button/button.js';
import { installTooltips } from '../../../components/tooltip/tooltip.js';
import { type Child, effect, onCleanup } from '../../../dom/index.js';
import { classes } from '../../../stage/_generated/toolbar-line.module.css.js';
import type { StageModel } from '../../../stage/stage-model.js';

// What the stage's mocks share: a resizable frame, a raised surface, a drawing.

export const Raised =
  'background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float); border-radius: var(--msui-radius-lg); color: var(--msui-text);';

/** A block of the stage's chrome, as the toolbar line draws its own: its height, its buttons', its pad, its edge. */
export function Block(props: { children: Child; label?: string }) {
  return (
    <div
      class={`${classes.segment} ${classes.options}`}
      role="group"
      aria-label={props.label}
      style="box-sizing: border-box; height: calc(9 * var(--msui-unit)); color: var(--msui-text);"
    >
      {props.children}
    </div>
  );
}

export interface Shape {
  readonly id: number;
  readonly kind: 'box' | 'disc' | 'dot';
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
  readonly color: string;
}

const Colors = ['#f3a712', '#4f9dde', '#57b894', '#d9668f', '#9a7fd1'];
export const colorOf = (i: number) => Colors[i % Colors.length];

export const SomeShapes: readonly Shape[] = Array.from({ length: 14 }, (_, i) => ({
  id: i + 1,
  kind: i % 3 === 0 ? 'disc' : 'box',
  x: 80 + ((i * 173) % 860),
  y: 90 + ((i * 97) % 300),
  w: 48 + ((i * 31) % 60),
  h: 40 + ((i * 23) % 50),
  color: colorOf(i),
}));

/** A toggle above a mock. */
export function Toggle(props: { on: State<boolean>; children: string }) {
  return (
    <Button size="sm" pressed={props.on} onClick={() => props.on.set(!props.on.value)}>
      {props.children}
    </Button>
  );
}

/** A stage's frame `width` px wide by a slider, its controls above it. */
export function Frame(props: {
  width: State<number>;
  height: number;
  stage: StageModel;
  controls?: Child;
  children: Child;
}) {
  const { width, height, stage } = props;
  effect(width, (w) => stage.setSize(w, height));
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);">
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="360"
            max="1240"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
          {derive(width, (w) => `${w} px`)}
        </label>
        {props.controls}
      </div>
      <div
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: `${height}px`,
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
        ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      >
        {props.children}
      </div>
    </div>
  );
}
