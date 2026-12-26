/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { observeResize } from '../../dom/index.js';
import { classes } from './_generated/scale-bar.module.css.js';
import { scaleBar, ScaleBarWidth } from './scale-bar-model.js';

export interface ScaleBarProps {
  /**
   * How much one CSS pixel is, in the caller's unit, told as the camera or the drawing's size changes; `undefined`:
   * nothing to measure, the bar is not drawn and takes no room.
   */
  perPixel: ReadonlyState<number | undefined>;
  /** The length in words (500 → "50 nm"). */
  format: (value: number) => string;
  /** The longest it is, and the width it takes (px; default 120), less where its parent has less. */
  maxWidth?: number;
  /** Less room than this (px; default 60): not drawn. */
  minWidth?: number;
  /** Where it is in its width; default `center`. */
  align?: 'start' | 'center' | 'end';
  /** What it is, read before the length; default "Scale". */
  label?: string;
  class?: string;
}

/**
 * A scale bar (scale-bar §2): a line with a tick at each end, as long as the round length over it. It takes `maxWidth`
 * whatever it says, so nothing beside it moves as the picture is zoomed.
 */
export function ScaleBar(props: ScaleBarProps) {
  const { perPixel, format, maxWidth = ScaleBarWidth, minWidth, align = 'center', label = 'Scale' } = props;
  const model = scaleBar({ perPixel, maxWidth, minWidth });
  const words = derive(model.value, (v) => (v === undefined ? '' : format(v)));
  const root = (
    <div
      class={props.class ? `${classes.scaleBar} ${props.class}` : classes.scaleBar}
      style={`inline-size: ${maxWidth}px`}
      data-align={align}
      hidden={derive(perPixel, (per) => per === undefined)}
    >
      <div
        class={classes.bar}
        role="img"
        aria-label={derive(words, (w) => `${label} ${w}`)}
        hidden={derive(words, (w) => !w)}
      >
        <span>{words}</span>
        <span class={classes.line} style={derive(model.width, (w) => `inline-size: ${w}px`)} />
      </div>
    </div>
  ) as HTMLElement;
  observeResize(root, () => {
    // hidden it has no size, which is no room lost
    if (!root.hidden) model.setRoom(root.clientWidth);
  });
  return root;
}
