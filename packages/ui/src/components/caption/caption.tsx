/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { MaybeReactive } from '../../dom/index.js';
import { classes } from './_generated/caption.module.css.js';

export interface CaptionProps {
  /** What the control below sets ("Type", "Color"): muted. */
  label: string;
  /** Its current value in words ("Cartoon"): strong; also a value the strip below has no shortcut for. */
  value: MaybeReactive<string | undefined>;
  /** The label's id: the strip below is named by it (`aria-labelledby`). */
  id?: string;
  class?: string;
}

/**
 * A caption over a strip of shortcuts (styles §5, captions): the control's name muted, its current value strong after it,
 * always one line: the name keeps its width, the value fades where it is cut (styles §2) and shows whole in its tooltip
 * (`data-tip-overflow`), so the strip under it never moves. It names the value in words, which a strip of icons or
 * swatches cannot, so the strip itself carries no label. `Segmented` and `Swatches` draw it from their `label`; use it
 * alone over another strip.
 */
export function Caption(props: CaptionProps) {
  return (
    <div class={props.class ? `${classes.caption} ${props.class}` : classes.caption}>
      <span class={classes.label} id={props.id}>
        {props.label}
      </span>
      <span class={classes.value} data-tip-overflow="">
        {props.value}
      </span>
    </div>
  );
}
