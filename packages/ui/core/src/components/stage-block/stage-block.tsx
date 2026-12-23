/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child, MaybeReactive } from '../../dom/index.js';
import { classes } from './_generated/stage-block.module.css.js';
import { CutText } from '../cut-text/cut-text.js';

export interface StageBlockProps {
  /** Its accessible name (`role="group"`). */
  'aria-label'?: MaybeReactive<string>;
  children: Child;
  class?: string;
  /** Its tooltip (a pane's label: what its double click does). */
  'data-tip'?: MaybeReactive<string | undefined>;
  onDblClick?: (e: MouseEvent) => void;
}

/**
 * A block over the stage beside or under the toolbar line (stage §3.2): a deck, a pane's label. Drawn as the line's
 * segments are: one height, pad, edge, radius and shadow; its buttons 28 and bare, a toolbar in it too.
 */
export function StageBlock(props: StageBlockProps) {
  return (
    <div
      class={props.class ? `${classes.block} ${props.class}` : classes.block}
      role="group"
      aria-label={props['aria-label']}
      data-stage-block=""
      data-tip={props['data-tip']}
      onDblClick={props.onDblClick}
    >
      {props.children}
    </div>
  );
}

/** Words in a `StageBlock`, as far in as a button's, cut where the room is short. */
export function StageBlockWords(props: { children: Child }) {
  return <CutText text={props.children} class={classes.words} />;
}
