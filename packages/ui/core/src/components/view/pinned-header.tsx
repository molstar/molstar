/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child } from '../../dom/index.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/blocks.module.css.js';

/**
 * A header that stays while its body scrolls (shell §3.1): the header a row of its own outside the scrolling element,
 * the body a `ScrollArea` under it. The view frame's own header and body are this rule; a panel inside a view (an
 * inspector, a section's details) takes it here, never a sticky row of its own. The body's scrollbar lies in the view's
 * side padding (`edge`), over no field.
 */
export function PinnedHeader(props: { header: Child; children: Child; label?: string; class?: string }) {
  return (
    <div
      class={props.class ? `${classes.pinned} ${props.class}` : classes.pinned}
      role={props.label ? 'group' : undefined}
      aria-label={props.label}
      data-msui-pinned=""
    >
      <div class={classes.pinnedHeader} data-msui-pinned-header="">
        {props.header}
      </div>
      <ScrollArea edge class={classes.pinnedBody}>
        {props.children}
      </ScrollArea>
    </div>
  );
}
