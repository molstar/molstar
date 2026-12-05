/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A docked group's place, stood in for in the mocks and the pattern pages: the shell draws it in the viewer (its
// surface, the hairline on the stage's side), so a view never draws its own. Docked on the right, as the shell docks
// (the stage first, then this), and the side tooltip's edge on its left, toward the stage (`data-tip-edge`), so a cut
// row's card shows over the stage.

import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, onCleanup } from '@molstar/ui/dom';

export function Docked(props: {
  /** px, or a CSS length (`100%` at phone width). */
  width: number | string;
  /** A fixed height (the pattern pages); else it fills the frame's height. */
  height?: number;
  /** `data-*` attributes the mock's notes or scripts find the place by. */
  data?: Record<string, string>;
  children: Child;
}) {
  const width = typeof props.width === 'number' ? `${props.width}px` : props.width;
  const height = props.height === undefined ? 'min-height: 0;' : `height: ${props.height}px;`;
  const data: Record<string, string> = {};
  for (const [k, v] of Object.entries(props.data ?? {})) data[`data-${k}`] = v;
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-docked=""
      data-tip-edge="left"
      {...data}
      style={`position: relative; display: flex; flex-direction: column; flex: none; width: ${width}; max-width: 100%; ${height} background: var(--msui-surface); color: var(--msui-text); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      {props.children}
    </div>
  );
}
