/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stories of the viewer's own parts (packages/struct/viewer/src/parts): a UI root, and a part in both themes.

import type { Child } from '@molstar/ui/dom';

export { pattern as story } from '../patterns/support.js';

/** The same content in the light and the dark theme side by side, wrapping where the page is narrow. */
export function ThemePair(props: { children: () => Child }) {
  const side = (theme: 'light' | 'dark') => (
    <div
      data-msui-theme={theme}
      style="display: grid; align-content: start; padding: var(--msui-space-3); background: var(--msui-bg); color: var(--msui-text);"
    >
      {props.children()}
    </div>
  );
  return (
    <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-3); align-items: start;">
      {side('light')}
      {side('dark')}
    </div>
  );
}
