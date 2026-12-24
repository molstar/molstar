/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Icon } from '../../components/icon/icon.js';
import type { EmptyMarkContext } from '../empty-stage.js';

/** An empty stage's mark for the stories and tests (stage §4): an app gives its own. */
export const EmptyMark = (ctx: EmptyMarkContext) => (
  <span data-demo-mark="" style="display: inline-flex; color: var(--msui-text-subtle);">
    <Icon name="shapes" size={ctx.compact ? 48 : 72} />
  </span>
);
