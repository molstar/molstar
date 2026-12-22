/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child } from '@molstar/ui/dom';
import { GlassSplash } from './splash.js';
import type { EmptyMarkContext } from '@molstar/ui/stage/empty-stage';

// The Mol* glass as the empty canvas's mark (viewer › Stage): ui's `Stage` takes it as its `emptyMark`.

/** The Mol* wordmark as glass (`GlassSplash`), smaller on a compact stage. */
export const GlassEmptyMark = (ctx: EmptyMarkContext): Child => <GlassSplash scale={ctx.compact ? 2 : 3} />;
