/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation's chunk (viewer › Animation), loaded as it first shows: in Scene's lower half, or in a tab an app makes of
// it (`AnimationView`). One that fails to load (a redeploy since the page opened, the network) says so with Retry.

import type { ViewRenderer } from '@molstar/ui/dom';
import { LoadOnce } from '@molstar/ui/load-once';
import { lazyView } from '@molstar/ui/shell/view-host';
import type { StructViewContext } from '../../spec.js';

export const AnimationCode = new LoadOnce(() => import('./animation-view.js'));

/** Loads the chunk (once; a test or a host may load it ahead). */
export const loadAnimationPanel = () => AnimationCode.load();

/** Animation as a tab of an app's own: `{ place: 'rail-tab', id, label, view: AnimationView }`. */
export const AnimationView: ViewRenderer<StructViewContext> = lazyView(
  () => loadAnimationPanel().then((m) => m.AnimationPanel),
  { what: 'The Animation panel' },
);
