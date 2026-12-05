/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The manager's preview port (plugin › Commands › Menu): a browsed row's preview is a `{ show }` value (the look menu's
// preset rows), shown while the row rests; what `show` returned takes it away at the next preview or the clear.

import type { PreviewSink } from '@molstar/ui/commands/types';

export function previewPort(): PreviewSink {
  let unshow: (() => void) | undefined;
  const clear = () => {
    unshow?.();
    unshow = undefined;
  };
  return {
    set: (p) => {
      clear();
      unshow = (p as { show?(): () => void } | undefined)?.show?.();
    },
    clear,
  };
}
