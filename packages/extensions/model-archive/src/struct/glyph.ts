/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { IconGlyph } from '@molstar/ui/components/icon/icon';

// Model Archive's own glyph (the package's `_spec`, Viewer part): a toolbar button of an extension carries its own
// icon (viewer › Places, Canvas toolbar), drawn to the rules in `@molstar/struct-plugin`'s `commands/icons.ts` (ui's
// styles §4.1). The stub and the lazy part both import it: one module, one copy, in the app's start (the toolbar button
// and the pane tab draw before the extension loads), a few hundred bytes.

/**
 * A PAE matrix: a square split in four, a dark block on its diagonal in the two cells that compare a range with itself
 * (a stroke 2 square of 3 units reads as a solid block at 12-20 px), the two cells off the diagonal empty.
 */
export const PaeGlyph: IconGlyph =
  '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M12 3v18M3 12h18"/><rect x="6" y="6" width="3" height="3"/><rect x="15" y="15" width="3" height="3"/>';
