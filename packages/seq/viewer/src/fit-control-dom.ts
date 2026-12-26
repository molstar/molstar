/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Button } from '@molstar/ui/components/button/button';
import { Glyph } from '@molstar/ui/components/icon/glyph';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { render } from '@molstar/ui/dom/render';
import { onCleanup } from '@molstar/ui/dom/scope';

// The fit control's button (_spec/composition.md "Composition", The fit control): `@molstar/ui`'s button in its filled
// look (pressable at rest, not on a hover alone) and its tooltip, a chunk of its own loaded the first time a view is
// zoomed.

/** Two ends and arrows out to them: the whole from end to end. */
const WholeGlyph =
  '<path d="M3 5v14"/><path d="M21 5v14"/><path d="M7 12h10"/><path d="m10 9-3 3 3 3"/><path d="m14 9 3 3-3 3"/>';

/** Renders the button into `holder`; `title` is its tooltip and its accessible name. */
export function renderFitButton(holder: HTMLElement, title: string, onClick: () => void): () => void {
  return render(() => {
    onCleanup(installTooltips(holder));
    return Button({ size: 'xs', icon: Glyph({ glyph: WholeGlyph }), title, onClick });
  }, holder);
}
