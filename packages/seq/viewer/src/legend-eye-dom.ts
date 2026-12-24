/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Button } from '@molstar/ui/components/button/button';
import { Glyph } from '@molstar/ui/components/icon/glyph';
import { lucideEye } from '@molstar/ui/components/icon/lucide/eye';
import { lucideEyeOff } from '@molstar/ui/components/icon/lucide/eye-off';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { render } from '@molstar/ui/dom/render';
import { onCleanup } from '@molstar/ui/dom/scope';

// The Legend part's eyes (_spec/commands.md "Legends", A layer's eye): `@molstar/ui`'s ghost icon button and its tooltip,
// a chunk of their own that the part loads the first time it draws an eye (the default viewer's first chunk carries
// none of the button, the tooltip or the DOM runtime they need). Each returns what takes it away.

export interface EyeButton {
  /** Its name: its tooltip and accessible name ("Visibility of Contacts", one name shown or hidden). */
  readonly title: string;
  /** The eye-off (its layer hidden), else the eye. */
  readonly off: boolean;
  /** It opens a menu (a legend over several layers). */
  readonly menu: boolean;
  /** A toggle (one layer): pressed while shown, `aria-pressed` its state, drawn as an eye (`data-eye`). */
  readonly pressed?: boolean;
  onClick(button: HTMLElement): void;
}

/** Renders an eye into `holder`. */
export function renderEye(holder: HTMLElement, eye: EyeButton): () => void {
  return render(() => {
    const b = Button({
      variant: 'ghost',
      size: 'xs',
      icon: Glyph({ glyph: eye.off ? lucideEyeOff : lucideEye }),
      title: eye.title,
      ...(eye.pressed === undefined ? {} : { pressed: eye.pressed, 'data-eye': '' }),
      onClick: (ev) => eye.onClick(ev.currentTarget as HTMLElement),
    }) as HTMLElement;
    if (eye.menu) b.setAttribute('aria-haspopup', 'menu');
    return b;
  }, holder);
}

/** The tooltip the eyes' `data-tip` shows, in `root`. */
export function eyeTooltips(root: HTMLElement): () => void {
  return render(() => {
    onCleanup(installTooltips(root));
    return null;
  }, root);
}
