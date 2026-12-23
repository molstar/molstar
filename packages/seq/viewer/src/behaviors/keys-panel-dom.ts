/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { keyBindings } from '@molstar/seq-viewer/keys';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import { BindingGroups } from '@molstar/ui/commands/bindings-view';
import { FloatingCard } from '@molstar/ui/components/card/floating-card';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { rememberFocus } from '@molstar/ui/dom/focus';
import { render } from '@molstar/ui/dom/render';
import { onCleanup } from '@molstar/ui/dom/scope';

// The keys panel's DOM (_spec/behaviors.md "Behaviors", keysPanel): `@molstar/ui`'s card in the canvas's corner with its
// list of keys and gestures; a lazy chunk, asked for at the panel's first open. Internal: the behavior is the way in.

const Title = 'Keys and gestures';

/** @internal The panel over the canvas while `open`; the returned function takes it away. */
export function mountKeysPanel(
  container: HTMLElement,
  viewer: SeqViewer,
  open: ReadonlyState<boolean>,
  close: () => void,
): () => void {
  let end: (() => void) | undefined;
  const sync = (shown: boolean) => {
    end?.();
    end = undefined;
    if (!shown) return;
    // non-modal (no trap): closed with the focus in it, what opened it has it again, else the canvas
    const giveBack = rememberFocus(() => container);
    // the card's room: past a short canvas's bottom (it floats over what follows), never past the window's; the pointer
    // goes through it to the canvas
    const room = container.ownerDocument.createElement('div');
    room.className = 'seq-keys-panel';
    Object.assign(room.style, {
      position: 'absolute',
      inset: '0 0 auto',
      height: 'min(420px, 80vh)',
      zIndex: 'var(--msui-z-overlay)',
      pointerEvents: 'none',
    });
    container.append(room);
    let card: HTMLElement | undefined;
    const dispose = render(() => {
      onCleanup(installTooltips(room));
      return FloatingCard({
        title: Title,
        at: 'top-right',
        width: 360,
        onClose: close,
        ref: (el) => {
          card = el;
        },
        children: BindingGroups({ groups: keyBindings(viewer) }),
      });
    }, room);
    // the card, not its Close: nothing was chosen, so no ring, no tip, and Enter closes nothing (as the shell's layers)
    if (card) {
      card.tabIndex = -1;
      card.style.outline = 'none';
      card.focus({ preventScroll: true });
    }
    end = () => {
      giveBack(room);
      dispose();
      room.remove();
    };
  };
  sync(open.value);
  const stop = open.listen(sync);
  return () => {
    stop();
    end?.();
  };
}
