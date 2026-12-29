/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { shownScale } from '@molstar/core/util/input/event-offset';
import { type MenuItem, openMenu } from '@molstar/ui/components/context-menu/context-menu';
import type { HeadersBehavior } from './behaviors/headers.js';
import type { HeaderMenu, HeaderMenuItem, HeaderMenuPortFactory } from './header-entries.js';

// The header menu's default adapter (_spec/composition.md "Ports", Header menu): `@molstar/ui`'s context menu in the canvas's
// element, at the place in the canvas. Its keyboard is the menu's (the first item focused, the arrows, Enter, Esc, a
// press outside), and closed it gives the focus back to the canvas. An item with a submenu opens it as a flyout beside
// its row (the menu staying open, the row marked): by a click, →, Enter, Space or the pointer resting on it
// (`submenuRestMs`); ← or Esc in the flyout closes it alone, a choice closes all. A scheme previews while its row is
// focused or hovered, and a menu closed without a choice (a flyout too) ends the preview in nothing. Its events are its
// own: the view under it never gets them (`overlay-events.ts`).
// Opened from a drawn part (a "⋯", a chip), it is by an element in that part's box while it is open: the part is a button
// to the menu as any (`openMenu`: a press on it closes it, it goes with its header).

/** @internal `@molstar/ui`'s context menu over the canvas: one at a time (the lazy chunk `headerMenuOverlay()` loads). */
export function contextMenuPort(): HeaderMenuPortFactory {
  return (container) => {
    if (!container) return { show() {}, hide() {} };
    let close: (() => void) | undefined;
    return {
      show(menu, place, behavior) {
        close?.();
        const r = container.getBoundingClientRect();
        const seat = place.part === undefined ? undefined : seatOf(container, menu, place.part, behavior);
        // the place is in the canvas's px, the menu's point the window's
        const at = seat
          ? { below: seat.el }
          : {
              x: r.left + place.x * shownScale(r.width, container.offsetWidth),
              y: r.top + place.y * shownScale(r.height, container.offsetHeight),
            };
        const itemOf = (it: HeaderMenuItem, i: number): MenuItem => ({
          id: `${it.name}:${i}`,
          label: it.kind === 'state' && it.text ? `${it.label} (${it.text})` : it.label,
          ...(it.icon ? { icon: it.icon } : {}),
          ...(it.enabled ? {} : { reason: it.why ?? 'Not available' }),
          ...(it.key ? { keys: it.key } : {}),
          ...(it.checked !== undefined ? { choice: true, on: it.checked } : {}),
          ...(it.separated ? { separated: true } : {}),
          ...(it.items ? { items: it.items.map(itemOf) } : {}),
          // a row focused or hovered previews its choice (a scheme), when its command has a preview
          onActive: () => {
            if (!it.items && it.enabled) behavior.preview(it);
          },
          run: () => void behavior.runItem(it),
        });
        const items = menu.groups.flat().map(itemOf);
        let done = false;
        close = openMenu(at, items, {
          // in the canvas's own element, where its overlay's events are kept from the view (`overlay-events.ts`)
          root: container,
          onClose: () => {
            seat?.end();
            if (done) return;
            done = true;
            close = undefined;
            behavior.closeMenu();
          },
          // titled with what it is about; a flyout closed alone ends its preview, the rest of the menu stays
          title: menu.title,
          restMs: behavior.submenuRestMs,
          onSubmenuClose: () => behavior.cancelPreview(),
        });
      },
      hide() {
        const c = close;
        close = undefined;
        c?.();
      },
      dispose() {
        this.hide();
      },
    };
  };
}

/** An element in the box of a drawn part of the menu's header, moved with it; not drawn while the part is out of sight. */
function seatOf(container: HTMLElement, menu: HeaderMenu, part: string, behavior: HeadersBehavior) {
  const el = container.ownerDocument.createElement('div');
  el.dataset.headerMenuSeat = '';
  // its look is the canvas's, and its name the view's own words say
  el.setAttribute('aria-hidden', 'true');
  el.setAttribute('aria-haspopup', 'menu');
  Object.assign(el.style, { position: 'absolute', cursor: 'pointer' });
  const place = () => {
    const { section, track } = menu.target;
    const g = behavior.geometry.value.find((h) => h.target.section === section && h.target.track === track);
    const box = g?.shown ? [...g.slots, ...g.states].find((s) => s.name === part)?.box : undefined;
    el.style.display = box ? '' : 'none';
    if (box)
      for (const [k, v] of [
        ['left', box.x],
        ['top', box.y],
        ['width', box.width],
        ['height', box.height],
      ] as const)
        el.style[k] = `${v}px`;
  };
  place();
  const stop = behavior.geometry.listen(place);
  container.append(el);
  return {
    el,
    end() {
      stop();
      el.remove();
    },
  };
}
