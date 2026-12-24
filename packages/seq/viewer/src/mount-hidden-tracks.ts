/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { Toolbar, type ToolbarItem, type ToolbarMenuSide } from '@molstar/ui/components/toolbar/toolbar';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { render } from '@molstar/ui/dom/render';
import { onCleanup } from '@molstar/ui/dom/scope';
import type { SeqViewer } from './viewer.js';

// The `HiddenTracks` part (_spec/commands.md "Hidden tracks"): a part the host places outside the view (a toolbar, a
// panel), never drawn on the canvas, which draws nothing for a hidden track so a hide moves nothing. One button with a
// menu: each hidden track, then "Show all". It is always there, disabled with the reason while no track is hidden, so
// the host's layout never shifts on a hide. Thin over `viewer.hiddenTracks` and `track.show`. Everything it adds is
// taken away by the function it returns.

export interface HiddenTracksPartOptions {
  /** Where the menu opens from the button (default `below`). */
  readonly menuSide?: ToolbarMenuSide;
}

/** Mounts the hidden tracks' list of a viewer into `element` (after whatever is in it); the function it returns takes it away. */
export function mountHiddenTracks(
  viewer: SeqViewer,
  element: HTMLElement,
  options: HiddenTracksPartOptions = {},
): () => void {
  const doc = element.ownerDocument;
  const host = doc.createElement('div');
  host.className = 'seq-hidden-tracks';
  host.style.position = 'relative';
  element.append(host);
  const hidden = viewer.hiddenTracks;
  const rows = derive(hidden, (list): readonly MenuItem[] => {
    const sections = new Set(list.map((t) => t.section));
    const out: MenuItem[] = list.map((t) => ({
      id: t.address,
      label: t.label,
      icon: 'eye',
      // sections told apart only when there is more than one
      ...(sections.size > 1 ? { group: t.section, heading: t.section } : {}),
      run: () => void viewer.execute('track.show', { address: t.address }),
    }));
    if (list.length > 1)
      out.push({
        id: 'show-all',
        label: 'Show all',
        group: '\u0001all',
        run: () => void viewer.execute('track.show', { all: true }),
      });
    return out;
  });
  const item: ToolbarItem = {
    id: 'hidden-tracks',
    icon: 'eye-off',
    label: derive(hidden, (list) => (list.length ? 'Hidden tracks: show' : 'Hidden tracks')),
    // the button looks different with a track hidden and without: the toolbar's count, over its corner, in its name
    count: derive(hidden, (list) => list.length),
    reason: derive(hidden, (list) => (list.length ? undefined : 'No hidden tracks')),
    menu: rows,
  };
  const dispose = render(() => {
    onCleanup(installTooltips(host));
    return Toolbar({
      groups: [{ id: 'hidden-tracks', label: 'Hidden tracks', items: [item] }],
      'aria-label': 'Hidden tracks',
      ...(options.menuSide ? { menuSide: options.menuSide } : {}),
    });
  }, host);
  return () => {
    dispose();
    host.remove();
  };
}
