/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `view.*` commands of panels alone (viewer › Hosts › Panels alone, What leads elsewhere): what a panel's control
// opens is a panel the page has mounted, else the page's own (`open`).

import type { StructCommand, StructPlugin } from '@molstar/struct-plugin';
import { leadCommands, type LeadsHost, type MenuOpen, type OpenAt } from './lead-commands.js';
import { ViewIds, viewNamed } from './retired.js';

export interface PanelsHost extends Pick<LeadsHost, 'changed' | 'has'> {
  /** Shows a mounted one; throws why it cannot. */
  show(view: string, at: OpenAt): void;
  /** Whether this panel is on the page now. */
  isMounted(view: string): boolean;
  readonly open?: (view: string, at: OpenAt) => void;
  /** Opens the command menu under what was pressed; resolves with why it cannot. */
  menu(at: MenuOpen | undefined): Promise<string | undefined>;
}

type Registered = StructPlugin & { addCommands(owner: string, commands: readonly StructCommand[]): () => void };

/** Registers them, there as this returns; the returned function takes them off. */
export function addPanelsCommands(plugin: StructPlugin, host: PanelsHost): () => void {
  // a page with a `view.open` of its own keeps it
  if (plugin.commands.get('view.open')) return () => {};
  const commands = leadCommands(plugin, {
    changed: host.changed,
    // a view of the page's own by the page's name for it
    named: (name) => ({ view: name, ...viewNamed(name, ViewIds) }),
    has: (view, section) => (host.isMounted(view) ? host.has(view, section) : !!host.open),
    open(view, at) {
      if (host.isMounted(view) || !host.open) host.show(view, at);
      else host.open(view, at);
    },
    menu: host.menu,
  });
  const own = [...commands.values()].flatMap(({ shortcut: _, ...c }): StructCommand[] => {
    // the list of all of them, and every key, are the page's
    if (c.id === 'view.open-commands')
      return [{ ...c, listed: false, offers: (at, ctx) => Object.keys(at).length > 0 && c.offers!(at, ctx) }];
    return c.id === 'view.state-tree' && !plugin.commands.get('state.get') ? [] : [c];
  });
  return (plugin as Registered).addCommands('panels', own);
}
