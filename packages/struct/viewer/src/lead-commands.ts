/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `view.*` commands a panel's controls lead by (viewer › Hosts › One host): the same in a viewer and in a page, which
// say what is there and open it.

import { codedError, type StructCommand, type StructPlugin, type StructRunOptions } from '@molstar/struct-plugin';
import type { ReadonlyState } from '@molstar/core/reactive';
import { GoneModuleError, PerhapsGoneModuleError } from '@molstar/core/util/load-module';
import { DefaultContentWords } from '@molstar/ui/components/content/content-state';
import { hasCommands, type MenuAt } from './views/leads.js';
import type { ViewNamed } from './retired.js';

/** Where a control leads: a view by its part's id (`core.tab.home`), at a section, about something. */
export interface OpenAt {
  readonly section?: string;
  readonly context?: unknown;
}

export type MenuOpen = MenuAt & { readonly values?: object };

export interface LeadsHost {
  /** Changes as what can be opened comes and goes. */
  readonly changed: ReadonlyState<unknown>;
  /** What a control's name for a view means here. */
  named(name: string): ViewNamed;
  /** Whether that view is there now, with that section (none: any). */
  has(view: string, section?: string): boolean;
  /** Opens it, by its id; throws why it cannot. */
  open(view: string, at: OpenAt, options?: Pick<StructRunOptions, 'origin'>): void;
  /** The command menu opened there, or with nothing named opened or closed: why it cannot (`menuCode`: its code did not load). */
  menu(at: MenuOpen | undefined): string | undefined | Promise<string | undefined>;
}

const Scene = 'core.tab.scene';
const Export = 'core.tab.export';

/** The one view a name means; throws that there is none, or those it may be. */
export function viewOf(name: string, { view, may }: ViewNamed): string {
  if (view !== undefined) return view;
  if (!may.length)
    throw codedError('struct.viewer.unknown-view', `There is no view '${name}'.`, undefined, undefined, { view: name });
  const text = `'${name}' names several views: ${may.join(', ')}.`;
  throw codedError('struct.viewer.ambiguous-view', text, undefined, undefined, { view: name, ids: may });
}

/** The command menu's code, a chunk of either host: one that does not load is the run's failure, with its Retry. */
export const menuCode = <T>(load: () => Promise<T>): Promise<T> =>
  load().catch((e: unknown) => {
    const { couldNotLoad, pageUpdated } = DefaultContentWords;
    const isGone = e instanceof GoneModuleError;
    const perhaps = isGone || (e instanceof PerhapsGoneModuleError && 'perhaps');
    const text = (isGone ? pageUpdated : couldNotLoad)('The command menu');
    throw codedError('struct.viewer.menu-failed', text, undefined, e, perhaps ? { isGone: perhaps } : undefined);
  });

/**
 * The node named by a ref or a selector of one, as the state commands name it (plugin › Tools › State tree); `signal`:
 * the run it is part of, whose origin it has and whose end tells of it.
 */
async function nodeNamed(plugin: StructPlugin, ref: string, signal: AbortSignal): Promise<string> {
  const r = await plugin.commands.run('state.get', { ref }, { signal });
  if (r.ok) return (r.value as { ref: string }).ref;
  throw codedError(r.detail?.code ?? 'struct.state.not-found', r.message, undefined, undefined, r.detail?.data);
}

/** By id. */
export function leadCommands(plugin: StructPlugin, host: LeadsHost): ReadonlyMap<string, StructCommand> {
  type Exports = { section?: string; output?: string };
  type Args = { view: string; section?: string; context?: object };
  const leads = (name: string, section?: string) => {
    const at = host.named(name);
    return at.view !== undefined && host.has(at.view, section ?? at.section);
  };
  const open = (name: string, at: OpenAt, options?: Pick<StructRunOptions, 'origin'>) => {
    const named = host.named(name);
    host.open(viewOf(name, named), { ...at, section: at.section ?? named.section }, options);
  };
  const view = { category: 'View', effect: 'view', safe: true, whenChanged: host.changed } as const;
  const opens = (id: string, title: string): StructCommand<Args> => ({
    ...view,
    id,
    title,
    offers: (a: Partial<Args>) => leads(String(a.view), a.section),
    async run({ view: name, ...at }, _ctx, _signal, options) {
      open(name, at, options);
      return {};
    },
  });
  const all = [
    opens('view.open', 'Open a view'),
    opens('view.show-section', 'Show a section'),
    {
      ...view,
      id: 'view.export',
      title: 'Export',
      // told apart from the loads' downloads (plugin › Commands, Priority and aliases)
      description: 'An image, an animation or the session, to a file',
      icon: 'download',
      alias: ['export', 'screenshot', 'save image'],
      shortcut: { key: 'e', mod: true },
      offers: (a: Exports) => leads(Export, a.section ?? (a.output ? 'image' : undefined)),
      // `output`: an `export-output` part picked in the Image section (an animation: "Export a video…")
      async run({ section, output }, _ctx, _signal, options) {
        open(Export, output ? { section: section ?? 'image', context: { output } } : { section }, options);
        return {};
      },
    } satisfies StructCommand<Exports>,
    {
      ...view,
      id: 'view.state-tree',
      title: 'State tree',
      icon: 'list-tree',
      alias: ['cells', 'state actions'],
      offers: () => leads(Scene, 'state-tree'),
      // in Scene's place (viewer › State tree)
      async run({ node }, _ctx, signal, options) {
        const context = node === undefined ? undefined : { node: await nodeNamed(plugin, node, signal) };
        open(Scene, { section: 'state-tree', context }, options);
        return {};
      },
    } satisfies StructCommand<{ node?: string }>,
    {
      id: 'view.open-commands',
      title: 'Search commands',
      category: 'View',
      effect: 'view',
      // the command menu's icon wherever it is drawn (the rail's corner, Home's footer); a search field keeps `search`
      icon: 'command',
      shortcut: { key: 'k', mod: true },
      // at a group or a command there is not, no control leads (a family's button)
      offers: (at) => hasCommands(plugin, at),
      // no params: a key or the rail opens it as it is (a toggle); a host's args name where
      async run(at) {
        const why = await host.menu(at.group !== undefined || at.command !== undefined ? at : undefined);
        if (why) throw codedError('struct.viewer.menu-blocked', why);
        return {};
      },
    } satisfies StructCommand<MenuOpen>,
  ];
  return new Map((all as unknown as StructCommand[]).map((c) => [c.id, c]));
}
