/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's navigation as commands (viewer › Layout; commands.md, `view`): a rail press, Back, ✕, Pop out and Dock
// run `view.*` for every caller, so a host's own rail, a key and ours do the same. They are the page's: the viewer
// mounts them on its plugin as an extension (`viewer`) when it is created and removes them with it; a headless plugin
// has none. Effect `view`: never an undo step.

import { codedError, type StructCommand, type StructExtension } from '@molstar/struct-plugin';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { UiTheme } from './spec.js';

type NoArgs = Record<never, never>;

declare module '@molstar/struct-plugin' {
  interface StructCommandTable {
    /** A tab, a card or a stage pane, at a section; the rail's presses. */
    'view.open': { args: { view: string; section?: string; context?: object }; result: void };
    'view.show-section': { args: { view: string; section: string }; result: void };
    /** A card or a pane in the panel's place returns to where it came from. */
    'view.back': { args: NoArgs; result: void };
    'view.close': { args: { pane: string }; result: void };
    'view.pop-out': { args: { pane: string }; result: void };
    'view.dock': { args: { pane: string }; result: void };
    'view.expand': { args: { on?: boolean }; result: void };
    'view.fullscreen': { args: { on?: boolean }; result: void };
    'view.reset-layout': { args: NoArgs; result: void };
    'view.show-tabs': { args: { on?: boolean }; result: void };
    'view.next-theme': { args: NoArgs; result: { theme: UiTheme } };
  }
}

/** What the commands act on: the shell, and the viewer's own (panes, the theme). */
export interface ViewCommandHost {
  readonly shell: ShellModel;
  /** A view id as the caller named it (a part id or its last segment): undefined, none. */
  resolve(name: string): string | undefined;
  /** Whether a view is a stage pane (pop out, dock). */
  isPane(id: string): boolean;
  popOut(id: string): void;
  dock(id: string): void;
  nextTheme(): Promise<UiTheme>;
}

const Category = 'View';

function unknownView(name: string): never {
  throw codedError('struct.viewer.unknown-view', `There is no view '${name}'.`, undefined, undefined, { view: name });
}

function viewCommands(host: ViewCommandHost): StructCommand[] {
  const { shell } = host;
  const t = shell.labels;
  const view = (name: string) => host.resolve(name) ?? unknownView(name);
  const pane = (name: string) => {
    const id = view(name);
    if (!host.isPane(id))
      throw codedError('struct.viewer.not-a-pane', `'${name}' is not a stage pane.`, undefined, undefined, {
        view: name,
      });
    return id;
  };
  const cmd = <P extends object>(c: StructCommand<P>) => c as unknown as StructCommand;
  return [
    cmd<{ view: string; section?: string }>({
      id: 'view.open',
      title: 'Open a view',
      category: Category,
      effect: 'view',
      safe: true,
      async run(args) {
        const id = view(args.view);
        shell.show(id, args.section ? { section: args.section } : {});
        return {};
      },
    }),
    cmd<{ view: string; section: string }>({
      id: 'view.show-section',
      title: 'Show a section',
      category: Category,
      effect: 'view',
      safe: true,
      async run(args) {
        shell.show(view(args.view), { section: args.section });
        return {};
      },
    }),
    {
      id: 'view.back',
      title: t.backTitle,
      category: Category,
      effect: 'view',
      icon: 'chevron-left',
      when: () => (shell.backTarget(shell.card.value) ? true : t.noBack),
      async run() {
        shell.back();
        return {};
      },
    },
    cmd<{ pane: string }>({
      id: 'view.close',
      title: 'Close a view',
      category: Category,
      effect: 'view',
      async run(args) {
        shell.close(view(args.pane));
        return {};
      },
    }),
    cmd<{ pane: string }>({
      id: 'view.pop-out',
      title: 'Pop out over the canvas',
      category: Category,
      effect: 'view',
      async run(args) {
        host.popOut(pane(args.pane));
        return {};
      },
    }),
    cmd<{ pane: string }>({
      id: 'view.dock',
      title: "Dock in the panel's place",
      category: Category,
      effect: 'view',
      async run(args) {
        host.dock(pane(args.pane));
        return {};
      },
    }),
    cmd<{ on?: boolean }>({
      id: 'view.expand',
      title: t.expandTitle,
      category: Category,
      effect: 'view',
      icon: 'maximize-2',
      alias: ['expand', 'focus mode'],
      async run(args) {
        shell.toggleExpanded(args.on);
        return { message: shell.expanded.value ? t.expandedMessage : t.notExpandedMessage };
      },
    }),
    cmd<{ on?: boolean }>({
      id: 'view.fullscreen',
      title: t.fullscreenTitle,
      category: Category,
      effect: 'view',
      icon: 'fullscreen',
      when: () => shell.fullscreenAvailable.value,
      async run(args) {
        if (args.on === undefined || args.on !== shell.fullscreen.value) shell.requestFullscreen(args.on);
        return {};
      },
    }),
    {
      id: 'view.reset-layout',
      title: t.resetLayoutTitle,
      category: Category,
      effect: 'view',
      icon: 'list-restart',
      async run() {
        shell.resetLayout();
        return { message: t.layoutResetMessage };
      },
    },
    cmd<{ on?: boolean }>({
      id: 'view.show-tabs',
      title: t.toggleRailTitle,
      category: Category,
      effect: 'view',
      async run(args) {
        shell.toggleRail(args.on);
        return { message: shell.railShown.value ? t.viewsShownMessage : t.viewsHiddenMessage };
      },
    }),
    {
      id: 'view.next-theme',
      title: 'Next theme',
      category: Category,
      effect: 'view',
      icon: 'sun-moon',
      async run() {
        const theme = await host.nextTheme();
        return { data: { theme }, message: `Theme: ${theme}` };
      },
    },
  ];
}

/** The viewer's part of the plugin: its `view.*` commands, mounted while the viewer lives. */
export function viewerExtension(host: ViewCommandHost): StructExtension {
  return {
    id: 'viewer',
    title: 'Viewer',
    commands: () => viewCommands(host),
  };
}
