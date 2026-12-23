/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's navigation as commands (viewer › Layout): a rail press, Back, ✕, Pop out and Dock
// run `view.*` for every caller, so a host's own rail, a key and ours do the same. They are the page's: the viewer
// mounts them on its plugin as an extension (`viewer`) when it is created and removes them with it; a headless plugin
// has none. Effect `view`: never an undo step.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { memoize1 } from '@molstar/core/util/memoize';
import {
  codedError,
  type StructCommand,
  type StructCommandContext,
  type StructCommandReturn,
  type StructExtension,
} from '@molstar/struct-plugin';
import { railGroup, type ShellLayout } from '@molstar/ui/shell/layout';
import { shellCommands } from '@molstar/ui/shell/shell-commands';
import type { ActOptions, ShellModel } from '@molstar/ui/shell/shell-model';
import type { ThemeName } from '@molstar/ui/styles/theme';
import type { ViewerXr } from './xr.js';

type NoArgs = Record<never, never>;

// The table's own module, not the package's root: through the root, features' rows loaded after these are lost to a host
// (plugin › Composition, Extending a table).
declare module '@molstar/struct-plugin/commands/table' {
  interface StructCommandTable {
    /** A tab, a card, a page or a stage pane, at a section; `context` what it is about (the shell's subject). */
    'view.open': { args: { view: string; section?: string; context?: object }; result: void };
    /** The state tree panel (viewer › State tree), at a node (a ref or a selector of one), else at Scene's pick. */
    'view.state-tree': { args: { node?: string }; result: void };
    'view.show-section': { args: { view: string; section: string }; result: void };
    /** A card or a pane in the panel's place returns to where it came from. */
    'view.back': { args: NoArgs; result: void };
    'view.close': { args: { pane: string }; result: void };
    'view.pop-out': { args: { pane: string }; result: void };
    'view.dock': { args: { pane: string }; result: void };
    'view.expand': { args: { on?: boolean }; result: void };
    'view.fullscreen': { args: { on?: boolean }; result: void };
    'view.reset-layout': { args: NoArgs; result: void };
    /** The person's last layout step back (a reset, a move): the shell's layout undo. */
    'view.undo-layout': { args: NoArgs; result: void };
    'view.show-tabs': { args: { on?: boolean }; result: void };
    /**
     * v5's layout (viewer › Layout, Layout modes): the controls' display (`auto` by the width, `desktop` beside the
     * canvas, `compact` a bottom sheet) and the panel's state (`full`, `collapsed` to the rail, `hidden`).
     */
    'view.set-layout': { args: { controls?: ControlsDisplay; panel?: PanelState }; result: void };
    /** The immersive session (XR) of the canvas: entered, left, or toggled (no `on`), where the browser offers it. */
    'view.xr': { args: { on?: boolean }; result: void };
    'view.next-theme': { args: NoArgs; result: { theme: ThemeName } };
    /** The legends over the canvas: shown, hidden, or toggled (no `show`); kept in the settings' layout. */
    'view.legends': { args: { show?: boolean }; result: { show: boolean } };
    /** The Export view (viewer › Export), mod+E: the toolbar's export button, the canvas menu's Screenshot. */
    'view.export': { args: { section?: string; output?: string }; result: void };
    /** Help (viewer › Help): its panel opened; `?` (plugin › Keys, the defaults). */
    'help.show': { args: NoArgs; result: void };
    /** The command menu (viewer › Command menu): at a group, on one command, or as it was; open, it closes. */
    'view.open-commands': { args: { group?: string; command?: string; values?: object }; result: void };
  }
}

/** v5's controls display as the shell's mode (`outside`, `landscape`: desktop; `portrait`: compact; `reactive`: auto). */
export type ControlsDisplay = 'auto' | 'desktop' | 'compact';
/** v5's `regionState` of the controls: the panel open, folded to the rail, or gone with the rail. */
export type PanelState = 'full' | 'collapsed' | 'hidden';

/** The panel's state in a layout (`view.set-layout`'s `panel`). */
export function panelState(l: ShellLayout): PanelState {
  return !l.rail ? 'hidden' : railGroup(l)?.fold ? 'collapsed' : 'full';
}

/** What the commands act on: the shell, and the viewer's own (panes, the kept layout, the theme). */
export interface ViewCommandHost {
  readonly shell: ShellModel;
  /** The canvas's XR (none without a canvas host). */
  readonly xr?: ViewerXr;
  /** The views a name may mean (a part id, or its last segment). */
  resolve(name: string): readonly string[];
  /** Opens a view: a pane where the person left it, any other by the shell (`context` its subject); `act`: whose act. */
  open(id: string, section?: string, context?: object, act?: ActOptions): void;
  /** The cell of the row picked in Scene (the state tree opens there). */
  scenePicked?(): string | undefined;
  /** A node named by a ref or a selector of one, as the state commands name it (throws not found, ambiguous). */
  resolveNode?(what: string): Promise<string>;
  /** Closes a view (a pane leaves the open list). */
  close(id: string, act?: ActOptions): void;
  /** Whether a view is a stage pane (pop out, dock). */
  isPane(id: string): boolean;
  popOut(id: string, act?: ActOptions): void;
  dock(id: string, act?: ActOptions): void;
  /**
   * The panes' kept places forgotten (a reset of the layout: each opens at the spec's place again), back while the
   * layout returns to `before` (the reset undone) before any other change.
   */
  forgetPlaces(before: ShellLayout): void;
  nextTheme(): Promise<ThemeName>;
  /** Whether the legends show now. */
  readonly legendsOn: ReadonlyState<boolean>;
  /** Shows or hides the legends (toggles without `show`); whether they show now. */
  legends(show?: boolean): Promise<boolean>;
  /** The command menu: opened (at a group, on one command) or closed; why not, when it cannot open. */
  menu(request: { group?: string; command?: string; values?: object } | undefined): string | undefined;
  /** A click on the canvas: true when it closed an overlay (the command menu) and is to do nothing else. */
  canvasClick?(): boolean;
}

const Category = 'View';

/**
 * Whose act a run is to the shell (ui shell §2, Who did it): the person's when they ran it, under the viewer's own rules
 * (no undo step, no lock); a script's or the host's the app's.
 */
const actOf = (options: { readonly origin?: string } | undefined): ActOptions | undefined =>
  options?.origin === 'person' ? { by: 'person', under: 'app' } : undefined;

/** The state tree panel's part id (viewer › State tree). */
export const StateTreePageId = 'core.tab.state-tree';

function unknownView(name: string): never {
  throw codedError('struct.viewer.unknown-view', `There is no view '${name}'.`, undefined, undefined, { view: name });
}

function viewCommands(host: ViewCommandHost): StructCommand[] {
  const { shell } = host;
  const t = shell.labels;
  // the panel's state and how the controls show, as a choice of them shows it: a state each, made once
  const panelIs = memoize1((panel: string) => derive(shell.layout, (l) => panelState(l) === panel));
  const controlsAre = memoize1((mode: string) => derive(shell.modeOption, (m) => m === mode));
  const view = (name: string) => {
    const ids = host.resolve(name);
    if (ids.length === 1) return ids[0];
    if (ids.length === 0) return unknownView(name);
    throw codedError(
      'struct.viewer.ambiguous-view',
      `'${name}' names several views: ${ids.join(', ')}.`,
      undefined,
      undefined,
      {
        view: name,
        ids,
      },
    );
  };
  const pane = (name: string) => {
    const id = view(name);
    if (!host.isPane(id))
      throw codedError('struct.viewer.not-a-pane', `'${name}' is not a stage pane.`, undefined, undefined, {
        view: name,
      });
    return id;
  };
  const cmd = <P extends object>(c: StructCommand<P>) => c as unknown as StructCommand;
  // the shell's own commands where they are the viewer's (ui shell §3.9): its titles, icons, keys and rules, in the
  // viewer's category, `view` runs; `around` wraps its run (the viewer's part of it)
  const shared = new Map(shellCommands<StructCommandContext>(shell).map((c) => [c.id, c]));
  type ShellRun = () => Promise<StructCommandReturn<unknown>>;
  const fromShell = (id: string, around?: (run: ShellRun) => Promise<StructCommandReturn<unknown>>): StructCommand => {
    const { view: _, dryRun: __, effect: ___, run, ...c } = shared.get(id)!;
    return {
      ...c,
      category: Category,
      effect: 'view',
      async run(args, ctx, signal, options) {
        const once: ShellRun = async () => run(args as Readonly<Record<string, unknown>>, ctx, signal, options);
        return around ? around(once) : once();
      },
    };
  };
  return [
    cmd<{ view: string; section?: string; context?: object }>({
      id: 'view.open',
      title: 'Open a view',
      category: Category,
      effect: 'view',
      safe: true,
      async run(args, _ctx, _signal, options) {
        host.open(view(args.view), args.section, args.context, actOf(options));
        return {};
      },
    }),
    cmd<{ node?: string }>({
      id: 'view.state-tree',
      title: 'State tree',
      category: Category,
      effect: 'view',
      safe: true,
      icon: 'list-tree',
      alias: ['cells', 'state actions'],
      // the panel is the viewer's when the plugin has the state tree (viewer › State tree)
      when: () => (host.resolve(StateTreePageId).length ? true : 'This viewer has no state tree panel'),
      async run(args, _ctx, _signal, options) {
        const node =
          args.node !== undefined ? ((await host.resolveNode?.(args.node)) ?? args.node) : host.scenePicked?.();
        host.open(view(StateTreePageId), undefined, { node }, actOf(options));
        return {};
      },
    }),
    cmd<NoArgs>({
      id: 'help.show',
      title: 'Help',
      category: Category,
      effect: 'view',
      safe: true,
      icon: 'circle-help',
      // its key is the plugin's default (`?`, plugin › Keys); a composition without Help refuses it (`view`)
      async run(_args, _ctx, _signal, options) {
        host.open(view('core.tab.help'), undefined, undefined, actOf(options));
        return {};
      },
    }),
    cmd<{ section?: string; output?: string }>({
      id: 'view.export',
      title: 'Export',
      // told apart from the loads' downloads (plugin › Commands, Priority and aliases)
      description: 'An image, an animation or the session, to a file',
      category: Category,
      effect: 'view',
      safe: true,
      icon: 'download',
      alias: ['export', 'screenshot', 'save image'],
      shortcut: { key: 'e', mod: true },
      // `output`: an `export-output` part picked in the Image section (an animation: "Export a video…")
      async run(args, _ctx, _signal, options) {
        const act = actOf(options);
        if (args.output) host.open('core.tab.export', args.section ?? 'image', { output: args.output }, act);
        else host.open('core.tab.export', args.section, undefined, act);
        return {};
      },
    }),
    cmd<{ view: string; section: string }>({
      id: 'view.show-section',
      title: 'Show a section',
      category: Category,
      effect: 'view',
      safe: true,
      async run(args, _ctx, _signal, options) {
        shell.show(view(args.view), { section: args.section, ...actOf(options) });
        return {};
      },
    }),
    fromShell('view.back'),
    cmd<{ pane: string }>({
      id: 'view.close',
      title: 'Close a view',
      category: Category,
      effect: 'view',
      async run(args, _ctx, _signal, options) {
        host.close(view(args.pane), actOf(options));
        return {};
      },
    }),
    cmd<{ pane: string }>({
      id: 'view.pop-out',
      title: 'Pop out over the canvas',
      category: Category,
      effect: 'view',
      async run(args, _ctx, _signal, options) {
        host.popOut(pane(args.pane), actOf(options));
        return {};
      },
    }),
    cmd<{ pane: string }>({
      id: 'view.dock',
      title: "Dock in the panel's place",
      category: Category,
      effect: 'view',
      async run(args, _ctx, _signal, options) {
        host.dock(pane(args.pane), actOf(options));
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
      on: () => shell.expanded,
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
      whenChanged: shell.fullscreenAvailable,
      on: () => shell.fullscreen,
      async run(args) {
        if (args.on === undefined || args.on !== shell.fullscreen.value) shell.requestFullscreen(args.on);
        return {};
      },
    }),
    // the shell's default, undoable by the shell's layout undo; the panes' kept places forgotten with it, once the shell
    // reset (not refused: locked, unchanged), and back with its undo
    // the person's last layout step back (a reset, a move): the shell's, its key mod+alt+Z
    fromShell('view.undo-layout'),
    fromShell('view.reset-layout', async (reset) => {
      const before = shell.unheld;
      const r = await reset();
      if (r.changed) host.forgetPlaces(before);
      return r;
    }),
    cmd<{ on?: boolean }>({
      id: 'view.show-tabs',
      title: t.toggleRailTitle,
      category: Category,
      effect: 'view',
      on: () => shell.railShown,
      async run(args, _ctx, _signal, options) {
        shell.toggleRail(args.on, actOf(options));
        return { message: shell.railShown.value ? t.viewsShownMessage : t.viewsHiddenMessage };
      },
    }),
    cmd<{ controls?: ControlsDisplay; panel?: PanelState }>({
      id: 'view.set-layout',
      title: 'Set the layout',
      category: Category,
      effect: 'view',
      on: (_c, given) =>
        given?.panel
          ? panelIs(given.panel as string)
          : given?.controls
            ? controlsAre(given.controls as string)
            : undefined,
      alias: ['layout', 'controls', 'panel'],
      async run(args, _ctx, _signal, options) {
        // embedded is the host's choice (`layout.mode`, by option only: ui shell §2, Modes): a person's controls never
        // leave it, or the viewer would stay out of it for good
        if (args.controls !== undefined && shell.modeOption.value === 'embedded')
          throw codedError(
            'struct.viewer.embedded-layout',
            "This viewer is embedded: its page sets how its controls show, so they can't change here.",
            undefined,
            undefined,
            { field: 'controls' },
          );
        if (args.controls !== undefined) shell.setModeOption(args.controls);
        if (args.panel !== undefined) {
          const act = actOf(options);
          shell.toggleRail(args.panel !== 'hidden', act);
          const g = railGroup(shell.layout.value);
          if (args.panel === 'collapsed' && g) shell.fold(g.id, act);
          else if (args.panel !== 'hidden' && g) shell.unfold(g.id, undefined, act);
        }
        return {};
      },
    }),
    cmd<{ on?: boolean }>({
      id: 'view.xr',
      title: 'XR',
      category: Category,
      effect: 'view',
      icon: 'glasses',
      alias: ['vr', 'ar', 'virtual reality', 'augmented reality', 'headset'],
      when: () => (host.xr?.supported.value ? true : 'This browser offers no XR session here'),
      ...(host.xr ? { whenChanged: host.xr.supported } : {}),
      on: () => host.xr?.presenting ?? false,
      async run(args) {
        const xr = host.xr;
        if (!xr?.supported.value)
          throw codedError('struct.viewer.xr-unavailable', 'This browser offers no XR session here');
        await xr.set(args.on);
        return { message: xr.presenting.value ? 'XR session started' : 'XR session ended' };
      },
    }),
    cmd<{ group?: string; command?: string; values?: object }>({
      id: 'view.open-commands',
      title: 'Search commands',
      category: Category,
      effect: 'view',
      // the command menu's icon wherever it is drawn (the rail's corner, Home's footer); a search field keeps `search`
      icon: 'command',
      shortcut: { key: 'k', mod: true },
      // no params: a key or the rail opens it as it is (a toggle); a host's args name where
      async run(args) {
        const open = args.group !== undefined || args.command !== undefined;
        const reason = host.menu(open ? args : undefined);
        if (reason) throw codedError('struct.viewer.menu-blocked', reason);
        return {};
      },
    }),
    cmd<{ show?: boolean }>({
      id: 'view.legends',
      title: 'Show or hide legends',
      category: Category,
      effect: 'view',
      icon: 'swatch-book',
      alias: ['legends', 'legend', 'hide legends', 'show legends'],
      on: () => host.legendsOn,
      async run(args) {
        const show = await host.legends(args.show);
        return { data: { show }, message: show ? 'Legends shown' : 'Legends hidden' };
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
    // the page's overlays a click on the canvas closes, that click doing nothing else (viewer › Command menu, Escape's one order)
    init: (ctx) => (host.canvasClick ? ctx.canvasClicks.take(() => host.canvasClick!()) : undefined),
  };
}
