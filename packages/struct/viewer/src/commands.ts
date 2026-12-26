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
  type StructExtension,
  type StructPlugin,
} from '@molstar/struct-plugin';
import { railGroup, type ShellLayout } from '@molstar/ui/shell/layout';
import { shellCommands } from '@molstar/ui/shell/shell-commands';
import type { ActOptions, ShellModel } from '@molstar/ui/shell/shell-model';
import type { ThemeName } from '@molstar/ui/styles/theme';
import { leadCommands, type LeadsHost, viewOf } from './lead-commands.js';
import { SceneViewId, StateTreeSection } from './views/scene/scene-state-tree.js';
import { type ControlsDisplays, layoutProblem, type PanelStates } from './values.js';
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
    'view.set-layout': { args: { controls?: ControlsDisplay; panel?: PanelState; width?: number }; result: void };
    /** The immersive session (XR) of the canvas: entered, left, or toggled (no `on`), where the browser offers it. */
    'view.xr': { args: { on?: boolean }; result: void };
    /** The canvas that could not be made (no graphics) tried again (viewer › Ports › Canvas host). */
    'view.retry-canvas': { args: NoArgs; result: void };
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
export type ControlsDisplay = (typeof ControlsDisplays)[number];
/** v5's `regionState` of the controls: the panel open, folded to the rail, or gone with the rail. */
export type PanelState = (typeof PanelStates)[number];

/** The panel's state in a layout (`view.set-layout`'s `panel`). */
export function panelState(l: ShellLayout): PanelState {
  return !l.rail ? 'hidden' : railGroup(l)?.fold ? 'collapsed' : 'full';
}

/** What the commands act on: the shell, and the viewer's own (panes, the kept layout, the theme). */
export interface ViewCommandHost extends Pick<LeadsHost, 'menu' | 'named' | 'has'> {
  readonly plugin: StructPlugin;
  readonly shell: ShellModel;
  /** The canvas's XR (none without a canvas host). */
  readonly xr?: ViewerXr;
  /** The canvas could not be made (`view.retry-canvas` may run). */
  readonly canvasFailed?: ReadonlyState<boolean>;
  /** Makes the canvas that could not be made again; none where the viewer makes none. */
  retryCanvas?(): Promise<void> | undefined;
  /** Opens a view: a pane where the person left it, any other by the shell (`context` its subject); `act`: whose act. */
  open(id: string, section?: string, context?: object, act?: ActOptions): void;
  /** The commands this page leaves out: what they show is not there (the legends). */
  readonly without?: readonly string[];
  /** Closes a view (a pane leaves the open list), or the section of it a retired part is now. */
  close(id: string, act?: ActOptions, section?: string): void;
  /** Whether a view is a stage pane (pop out, dock). */
  isPane(id: string): boolean;
  popOut(id: string, act?: ActOptions): void;
  dock(id: string, act?: ActOptions): void;
  nextTheme(): Promise<ThemeName>;
  /** Whether the legends show now. */
  readonly legendsOn: ReadonlyState<boolean>;
  /** Shows or hides the legends (toggles without `show`); whether they show now. */
  legends(show?: boolean): Promise<boolean>;
  /**
   * A click on the canvas: true when it closed an overlay (the command menu) or ended a press held for a menu, and is
   * to do nothing else.
   */
  canvasClick?(): boolean;
}

const Category = 'View';

/**
 * Whose act a run is to the shell (ui shell §2, Who did it): the person's when they ran it, under the viewer's own rules
 * (no undo step, no lock); a script's or the host's the app's.
 */
const actOf = (options: { readonly origin?: string } | undefined): ActOptions | undefined =>
  options?.origin === 'person' ? { by: 'person', under: 'app' } : undefined;

function viewCommands(host: ViewCommandHost): StructCommand[] {
  const { shell } = host;
  const t = shell.labels;
  // the panel's state and how the controls show, as a choice of them shows it: a state each, made once
  const panelIs = memoize1((panel: string) => derive(shell.layout, (l) => panelState(l) === panel));
  const controlsAre = memoize1((mode: string) => derive(shell.modeOption, (m) => m === mode));
  const view = (name: string) => viewOf(name, host.named(name));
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
  // viewer's category, `view` runs
  const shared = new Map(shellCommands<StructCommandContext>(shell).map((c) => [c.id, c]));
  const fromShell = (id: string): StructCommand => {
    const { view: _, dryRun: __, effect: ___, run, ...c } = shared.get(id)!;
    return {
      ...c,
      category: Category,
      effect: 'view',
      async run(args, ctx, signal, options) {
        return run(args as Readonly<Record<string, unknown>>, ctx, signal, options);
      },
    };
  };
  // a command whose own panel this page has not is not made: no key, no menu's row, no button of it
  const absent = new Set([
    ...(host.has('core.tab.export') ? [] : ['view.export']),
    ...(host.has('core.tab.help') ? [] : ['help.show']),
    ...(host.has(SceneViewId, StateTreeSection) ? [] : ['view.state-tree']),
    ...(host.without ?? []),
  ]);
  // what a page's panels have too (viewer › Hosts › One host)
  const leads = leadCommands(host.plugin, {
    changed: shell.views,
    named: host.named,
    has: host.has,
    open(name, { section, context }, options) {
      host.open(name, section, context as object | undefined, actOf(options));
    },
    menu: host.menu,
  });
  const lead = (id: string) => leads.get(id)!;
  const all: StructCommand[] = [
    lead('view.open'),
    lead('view.state-tree'),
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
    lead('view.export'),
    lead('view.show-section'),
    fromShell('view.back'),
    cmd<{ pane: string }>({
      id: 'view.close',
      title: 'Close a view',
      category: Category,
      effect: 'view',
      async run(args, _ctx, _signal, options) {
        host.close(view(args.pane), actOf(options), host.named(args.pane).section);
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
    // the shell's default, undoable by the shell's layout undo (where each view was left forgotten and back with it)
    // the person's last layout step back (a reset, a move): the shell's, its key mod+alt+Z
    fromShell('view.undo-layout'),
    fromShell('view.reset-layout'),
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
    cmd<{ controls?: ControlsDisplay; panel?: PanelState; width?: number }>({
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
      check(args) {
        const problem = layoutProblem(args);
        return problem && { ...problem, code: 'struct.viewer.invalid-value' };
      },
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
        const g = railGroup(shell.layout.value);
        if (args.width !== undefined && g) shell.resize(g.id, args.width, actOf(options));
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
    cmd({
      id: 'view.retry-canvas',
      title: 'Make the canvas again',
      category: Category,
      effect: 'view',
      // the stage's Retry, where the canvas could not be made: nothing to read in a list of commands
      listed: false,
      when: () => (host.canvasFailed?.value ? true : 'There is no canvas to make again'),
      ...(host.canvasFailed ? { whenChanged: host.canvasFailed } : {}),
      async run() {
        await host.retryCanvas?.();
        return {};
      },
    }),
    lead('view.open-commands'),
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
  return all.filter((c) => !absent.has(c.id));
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
