/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `createStructViewer` (viewer › Composition): the shell over a plugin
// already made. It resolves the spec's places, registers the tabs, the on-demand panels and the panes with `@molstar/ui`'s shell, mounts
// the `view.*` commands on the plugin, binds the stage and the status to the plugin's models, keeps the layout and the
// theme in the `layout` store, renders into `element`, and attaches the canvas when a host gives one. Disposal runs it
// backwards; a creation that fails half way disposes what it made before it rejects (EC-241).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { rootKeys } from '@molstar/ui/commands/root-keys';
import { domView, type ViewRenderer, render } from '@molstar/ui/dom';
import { LogProblems } from '@molstar/ui/log/log-model';
import '@molstar/ui/styles/base';
import { followChangedViews } from './changed-marks.js';
import { BandMaxShare, viewOpen } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewContext, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { FoldedBands } from '@molstar/ui/shell/parts/bands';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { StageModel } from '@molstar/ui/stage/stage-model';
import type { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import { focusBack } from '@molstar/ui/status/focus';
import type { StatusModel } from '@molstar/ui/status/status-model';
import {
  type CanvasHost,
  addStructLabelWords,
  codedError,
  registerStructIcons,
  type StructPlugin,
  type StructResult,
  type StructView,
} from '@molstar/struct-plugin';
import { bindBand } from './bands.js';
import type { DomCanvasOptions } from './dom-canvas-host.js';
import type { KeptItem } from './views/settings/settings-model.js';
import { viewerExtension } from './commands.js';
import { PanePlaces } from './layout.js';
import { CornerOverlays } from './overlays.js';
import { StagePanes } from './panes.js';
import { composePlaces, partIdsOf, placeEditors, placeState, type ResolvedPlaces, sectionWhen } from './places.js';
import {
  DefaultStagePaneBox,
  DefaultStructViewerSpec,
  DefaultViewerLayout,
  hoverPlacement,
  type StructViewContext,
  type StructViewerSpec,
} from './spec.js';
import { bindStage, StructStage, storyBarShown, toolbarGroups } from './stage.js';
import { followMessageSeconds, statusBridge } from './status.js';
import { defineViewerStyles, setTheme, themeState, viewerStylesElement } from './theme.js';
import { ViewerRoot } from './root.js';
import {
  nextTheme,
  ThemeAttribute,
  themeKind,
  ThemeLabels,
  type ThemeName,
  ThemeNames,
} from '@molstar/ui/styles/theme';
import { watchTheme } from '@molstar/ui/styles/theme-change';
import { CommandMenuModel } from './views/menu/menu-model.js';
import {
  legendsShown,
  setLegendsDefault,
  setLegendsShown,
  StageLooks,
  topRightOccupied,
} from './views/looks/stage-looks.js';
import { CommandMenuLayer } from './views/menu/menu-view.js';
import { selectionChrome } from './views/selection/selection-bar-view.js';
import { framesChrome } from './views/trajectory/frames-bar.js';
import { closeNarrationWhenHidden, openStoryOnLoad, StoryCardId } from './views/story/story-card-view.js';
import { hostsPromptChrome } from './hosts-prompt.js';
import { scenePickedCell } from './views/scene/scene-picked.js';
import { followLogFilter } from './views/history/history-tab.js';
import { type ViewerXr, withXr, XrPort } from './xr.js';
import { standardParts } from '@molstar/ui/shell/standard-parts';

/** What a host gives `createStructViewer` beside the spec. */
export interface StructViewerOptions {
  /**
   * The canvas host for the stage's element (the page's `domCanvasHost`): attached once the stage is in the page,
   * unless the plugin has a view already, given the device's backend and power preference and what the spec's canvas
   * draws (`StructViewerSpec.canvas`: its effects and passes). None: no canvas (a test, a host that attaches its own).
   */
  readonly canvasHost?: (element: HTMLElement, device: DomCanvasOptions) => CanvasHost;
  /**
   * What the page keeps between visits beside the plugin's stores (an app's: its theme in the browser), each a name, a
   * value and its forget: Settings' Storage lists them (viewer › Settings). None: the page keeps nothing of its own.
   */
  readonly kept?: ReadonlyState<readonly KeptItem[]>;
  /** The timers the status's fade, the tasks' wait, the layout's and the bands' writes run on (a test's fake ones). */
  readonly timers?: { setTimeout(fn: () => void, ms: number): unknown; clearTimeout(id: unknown): void };
}

/** The viewer a host gets: its parts' models, and its disposal. */
export interface StructViewer {
  readonly plugin: StructPlugin;
  readonly spec: StructViewerSpec;
  readonly shell: ShellModel;
  readonly stage: StageModel;
  readonly status: StatusModel;
  readonly theme: ReadonlyState<ThemeName>;
  /** The viewer's root element (inside the host's element). */
  readonly root: HTMLElement;
  /** The attached view, when a canvas host was given. */
  readonly view: StructView | undefined;
  /** What the page keeps beside the plugin's stores (`StructViewerOptions.kept`; none: empty). */
  readonly kept: ReadonlyState<readonly KeptItem[]>;
  /** The canvas's XR (viewer › Stage › The toolbar, XR): offered or not, presenting, `view.xr`. */
  readonly xr: ViewerXr;
  /** The command menu (viewer › Command menu): `open` at a group (a family's button) or on one command. */
  readonly menu: CommandMenuModel;
  /** The spec's places resolved (viewer › Composition): overrides applied, the order lists' order. */
  readonly places: ResolvedPlaces;
  /** The one editor registry every form of the viewer draws with (viewer › Places, Editor). */
  readonly editors: ParamsEditors;
  /** The stage panes open, by id, in order (viewer › Layout › Stage panes): a pane's toolbar button is pressed. */
  readonly panes: ReadonlyState<readonly string[]>;
  /**
   * Runs a command by id as the person would (a part's button). `gesture`: the runs of one drag with it are one undo
   * step (a command that coalesces). A gesture's id is unique to it (a new text per press); it ends at
   * `plugin.commands.endGesture(id)` (a transaction's commit does it: ui commands §4.8), else when a command with
   * another id, or none, runs.
   */
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /**
   * Resolves once the plugin settled and the viewer's own pending writes are written (the kept layout's, debounced:
   * viewer › Layout), so nothing of the viewer runs later from a timer. For tests and hosts that wait for a quiet viewer.
   */
  settle(): Promise<void>;
  /** Writes what is pending (the kept layout), then disposes: no timer outlives the viewer. */
  dispose(): Promise<void>;
}

/** The shell's view of a part's renderer: the shell's context with the plugin and the viewer. */
function wrap(r: ViewRenderer<StructViewContext>, viewer: StructViewer): ViewRenderer<ShellViewContext> {
  return {
    mount: (host, ctx, scope) =>
      r.mount(host, Object.assign(Object.create(ctx) as ShellViewContext, { plugin: viewer.plugin, viewer }), scope),
  };
}

/** The shell's own options from the layout spec. */
function shellMode(spec: StructViewerSpec) {
  const mode = spec.layout?.mode ?? 'auto';
  return { mode, compactWidth: spec.layout?.compactBelowPx ?? DefaultViewerLayout.compactBelowPx } as const;
}

/**
 * Mounts the default UI into `element` over `plugin` (viewer › Composition). `spec` defaults to `DefaultStructViewerSpec()`;
 * a part id nobody contributes fails before anything is made (EC-221).
 */
export async function createStructViewer(
  plugin: StructPlugin,
  element: HTMLElement,
  spec: StructViewerSpec = DefaultStructViewerSpec(),
  options: StructViewerOptions = {},
): Promise<StructViewer> {
  const composed = composePlaces(plugin, spec);
  const { places } = composed;
  // one viewer a plugin: its `view.*` commands and its layout store are the viewer's
  if (plugin.extensions.list.value.some((e) => e.id === 'viewer'))
    throw codedError('struct.viewer.plugin-taken', 'The plugin has a viewer already: dispose it first.');
  const undo: (() => void | Promise<void>)[] = [];
  const disposeAll = async () => {
    for (const u of undo.reverse()) await u();
    undo.length = 0;
  };
  try {
    defineViewerStyles();
    // Struct*'s glyphs and label words (plugin › Commands, Icons, Label words): the plugin added them; again for a
    // plugin made elsewhere
    registerStructIcons();
    addStructLabelWords();
    const { mode, compactWidth } = shellMode(spec);
    const embedded = mode === 'embedded';
    // a folded band's button heads the stage's top-right column (viewer › Stage, Bands), never over it; the most of the
    // stage a band takes, the least its parts ask, a part that asks nothing the shell's default (`band.maxShare` is one
    // for every band)
    const band = {
      foldTo: 'app' as const,
      maxShare: places.tops.length ? Math.min(...places.tops.map((t) => t.maxShare ?? BandMaxShare)) : BandMaxShare,
    };
    const shell = new ShellModel({ parts: standardParts(), mode, compactWidth, band, source: plugin.commands });
    const stage = new StageModel({
      empty: plugin.models.scene.roots.value.length === 0,
      mark: spec.splash !== false,
      compactWidth: spec.layout?.cornerRowBelowPx ?? DefaultViewerLayout.cornerRowBelowPx,
      hoverPlacement: hoverPlacement(spec.hoverLabel),
    });
    undo.push(() => stage.dispose());
    // a lazy viewer part loads once its plugin part has (viewer › Places)
    undo.push(composed.follow());
    const run = (id: string, args: object = {}, options?: { gesture?: string }) =>
      (plugin.commands as unknown as UntypedRun).run(id, args, { origin: 'person', ...options });
    const bridge = statusBridge(plugin, {
      // a failure's Show: History, the Log under its steps at its problems
      showLog: (text, at) => {
        const { log } = plugin.models;
        log.setFilter(LogProblems);
        log.setQuery('');
        log.read(log.latest(text)?.id, focusBack(at));
        void run('view.open', { view: 'core.tab.history' });
      },
      ...(options.timers ? { timers: options.timers } : {}),
      ...(spec.busy?.showAfterMs !== undefined ? { busyAfterMs: spec.busy.showAfterMs } : {}),
    });
    undo.push(() => bridge.dispose());
    undo.push(followMessageSeconds(plugin, bridge.status));
    // the Log's filter as the person left it, followed (viewer › History and Log)
    undo.push(followLogFilter(plugin));
    const theme = themeState(plugin, spec.theme ?? 'auto');
    const root = document.createElement('div');
    root.setAttribute(ViewerRoot, '');
    // what takes the focus when the command menu closes and what opened it is gone (viewer › Command menu): the root,
    // focusable by script only (no Tab stop, no ring), so the viewer's keys still reach it
    const focusRoot = () => {
      if (!root.hasAttribute('tabindex')) root.tabIndex = -1;
      return root;
    };
    root.classList.add('msui-root');
    let view: StructView | undefined;
    // the views given no spec (the Scene menu's Show legend) read the same default: set before any reads it
    undo.push(setLegendsDefault(plugin, spec.legends?.show ?? false));
    // The kept layout (not embedded), and the panes' places; restored before the views register (they land where the
    // person left them).
    const topRight = topRightOccupied(plugin, spec.legends, spec.hoverLabel === 'top-right');
    const keeper = new PanePlaces(plugin, shell, {
      ephemeral: embedded,
      floating: spec.stagePane?.floating ?? DefaultStagePaneBox,
      occupied: () => (topRight() ? ['top-right'] : []),
      // the bands over the canvas (`stage-top` parts) drawn now: a floating pane opens below the lowest of them, as the
      // shell lays them (folded: none; its capped or fitted size)
      top: () => {
        let bottom = 0;
        for (const b of shell.bands.geometry.value.boxes) {
          if (b.edge === 'top' && places.tops.some((t) => t.id === b.ref))
            bottom = Math.max(bottom, b.rect.y + b.rect.height);
        }
        return bottom;
      },
      ...(options.timers ? { timers: options.timers } : {}),
    });
    undo.push(() => keeper.dispose());
    // The command menu's model: the plugin's menu model (formats, groups from `groupMin`), held while the viewer lives.
    const menu = new CommandMenuModel(
      plugin,
      spec.menu,
      (v, section) => void run('view.open', { view: v, ...(section ? { section } : {}) }),
      spec.layout?.cornerRowBelowPx ?? DefaultViewerLayout.cornerRowBelowPx,
    );
    undo.push(() => menu.dispose());
    // the panes' open list, the stage panes' (made below, with the viewer)
    const openPanes = new State<readonly string[]>([]);
    const xr = new XrPort();
    undo.push(() => xr.unbind());
    const viewer: StructViewer = {
      plugin,
      spec,
      shell,
      stage,
      status: bridge.status,
      theme,
      root,
      menu,
      places,
      editors: placeEditors(plugin, places.editors),
      panes: openPanes,
      kept: options.kept ?? new State<readonly KeptItem[]>([]).asReadonly,
      get view() {
        return view;
      },
      xr,
      run,
      settle: async () => {
        await plugin.settle();
        await keeper.flush();
      },
      dispose: async () => {
        await keeper.flush();
        await disposeAll();
      },
    };

    // The parts as the shell's views: the rail's tabs (by their order), the cards, the panes (cards that pop out). The
    // viewer's own tabs, pages and bands are `removable: false`; the on-demand cards and panes stay removable.
    const panes = new StagePanes({
      shell,
      keeper,
      parts: places.panes,
      fallback: spec.stagePane?.open ?? 'panel',
      box: spec.stagePane?.floating ?? DefaultStagePaneBox,
      run: (id, args) => void run(id, args),
      context: (ctx) => Object.assign(Object.create(ctx) as ShellViewContext, { plugin, viewer }),
      when: (p) => placeState(plugin, p.id, p.when && (() => p.when!(viewer))),
      // the marks a pane owns go with it (EC-226)
      unmark: (owner) => {
        if ('highlight' in plugin.models && plugin.models.highlight.marks.value.has(owner))
          void run('highlight.unmark', { owner });
      },
      order: places.tabs.length + places.cards.length,
    });
    undo.push(() => panes.dispose());
    const paneList = panes.open.subscribe((l) => openPanes.set(l));
    undo.push(() => paneList.unsubscribe());
    // what the shell shows, followed (a derived constant would never tell: each state on its own)
    undo.push(shell.onChange(() => panes.sync()));
    // a tab's `when`, made once and guarded: one that throws leaves the tab out (viewer › Places)
    const tabWhen = new Map(
      places.tabs.map((t) => [t.id, placeState(plugin, t.id, t.when && (() => t.when!(viewer)))]),
    );
    const defs: ShellViewDef[] = [
      ...places.tabs.map(
        (t, i): ShellViewDef => ({
          id: t.id,
          title: t.label,
          ...(t.heading ? { heading: () => t.heading!(viewer) } : {}),
          ...(t.actions ? { actions: domView(() => t.actions!(viewer)) } : {}),
          icon: t.icon,
          order: i,
          removable: false,
          place: t.dock ?? 'strip',
          compactBar: t.compactBar ?? t.dock !== 'foot',
          // a conditional tab gone while open gives way to the one before it: the shell's (ui shell §2, Visible flags; EC-209)
          ...(tabWhen.get(t.id) ? { visible: tabWhen.get(t.id)! } : {}),
          ...(t.fill ? { fill: true } : {}),
          render: wrap(t.view, viewer),
        }),
      ),
      // the on-demand panels (`card` parts: Story, an extension's form): docked in the panel as every side panel,
      // hidden until opened, on the rail while open, ✕ back to the panel they were opened over (viewer › Layout); the
      // views the person may move (`moves`: the viewer's own stay where it puts them, the shell's default `chosen`)
      // and remove (the viewer's own do not: `removable: false`)
      ...places.cards.map(
        (c, i): ShellViewDef => ({
          id: c.id,
          title: c.label,
          icon: c.icon,
          onDemand: true,
          moves: true,
          order: places.tabs.length + i,
          ...(c.fill ? { fill: true } : {}),
          ...(c.heading ? { heading: () => c.heading!(viewer) } : {}),
          render: wrap(c.view, viewer),
        }),
      ),
      ...panes.defs(),
      // the pages (viewer › State tree): the full main area, opaque; off the rail, made only with their command
      ...places.pages
        .filter((p) => p.command === undefined || plugin.commands.get(p.command) !== undefined)
        .map(
          (p): ShellViewDef => ({
            id: p.id,
            title: p.label,
            icon: p.icon,
            home: 'page',
            removable: false,
            fill: true,
            render: wrap(p.view, viewer),
          }),
        ),
      // the bands above the canvas: the shell's bands at the top, pushing it (the camera never framed under them), no
      // header (viewer › Sequence); out of the layout while not shown (its view unmounted, its brush with it), its kept
      // size in the `layout` store (bands.ts)
      ...places.tops.map(
        (t): ShellViewDef => ({
          id: t.id,
          title: t.label,
          icon: t.icon,
          home: 'band',
          band: { mode: 'push', ...(t.endInset ? { end: t.endInset } : {}) },
          placements: { edges: ['top'] },
          removable: false,
          canvas: true,
          remember: false,
          ...(t.heightPx ? { region: { size: t.heightPx } } : {}),
          render: wrap(t.view, viewer),
        }),
      ),
    ];
    undo.push(shell.registerViews(defs));
    // the tabs that changed out of sight carry the shell's mark (viewer › Layout, Changed marks)
    const tabIds = new Set(places.tabs.map((t) => t.id));
    undo.push(followChangedViews(plugin, shell, (id) => tabIds.has(id)));
    // each band shows while its part says so, at its kept size, its content's height told to the shell (viewer › Stage)
    for (const t of places.tops) undo.push(bindBand(plugin, shell, t, viewer, options.timers));
    // a section's `when` asked with the view's subject, a state answer followed (viewer › Places, sections)
    const whens = places.sections.map((s) => (s.when ? sectionWhen(plugin, s.id, s.when.bind(s)) : undefined));
    undo.push(() => whens.forEach((w) => w?.dispose()));
    undo.push(
      shell.registerSections(
        places.sections.map((s, i) => ({
          id: s.id,
          slot: s.place,
          title: s.label,
          ...(s.order !== undefined ? { order: s.order } : {}),
          ...(s.open !== undefined ? { open: s.open } : {}),
          ...(whens[i] ? { when: whens[i].when, whenChanged: whens[i].whenChanged } : {}),
          render: wrap(s.view, viewer),
        })),
      ),
    );
    // The parts' rail items (the corner's command menu, MENU's), and the theme on the rail's foot (F-THEME-1): a
    // choice, kept once changed.
    undo.push(
      shell.registerRailItems([
        ...places.items.map((i) => ({
          ...(i.command !== undefined && !i.run
            ? { command: i.command, ...(i.values ? { values: i.values } : {}) }
            : i.run
              ? { run: (anchor?: HTMLElement) => i.run!(viewer, anchor ?? viewer.root) }
              : {}),
          id: i.id,
          icon: i.icon,
          label: i.label,
          ...(i.corner ? { corner: true } : {}),
          ...(i.caption ? { caption: i.caption } : {}),
          ...(i.menu ? { menu: () => i.menu!(viewer) } : {}),
        })),
        {
          id: 'core.rail.theme',
          icon: 'sun-moon',
          label: 'Theme',
          menu: () =>
            ThemeNames.map((t) => ({
              id: t,
              label: ThemeLabels[t],
              choice: true,
              on: theme.value === t,
              run: () => void setTheme(plugin, t),
            })),
        },
      ]),
    );

    const legendsOn = legendsShown(plugin, spec.legends);
    // The `view.*` commands, the page's: mounted on the plugin while the viewer lives.
    const ids = () => [...shell.views.value.keys()];
    const removeExtension = await plugin.extensions.mount(
      viewerExtension({
        shell,
        xr,
        resolve: (name) => partIdsOf(name, ids()),
        open: (id, section, context, act) =>
          panes.isPane(id)
            ? panes.show(id, act)
            : shell.show(id, { ...act, ...(section ? { section } : {}), ...(context ? { subject: context } : {}) }),
        scenePicked: () => scenePickedCell(viewer),
        async resolveNode(what) {
          // the state commands' one rule (plugin › Tools › State tree): a ref, or a selector that matches one node
          const r = await run('state.get', { ref: what });
          if (!r.ok)
            throw codedError(
              r.detail?.code ?? 'struct.state.not-found',
              r.message,
              undefined,
              undefined,
              r.detail?.data,
            );
          return (r.value as { ref: string }).ref;
        },
        close: (id, act) => (panes.isPane(id) ? panes.close(id, act) : void shell.close(id, act)),
        isPane: (id) => panes.isPane(id),
        popOut: (id, act) => panes.popOut(id, act),
        dock: (id, act) => panes.dock(id, act),
        forgetPlaces: (before) => keeper.forget(before),
        legendsOn,
        async legends(show) {
          const next = show ?? !legendsOn.value;
          await setLegendsShown(plugin, next);
          return legendsOn.value;
        },
        async nextTheme() {
          const t = nextTheme(theme.value);
          await setTheme(plugin, t);
          return t;
        },
        menu(request) {
          if (!request) {
            menu.toggle();
            return undefined;
          }
          const r = menu.open(request as Parameters<CommandMenuModel['open']>[0]);
          return r.ok ? undefined : r.reason;
        },
        // a click on the canvas while the command menu is open closes it and does nothing else (viewer › Command menu, Escape's one order)
        canvasClick() {
          if (!menu.opened.value) return false;
          menu.close();
          return true;
        },
      }),
    );
    undo.push(removeExtension);
    undo.push(bindStage(plugin, stage));

    // The page.
    const storyOpen = derive(shell.layout, (l) => viewOpen(l, StoryCardId));
    // after a load that brought a story, its panel opens on its own (EC-58), where it is composed; hidden, it closes the
    // narration (viewer › Story)
    if (places.cards.some((c) => c.id === StoryCardId) && 'snapshots' in plugin.models) {
      undo.push(openStoryOnLoad(plugin, () => void run('view.open', { view: StoryCardId })));
      undo.push(closeNarrationWhenHidden(plugin, shell));
    }
    const toolbar = toolbarGroups(viewer, places.toolbar);
    let canvasEl: HTMLElement | undefined;
    // the selection bar, the tool's hint and the canvas's menus (viewer › Selection › Bar, menus)
    const chrome = selectionChrome(viewer);
    undo.push(() => chrome.dispose());
    // the playing frames' chip and bar (viewer › Trajectory)
    const frames = framesChrome(viewer, storyBarShown(viewer, storyOpen));
    undo.push(() => frames.dispose());
    // the unknown-hosts prompt in the bottom row while an open waits for it (viewer › Stage › Hosts)
    const hosts = hostsPromptChrome(plugin, stage);
    undo.push(() => hosts.dispose());
    // a corner's overlays before its "N more": `overlay.maxPerCorner`, one on a narrow stage (viewer › Places)
    const overlayMax = derive(stage.compact, (narrow) => (narrow ? 1 : (spec.overlay?.maxPerCorner ?? 2)));
    const main = (m: { pane: import('@molstar/ui/shell/shell-model').PanePort }) => (
      <StructStage
        viewer={viewer}
        stage={stage}
        toolbar={toolbar}
        pane={m.pane}
        splash={spec.splash !== false}
        reserve={spec.bottomRow?.reservePx ?? 160}
        openLog={() => void run('view.open', { view: 'core.tab.history' })}
        openTasks={() => void run('view.open', { view: 'core.tab.history' })}
        canvasRef={(el) => {
          canvasEl = el;
          chrome.attach(el);
        }}
        storyOpen={storyOpen}
        row={{ ...chrome.row, ...frames.row, ...hosts.row }}
        framesLead={frames.lead}
        topRight={[<FoldedBands shell={shell} />, <StageLooks plugin={plugin} spec={spec.legends} />]}
        corners={(corner) =>
          places.overlays.some((p) => p.corner === corner) ? (
            <CornerOverlays viewer={viewer} parts={places.overlays} corner={corner} max={overlayMax} pane={m.pane} />
          ) : null
        }
        tools={chrome.tools}
        overlays={
          <>
            {chrome.overlay()}
            <CommandMenuLayer model={menu} returnFocus={focusRoot} />
          </>
        }
      />
    );
    // the theme's light or dark is the plugin's `uiTheme` (viewer › Themes): what the background behavior follows
    const kind = () => plugin.models.settings.setUiTheme(themeKind(theme.value));
    const themeSub = theme.subscribe((t) => {
      root.setAttribute(ThemeAttribute, t);
      kind();
    });
    // auto follows the system's light or dark
    const stopTheme = watchTheme(root, kind);
    // the background follows the theme as the spec says (default on): the host's layer, under the person's kept choice
    const follows = 'look.behavior.background-follows-ui';
    if (plugin.behaviors.list().some((b) => b.id === follows))
      void plugin.behaviors.setEnabled(follows, spec.backgroundFollowsTheme !== false);
    undo.push(() => {
      themeSub.unsubscribe();
      stopTheme();
    });
    // The one Shift gesture (viewer › Selection, Shift; plugin › Selection › Extend): Shift held over this viewer is
    // the hover's `shift`, so every surface's hover (the canvas, the band, a row) lights what a Shift+click would add;
    // let go, or the window left, it ends. The canvas's pointer tells the plugin too; this covers the surfaces without
    // one and a Shift pressed with the pointer still.
    if (plugin.commands.get('hover.shift') && 'hover' in plugin.models) {
      const held = plugin.models.hover.shift;
      const shift = (on: boolean) => {
        if (held.value !== on) void run('hover.shift', { on });
      };
      // this viewer's only (focused or under the pointer: a page may hold several), never a capital typed in a field
      const editable = (t: EventTarget | null) =>
        t instanceof HTMLElement && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(t.tagName));
      const ours = () => root.contains(document.activeElement) || root.matches(':hover');
      const down = (e: KeyboardEvent) =>
        e.key === 'Shift' && !editable(e.composedPath()[0] ?? e.target) && ours() && shift(true);
      const up = (e: KeyboardEvent) => e.key === 'Shift' && shift(false);
      const blur = () => shift(false);
      window.addEventListener('keydown', down, true);
      window.addEventListener('keyup', up, true);
      window.addEventListener('blur', blur);
      undo.push(() => {
        window.removeEventListener('keydown', down, true);
        window.removeEventListener('keyup', up, true);
        window.removeEventListener('blur', blur);
      });
    }
    // The viewer's keys (viewer › Command menu, Keys; ui commands §6.7): Escape's one order, the shell's rungs first (its
    // own ladder, on its root inside this one), then the tool's drag and the tool, then the menu; else the keymap, whose
    // Escape is the last rung (`focus.escape`)
    const keys = rootKeys(root, {
      commands: plugin.commands,
      rungs: [{ id: 'tool', title: 'Tool', active: () => chrome.toolOn(), run: () => chrome.endTool() }],
      menu: { open: menu.opened, close: () => menu.close(), command: 'view.open-commands' },
      // the canvas's keys are the plugin's (the engine's listener), its click with the menu open too (`canvasClicks`)
      content: '[data-msui-stage-canvas]',
    });
    undo.push(() => keys.dispose());
    element.append(root);
    undo.push(() => root.remove());
    // the styles are adopted where the root is connected, when it is (never a <style> in the host's tree)
    root.append(viewerStylesElement());
    // What brings a hidden rail back wears its head view's icon (Home's), else the app's mark (viewer › Layout)
    const headed = [...shell.views.value.values()].some((v) => v.place === 'head');
    const unrender = render(
      () => (
        <ShellView
          shell={shell}
          main={main}
          railToggleIcon={headed ? undefined : 'molstar'}
          busy={bridge.busy}
          onDropFiles={(files) => void dropFiles(plugin, files)}
        />
      ),
      root,
    );
    undo.push(unrender);

    // Home at start (`viewerSpec.home.atStart`): nothing loaded, nothing open, not embedded.
    const start = spec.layout?.start ?? 'core.tab.home';
    if (!embedded && plugin.models.scene.roots.value.length === 0 && shell.view(start)) shell.show(start);

    // The canvas, before the first load (viewer › Ports › Canvas host).
    if (options.canvasHost && canvasEl && plugin.views.value.length === 0) {
      // what it draws is the spec's (its effects and passes), how it is made the device's (viewer › Ports › Canvas host)
      const made = { ...deviceCanvas(plugin), ...spec.canvas };
      view = await plugin.attachCanvas(withXr(options.canvasHost(canvasEl, made), xr));
      const attached = view;
      undo.push(() => plugin.detachCanvas(attached));
    }
    return viewer;
  } catch (e) {
    await disposeAll();
    throw e;
  }
}

/**
 * What the device settings say of the canvas to make (plugin › Canvas › Look and device: the backend and the power
 * preference are the viewer's to apply), read once at attach; none without the canvas feature's device area.
 */
function deviceCanvas(plugin: StructPlugin): DomCanvasOptions {
  if (!plugin.models.settings.ids.includes('device')) return {};
  const d = plugin.models.settings.get('device') as { backend?: string; powerPreference?: string };
  return {
    ...(d.backend ? { backend: d.backend as DomCanvasOptions['backend'] } : {}),
    ...(d.powerPreference && d.powerPreference !== 'default'
      ? { powerPreference: d.powerPreference as DomCanvasOptions['powerPreference'] }
      : {}),
  };
}

/** Files dropped on the viewer: the one files dispatcher (F-LOAD-4), as the person's. */
async function dropFiles(plugin: StructPlugin, files: File[]) {
  const read = await Promise.all(
    files.map(async (f) => ({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) })),
  );
  await (plugin.commands as unknown as UntypedRun).run('data.load-files', { files: read }, { origin: 'person' });
}

/** `plugin.commands.run` by an id held as text. */
interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person'; gesture?: string }): Promise<StructResult>;
}
