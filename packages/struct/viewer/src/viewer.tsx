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

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { rootKeys } from '@molstar/ui/commands/root-keys';
import { type Child, domView, type ViewRenderer, render } from '@molstar/ui/dom';
import { LogProblems } from '@molstar/ui/log/log-model';
import { pressClosedMenu } from '@molstar/ui/components/popover/dismiss';
import '@molstar/ui/styles/base';
import { followChangedViews } from './changed-marks.js';
import { BandMaxShare, viewOpen } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewContext, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { FoldedBands } from '@molstar/ui/shell/parts/bands';
import { keepLayout } from '@molstar/ui/shell/keep';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { StageCanvas } from '@molstar/ui/stage/stage-canvas';
import { StageModel } from '@molstar/ui/stage/stage-model';
import type { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import { focusBack } from '@molstar/ui/status/focus';
import type { StatusModel } from '@molstar/ui/status/status-model';
import { isCodedError, type StructPlugin, type StructResult } from '@molstar/struct-plugin';
import { bindBand } from './bands.js';
import type { StructHostLoad } from './host-loads.js';
import { followBackground, type ThemeColors, themeBackgrounds } from './page-background.js';
import type { CanvasHostMaker, DomCanvasOptions } from './dom-canvas-host.js';
import type { KeptItem } from './views/settings/settings-model.js';
import { viewerExtension } from './commands.js';
import { layoutStore } from './layout.js';
import { CornerOverlays } from './overlays.js';
import { StagePanes } from './panes.js';
import { panelHost, refuseTaken } from './panels/host.js';
import { hasSection } from './panels/panel.js';
import { panelOf, ViewerPanels } from './panels/viewer-panels.js';
import { mountPlace } from './part-view.js';
import { menuCode } from './lead-commands.js';
import { viewNamed } from './retired.js';
import { composePlaces, partIdsOf, placeState, type ResolvedPlaces } from './places.js';
import {
  DefaultStagePaneBox,
  DefaultViewerLayout,
  hoverPlacement,
  type BuiltInViewContext,
  type StructViewContext,
  type StructViewerSpec,
} from './spec.js';
import { isCompact } from './compact.js';
import { sayUnknown, wholeSpec } from './spec-check.js';
import { asked, forgetThrown } from './guards.js';
import { ViewerOptionsShape } from './host-shapes.js';
import { around } from './around.js';
import { checkShape, meant } from './shape.js';
import type { SharedModels } from './shared-models.js';
import type { LayoutModes } from './values.js';
import { bindStage, StructStage, storyBarShown, toolbarGroups } from './stage.js';
import { statusBridge } from './status.js';
import { onPageTheme, setTheme, themeState, viewerStylesElement } from './theme.js';
import { focusedIn, ViewerRoot } from './root.js';
import { nextTheme, ThemeAttribute, themeKind, type ThemeName } from '@molstar/ui/styles/theme';
import { watchTheme } from '@molstar/ui/styles/theme-change';
import { CommandMenuModel } from './views/menu/menu-model.js';
import { anyLegendShown, setLegendsDefault, setLegendsShown } from './views/looks/legends-shown.js';
import { StageLooks, topRightOccupied } from './views/looks/stage-looks.js';
import { CommandMenuLayer, loadCommandMenu } from './views/menu/menu-view.js';
import { selectionChrome } from './views/selection/selection-bar-view.js';
import { framesChrome } from './views/trajectory/frames-bar.js';
import { closeNarrationWhenHidden, openStoryOnLoad, StoryCardId } from './views/story/story-card-view.js';
import { CanvasMessage } from './canvas-message.js';
import { canvasMessage } from './canvas-words.js';
import { hostsPromptChrome } from './hosts-prompt.js';
import { AnimationSection, type SceneAnimation } from './views/scene/scene-animation.js';
import { sceneKept, showSection } from './views/scene/scene-host.js';
import { type SceneStateTree, SceneViewId, StateTreeSection } from './views/scene/scene-state-tree.js';
import { followLogFilter } from './views/history/history-tab.js';
import { type ViewerXr, withXr, XrPort } from './xr.js';
import { standardParts } from '@molstar/ui/shell/standard-parts';
import { cannotRead, readFiles } from './views/read-files.js';
import { asPerson, type EditRunOptions } from './views/run-options.js';

/** What a host gives `createStructViewer` beside the spec. */
export interface StructViewerOptions {
  /**
   * The canvas host for the stage's element (the page's `domCanvasHost`): its canvas made and attached once the stage
   * is in the page, not waited for (`plugin.canvas`; `settle` waits), unless the plugin has a view already, given the device's backend and power preference and what the spec's canvas
   * draws (`StructViewerSpec.canvas`: its effects and passes). Its `request`, when it has one, is called as creation
   * starts. None: no canvas (a test, a host that attaches its own).
   */
  readonly canvasHost?: CanvasHostMaker;
  /**
   * What the page keeps between visits beside the plugin's stores (an app's: its theme in the browser), each a name, a
   * value and its forget: Settings' Storage lists them (viewer › Settings). None: the page keeps nothing of its own.
   */
  readonly kept?: ReadonlyState<readonly KeptItem[]>;
  /** The page loads something itself once the viewer is there: it opens on Scene, not on Home (viewer › Layout, The start). */
  readonly loadsLater?: boolean;
  /** What `viewer.load` runs (default: each as the page's own call, `runHostLoads`): a host's, with its own options. */
  readonly load?: StructViewer['load'];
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
  /** What the page keeps beside the plugin's stores (`StructViewerOptions.kept`; none: empty). */
  readonly kept: ReadonlyState<readonly KeptItem[]>;
  /** The app's mark of its state (`viewerSpec.badge`): "Beta". */
  readonly badge: string | undefined;
  /** The controls beside the canvas: how they show (`embedded`: the page's say only), and whether they do now. */
  readonly controls: {
    readonly mode: ReadonlyState<(typeof LayoutModes)[number]>;
    readonly shown: ReadonlyState<boolean>;
  };
  /** The canvas's XR (viewer › Stage › The toolbar, XR): offered or not, presenting, `view.xr`. */
  readonly xr: ViewerXr;
  /** The state tree in Scene's place (viewer › State tree): whether it shows, and what is kept of it. */
  readonly stateTree: SceneStateTree;
  /** Animation in Scene's lower half (viewer › Animation): whether it shows, and what plays. */
  readonly animation: SceneAnimation;
  /** The command menu (viewer › Command menu): `open` at a group (a family's button) or on one command. */
  readonly menu: CommandMenuModel;
  /** What its views share, kept as they come and go (viewer › Hosts › Panels alone, What panels share). */
  readonly shared: SharedModels;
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
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** Loads in order, as the page's own code (`StructHostLoad`): a file by its URL, an entry of an archive. */
  load(...loads: StructHostLoad[]): Promise<readonly StructResult[]>;
  /**
   * Resolves once the plugin settled and the viewer's own pending writes are written (the kept layout's, debounced:
   * viewer › Layout), so nothing of the viewer runs later from a timer. For tests and hosts that wait for a quiet viewer.
   */
  settle(): Promise<void>;
  /** Writes what is pending (the kept layout), then disposes: no timer outlives the viewer. */
  dispose(): Promise<void>;
}

/**
 * A part's view as the shell's: its context with the plugin and the viewer (`BuiltInViewContext`); one that throws draws
 * nothing and is said (viewer › Places, Failures).
 */
function wrap(
  { id, view }: { readonly id: string; readonly view: ViewRenderer<StructViewContext> },
  viewer: StructViewer,
): ViewRenderer<ShellViewContext> {
  return {
    mount: (host, ctx, scope) =>
      mountPlace<StructViewContext>(viewer.plugin, id, view, host, inViewer(ctx, viewer), scope),
  };
}

/** A part's own header, its label where that throws. */
const headingOf = (
  p: { readonly id: string; readonly label: string; heading?(viewer: StructViewer): Child },
  viewer: StructViewer,
) =>
  p.heading ? { heading: () => asked<Child>(viewer.plugin, p.id, 'heading', () => p.heading!(viewer), p.label) } : {};

function inViewer(ctx: ShellViewContext, viewer: StructViewer): BuiltInViewContext {
  const own = {
    plugin: viewer.plugin,
    viewer,
    compact: isCompact(viewer.shell),
    around: around(viewer.shell, ctx.ref),
  };
  return Object.assign(Object.create(ctx) as ShellViewContext, own);
}

/** The shell's own options from the layout spec. */
function shellMode(spec: StructViewerSpec) {
  const mode = spec.layout?.mode ?? 'auto';
  return { mode, compactWidth: spec.layout?.compactBelowPx ?? DefaultViewerLayout.compactBelowPx } as const;
}

/**
 * Mounts the default UI into `element` over `plugin` (viewer › Composition) and resolves with the page usable; its
 * canvas follows (`plugin.canvas`: being made, attached, or not made and why), and what needs it waits for it. what `given` leaves out is `DefaultStructViewerSpec()`'s;
 * a part id nobody contributes fails before anything is made (EC-221).
 */
export async function createStructViewer(
  plugin: StructPlugin,
  element: HTMLElement,
  given: StructViewerSpec = {},
  options: StructViewerOptions = {},
): Promise<StructViewer> {
  checkShape('createStructViewer', ViewerOptionsShape, options);
  const spec = wholeSpec(given);
  const composed = composePlaces(plugin, spec, undefined, ViewerPanels);
  const { places } = composed;
  const background = spec.background === undefined ? undefined : themeBackgrounds(spec.background, element);
  refuseTaken(plugin);
  // the canvas's code asked for at once, on its way while the page is made (viewer › Ports › Canvas host)
  if (plugin.views.value.length === 0 && 'canvas' in plugin.models)
    options.canvasHost?.request?.(plugin.models.canvas.backends, deviceCanvas(plugin));
  const undo: (() => void | Promise<void>)[] = [];
  const disposeAll = async () => {
    for (const u of undo.reverse()) await u();
    undo.length = 0;
  };
  try {
    const { mode, compactWidth } = shellMode(spec);
    const embedded = mode === 'embedded';
    // a folded band's button heads the stage's top-right column (viewer › Stage, Bands), never over it; the most of the
    // stage a band takes, the least its parts ask, a part that asks nothing the shell's default (`band.maxShare` is one
    // for every band)
    const band = {
      foldTo: 'app' as const,
      maxShare: places.tops.length ? Math.min(...places.tops.map((t) => t.maxShare ?? BandMaxShare)) : BandMaxShare,
    };
    // the views given no spec (the Scene menu's Show legend) read the same default: set before any reads it
    undo.push(setLegendsDefault(plugin, spec.legends?.show ?? false));
    // a window opens at a free corner of the canvas, below the bands: what shows at its top right (the legends) takes that
    const pane = spec.stagePane?.floating ?? DefaultStagePaneBox;
    const labelled = spec.hoverLabel === 'top-right' && !places.pieces.out('core.frame.hover-label');
    const topRight = topRightOccupied(
      plugin,
      places.pieces.out('core.frame.legends') ? { ...spec.legends, max: 0 } : spec.legends,
      labelled,
    );
    const shell = new ShellModel({
      parts: standardParts(),
      mode,
      compactWidth,
      band,
      source: plugin.commands,
      windowCorners: { occupied: () => (topRight() ? ['top-right'] : []), inset: pane.inset },
    });
    // a host's own mark shows whatever `splash` says of the glass one
    const { pieces } = places;
    const mark = pieces.of('core.frame.empty-mark')?.view
      ? true
      : spec.splash !== false && !pieces.out('core.frame.empty-mark');
    const stage = new StageModel({
      empty: plugin.models.scene.roots.value.length === 0,
      mark,
      compactWidth: spec.layout?.cornerRowBelowPx ?? DefaultViewerLayout.cornerRowBelowPx,
      hoverPlacement: hoverPlacement(spec.hoverLabel),
    });
    undo.push(() => stage.dispose());
    // the Log and the tasks are History's: a viewer without it offers neither (viewer › Places)
    const openHistory = places.tabs.some((t) => t.id === 'core.tab.history')
      ? () => void run('view.open', { view: 'core.tab.history' })
      : undefined;
    const bridge = statusBridge(plugin, {
      // a failure's Show: History, the Log under its steps at its problems
      ...(openHistory
        ? {
            showLog: (text, at) => {
              const { log } = plugin.models;
              log.setFilter(LogProblems);
              log.setQuery('');
              log.read(log.latest(text)?.id, focusBack(at));
              openHistory();
            },
          }
        : {}),
      ...(options.timers ? { timers: options.timers } : {}),
      ...(spec.busy?.showAfterMs !== undefined ? { busyAfterMs: spec.busy.showAfterMs } : {}),
    });
    undo.push(() => bridge.dispose());
    const base = panelHost(plugin, { composed, spec, status: bridge.status, load: options.load });
    undo.push(base.dispose);
    const { run, shared } = base.host;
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
    // The kept layout (not embedded), restored before the views register (they land where the person left them).
    const keeper = embedded
      ? undefined
      : keepLayout(shell, layoutStore(plugin), options.timers ? { timers: options.timers } : {});
    undo.push(() => keeper?.dispose());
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
    // a canvas still being made when the viewer goes: its end waited for, nothing of it left
    let making: Promise<unknown> = Promise.resolve();
    undo.push(async () => void (await making));
    // the state tree in Scene's place: off at each start (viewer › State tree)
    // Animation in the inspector's place: a cell picked in the state tree shows there, as a row does
    const isPanel = (id: string) => places.tabs.some((t) => t.id === id);
    const { stateTree, animation, editors } = sceneKept({ plugin, places, shared }, isPanel);
    const xr = new XrPort();
    undo.push(() => xr.unbind());
    const viewer: StructViewer = {
      ...base.host,
      spec,
      shell,
      stage,
      theme,
      root,
      menu,
      editors,
      panes: openPanes,
      kept: options.kept ?? new State<readonly KeptItem[]>([]).asReadonly,
      badge: spec.badge,
      controls: { mode: shell.modeOption, shown: shell.railShown },
      stateTree,
      animation,
      xr,
      settle: async () => {
        await plugin.settle();
        await keeper?.flush();
      },
      dispose: async () => {
        await keeper?.flush();
        await disposeAll();
      },
    };

    // The parts as the shell's views: the rail's tabs (by their order), the cards, the panes (cards that pop out). The
    // viewer's own tabs, pages and bands are `removable: false`; the on-demand cards and panes stay removable.
    const panes = new StagePanes({
      shell,
      parts: places.panes,
      fallback: spec.stagePane?.open ?? 'panel',
      box: pane,
      run: (id, args) => void run(id, args),
      context: (ctx) => inViewer(ctx, viewer),
      when: (p) => placeState(plugin, p, viewer),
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
    const tabWhen = new Map(places.tabs.map((t) => [t.id, placeState(plugin, t, viewer)]));
    const defs: ShellViewDef[] = [
      ...places.tabs.map(
        (t, i): ShellViewDef => ({
          id: t.id,
          title: t.label,
          ...headingOf(t, viewer),
          ...(t.actions
            ? { actions: domView(() => asked(plugin, t.id, 'actions', () => t.actions!(viewer), null)) }
            : {}),
          icon: t.icon,
          order: i,
          removable: false,
          place: t.dock ?? 'strip',
          compactBar: t.compactBar ?? t.dock !== 'foot',
          // a conditional tab gone while open gives way to the one before it: the shell's (ui shell §2, Visible flags; EC-209)
          ...(tabWhen.get(t.id) ? { visible: tabWhen.get(t.id)! } : {}),
          ...(t.fill ? { fill: true } : {}),
          render: wrap(t, viewer),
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
          ...headingOf(c, viewer),
          render: wrap(c, viewer),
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
            render: wrap(p, viewer),
          }),
        ),
      // the bands above the canvas: the shell's bands at the top, pushing it (the camera never framed under them), no
      // header (viewer › Sequence); on demand: out of the layout while not shown (its view unmounted, its brush with it)
      ...places.tops.map(
        (t): ShellViewDef => ({
          id: t.id,
          title: t.label,
          icon: t.icon,
          home: 'band',
          band: { mode: 'push', bare: true, ...(t.endInset ? { end: t.endInset } : {}) },
          placements: { edges: ['top'] },
          removable: false,
          canvas: true,
          onDemand: true,
          ...(t.heightPx ? { region: { size: t.heightPx } } : {}),
          render: wrap(t, viewer),
        }),
      ),
    ];
    undo.push(shell.registerViews(defs));
    // the tabs that changed out of sight carry the shell's mark (viewer › Layout, Changed marks)
    const tabIds = new Set(places.tabs.map((t) => t.id));
    undo.push(followChangedViews(plugin, shell, (id) => tabIds.has(id), stateTree));
    // each band shows while its part says so, at its kept size, its content's height told to the shell (viewer › Stage)
    for (const t of places.tops) undo.push(bindBand(shell, t, viewer));
    // a section's `when` asked with the view's subject, a state answer followed (viewer › Places, sections)
    undo.push(shell.registerSections(base.sections((ctx) => inViewer(ctx, viewer))));
    // The parts' rail items (the corner's command menu, the theme on the rail's foot)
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
      ]),
    );

    const legendsOut = places.pieces.out('core.frame.legends');
    const legendsOn = anyLegendShown(plugin, spec.legends);
    // The `view.*` commands, the page's: mounted on the plugin while the viewer lives.
    let takeHeldClick = () => false;
    const removeExtension = await plugin.extensions.mount(
      viewerExtension({
        plugin,
        shell,
        xr,
        named: (name) => viewNamed(name, shell.views.value.keys()),
        // a tab whose `when` leaves it out is no place to go
        has: (id, section) =>
          shell.view(id) !== undefined &&
          tabWhen.get(id)?.value !== false &&
          (!section || hasSection(panelOf(id), section, places.pieces)),
        without: legendsOut ? ['view.legends'] : [],
        open(id, section, context, act) {
          if (panes.isPane(id)) return panes.show(id, act);
          // the viewer's to hold, not the view's: Scene may not be mounted (viewer › State tree)
          const { node } = (context ?? {}) as { node?: string };
          if (id === SceneViewId && section && showSection(viewer, section, node)) return shell.show(id, act);
          shell.show(id, { ...act, ...(section ? { section } : {}), ...(context ? { subject: context } : {}) });
        },
        close(id, act, section) {
          if (id === SceneViewId && section === StateTreeSection) stateTree.back();
          else if (id === SceneViewId && section === AnimationSection) animation.hide();
          else if (panes.isPane(id)) panes.close(id, act);
          else shell.close(id, act);
        },
        isPane: (id) => panes.isPane(id),
        popOut: (id, act) => panes.popOut(id, act),
        dock: (id, act) => panes.dock(id, act),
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
          if (request) {
            const r = menu.open(request as Parameters<CommandMenuModel['open']>[0]);
            if (!r.ok) return r.reason;
          } else menu.toggle();
          // open at once, what is typed kept (`LazyMenu`, which closes it where its code does not come)
          return menu.opened.value ? menuCode(loadCommandMenu).then(() => undefined) : undefined;
        },
        canvasFailed: derive(plugin.canvas, (c) => c.status === 'failed'),
        retryCanvas: () => makeCanvas?.(),
        // a click on the canvas while the command menu is open closes it and does nothing else (viewer › Command menu,
        // Escape's one order), as a press that closed any menu does; the release of a press held for a menu is no click
        // (viewer › Selection › Menus)
        canvasClick() {
          if (takeHeldClick() || pressClosedMenu()) return true;
          if (!menu.opened.value) return false;
          menu.close();
          return true;
        },
      }),
    );
    undo.push(removeExtension);
    undo.push(() => forgetThrown(plugin));
    // once the plugin and the viewer have theirs
    sayUnknown(
      plugin,
      given.add || given.overrides ? { ...given, add: spec.add, overrides: spec.overrides } : given,
      places.owned.map(([, p]) => p),
    );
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
    // the stage's canvas made and attached, again after one that could not be (viewer › Ports › Canvas host)
    let makeCanvas: (() => Promise<void>) | undefined;
    // the selection bar, the tool's hint and the canvas's menus (viewer › Selection › Bar, menus)
    const chrome = selectionChrome(viewer);
    takeHeldClick = chrome.takeHeldClick;
    undo.push(() => chrome.dispose());
    // the playing frames' chip and bar (viewer › Trajectory)
    const frames = framesChrome(viewer, storyBarShown(viewer, storyOpen));
    undo.push(() => frames.dispose());
    // the unknown-hosts prompt in the bottom row while an open waits for it (viewer › Stage › Hosts)
    const hosts = hostsPromptChrome(plugin, stage, viewer);
    undo.push(() => hosts.dispose());
    // a corner's overlays before its "N more": `overlay.maxPerCorner`, one on a narrow stage (viewer › Places)
    const overlayMax = derive(stage.compact, (narrow) => (narrow ? 1 : (spec.overlay?.maxPerCorner ?? 2)));
    const main = (m: { pane: import('@molstar/ui/shell/shell-model').PanePort }) => (
      <StructStage
        viewer={viewer}
        stage={stage}
        toolbar={toolbar}
        pane={m.pane}
        splash={mark}
        scale={spec.bottomRow?.scale}
        openHistory={openHistory}
        canvasRef={(el) => {
          canvasEl = el;
          chrome.attach(el);
        }}
        storyOpen={storyOpen}
        row={{ ...chrome.row, ...frames.row, ...hosts.row }}
        framesLead={frames.lead}
        topRight={[<FoldedBands shell={shell} />, <StageLooks plugin={plugin} spec={spec.legends} viewer={viewer} />]}
        corners={(corner) =>
          places.overlays.some((p) => p.corner === corner) ? (
            <CornerOverlays viewer={viewer} parts={places.overlays} corner={corner} max={overlayMax} pane={m.pane} />
          ) : null
        }
        tools={chrome.tools}
        overlays={
          <>
            {chrome.overlay()}
            <CanvasMessage plugin={plugin} retry={() => void run('view.retry-canvas')} />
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
    if (plugin.behaviors.list().some((b) => b.id === follows)) {
      if (background) {
        void plugin.behaviors.update(follows, { ...background });
        const again = (colors: ThemeColors) => void plugin.behaviors.update(follows, { ...colors });
        const followed = followBackground(spec.background!, element, again, (e) =>
          plugin.models.log.write({ text: (e as Error).message, kind: 'warning', code: 'struct.viewer.invalid-value' }),
        );
        undo.push(followed.stop);
        undo.push(onPageTheme(plugin, followed.read));
      }
      void plugin.behaviors.setEnabled(follows, !!background || spec.backgroundFollowsTheme !== false);
    }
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
      const ours = () => root.contains(focusedIn(root)) || root.matches(':hover');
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
      content: StageCanvas,
    });
    undo.push(() => keys.dispose());
    element.append(root);
    undo.push(() => root.remove());
    undo.push(sayShared(plugin, element, root, options.timers));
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
          onDropFiles={(files) => void dropFiles(plugin, files, cannotRead({ status: bridge.status }))}
        />
      ),
      root,
    );
    undo.push(unrender);

    showStart(viewer, embedded, !!options.loadsLater);

    // The canvas, asked for with the page there and not waited for: the viewer is usable meanwhile, and what needs the
    // canvas waits (plugin › Lifetime, The canvas's making; viewer › Ports › Canvas host).
    const { canvasHost } = options;
    if (canvasHost && canvasEl && plugin.views.value.length === 0) {
      const el = canvasEl;
      const id = plugin.config.views.defaultId;
      makeCanvas = () => {
        // what it draws is the spec's (its effects and passes), how it is made the device's
        const made = { ...deviceCanvas(plugin), ...spec.canvas };
        const attached = plugin.attachCanvas(withXr(canvasHost(el, made), xr), { id });
        making = attached.catch(() => undefined);
        return attached.then(() => undefined);
      };
      // abandoned if it is still being made
      undo.push(() => plugin.detachCanvas(id));
      void makeCanvas().catch((e: unknown) => {
        // said on the stage (`CanvasMessage`) and in the Log; one abandoned by the viewer's end is no failure
        if (plugin.canvas.value.status !== 'failed') return;
        plugin.models.log.write({
          text: isCodedError(e) ? canvasMessage(e) : String(e),
          kind: 'error',
          source: 'viewer',
          action: { label: 'Retry', command: 'view.retry-canvas' },
          ...(isCodedError(e) ? { code: e.code } : {}),
        });
      });
    }
    return viewer;
  } catch (e) {
    await disposeAll();
    throw e;
  }
}

/**
 * The tab open at start (viewer › Layout, The start): the spec's; else Home while nothing is loaded and nothing on its
 * way, Scene where the page brings the content (a kept layout's own tab over content that is there). Embedded opens no
 * panel: the tab is what its button brings.
 */
function showStart(viewer: StructViewer, embedded: boolean, loading: boolean): void {
  const { plugin, shell, spec, places } = viewer;
  const asked = spec.layout?.start;
  const tabs = places.tabs.map((t) => t.id).filter((id) => shell.view(id));
  let [start] = asked === undefined ? [] : partIdsOf(asked, shell.views.value.keys());
  if (asked !== undefined && start === undefined) {
    plugin.models.log.write({
      text: `This viewer has no '${asked}' to open at start${meant(asked, tabs)}`,
      kind: 'warning',
      source: 'viewer',
      code: 'struct.viewer.unknown-view',
    });
  }
  if (start === undefined) {
    const there = plugin.models.scene.roots.value.length > 0;
    // a layout the person left says what is open
    if (there && !embedded && layoutStore(plugin).read()) return;
    const first = there || loading ? 'core.tab.scene' : 'core.tab.home';
    start = tabs.includes(first) ? first : tabs[0];
  }
  if (start === undefined) return;
  const railShown = shell.railShown.value;
  batch(() => {
    shell.show(start);
    if (embedded) shell.toggleRail(railShown);
  });
}

/** How long two viewers in one element are taken for one leaving as the next comes (ms). */
const SharedAfterMs = 1000;

/**
 * Says that the element holds another viewer too, both filling it, once both have been there a while (viewer ›
 * Composition). Said, not refused: a framework that mounts twice (React's StrictMode) makes the second before it can
 * dispose the first. Returns its stop.
 */
function sayShared(
  plugin: StructPlugin,
  element: HTMLElement,
  root: HTMLElement,
  timers: StructViewerOptions['timers'] = globalThis,
): () => void {
  const others = () => [...element.children].some((c) => c !== root && c.hasAttribute(ViewerRoot));
  if (!others()) return () => {};
  const timer = timers.setTimeout(() => {
    if (!others()) return;
    const text = 'Two viewers share one element and cover each other: dispose the first, or give each its own element.';
    plugin.models.log.write({ text, kind: 'warning', code: 'struct.viewer.element-shared', source: 'viewer' });
    console.warn(`Struct*: ${text}`, element);
  }, SharedAfterMs);
  return () => timers.clearTimeout(timer);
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
async function dropFiles(plugin: StructPlugin, files: File[], failed: (message: string) => void) {
  const read = await readFiles(plugin, files, failed);
  if (!read) return;
  await asPerson(plugin)('data.load-files', { files: read });
}
