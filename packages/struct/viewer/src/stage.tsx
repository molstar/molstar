/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage and its chrome (viewer › Stage): `@molstar/ui`'s `Stage` over the plugin's models.
// The canvas fills it (the canvas host attaches into `[data-struct-canvas]`); over it only the chrome, in the canvas's
// ink (F-SHELL-14): the status column at the bottom left (F-SHELL-11), the toolbar's pill at the bottom right once
// something is loaded, the bottom row's slots, the playback bar in the top-left corner, the hover label, the glass
// mark when empty (F-SHELL-13), shown for the sequence band's pointer too (the shell's band relays it, ui shell §2.1 Bands). Pinch and ctrl+wheel zoom the canvas only over it (F-SHELL-15: the stage holds them).

import { helperAtBottom } from '@molstar/struct-plugin/features/canvas/helper-place';
import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { stageCanvas } from '@molstar/ui/stage/stage-canvas';
import { commandKey } from './keys.js';
import type { Action } from '@molstar/ui/components/action/action';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { ToolbarGroup, ToolbarItem } from '@molstar/ui/components/toolbar/toolbar';
import { ariaKeyShortcut, isMac, parseChord } from '@molstar/ui/keys/keys';
import { ScaleBar } from '@molstar/ui/components/scale-bar/scale-bar';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { viewOpen } from '@molstar/ui/shell/layout';
import type { PanePort } from '@molstar/ui/shell/shell-model';
import { GlassEmptyMark } from './parts/splash/glass-empty-mark.js';
import { Stage } from '@molstar/ui/stage/stage';
import type { StageModel } from '@molstar/ui/stage/stage-model';
import type { StageTools } from '@molstar/ui/stage/stage-tools';
import { DefaultStageToolbarLabels, StageToolbar } from '@molstar/ui/stage/toolbar';
import { StatusLine } from '@molstar/ui/status/status-line';
import { lineText, type StructPlugin } from '@molstar/struct-plugin';
import { bandLensShows } from './views/sequence/sequence-band.js';
import { type AnimationId, StopButton, stoppable, titlesOf } from './views/animation/playing.js';
import { framePiece } from './frame.js';
import { playbackPlace } from './playback.js';
import { StoryBar } from './story-bar.js';
import type { OverlayCorner, ToolbarPart } from './spec.js';
import type { StructViewer } from './viewer.js';
import { loadingWords } from './loading-words.js';
import { placesKept, ScaleOnPage, scaleSetting } from './stage-scale.js';
import { hexOf as hex } from './views/volume/volume-words.js';

/**
 * What the folded toolbar tells of what is in its menu: something its Stop would stop, else Select while the canvas is
 * on it.
 */
function foldedTells(viewer: StructViewer, toolbar: readonly ToolbarGroup[]) {
  const { plugin } = viewer;
  const plays = toolbar.some((g) => g.items.some((i) => i.id === StopButton))
    ? stoppable(plugin)
    : new State<readonly AnimationId[]>([]);
  const mode = 'selection' in plugin.models ? plugin.models.selection.mode : new State(undefined);
  return {
    foldedIcon: derive(
      [plays, mode],
      (all, m): IconName => (all.length ? 'clapperboard' : m === 'select' ? 'mouse-pointer-click' : 'wrench'),
    ),
    foldedLabel: derive(plays, (all) =>
      all.length ? `${DefaultStageToolbarLabels.folded}, playing: ${titlesOf(all)}` : DefaultStageToolbarLabels.folded,
    ),
  };
}

/** (a hover is one object, written in place) */
const Always = () => false;

/**
 * The plugin's state on the stage model: empty while the scene has no root, busy while a task runs, the background
 * (the shown one over the look's) for the ink, the hover's lines. A hover over the same thing again writes nothing (the
 * hover path allocates nothing new here).
 */
export function bindStage(plugin: StructPlugin, stage: StageModel): () => void {
  const subs = [
    plugin.models.scene.roots.subscribe((roots) => stage.setEmpty(roots.length === 0)),
    plugin.models.tasks.busy.subscribe((b) => stage.setBusy(b)),
    derive(
      [plugin.models.canvas.look(), plugin.models.canvas.shownBackground()],
      (look, shown) => shown ?? look.background.color,
    ).subscribe((c) => stage.setBackground(hex(c))),
  ];
  if ('hover' in plugin.models) {
    let last = '';
    const { current } = plugin.models.hover;
    // on a narrow stage the band's lens says what the label would, and there is no room for both
    const lens = derive([bandLensShows(plugin), stage.compact], (shows, narrow) => shows && narrow);
    subs.push(
      derive([current, lens], (h, read) => (read && h?.surface === 'sequence' ? undefined : h), Always).subscribe(
        (h) => {
          const label = h?.label ?? '';
          if (label === last) return;
          last = label;
          stage.setHover(h ? h.lines.map(lineText) : []);
        },
      ),
    );
  }
  return () => {
    for (const s of subs) s.unsubscribe();
  };
}

/**
 * Whether the plugin has the commands a part names and needs, and the page the view its command or its `pane` leads to:
 * without one, the part is not made (nor its models).
 */
const composed = (v: StructViewer, part: ToolbarPart) => {
  const { commands } = v.plugin;
  return (
    (part.needs === undefined || commands.get(part.needs) !== undefined) &&
    // a press of its own runs no command
    (part.command === undefined || part.run !== undefined || commands.offers(part.command, part.values)) &&
    (part.pane === undefined || commands.offers('view.open', { view: part.pane }))
  );
};

/** A pane toolbar button's state: its pane is open and on screen (viewer › Layout › Stage panes). */
function paneShown(v: StructViewer, id: string): ReadonlyState<boolean> {
  return derive([v.panes, v.shell.layout], (open, layout) => open.includes(id) && viewOpen(layout, id));
}

/** What a part's button does (ui's action §1): the command it names, else its own (`run`, or its pane shown or not). */
function actionOf(v: StructViewer, part: ToolbarPart): Action {
  const { icon, pane, command, values } = part;
  const label = part.labelOf?.(v) ?? part.label;
  if (pane !== undefined) {
    const on = paneShown(v, pane);
    const run = () =>
      void (on.value
        ? v.run('view.close', { pane })
        : command
          ? v.run(command, values)
          : v.run('view.open', { view: pane }));
    return { label, icon, on, ...(command ? { keys: commandKey(v.plugin, command) } : {}), run };
  }
  if (command !== undefined && !part.run) return { command, ...(values ? { values } : {}), label, icon };
  return {
    label,
    icon,
    ...(part.keys ? { keys: part.keys(v) } : {}),
    ...(part.on ? { on: part.on(v) } : {}),
    ...(part.run ? { run: (at) => part.run!(v, at ?? v.root) } : {}),
  };
}

function itemOf(v: StructViewer, part: ToolbarPart): ToolbarItem {
  return {
    ...actionOf(v, part),
    id: part.id,
    visible: part.visible?.(v) ?? true,
    ...(part.menu ? { menu: part.menu(v) } : {}),
    ...(part.badge ? { badge: part.badge(v) } : {}),
  };
}

/** The More button's name and tooltip (viewer › Stage › The toolbar). */
export const MoreLabel = 'View options';

/**
 * The pill's blocks by `group`, in the parts' order; `more` (and `where: 'more'`) under one More button, whose rows
 * come and go as their parts show (XR once the browser answers); what each says is its action's, followed in place.
 */
export function toolbarGroups(v: StructViewer, parts: readonly ToolbarPart[]): ToolbarGroup[] {
  const groups = new Map<string, ToolbarItem[]>();
  const more: (() => MenuItem | undefined)[] = [];
  const sources: ReadonlyState<unknown>[] = [];
  for (const p of parts) {
    if (!composed(v, p)) continue;
    if (p.group === 'more' || p.where === 'more') {
      const { visible, menu, badge: _, ...action } = itemOf(v, p);
      if (visible === false) continue;
      for (const s of [visible, menu]) if (isState(s)) sources.push(s);
      more.push(() => {
        if (isState(visible) && !visible.value) return undefined;
        const items = isState(menu) ? menu.value : (menu as readonly MenuItem[] | undefined);
        // no heading: the button names the menu (the author, 2026-11-30); its groups apart by dividers only
        return { ...action, group: p.group, ...(items?.length ? { items } : {}) };
      });
      continue;
    }
    let g = groups.get(p.group);
    if (!g) groups.set(p.group, (g = []));
    g.push(itemOf(v, p));
  }
  const out: ToolbarGroup[] = [...groups].map(([id, items]) => ({ id, label: id, items }));
  // its icon and name say what it holds, the view's options (Spin, Measure, Canvas settings, Export), not "…"
  if (more.length) {
    const rows = () => more.map((r) => r()).filter((r): r is MenuItem => r !== undefined);
    out.push({
      id: 'more',
      label: MoreLabel,
      items: [
        {
          id: 'core.toolbar.more',
          icon: 'monitor-cog',
          label: MoreLabel,
          menu: sources.length ? derive(sources, rows) : rows(),
        },
      ],
    });
  }
  return out;
}

export interface StructStageProps {
  readonly viewer: StructViewer;
  readonly stage: StageModel;
  readonly toolbar: readonly ToolbarGroup[];
  readonly pane: PanePort;
  readonly splash: boolean;
  /** The scale in the bottom row's middle (`viewerSpec.bottomRow.scale`; default on). */
  readonly scale?: boolean;
  /** Opens History, where the Log and the running tasks are; none without it, and the status line offers neither. */
  readonly openHistory?: () => void;
  /** The canvas's element, for the canvas host. */
  readonly canvasRef: (el: HTMLElement) => void;
  /** Whether the Story card is open (the playback bar is its step row then, `auto`). */
  readonly storyOpen: ReadonlyState<boolean>;
  /** The top-left corner's frames bar (viewer › Trajectory), after the story's. */
  readonly framesLead?: () => Child;
  /** The bottom row's slots by id (the selection bar, a trajectory's chip), shown by `stage.showInRow`. */
  readonly row: Readonly<Record<string, () => Child>>;
  /** The top-right column, under the hover label's `top-right` place (the legends, viewer › Looks). */
  readonly topRight?: Child;
  /** The tools that take the canvas's press while they are on (ui stage §3.4: Clipping's Draw). */
  readonly tools?: StageTools;
  /** Over the whole stage (the command menu, viewer › Command menu). */
  readonly overlays?: Child;
  /** A corner's canvas overlays (viewer › Places, Canvas overlay), after the corner's own chrome; null when none. */
  readonly corners?: (corner: OverlayCorner) => Child;
}

/** A corner's column: its overlays stacked over the corner's own chrome (the bottom corners'). */
const column = (overlays: Child, own: Child, end: boolean): Child =>
  overlays === null || overlays === undefined ? (
    own
  ) : (
    <div style={`display: grid; gap: var(--msui-space-2); min-width: 0; justify-items: ${end ? 'end' : 'start'};`}>
      {overlays}
      {own}
    </div>
  );

/**
 * Whether the story's bar shows in the stage's corner: none for one step with no animation (EC-110), in the corner
 * unless the Story card holds it; never without the snapshots feature.
 */
export function storyBarShown(viewer: StructViewer, storyOpen: ReadonlyState<boolean>): ReadonlyState<boolean> {
  const { plugin } = viewer;
  if (!('snapshots' in plugin.models) || viewer.places.pieces.out('core.frame.playback'))
    return derive(storyOpen, () => false);
  const place = viewer.spec.playback?.place;
  return derive(
    [plugin.models.snapshots.steps, storyOpen],
    (steps, open) => (steps.length > 1 || steps.some((s) => s.transition)) && playbackPlace(place, open) === 'stage',
  );
}

/**
 * The canvas's name for the keyboard and a reader (viewer › Hosts › Accessibility): what is loaded by the scene's roots
 * ("1CBS", "2 structures", "3 items"), else the load on its way ("Loading 1TQN…") or "Nothing loaded"; `aria-roledescription` says it is the 3D view. Never the
 * facts: naming the canvas counts no atoms (plugin › Scene › Facts and lazy groups).
 */
export function canvasLabel(plugin: StructPlugin): ReadonlyState<string> {
  return derive([plugin.models.scene.roots, loadingWords(plugin)], (roots, loading) => {
    if (!roots.length) return loading ?? 'Nothing loaded';
    if (roots.length === 1) return roots[0].label;
    const structures = roots.filter((r) => r.kind === 'structure').length;
    return structures === roots.length ? `${structures} structures` : `${roots.length} items`;
  });
}

/** The keys the canvas takes when focused (the keymap's `canvas` scope), in `aria-keyshortcuts`' syntax. */
export function canvasKeys(plugin: StructPlugin): ReadonlyState<string> | string {
  if (!('keys' in plugin.models)) return '';
  const mac = isMac();
  return derive(plugin.models.keys.keymap, (k) =>
    k.bindings
      .filter((b) => b.scope === 'canvas')
      .flatMap((b) => b.keys.map((id) => ariaKeyShortcut(parseChord(id), mac)))
      .join(' '),
  );
}

/**
 * The scale in the bottom row's middle (viewer › Stage, The scale bar): the row keeps the middle for it, as wide as the
 * scale at its longest; it is on the row's line, level with the selection's bar and the toolbar.
 */
function scaleInRow(viewer: StructViewer) {
  const { plugin } = viewer;
  const id = 'core.frame.scale';
  // left out: nowhere, so the canvas draws no line of its own either
  if (viewer.places.pieces.out(id)) {
    onCleanup(plugin.models.canvas.showScaleOnPage());
    return {};
  }
  return {
    reserve: derive(scaleSetting(plugin, placesKept(plugin)), (s) => s?.maxWidth ?? 0),
    chips: (
      <div data-struct-scale="">
        <ScaleOnPage plugin={plugin}>{(m) => framePiece(viewer, id, m, () => <ScaleBar {...m} />)}</ScaleOnPage>
      </div>
    ),
  };
}

/** The stage over the plugin, with its chrome. */
export function StructStage(props: StructStageProps) {
  const { viewer, stage, openHistory } = props;
  const { plugin } = viewer;
  const { pieces } = viewer.places;
  const loaded = derive(stage.empty, (e) => !e);
  // the camera's axes, the engine's drawing in the canvas (viewer › Stage, The scale bar)
  // (its place is kept from the first load on: come with what is built, it moved that load's ✕ from under the pointer)
  const placed = placesKept(plugin);
  const helper = derive([plugin.models.settings.device, placed], (device, on) =>
    on ? helperAtBottom(device.cameraHelper) : {},
  );
  let lead: Child = null;
  if ('snapshots' in plugin.models) {
    lead = (
      <Show when={storyBarShown(viewer, props.storyOpen)}>{() => <StoryBar viewer={viewer} variant="floating" />}</Show>
    );
  }
  // the playing frames' bar while their row is off screen and no story holds the corner (viewer › Trajectory)
  if (props.framesLead) lead = [lead, props.framesLead()];
  const at = (c: OverlayCorner) => props.corners?.(c) ?? null;
  const topLeft = at('top-left');
  if (topLeft !== null) lead = [lead, topLeft];
  const topRight = at('top-right');
  return (
    <Stage
      model={stage}
      emptyMark={
        // none under the message of a canvas that could not be made
        props.splash
          ? (ctx) => (
              <Show when={derive(plugin.canvas, (c) => c.status !== 'failed')}>
                {() => framePiece(viewer, 'core.frame.empty-mark', ctx, () => GlassEmptyMark(ctx))}
              </Show>
            )
          : undefined
      }
      hoverLabel={
        pieces.out('core.frame.hover-label')
          ? null
          : pieces.of('core.frame.hover-label')?.view
            ? (m) => framePiece(viewer, 'core.frame.hover-label', m, () => null)
            : undefined
      }
      canvas={<div data-struct-canvas="" ref={props.canvasRef} />}
      canvasLabel={canvasLabel(plugin)}
      canvasRole="3D view"
      canvasScope="canvas"
      canvasKeys={canvasKeys(plugin)}
      lead={lead}
      status={column(
        at('bottom-left'),
        framePiece(viewer, 'core.frame.status', viewer.status, () => (
          <StatusLine
            status={viewer.status}
            source={plugin.commands}
            onOpenLog={openHistory && (() => openHistory())}
            // History's head lists what runs, over the Log
            onTask={openHistory && (() => openHistory())}
            returnFocus={stageCanvas}
          />
        )),
        false,
      )}
      corner={column(
        at('bottom-right'),
        // (and the toolbar's, which a narrow stage has under the status line)
        <Show when={placed}>
          {() => (
            <div style={{ display: 'contents', visibility: derive(loaded, (on) => (on ? '' : 'hidden')) }}>
              <StageToolbar
                source={plugin.commands}
                groups={props.toolbar}
                stage={stage}
                {...foldedTells(viewer, props.toolbar)}
              />
            </div>
          )}
        </Show>,
        true,
      )}
      row={props.row}
      insets={props.pane.insets}
      {...(props.scale === false ? {} : scaleInRow(viewer))}
      {...(props.topRight !== undefined || topRight !== null ? { topRight: [props.topRight ?? null, topRight] } : {})}
      drawn={helper}
      onDrawnRaise={(raise) => plugin.models.canvas.setHelperRaise(raise)}
      tools={props.tools}
      overlays={props.overlays ?? null}
    />
  );
}
