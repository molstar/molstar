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
// mark when empty (F-SHELL-13), shown for the sequence band's pointer too (`hoverRelay`). Pinch and ctrl+wheel zoom the canvas only over it (F-SHELL-15: the stage holds them).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ToolbarGroup, ToolbarItem, ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import { ariaKeyShortcut, isMac } from '@molstar/ui/commands/keys';
import { type Child, Show } from '@molstar/ui/dom';
import { viewOpen } from '@molstar/ui/shell/layout';
import type { PanePort } from '@molstar/ui/shell/shell-model';
import { GlassEmptyMark } from '@molstar/ui/stage/glass-empty-mark';
import { Stage } from '@molstar/ui/stage/stage';
import type { StageModel } from '@molstar/ui/stage/stage-model';
import { StageToolbar } from '@molstar/ui/stage/toolbar';
import { StatusLine } from '@molstar/ui/status/status-line';
import { lineText, type StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { playbackPlace, StoryPlaybackBar } from './playback.js';
import { ViewerRoot } from './theme.js';
import type { OverlayCorner, ToolbarPart } from './spec.js';
import type { StructViewer } from './viewer.js';
import { hexOf as hex } from './views/volume/volume-words.js';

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
    subs.push(
      plugin.models.hover.current.subscribe((h) => {
        const label = h?.label ?? '';
        if (label === last) return;
        last = label;
        stage.setHover(h ? h.lines.map(lineText) : []);
      }),
    );
  }
  return () => {
    for (const s of subs) s.unsubscribe();
  };
}

const visibleOf = (v: StructViewer, part: ToolbarPart): boolean | ReadonlyState<boolean> => {
  if (part.command && v.plugin.commands.get(part.command) === undefined) return false;
  return part.visible ? part.visible(v) : true;
};

/** A pane toolbar button's pressed: its pane is open and on screen (viewer › Layout › Stage panes). */
function paneShown(v: StructViewer, id: string): ReadonlyState<boolean> {
  return derive([v.panes, v.shell.layout], (open, layout) => open.includes(id) && viewOpen(layout, id));
}

function itemOf(v: StructViewer, part: ToolbarPart): ToolbarItem {
  const shown = part.pane && !part.pressed ? paneShown(v, part.pane) : undefined;
  const toggle = (id: string) => () =>
    void (shown!.value
      ? v.run('view.close', { pane: id })
      : part.command
        ? v.run(part.command)
        : v.run('view.open', { view: id }));
  return {
    id: part.id,
    icon: part.icon,
    title: part.label,
    visible: visibleOf(v, part),
    ...(part.run ? { run: (anchor: HTMLElement) => part.run!(v, anchor) } : shown ? { run: toggle(part.pane!) } : {}),
    ...(part.menu ? { menu: part.menu(v) } : {}),
    ...(part.pressed ? { pressed: part.pressed(v) } : shown ? { pressed: shown } : {}),
    ...(part.disabled ? { disabled: part.disabled(v) } : {}),
    ...(part.badge ? { badge: part.badge(v) } : {}),
  };
}

const isState = <T,>(v: unknown): v is ReadonlyState<T> =>
  !!v && typeof v === 'object' && typeof (v as ReadonlyState<T>).subscribe === 'function';

/** The More button's name and tooltip (viewer › Stage › The toolbar). */
export const MoreLabel = 'View options';

/**
 * The pill's blocks by `group`, in the parts' order; `more` (and `where: 'more'`) under one More button, whose rows
 * follow their parts' states (shown, greyed and its submenu as they change: XR once the browser answers, Fullscreen
 * once the shell is mounted).
 */
export function toolbarGroups(v: StructViewer, parts: readonly ToolbarPart[]): ToolbarGroup[] {
  const groups = new Map<string, ToolbarItem[]>();
  const more: (() => ToolbarMenuRow | undefined)[] = [];
  const sources: ReadonlyState<unknown>[] = [];
  for (const p of parts) {
    // a part whose command is not composed is not made at all (its models may be absent too)
    if (p.command && v.plugin.commands.get(p.command) === undefined) continue;
    if (p.group === 'more' || p.where === 'more') {
      const shown = visibleOf(v, p);
      if (shown === false) continue;
      // a toggle keeps its check (Spin, Measure), a button with a menu its rows as a submenu
      const run = () => p.run?.(v, v.root);
      const menu = p.menu?.(v);
      const disabled = p.disabled?.(v);
      const pressed = p.pressed?.(v);
      const label = p.labelOf?.(v);
      for (const s of [shown, menu, disabled, label]) if (isState(s)) sources.push(s);
      more.push(() => {
        if (shown !== true && !(shown as ReadonlyState<boolean>).value) return undefined;
        const rows = menu === undefined ? undefined : isState<readonly ToolbarMenuRow[]>(menu) ? menu.value : menu;
        const off = disabled?.value;
        return {
          // no heading: the button names the menu (the author, 2026-11-30); its groups apart by dividers only
          id: p.id,
          label: label?.value ?? p.label,
          icon: p.icon,
          group: p.group,
          ...(pressed ? { pressed } : {}),
          ...(off ? { disabled: off } : {}),
          ...(p.shortcut ? { keys: p.shortcut } : {}),
          ...(rows?.length ? { items: rows } : { run }),
        };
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
    const rows = () => more.map((r) => r()).filter((r): r is ToolbarMenuRow => r !== undefined);
    out.push({
      id: 'more',
      label: MoreLabel,
      items: [
        {
          id: 'core.toolbar.more',
          icon: 'monitor-cog',
          title: MoreLabel,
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
  readonly top: () => Child;
  readonly pane: PanePort;
  readonly splash: boolean;
  /** The bottom centre kept clear of the status line (`viewerSpec.bottomRow.reservePx`). */
  readonly reserve?: number;
  readonly openLog: () => void;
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
  if (!('snapshots' in plugin.models)) return derive(storyOpen, () => false);
  const place = viewer.spec.playback?.place;
  return derive(
    [plugin.models.snapshots.steps, storyOpen],
    (steps, open) => (steps.length > 1 || steps.some((s) => s.transition)) && playbackPlace(place, open) === 'stage',
  );
}

/**
 * The canvas's name for the keyboard and a reader (viewer › Hosts › Accessibility): what is loaded by the scene's roots
 * ("1CBS", "2 structures", "3 items"), else "Nothing loaded"; `aria-roledescription` says it is the 3D view. Never the
 * facts: naming the canvas counts no atoms (plugin › Scene › Facts and lazy groups).
 */
export function canvasLabel(plugin: StructPlugin): ReadonlyState<string> {
  return derive(plugin.models.scene.roots, (roots) => {
    if (!roots.length) return 'Nothing loaded';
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
      .flatMap((b) => b.keys.map((id) => ariaKeyShortcut(chordOfId(id), mac)))
      .join(' '),
  );
}

/** A canonical chord id (`alt+arrowleft`, `mod+a`) as a chord. */
function chordOfId(id: string) {
  const parts = id.split('+');
  // a chord on `+` itself ends in an empty part
  const key = parts.at(-1) === '' ? '+' : parts.pop()!;
  return { key, mod: parts.includes('mod'), alt: parts.includes('alt'), shift: parts.includes('shift') };
}

/** The stage over the plugin, with its chrome. */
export function StructStage(props: StructStageProps) {
  const { viewer, stage } = props;
  const { plugin } = viewer;
  const loaded = derive(stage.empty, (e) => !e);
  let lead: Child = null;
  if ('snapshots' in plugin.models) {
    lead = (
      <Show when={storyBarShown(viewer, props.storyOpen)}>
        {() => <StoryPlaybackBar plugin={plugin} options={viewer.spec.playback} variant="floating" />}
      </Show>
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
      emptyMark={props.splash ? GlassEmptyMark : undefined}
      top={props.top()}
      canvas={<div data-struct-canvas="" ref={props.canvasRef} />}
      canvasLabel={canvasLabel(plugin)}
      canvasScope="canvas"
      canvasKeys={canvasKeys(plugin)}
      lead={lead}
      status={column(at('bottom-left'), <StatusLine status={viewer.status} onOpenLog={() => props.openLog()} />, false)}
      corner={column(
        at('bottom-right'),
        <Show when={loaded}>{() => <StageToolbar groups={props.toolbar} stage={stage} />}</Show>,
        true,
      )}
      row={props.row}
      insets={props.pane.insets}
      {...(props.reserve !== undefined ? { reserve: props.reserve } : {})}
      {...(props.topRight !== undefined || topRight !== null ? { topRight: [props.topRight ?? null, topRight] } : {})}
      overlays={[
        props.overlays ?? null,
        // the band's pointer relayed into the stage (`hoverRelay`): the canvas's hover label shown for it
        <span {...{ [HoverRelay]: '', 'data-msui-hover-source': '' }} hidden />,
      ]}
    />
  );
}

/** The element in the stage that relays a pointer outside it (the sequence band, a pane of its own) to its hover label. */
export const HoverRelay = 'data-struct-hover-relay';

/** A pointer relayed into the stage's hover label (`hoverRelay`). */
export interface HoverRelayPort {
  /** The pointer moved over the relayed element (client px): relayed once a frame, the last move. */
  move(clientX: number, clientY: number, buttons: number): void;
  /** The pointer left it (or it went): relayed at once. */
  leave(): void;
  dispose(): void;
}

/**
 * Relays a pointer over `from` (the sequence band, outside the stage's element) to its stage's hover label (viewer ›
 * Sequence, Hover label): its moves as the stage's own over a hover source (the label shows, at the corner or beside
 * the pointer, kept inside the stage), at most one a frame, and its leaving. The stage's relay is found once (its
 * viewer's, `from`'s nearest), again only once it left the page; nothing when `from` is in no viewer. A move allocates
 * nothing but the one event a frame the label listens for; `dispose` relays a leave (a band gone under the pointer).
 */
export function hoverRelay(from: Element): HoverRelayPort {
  let relay: Element | null = null;
  const find = (): Element | null => {
    if (!relay?.isConnected) relay = from.closest(`[${ViewerRoot}]`)?.querySelector(`[${HoverRelay}]`) ?? null;
    return relay;
  };
  const View = from.ownerDocument.defaultView;
  // a page with no PointerEvent (a test's DOM): a MouseEvent carries the same fields the label reads
  const Ctor = View
    ? ((View as unknown as { PointerEvent?: typeof PointerEvent }).PointerEvent ?? View.MouseEvent)
    : undefined;
  const at = { x: 0, y: 0, buttons: 0 };
  let due: number | undefined;
  let inside = false;
  const send = () => {
    due = undefined;
    const r = find();
    if (!r || !Ctor) return;
    r.dispatchEvent(new Ctor('pointermove', { bubbles: true, clientX: at.x, clientY: at.y, buttons: at.buttons }));
  };
  return {
    move(x, y, buttons) {
      at.x = x;
      at.y = y;
      at.buttons = buttons;
      inside = true;
      if (due === undefined && View) due = View.requestAnimationFrame(send);
    },
    leave() {
      if (due !== undefined) View?.cancelAnimationFrame(due);
      due = undefined;
      if (!inside) return;
      inside = false;
      const r = find();
      if (r && Ctor) r.dispatchEvent(new Ctor('pointerleave', { bubbles: true }));
    },
    dispose() {
      this.leave();
      relay = null;
    },
  };
}
