/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { installMenuPress } from '../components/context-menu/context-menu.js';
import { type IconRef } from '../components/icon/icon.js';
import { installTooltips } from '../components/tooltip/tooltip.js';
import { columnWidth } from './card-width.js';
import {
  activity,
  type Child,
  deepActiveElement,
  DomHost,
  effect,
  focusables,
  getScope,
  observeResize,
  on,
  onCleanup,
  requireScope,
  runInScope,
  Show,
  setAttr,
  watch,
} from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { layoutIndex, railGroup } from './layout.js';
import { type PanePort, type ShellModel } from './shell-model.js';
import { DockTree } from './dock-tree.js';
import { followPlacements, Region, MaximizedHost, OverHost } from './region-view.js';
import { MainCorner, Rail } from './rail-view.js';
import { WindowsLayer } from './windows-view.js';
import { CardHost, PageHost, ModalHost } from './layer-hosts.js';
import { BusyOverlay, FileDrop } from './shell-overlays.js';
import { Compact } from './compact-view.js';
import { DockDrag } from './dock-drag.js';
import { handleMenus } from './handle-menu.js';
import { BottomHandle, LeftEdge } from './folds-view.js';
import { focusOnPress, followFree, overMain } from './docking-view.js';
import { ViewBodies } from './view-bodies.js';
import { overRung } from './placements.js';
import { escapeLadder } from '../commands/escape.js';
import { BandsLayer, followBands } from './band-view.js';

// the folded bands' buttons where the app places them (`band.foldTo: 'app'`; shell §2.1, Bands)
export { FoldedBands } from './band-view.js';
import type { CornerPart } from '../stage/corner-stack.js';

/**
 * What holds the app (shell §3.6, busy): a label, a progress 0–1 (none: indeterminate), a cancel. The overlay shows the
 * current value: a task replacing another changes its label, its progress and its Cancel (shown while it has one).
 */
export interface ShellBusy {
  readonly label: string;
  readonly progress?: number;
  cancel?(): void;
}

export interface ShellViewProps {
  readonly shell: ShellModel;
  /** The app's main view (a canvas, a document): rendered once, kept across modes. */
  readonly main: (ctx: {
    /** The app's content as a pane (shell §2.1): its status, its insets, its title. */
    pane: PanePort;
  }) => Child;
  /**
   * Chrome over the whole main area, once (shell §2.1): its `status` at the bottom left, its `corner` at the bottom right,
   * over every pane and under the windows (a toolbar shared by the panes follows `shell.activePane`). Each stage keeps
   * its own slots too: which chrome goes where is the app's.
   */
  readonly over?: { readonly status?: () => Child; readonly corner?: () => Child };
  /**
   * The app's own parts in the folded bands' corner stack (shell §2.1, Bands; `ShellOptions.band.foldTo`), after the
   * folded bands' buttons, in their order.
   */
  readonly bandCorner?: readonly CornerPart[] | ReadonlyState<readonly CornerPart[]>;
  /** While set, a scrim and its card hold the app. */
  readonly busy?: ReadonlyState<ShellBusy | undefined>;
  /** Files dropped anywhere on the shell; without it, no drop overlay (it says `labels.dropFiles`). */
  readonly onDropFiles?: (files: File[]) => void;
  /** What can be dropped, a hint under the overlay's words (a list of formats). */
  readonly dropFormats?: string;
  /**
   * How far Expand reaches (shell §3.9): `shell` (default: the main area takes the shell's box) or `page` (the shell
   * itself fills the page while expanded: a viewer embedded in a page).
   */
  readonly fill?: 'shell' | 'page';
  /**
   * The rail can be hidden (default on): a Hide button at its foot, and a button in the main area's corner that shows
   * it again, with `railToggleIcon` (default the app's Home: the icon of its view at the rail's head, shell › 1; the
   * Mol* star when it has none).
   */
  readonly railToggle?: boolean;
  readonly railToggleIcon?: IconRef;
  /**
   * The shell's own mark of the active pane (an accent line along its top edge), where the active pane is a choice: off
   * by default. A function names the panes that are peers (`content` or a view's ref: the stages a shared toolbar acts
   * on), and the mark shows while two or more of them do, on the active one of them; a panel beside the content is not
   * one. `true`: every pane of the main area. Off: the panes mark themselves from their status (`ctx.pane`), or
   * nothing does (shell › 2.1).
   */
  readonly paneMark?: boolean | ((pane: string) => boolean);
  /**
   * A ⋯ button in each view's header for its layout menu (Float, Dock, Split below, …). Off by default: the same menu
   * is a right-click (or Shift+F10) on a view's header, its tab or its rail button; ✕ closes.
   */
  readonly viewMenu?: boolean;
  /**
   * The shell's tooltips (default on): one layer for everything in it, the app's views included (`data-tip`, and a
   * row's card beside its view, `data-tip-row`). Off when the app installs its own around the shell.
   */
  readonly tooltips?: boolean;
  readonly class?: string;
}

/**
 * The shell (shell §1–4): the app's main area (its region of panes) with the docked layout around it (the right column
 * of groups, the rail at the edge), windows over the main area, a card in the right column's place, a page over the
 * main area, a modal over everything; compact below its compact width (the views in a bottom sheet). Mode by its own
 * width, the rail's steps by its height. Its accessible name is `labels.workspace`.
 */
export function ShellView(props: ShellViewProps) {
  const { shell } = props;
  const t = shell.labels;
  const owner = requireScope('ShellView');
  const mainArea = (
    <div
      class={classes.main}
      data-msui-shell-main=""
      data-msui-region=""
      tabIndex={-1}
      aria-label={t.mainArea}
      role="region"
    />
  ) as HTMLElement;
  const bodies = new ViewBodies(shell, owner, {
    menuButton: !!props.viewMenu,
    railToggle: props.railToggle !== false,
    main: mainArea,
  });
  onCleanup(() => bodies.dispose());
  // The app's main view: made once, moved between the desktop and compact layouts (its state, a canvas, kept).
  const mainContent = (
    <div class={classes.mainContent}>
      {props.main({
        pane: shell.panePort('content'),
      })}
    </div>
  ) as HTMLElement;
  // The main area's region: the content and the views docked beside it (shell §2.1); the app's chrome over it.
  const paneMark = props.paneMark === true ? () => true : props.paneMark || undefined;
  mainArea.append(Region({ shell, bodies, content: mainContent, mark: paneMark }));
  // The bands along the content's edges (shell §2.1, Bands), over the region.
  mainArea.append((<BandsLayer shell={shell} bodies={bodies} parts={props.bandCorner} />) as Node);
  followBands(shell, mainArea);
  // A view placed over the content (shell §2.1, Placements).
  mainArea.append((<OverHost shell={shell} bodies={bodies} />) as Node);
  followPlacements(shell, mainArea);
  if (props.over) {
    const status = (<div class={classes.overStatus}>{props.over.status?.() ?? null}</div>) as HTMLElement;
    const corner = (<div class={classes.overCorner}>{props.over.corner?.() ?? null}</div>) as HTMLElement;
    mainArea.append(
      (
        <div class={classes.over}>
          {status}
          {corner}
        </div>
      ) as HTMLElement,
    );
    // What the shared chrome covers of the panes in the main area's bottom corners (shell §2.1): its widths, and the
    // gap a pane keeps from it (the bar's padding, a unit each side), told to the panes through their ports.
    const covered = (el: HTMLElement) => (el.offsetWidth > 0 ? el.offsetWidth + 16 : 0);
    const measure = () => shell.setOverChrome({ bottomLeft: covered(status), bottomRight: covered(corner) });
    observeResize(status, measure);
    observeResize(corner, measure);
  }
  observeResize(mainArea, () => shell.setArea(mainArea.clientWidth, mainArea.clientHeight));
  followFree(shell, mainArea);
  focusOnPress(shell, mainArea, mainContent);
  // Under a page, the app's main view takes no pointer or focus (the page covers it).
  watch([shell.page], () => setAttr(mainContent, 'inert', !!shell.page.value));

  const root = (
    <div
      class={props.class ? `${classes.shell} ${props.class}` : classes.shell}
      role="application"
      aria-roledescription={t.workspaceRole}
      aria-label={t.workspace}
      data-msui-shell=""
    />
  ) as HTMLElement;
  observeResize(root, () => shell.setWidth(root.clientWidth));
  // Docking (shell §2.1): in `over`, the main area fills the layout's box, the docked parts over its margins.
  setAttr(root, 'data-docking', shell.docking === 'over' && 'over');
  if (props.tooltips !== false) {
    onCleanup(installTooltips(root));
    // Its menus open at the closest `.msui-root` (`menuRoot`), outside it when the app's root wraps it: the layer there
    // too, once the shell is in the document (shell §3.5); inside the shell, its own layer answers (the nearest).
    const scope = getScope();
    DomHost.queueMicrotask(() => {
      const at = root.parentElement?.closest<HTMLElement>('.msui-root');
      if (at && scope && !scope.disposed) runInScope(scope, () => onCleanup(installTooltips(at)));
    });
  }
  // menus open on the press, a release on a row runs it (context-menu §3)
  installMenuPress(root);
  watch([shell.mode], () => setAttr(root, 'data-mode', shell.mode.value));
  // Where a long press can start a drag (shell §3.10: the desktop layout, not locked): its sources take no pan.
  watch([shell.mode, shell.locked], () =>
    setAttr(root, 'data-msui-drags', shell.mode.value !== 'compact' && !shell.locked.value),
  );
  // Expand (shell §3.9): the main area alone; with `fill: 'page'`, the shell over the page.
  watch([shell.expanded], () => {
    setAttr(root, 'data-expanded', shell.expanded.value);
    setAttr(root, 'data-fill', shell.expanded.value && props.fill === 'page' ? 'page' : false);
  });
  // The shell's Escape ladder (shell §4), after whatever is inside took it (a menu, a card: the dismissal rule): a view
  // over the content off (the focus back to the content; heard with the focus on nothing too, in the shell last used),
  // then out of Expand, then out of a maximized pane.
  const over = overRung(shell);
  const ladder = escapeLadder(
    root,
    [
      {
        ...over,
        run: () => {
          over.run();
          focusShown(shell, mainArea, mainContent);
        },
      },
      { id: 'expanded', active: () => shell.expanded.value, run: () => shell.toggleExpanded(false) },
      { id: 'maximized', active: () => !!shell.maximized.value, run: () => shell.maximize(undefined) },
    ],
    // a press on the stage's canvas gives the body's keys to the app's canvas (its tool's Escape first)
    { unfocused: { leaves: '[data-msui-stage-canvas]' }, listen: on },
  );
  onCleanup(() => ladder.dispose());
  // a view's handle's press: its places, in every layout (shell §2.1, A view's handle)
  handleMenus(shell, root);
  // Fullscreen: the model asks, the view does it on the shell's root and writes back what the browser did (its own Esc
  // too); where the page or an iframe forbids it, the model says why.
  const doc = root.ownerDocument;
  shell.setFullscreenAvailable(
    typeof root.requestFullscreen !== 'function'
      ? t.fullscreenNoApi
      : doc.fullscreenEnabled === false
        ? t.fullscreenNotAllowed
        : true,
  );
  effect(shell.fullscreenRequest, (on) => {
    if (on === undefined) return;
    const done = () => shell.setFullscreen(doc.fullscreenElement === root);
    const ask = on ? root.requestFullscreen?.() : doc.fullscreenElement ? doc.exitFullscreen?.() : undefined;
    if (ask && typeof ask.then === 'function') ask.then(done, done);
    else done();
  });
  on(doc, 'fullscreenchange', () => shell.setFullscreen(doc.fullscreenElement === root));
  on<KeyboardEvent>(root, 'keydown', (e) => {
    if (e.key === 'F6' && !e.defaultPrevented) {
      e.preventDefault();
      cycleRegions(root, e.shiftKey ? -1 : 1);
    }
  });

  const compact = derive(shell.mode, (m) => m === 'compact');
  // Everything but the layers that hold the app (a modal, the busy overlay): inert while one is up (the rest of the
  // shell takes no pointer, focus or assistive tech), decided as it changes, whatever is in it then.
  const layout = (
    <div class={classes.layout}>
      <Show when={compact} fallback={() => <Desktop shell={shell} bodies={bodies} main={mainArea} props={props} />}>
        {() => <Compact shell={shell} bodies={bodies} main={mainArea} />}
      </Show>
    </div>
  ) as HTMLElement;
  const holding = derive([shell.modal, props.busy ?? new State(undefined)], (m, b) => !!m || !!b);
  watch([holding], () => setAttr(layout, 'inert', holding.value));
  root.append(
    (
      <>
        {layout}
        <ModalHost shell={shell} bodies={bodies} />
        {props.busy ? (
          <BusyOverlay
            busy={props.busy}
            cancel={t.cancel}
            over={mainArea}
            free={shell.docking === 'over' ? shell.free : undefined}
          />
        ) : null}
        {props.onDropFiles ? (
          <FileDrop onDrop={props.onDropFiles} label={t.dropFiles} formats={props.dropFormats} />
        ) : null}
      </>
    ) as Node,
  );
  // The layers over the main area (in it in both modes): windows (desktop only), a window's maximized pane, the page,
  // the corner (Put back, the rail toggle).
  mainArea.append(
    (
      <>
        {/* Covered by a page, the windows are inert and paused (hidden UI does no work, shell §1). */}
        <Show when={derive(compact, (c) => !c)}>
          {() =>
            activity(
              // Covered by a page: inert and paused (away while expanded: each window pauses its own frame, below).
              derive(shell.page, (p) => !p),
              () => <WindowsLayer shell={shell} bodies={bodies} />,
            )
          }
        </Show>
        <Show when={derive(compact, (c) => !c)}>{() => <BottomHandle shell={shell} />}</Show>
        <MaximizedHost shell={shell} bodies={bodies} />
        <PageHost shell={shell} bodies={bodies} />
        <MainCorner
          shell={shell}
          compact={compact}
          railToggle={props.railToggle !== false}
          icon={props.railToggleIcon}
        />
      </>
    ) as Node,
  );
  return root;
}

/**
 * The focus after the view over the content went (shell §4): the content's group when it shows, else what shows in its
 * place (the maximized pane's first control), else the main area.
 */
function focusShown(shell: ShellModel, main: HTMLElement, content: HTMLElement): void {
  const away = (el: Element) => !!el.closest('[hidden], [data-shown="false"]');
  const group = content.querySelector<HTMLElement>('[role="group"][tabindex]:not([tabindex="-1"])');
  const m = shell.maximized.value;
  const pane = [...main.querySelectorAll<HTMLElement>('[data-msui-view]')].find(
    (el) => el.getAttribute('data-msui-view') === m && !away(el),
  );
  const target = group && !away(group) ? group : pane ? (focusables(pane)[0] ?? main) : main;
  target.focus({ preventScroll: true });
}

function Desktop(props: { shell: ShellModel; bodies: ViewBodies; main: HTMLElement; props: ShellViewProps }) {
  const { shell, bodies } = props;
  const dock = (<div class={classes.dock} />) as HTMLElement;
  // The card's place in the dock, kept apart from the tree (which is replaced at each layout change).
  const cardSlot = (<div class={classes.cardSlot} />) as HTMLElement;
  // `over` (shell §2.1): the tree's leaf an empty slot, the main area on the ground under the parts
  const over = overMain(shell, props.main);
  const tree = DockTree({
    shell,
    bodies,
    leaf: 'main',
    leafEl: over?.slot ?? props.main,
    rootOf: (l) => l.root,
    // Covered by the card (it takes the right column's place): paused and inert, as hidden UI is.
    covered: (l, n) => !!shell.card.value && n.kind === 'group' && l.rail && layoutIndex(l).rightGroups.has(n.id),
    // Expanded (shell §3.9): the main area alone; every group away, paused.
    away: (_, n) => shell.expanded.value && n.kind === 'group',
    sources: [shell.card, shell.expanded],
  });
  dock.append(tree, cardSlot);
  // The card: over the right column (the rail beside it), or at the main area's right edge.
  const cardWidth = columnWidth(shell);
  watch([cardWidth], () => dock.style.setProperty('--msui-shell-card', `${cardWidth.value}px`));
  dock.style.position = 'relative';
  return (
    <>
      {over?.ground ?? null}
      <LeftEdge shell={shell} expanded={shell.expanded} />
      {dock}
      <CardHost shell={shell} bodies={bodies} into={cardSlot} column={cardWidth} />
      <Show
        when={derive(
          [shell.layout, shell.absent, shell.views, shell.expanded],
          (l, _a, _v, e) => !!railGroup(l) && l.rail && !e,
        )}
        reveal="side"
      >
        {() => <Rail shell={shell} hideable={bodies.ui.railToggle} />}
      </Show>
      {/* Every move of a view as one drag onto a target (shell §3.10): the overlay and its one listener. */}
      <DockDrag shell={shell} />
    </>
  );
}

// ---------------------------------------------------------------------------------------------------------------------
// F6

/**
 * The regions F6 moves between (shell §4): the main area, each docked group that shows, the rail, each window, the card,
 * the compact bar. The shell marks its own (`data-msui-region`): not found by a label (translated) or a tag (an app's
 * `nav` in a view), nor in a shell nested in a view.
 */
function cycleRegions(root: HTMLElement, dir: 1 | -1): void {
  const regions = [...root.querySelectorAll<HTMLElement>('[data-msui-region]')].filter(
    (r) =>
      r.closest('[data-msui-shell]') === root &&
      !r.closest('[hidden], [inert], [data-shown="false"]') &&
      r.getClientRects().length > 0,
  );
  if (!regions.length) return;
  const now = deepActiveElement();
  // The innermost region holding the focus (windows are in the main area: a later region in document order).
  let at = -1;
  for (let i = 0; i < regions.length; i++) if (now && regions[i].contains(now)) at = i;
  const next = regions[(at + dir + regions.length) % regions.length];
  const target = next.matches('[data-msui-shell-main]') ? next : (focusables(next)[0] ?? next);
  if (target === next && next.tabIndex < 0 && !next.hasAttribute('tabindex')) next.tabIndex = -1;
  target.focus({ preventScroll: true });
}
