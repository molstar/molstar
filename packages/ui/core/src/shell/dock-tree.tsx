/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type ContextMenuItem, openContextMenu } from '../components/context-menu/context-menu.js';
import { Icon } from '../components/icon/icon.js';
import { fitSize } from './fit.js';
import { Badge, badgedLabel, changedProps } from './badge.js';
import { columnFolded, foldedToHeader, foldIcon, foldPlace, foldsContainer, isFolded } from './folds.js';
import {
  deepActiveElement,
  drag,
  effect,
  flush,
  frameState,
  markReveal,
  Motion,
  on,
  onCleanup,
  requireScope,
  rovingFocus,
  runInScope,
  Show,
  setAttr,
  type ViewScope,
  watch,
} from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import {
  acrossAxis,
  containsMain,
  DefaultGroupSize,
  findGroup,
  DefaultColumnSize,
  MinGroupSize,
  MinPaneSize,
  gridPeers,
  type GroupNode,
  type LayoutIndex,
  type LayoutNode,
  layoutIndex,
  nodeOf,
  railGroup,
  type ShellLayout,
  type Side,
  type SplitNode,
  type ViewRef,
} from './layout.js';
import { type ShellModel } from './shell-model.js';
import { paneMenu, viewMenu } from './view-menu.js';
import { KeptFrame } from './layer-hosts.js';
import {
  activeOf,
  anchorIn,
  closeViews,
  isRemovable,
  hasShown,
  holds,
  menuRoot,
  sameGroup,
  sameList,
  shownViews,
} from './view-helpers.js';
import { ViewBodies } from './view-bodies.js';

export interface DockTreeOptions {
  shell: ShellModel;
  bodies: ViewBodies;
  /** The level's leaf (shell §2.1): the main area at the shell's level, the app's content in the main area's region. */
  leaf: 'main' | 'content';
  leafEl: HTMLElement;
  rootOf: (l: ShellLayout) => LayoutNode;
  /** A node covered (inert and paused, still shown): the right column under a card. */
  covered?: (l: ShellLayout, n: LayoutNode) => boolean;
  /** A node away (not shown, paused): the groups while expanded, the other panes while one is maximized. */
  away?: (l: ShellLayout, n: LayoutNode) => boolean;
  /** What `covered` and `away` read besides the layout. */
  sources?: readonly ReadonlyState<unknown>[];
  /**
   * Groups slide in and out as they show and hide (default on: a panel folding beside the main area). Off for the main
   * area's panes: a pane maximized or back shows at once (sliding each pane out in turn drew every layout between).
   */
  motion?: boolean;
  /** After each rebuild (its nodes are new): what is written on them from outside (the active pane's mark). */
  onBuild?: (host: HTMLElement) => void;
}

/**
 * A docked tree (shell §3): groups and splits around the level's leaf. Built only when its structure changes
 * (`sameShape`); everything else is written in place (`applyState`): which nodes show and which are folded, which takes
 * the rest, the sizes, the splitters' sides. Why: rebuilding moves the leaf (the app's canvas), which drops the focus in
 * it and ends a splitter's drag; folding the right group or hiding the rail must not. Each group's element is kept by id
 * while the tree around it changes (its view stays mounted).
 */
export function DockTree(o: DockTreeOptions): HTMLElement {
  const { shell, bodies } = o;
  const owner = requireScope('DockTree');
  const host = (<div class={classes.tree} />) as HTMLElement;
  const groups = new Map<string, { el: HTMLElement; scope: ViewScope }>();
  const nodes = new Map<string, HTMLElement>();
  // A group that opens slides in, one that closes slides out before it goes (styles §7.1, `side`); not at the first
  // write, nor when the tree was just rebuilt (its nodes are new).
  let settled = false;
  const closing = new WeakMap<HTMLElement, Animation>();
  const showNode = (el: HTMLElement, n: LayoutNode, shows: boolean) => {
    const was = el.getAttribute('data-shown') !== 'false';
    const pending = closing.get(el);
    if (pending) {
      closing.delete(el);
      pending.cancel();
    }
    if (shows === was || !settled || n.kind !== 'group' || o.motion === false)
      return setAttr(el, 'data-shown', shows ? false : 'false');
    if (shows) {
      setAttr(el, 'data-shown', false);
      markReveal(el, 'side');
      return;
    }
    const anim = Motion.close?.(el, 'side');
    if (!anim) return setAttr(el, 'data-shown', 'false');
    closing.set(el, anim);
    anim.finished.then(
      () => {
        if (closing.get(el) !== anim) return;
        closing.delete(el);
        setAttr(el, 'data-shown', 'false');
        anim.cancel();
      },
      () => {},
    );
  };
  // A pane as long as its content across its side (shell §2.1): its axis while its view asks and its place allows (laid
  // out at its content's length by the style, never measured), and the length the person keeps.
  const writeAcross = (el: HTMLElement, g: GroupNode, l: ShellLayout) => {
    const ref = activeOf(shell, g);
    const asks = !!ref && shell.view(ref)?.region?.across === 'content';
    const axis = asks ? acrossAxis(l, g.id, shell.maximized.value) : undefined;
    setAttr(el, 'data-across', axis ?? false);
    const kept = axis && g.across !== undefined ? `${g.across}px` : '';
    if (el.style.getPropertyValue('--msui-shell-across') !== kept) el.style.setProperty('--msui-shell-across', kept);
    // its bar only while it fits, its orientation the axis's, its value the kept length (read again as it is focused)
    const bar = el.querySelector<HTMLElement>(':scope > [data-group] > [data-across-bar]');
    if (!bar) return;
    setAttr(bar, 'hidden', !axis);
    setAttr(bar, 'aria-orientation', axis === 'width' ? 'vertical' : 'horizontal');
    if (g.across !== undefined) setAttr(bar, 'aria-valuenow', String(g.across));
  };
  // The last size written to each node (a write only when it changed: a drag's frames touch one node).
  const sizes = new Map<HTMLElement, number>();
  // Whether each node shows, asked once a node per write (a folded group asks its column's, a split its children's).
  const shown = new Map<LayoutNode, boolean>();
  const applyState = (l: ShellLayout) => {
    const ix = layoutIndex(l);
    shown.clear();
    const away = (n: LayoutNode) => o.away?.(l, n) ?? false;
    const shows = (n: LayoutNode): boolean => {
      let v = shown.get(n);
      if (v === undefined) shown.set(n, (v = nodeShows(shell, l, ix, n, shows)));
      return v;
    };
    // `toward`: the side of a group where the main area is (docking Defaults: its hairline is drawn there), from the
    // innermost split that holds the main area in another child.
    const walk = (n: LayoutNode, flex: boolean, at: 'start' | 'end' | undefined, toward: Side | undefined) => {
      const el = nodes.get(n.id);
      const covered = o.covered?.(l, n) ?? false;
      const show = shows(n) && !away(n);
      if (el) {
        showNode(el, n, show);
        setAttr(el, 'data-folded', n.kind === 'group' && foldedToHeader(l, n.id));
        setAttr(el, 'data-flex', flex);
        setAttr(el, 'data-at', at ?? false);
        setAttr(el, 'data-toward', (n.kind === 'group' && toward) || false);
        // The node that takes the rest has no splitter (hidden for assistive tech too, not only by its style).
        const splitter = el.lastElementChild;
        if (splitter?.getAttribute('role') === 'separator') setAttr(splitter, 'hidden', flex);
        setAttr(el, 'inert', covered);
        if (!flex && (n.kind === 'group' || n.kind === 'split')) {
          const size = n.size ?? DefaultGroupSize;
          if (sizes.get(el) !== size) {
            sizes.set(el, size);
            el.style.setProperty('--msui-shell-size', `${size}px`);
          }
        }
      }
      if (n.kind === 'group') groups.get(n.id)?.scope.setActive(show && !covered);
      if (el && n.kind === 'group' && o.leaf === 'content') writeAcross(el, n, l);
      if (n.kind !== 'split') return;
      const f = flexIndex(ix, n, o.leaf, shows, away);
      const main = n.children.findIndex(containsMain);
      for (let i = 0; i < n.children.length; i++) {
        const side: Side | undefined =
          main < 0 || main === i
            ? toward
            : n.dir === 'row'
              ? i < main
                ? 'right'
                : 'left'
              : i < main
                ? 'bottom'
                : 'top';
        walk(n.children[i], i === f, i === f ? undefined : i > f ? 'start' : 'end', side);
      }
    };
    walk(o.rootOf(l), true, undefined, undefined);
  };
  const sources = o.sources ?? [];
  // Written again only when what it reads changes (shell §3.1): the tree's nodes, sizes, folds and views, what shows,
  // the rail, and the options' sources; a window's move or the other tree's drag skips it.
  effect(
    derive(
      [shell.layout, shell.absent, shell.views, shell.hiddenViews, ...sources],
      (l, a, v, h, ...rest) => ({ l, a, v, h, rest }),
      (x, y) =>
        x.a === y.a &&
        x.v === y.v &&
        x.h === y.h &&
        x.l.rail === y.l.rail &&
        x.rest.every((r, i) => r === y.rest[i]) &&
        sameTree(o.rootOf(x.l), o.rootOf(y.l)),
    ),
    ({ l }) => {
      applyState(l);
      settled = true;
    },
  );
  let buildScope: ViewScope | undefined;
  // Rebuilt only when its structure changes (compared, not keyed by a string made at each write).
  const shape = derive(
    shell.layout,
    (l) => l,
    (a, b) => railGroup(a)?.id === railGroup(b)?.id && sameShape(o.rootOf(a), o.rootOf(b)),
  );
  effect(shape, () => {
    const l = shell.layout.value;
    buildScope?.dispose();
    buildScope = owner.child();
    const used = new Set<string>();
    nodes.clear();
    sizes.clear();
    const tree = runInScope(buildScope, () =>
      buildNode(shell, o.rootOf(l), undefined, {
        groups,
        used,
        owner,
        bodies,
        leaf: o.leaf,
        leafEl: o.leafEl,
        nodes,
        region: o.leaf === 'content',
      }),
    );
    host.replaceChildren(tree);
    const was = settled;
    settled = false;
    applyState(l);
    settled = was;
    o.onBuild?.(host);
    for (const [id, g] of groups) {
      if (used.has(id)) continue;
      g.scope.dispose();
      g.el.remove();
      groups.delete(id);
    }
  });
  onCleanup(() => {
    for (const g of groups.values()) g.scope.dispose();
  });
  return host;
}

/**
 * Whether a node shows: a group with a view to show (not in an edge container folded whole: shell §3.3), a split with
 * one. `shows` asks it of another node (memoized by the caller: once a node per write).
 */
export function nodeShows(
  shell: ShellModel,
  l: ShellLayout,
  ix: LayoutIndex,
  n: LayoutNode,
  shows: (n: LayoutNode) => boolean,
): boolean {
  if (n.kind === 'main' || n.kind === 'content') return true;
  if (n.kind === 'group') {
    if (!hasShown(shell, n)) return false;
    if (!l.rail && ix.rightGroups.has(n.id)) return false;
    // What a folded group draws (shell §3.3): an edge container folded whole draws none of its groups here (the right
    // column folds into the rail, the left to its strip, the bottom group to one button); a lower group folded on its
    // own draws its header; a head rested alone (§2, Folds) its header at the left, nothing at the right (the rail).
    const place = foldPlace(l, n.id);
    if (!place) return true;
    if (foldsContainer(place.head, place.home)) return false;
    if (place.head.id === n.id && n.fold && place.home === 'right') return false;
    return place.home === 'bottom' || !columnFolded(l, place.home, (g) => !g.fold && hasShown(shell, g));
  }
  for (const c of n.children) if (shows(c)) return true;
  return false;
}

/**
 * Whether two trees read the same to `applyState`: nodes, order, direction, sizes, folds, views and the active one (a
 * pane's length across follows its view: shell §2.1).
 */
export function sameTree(a: LayoutNode, b: LayoutNode): boolean {
  if (a === b) return true;
  if (a.kind !== b.kind || a.id !== b.id) return false;
  if (a.kind === 'group') {
    const g = b as GroupNode;
    return (
      a.size === g.size &&
      a.across === g.across &&
      a.active === g.active &&
      a.fold?.by === g.fold?.by &&
      sameList(a.views, g.views)
    );
  }
  if (a.kind === 'split') {
    const s = b as SplitNode;
    if (a.dir !== s.dir || a.size !== s.size || a.children.length !== s.children.length) return false;
    for (let i = 0; i < a.children.length; i++) if (!sameTree(a.children[i], s.children[i])) return false;
  }
  // The main area is a leaf of the shell's tree (its region is the other tree's).
  return true;
}

/** Whether two trees have one structure (`buildNode`'s): nodes, order, direction. */
export function sameShape(a: LayoutNode, b: LayoutNode): boolean {
  if (a === b) return true;
  if (a.kind !== b.kind || a.id !== b.id) return false;
  if (a.kind !== 'split') return true;
  const s = b as SplitNode;
  if (a.dir !== s.dir || a.children.length !== s.children.length) return false;
  for (let i = 0; i < a.children.length; i++) if (!sameShape(a.children[i], s.children[i])) return false;
  return true;
}

/**
 * The child of a split that takes the rest: the one holding the main area, else the first that shows open with no
 * size, else the first that shows open (a folded group gives its height to the other).
 */
export function flexIndex(
  ix: LayoutIndex,
  n: SplitNode,
  leaf: 'main' | 'content',
  shows: (n: LayoutNode) => boolean,
  away: (n: LayoutNode) => boolean,
): number {
  const open = (c: LayoutNode) => shows(c) && !(c.kind === 'group' && c.fold) && !away(c);
  // The leaf takes the rest, unless it is away (another pane maximized): then the pane that shows does.
  let flex = n.children.findIndex((c) => holds(ix, c, leaf) && !away(c));
  if (flex < 0) flex = n.children.findIndex((c) => (c as GroupNode).size === undefined && open(c));
  if (flex < 0) flex = n.children.findIndex(open);
  return Math.max(0, flex);
}

export interface BuildContext {
  readonly groups: Map<string, { el: HTMLElement; scope: ViewScope }>;
  readonly used: Set<string>;
  readonly owner: ViewScope;
  readonly bodies: ViewBodies;
  readonly leaf: 'main' | 'content';
  readonly leafEl: HTMLElement;
  readonly nodes: Map<string, HTMLElement>;
  /** The main area's region: its groups and its content are panes. */
  readonly region: boolean;
}

/** A node's element (and its children's); what changes without the structure is `applyState`'s. */
export function buildNode(
  shell: ShellModel,
  n: LayoutNode,
  parentDir: 'row' | 'column' | undefined,
  ctx: BuildContext,
): HTMLElement {
  const { groups, used, owner, bodies } = ctx;
  const wrap = (<div class={classes.node} data-node={n.id} />) as HTMLElement;
  ctx.nodes.set(n.id, wrap);
  if (ctx.region && (n.kind === 'group' || n.kind === 'content')) wrap.setAttribute('data-pane', n.id);
  if (n.kind === 'main' || n.kind === 'content') {
    // The leaf takes the rest: no splitter of its own (a sized neighbour's is on the neighbour).
    if (n.kind === ctx.leaf) wrap.append(ctx.leafEl);
    return wrap;
  }
  if (n.kind === 'group') {
    used.add(n.id);
    let g = groups.get(n.id);
    if (!g) {
      const scope = owner.child();
      const el = runInScope(scope, () =>
        ctx.region
          ? ((<PaneGroupView shell={shell} id={n.id} bodies={bodies} />) as HTMLElement)
          : ((<GroupView shell={shell} id={n.id} bodies={bodies} />) as HTMLElement),
      );
      g = { el, scope };
      groups.set(n.id, g);
    }
    wrap.append(g.el);
  } else {
    const split = (<div class={classes.split} data-dir={n.dir} />) as HTMLElement;
    for (const c of n.children) split.append(buildNode(shell, c, n.dir, ctx));
    wrap.append(split);
  }
  // Every node in a split has its splitter; it shows on a sized node (`data-at`: the side toward the one that takes
  // the rest), written in place.
  if (parentDir)
    wrap.append(
      <Splitter
        shell={shell}
        id={n.id}
        dir={parentDir}
        wrap={wrap}
        min={ctx.region || parentDir === 'column' ? MinPaneSize : MinGroupSize}
      />,
    );
  return wrap;
}

/** A splitter on a sized node's edge toward the node that takes the rest: drags or arrows resize it. */
export function Splitter(props: {
  shell: ShellModel;
  id: string;
  dir: 'row' | 'column';
  wrap: HTMLElement;
  min: number;
}) {
  const { shell, id, dir } = props;
  // Its side (toward the node that takes the rest) is its node's, written in place: read when it is used.
  const sign = () => (props.wrap.dataset.at === 'start' ? -1 : 1);
  const size = () => {
    const r = props.wrap.getBoundingClientRect();
    return dir === 'row' ? r.width : r.height;
  };
  const el = (
    <div
      class={classes.splitter}
      data-dir={dir}
      role="separator"
      tabIndex={0}
      aria-orientation={dir === 'row' ? 'vertical' : 'horizontal'}
      aria-label={shell.labels.resize}
      aria-valuemin={String(props.min)}
      onKeyDown={(e: KeyboardEvent) => {
        const step = e.shiftKey ? 64 : 16;
        const keys = dir === 'row' ? ['ArrowLeft', 'ArrowRight'] : ['ArrowUp', 'ArrowDown'];
        const i = keys.indexOf(e.key);
        if (i < 0) return;
        e.preventDefault();
        shell.resize(id, size() + (i === 0 ? -1 : 1) * step * sign(), { by: 'person' });
      }}
    />
  ) as HTMLElement;
  const next = frameState(0);
  watch([next], () => {
    if (next.value > 0) shell.resize(id, next.value, { by: 'person' });
  });
  // a double-click fits the node to its content (shell §3.3): its view's own fit, else the size it measures (the node
  // put at its least for one read, then back as it was)
  on(el, 'dblclick', () => {
    const was = props.wrap.style.getPropertyValue('--msui-shell-size');
    const measured = fitSize(props.wrap, dir === 'row' ? 'width' : 'height', props.min, (px) =>
      props.wrap.style.setProperty('--msui-shell-size', px === undefined ? was : `${px}px`),
    );
    // across: never narrower than a column's default (a form there reflows rather than cuts: its least would squeeze it)
    shell.fit(id, measured === undefined || dir !== 'row' ? measured : Math.max(measured, DefaultColumnSize), {
      by: 'person',
    });
  });
  // Its value is the node's size (a focusable separator says where it is).
  const value = derive(shell.layout, (l) => {
    const n = nodeOf(l, id);
    return n?.kind === 'group' || n?.kind === 'split' ? n.size : undefined;
  });
  watch([value], () => setAttr(el, 'aria-valuenow', value.value === undefined ? false : String(value.value)));
  // In a lined-up grid, the cells at its place in the other lines move with it: their splitters light with it (hovered,
  // focused, dragged), so the line across reads as one.
  let lit: Element[] = [];
  const light = (on: boolean) => {
    for (const p of lit) p.removeAttribute('data-linked');
    lit = [];
    if (!on) return;
    const tree = props.wrap.closest(`.${classes.tree}`);
    for (const peer of gridPeers(shell.layout.value, id)) {
      const s = tree?.querySelector(`[data-node="${peer}"] > [role="separator"]`);
      if (s) {
        s.setAttribute('data-linked', '');
        lit.push(s);
      }
    }
  };
  let hovered = false;
  let focused = false;
  let dragging = false;
  // the drag is one act of the person's: one undo step, at its end (docking L2)
  let act: (() => void) | undefined;
  const relight = () => light(hovered || focused || dragging);
  on(el, 'pointerenter', () => {
    hovered = true;
    relight();
  });
  on(el, 'pointerleave', () => {
    hovered = false;
    relight();
  });
  on(el, 'focus', () => {
    focused = true;
    relight();
  });
  on(el, 'blur', () => {
    focused = false;
    relight();
  });
  onCleanup(() => {
    light(false);
    act?.();
  });
  drag(el, {
    start: (e) => {
      e.preventDefault();
      dragging = true;
      act = shell.layoutStep();
      relight();
      el.setAttribute('data-dragging', '');
      return { from: dir === 'row' ? e.clientX : e.clientY, size: size(), sign: sign() };
    },
    move: (e, s) => next.offer(s.size + ((dir === 'row' ? e.clientX : e.clientY) - s.from) * s.sign),
    end: () => {
      el.removeAttribute('data-dragging');
      dragging = false;
      relight();
      // the size at its end written now (the frame lane would a frame later), then the step taken
      if (next.latest > 0) shell.resize(id, next.latest, { by: 'person' });
      act?.();
      act = undefined;
    },
  });
  return el;
}

const Fold = 'header [data-fold]';
const TabOrFold = `header [role="tab"][aria-selected="true"], ${Fold}`;

/** A docked group: its view's frame, with the group's tabs in its header when it is not the rail's. */
export function GroupView(props: { shell: ShellModel; id: string; bodies: ViewBodies }) {
  const { shell, id, bodies } = props;
  const node = groupNode(shell, (l) => findGroup(l, id)?.group);
  const isRail = derive(shell.layout, (l) => railGroup(l)?.id === id);
  // where it folds to (shell §3.3): its fold button's icon points there
  const folds = derive(shell.layout, (l) => {
    const place = foldPlace(l, id);
    // folded to its header: the button unfolds it
    return foldedToHeader(l, id) ? 'chevron-up' : foldIcon(place);
  });
  const state = derive(
    [node, isRail, folds, shell.absent, shell.views, shell.hiddenViews],
    (g, rail, fold) => ({ active: activeOf(shell, g), rail, fold, views: shownViews(shell, g) }),
    (a, b) => a.active === b.active && a.rail === b.rail && a.fold === b.fold && sameList(a.views, b.views),
  );
  const key = derive(state, (s) => `${s.active}|${s.rail}|${s.fold}|${s.views.join(',')}`);
  // Its body shows unless the group itself is folded to its header (shell §3.3, as `data-folded`); a group folded whole
  // (to its edge, into the rail), or under a folded column, keeps its body shown while its node slides out, and the
  // hidden node pauses it.
  const open = derive([node, shell.layout], (g, l) => !(g?.fold && foldedToHeader(l, id)));
  // The frame is made anew when what its header shows changes (a fold's icon, the tabs): the focus that was in it goes
  // to the new header (dom §7): to its fold button when it was on the old one (the press that folded or unfolded it),
  // else to its selected tab, else its fold button.
  let refocus: string | undefined;
  const group =
    // A row's tooltip card goes outside the group, toward the roomier side (the main area).
    (
      <div class={classes.group} data-group={id} data-tip-edge="" data-msui-region="">
        <Show when={key}>
          {() => {
            onCleanup(() => {
              const active = deepActiveElement();
              // the header's tabs come before its fold button: the first match is the selected tab, else the fold
              refocus =
                !active || !group.contains(active) ? undefined : active.closest('[data-fold]') ? Fold : TabOrFold;
            });
            const s = state.value;
            if (!s.active) return null;
            const ref = s.active;
            const tabs =
              !s.rail && s.views.length > 1 ? (
                <Tabs shell={shell} views={s.views} active={ref} menu={(r) => viewMenu(shell, r)} />
              ) : undefined;
            let header!: HTMLElement;
            return (
              <KeptFrame
                shell={shell}
                bodies={bodies}
                ref={ref}
                placement="docked"
                head={s.rail ? 'rail' : 'header'}
                tabs={tabs}
                open={open}
                headerRef={(el) => {
                  header = el;
                  // a press on a folded header's own part (not a tab or a button) unfolds it (shell §3.3)
                  on(el, 'click', (e) => {
                    if (!(e.target as Element).closest('button') && isFolded(shell.layout.value, id))
                      shell.unfold(id, undefined, { by: 'person' });
                  });
                }}
                // ✕ (docking L2, one close rule): the open view hidden where it is, in every group, the rail's too (✕
                // never folds; the rail's button does); an on-demand view back to the view it was shown over (shell §2)
                onClose={isRemovable(shell, ref) ? () => shell.close(ref, { by: 'person' }) : undefined}
                // the fold button (shell §3.1): the group folds (the column into the rail, the left to its edge, …)
                fold={
                  s.fold
                    ? {
                        icon: s.fold,
                        unfold: s.fold === 'chevron-up',
                        run: () => {
                          const active = deepActiveElement();
                          const had = !active || active === document.body || group.contains(active);
                          shell.toggleFold(id, { by: 'person' });
                          if (had) toFoldedButton(group, shell, id, ref);
                        },
                      }
                    : undefined
                }
                menu={() => viewMenu(shell, ref, { anchorRect: () => anchorIn(header, shell, bodies.ui.main) })}
              />
            );
          }}
        </Show>
      </div>
    ) as HTMLElement;
  watch([key], () => {
    const to = refocus;
    refocus = undefined;
    if (to) group.querySelector<HTMLElement>(to)?.focus({ preventScroll: true });
  });
  return group;
}

/**
 * A group folded whole by its header's fold (shell §3.2: the right column into the rail, the left to its strip, the
 * bottom to its button) gives the focus to the button that brings it back (dom §7): its open view's rail or strip button
 * when shown, else the rail's More (the rail out of room); the bottom group's fold button; with none, the main area.
 * Never the page: its node is hidden, and the focus left on it went there.
 */
function toFoldedButton(group: HTMLElement, shell: ShellModel, id: string, ref: ViewRef): void {
  const l = shell.layout.value;
  const place = foldPlace(l, id);
  if (!isFolded(l, id) || !place || place.kind === 'header' || foldedToHeader(l, id)) return;
  flush();
  const root = group.closest('[data-msui-shell]');
  if (!root) return;
  const shown = (el: Element | null | undefined): el is HTMLElement =>
    !!el && !el.closest('[hidden], [inert], [data-shown="false"]');
  let to: HTMLElement | undefined;
  if (place.kind === 'button') {
    const b = root.querySelector('[data-bottom-fold]');
    if (shown(b)) to = b;
  } else {
    const buttons = root.querySelectorAll<HTMLElement>('[data-rail-button][data-ref], [data-edge-button][data-ref]');
    to = [...buttons].find((b) => b.dataset.ref === ref && shown(b));
    const more = root.querySelector('[data-rail-more]');
    if (!to && place.home === 'right' && shown(more)) to = more;
  }
  (to ?? root.querySelector<HTMLElement>('[data-msui-shell-main]'))?.focus({ preventScroll: true });
}

/**
 * A group in the main area's region (shell §2.1): a pane. A canvas view alone has no header (no chrome above a canvas;
 * its pane's menu is the canvas's right-click, the app's); several views show their tabs; a panel shows its header. Its
 * ✕ closes its views (they leave the region; shown again they go home).
 */
export function PaneGroupView(props: { shell: ShellModel; id: string; bodies: ViewBodies }) {
  const { shell, id, bodies } = props;
  const state = shownState(
    shell,
    groupNode(shell, (l) => findGroup(l, id)?.group),
  );
  const key = derive(state, (s) => `${s.active}|${s.views.join(',')}`);
  return (
    <div class={classes.group} data-group={id} data-tip-edge="" data-msui-region="">
      <AcrossBar shell={shell} id={id} />
      <Show when={key}>
        {() => {
          const s = state.value;
          if (!s.active) return null;
          const ref = s.active;
          const def = shell.view(ref);
          const tabs =
            s.views.length > 1 ? (
              <Tabs shell={shell} views={s.views} active={ref} menu={(r) => paneMenu(shell, r)} />
            ) : undefined;
          let header!: HTMLElement;
          return (
            <KeptFrame
              shell={shell}
              bodies={bodies}
              ref={ref}
              placement="stage"
              head={def?.canvas && !tabs ? 'none' : 'header'}
              tabs={tabs}
              headerRef={(el) => (header = el)}
              onClose={
                isRemovable(shell, ref)
                  ? () => closeViews(shell, findGroup(shell.layout.value, id)?.group.views ?? [])
                  : undefined
              }
              menu={() => paneMenu(shell, ref, { anchorRect: () => anchorIn(header, shell, bodies.ui.main) })}
            />
          );
        }}
      </Show>
    </div>
  );
}

/**
 * A pane's bar at its free end across its side (shell §2.1, A pane as long as its content), shown while it fits: a drag
 * or the arrows (16 px, 64 with Shift) keep a length, one undo step; a double-click fits it again.
 */
function AcrossBar(props: { shell: ShellModel; id: string }) {
  const { shell, id } = props;
  const axis = (el: Element) => (el.closest('[data-node]') as HTMLElement | null)?.dataset.across;
  const length = (el: Element) => {
    const r = (el.closest('[data-node]') as HTMLElement).getBoundingClientRect();
    return axis(el) === 'width' ? r.width : r.height;
  };
  const el = (
    <div
      class={classes.acrossBar}
      data-across-bar=""
      hidden
      role="separator"
      tabIndex={0}
      aria-label={shell.labels.resize}
      aria-valuenow="0"
      onFocus={() => setAttr(el, 'aria-valuenow', String(Math.round(length(el))))}
      onKeyDown={(e: KeyboardEvent) => {
        const keys = axis(el) === 'width' ? ['ArrowLeft', 'ArrowRight'] : ['ArrowUp', 'ArrowDown'];
        const i = keys.indexOf(e.key);
        if (i < 0) return;
        e.preventDefault();
        shell.resizeAcross(id, length(el) + (i === 0 ? -1 : 1) * (e.shiftKey ? 64 : 16), { by: 'person' });
      }}
    />
  ) as HTMLElement;
  on(el, 'dblclick', () => shell.resizeAcross(id, undefined, { by: 'person' }));
  const next = frameState(0);
  watch([next], () => {
    if (next.value > 0) shell.resizeAcross(id, next.value, { by: 'person' });
  });
  // the drag is one act of the person's: one undo step, at its end (docking L2)
  let act: (() => void) | undefined;
  onCleanup(() => act?.());
  drag(el, {
    start: (e) => {
      e.preventDefault();
      act = shell.layoutStep();
      const across = axis(el) === 'width' ? 'x' : 'y';
      return { across, from: across === 'x' ? e.clientX : e.clientY, size: length(el) };
    },
    move: (e, s) => next.offer(s.size + (s.across === 'x' ? e.clientX : e.clientY) - s.from),
    end: () => {
      if (next.latest > 0) shell.resizeAcross(id, next.latest, { by: 'person' });
      act?.();
      act = undefined;
    },
  });
  return el;
}

/** A group's value, a new one only when it reads differently (a drag's frames and a window's move write none). */
export function groupNode(
  shell: ShellModel,
  of: (l: ShellLayout) => GroupNode | undefined,
): ReadonlyState<GroupNode | undefined> {
  return derive(shell.layout, of, sameGroup);
}

/** The views of a group that show and the one it shows, a new value only when they change. */
export function shownState(
  shell: ShellModel,
  node: ReadonlyState<GroupNode | undefined>,
): ReadonlyState<{ active: ViewRef | undefined; views: ViewRef[] }> {
  return derive(
    [node, shell.absent, shell.views, shell.hiddenViews],
    (g) => ({ active: activeOf(shell, g), views: shownViews(shell, g) }),
    (a, b) => a.active === b.active && sameList(a.views, b.views),
  );
}

/**
 * A group's labelled tabs (a group not at the rail, a window of several views): a tab list, the arrows between. A tab's
 * context menu (or Shift+F10) is `menu`'s: the view's where it is docked or in a window, the pane's in the main area.
 */
export function Tabs(props: {
  shell: ShellModel;
  views: readonly ViewRef[];
  active: ViewRef;
  menu: (ref: ViewRef) => ContextMenuItem[];
}) {
  const { shell } = props;
  const list = (
    <div class={classes.tabs} role="tablist">
      {props.views.map((ref) => {
        const def = shell.view(ref)!;
        const label = def.heading && typeof def.heading === 'string' ? def.heading : shell.paneTitle(ref);
        // its badge and its changed mark read with its name (shell §2, badges; §3.2); its text alone without either
        const named = def.badge ? badgedLabel(shell.labels, label, def.badge) : label;
        return (
          <button
            type="button"
            role="tab"
            class={classes.tab}
            data-ref={ref}
            {...changedProps(shell, ref, named, !def.badge)}
            aria-selected={String(ref === props.active)}
            tabIndex={ref === props.active ? 0 : -1}
            onClick={() => shell.select(ref, { by: 'person' })}
            onContextMenu={(e: MouseEvent) => {
              e.preventDefault();
              openContextMenu(menuRoot(e.currentTarget as Element), { x: e.clientX, y: e.clientY }, props.menu(ref));
            }}
            onKeyDown={(e: KeyboardEvent) => {
              if ((e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu') {
                e.preventDefault();
                const r = (e.currentTarget as Element).getBoundingClientRect();
                openContextMenu(menuRoot(e.currentTarget as Element), { x: r.left, y: r.bottom }, props.menu(ref));
              }
            }}
          >
            <Icon name={def.icon} />
            <span class={classes.tabLabel} data-tip-overflow="">
              {label}
            </span>
            <Badge value={def.badge} />
          </button>
        );
      })}
    </div>
  ) as HTMLElement;
  rovingFocus(list, {
    items: '[role="tab"]',
    axis: 'horizontal',
    preferred: (all) => all.find((t) => t.ariaSelected === 'true'),
  });
  return list;
}
