/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState } from '@molstar/core/reactive';
import { effect, on, onCleanup, Show, setAttr, watch } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { findGroup, findView, layoutIndex, mainNode } from './layout.js';
import { type ShellModel } from './shell-model.js';
import { DockTree } from './dock-tree.js';
import { KeptFrame } from './layer-hosts.js';
import { holds, activeOf } from './view-helpers.js';
import { ViewBodies } from './view-bodies.js';
import { linksOf, linksState } from './pane-map.js';
import { Icon } from '../components/icon/icon.js';
import type { Side } from './layout.js';
import type { PlacementMotion } from './placements.js';
import { CardMax, regionSizeOf } from './shell-types.js';
import { milliseconds } from '../styles/transitions.js';

/**
 * The main area's region (shell §2.1): the app's content and the views docked beside it, one tree of the same groups,
 * splits and splitters as the shell's. Its panes: the pane a person works in is the shell's active pane (a press, the
 * focus), marked while there are several; a maximized pane shows alone, the rest away and paused, Escape back.
 */
export function Region(props: {
  shell: ShellModel;
  bodies: ViewBodies;
  content: HTMLElement;
  /** Which panes are peers for the active pane's mark; none: no mark. */
  mark: ((pane: string) => boolean) | undefined;
}) {
  const { shell, bodies } = props;
  const t = shell.labels;
  // The region's node shown alone: the maximized pane's, when it is the region's (a window's comes out over it
  // instead).
  const alone = (): string | undefined => {
    const m = shell.maximized.value;
    return m && shell.paneNode(m);
  };
  // Several panes shown (the model's: of the panes that show; a maximized one shows alone, no mark of being active).
  const several = derive(shell.paneStatus('content'), (s) => s.several);
  const marked = derive([shell.activePane, shell.layout], (p) => shell.paneNode(p));
  // The shell's own mark of the active pane (several panes); what a pane shows on its status is the pane's (`ctx.pane`).
  // Written as either changes and after each rebuild (the panes' wrappers are new then).
  const peer = props.mark;
  const paneIdOf = (el: Element): string | undefined => {
    const id = el.getAttribute('data-pane')!;
    return id === 'content' ? id : activeOf(shell, findGroup(shell.layout.value, id)?.group);
  };
  const mark = (host: HTMLElement) => {
    const els = [...host.querySelectorAll<HTMLElement>('[data-pane]')];
    // The peers on screen (a node away while one is maximized, or hidden, is not); the mark while two or more show.
    const peers = peer && several.value ? els.filter((el) => !el.closest('[hidden]') && peer(paneIdOf(el) ?? '')) : [];
    const on = peers.length >= 2;
    for (const el of els)
      setAttr(el, 'data-active', on && peers.includes(el) && el.getAttribute('data-pane') === marked.value);
    linkMarks(els);
  };
  // Linked panes (shell §2.1, `PaneLinks`): a link mark on each linked pane, named by the panes it is linked with.
  const linkMarks = (els: readonly HTMLElement[]) => {
    const links = linksOf(shell);
    for (const el of els) {
      const pane = paneIdOf(el);
      const linked = links && pane ? links.linked(pane) : [];
      const name = linked.length ? t.linkedWith(linked.map((p) => shell.paneTitle(p).value).join(', ')) : undefined;
      let markEl = el.querySelector<HTMLElement>(':scope > [data-link-mark]');
      if (!name) {
        markEl?.remove();
        continue;
      }
      if (!markEl) {
        markEl = (<span class={classes.linkMark} data-link-mark="" role="img" />) as HTMLElement;
        markEl.append(Icon({ name: 'link' }));
        el.prepend(markEl);
      }
      markEl.setAttribute('aria-label', name);
      markEl.setAttribute('data-tip', name);
    }
  };
  // Docking `over` (shell §2.1): the content on a ground filling the main area, never resized; the region's tree in the
  // free rectangle over it, the content's leaf an empty slot (its share, `contentRect`), so a pane beside the content
  // never lies under a column or the rail. `beside`: the content is the tree's leaf, the tree the whole main area.
  const over = shell.docking === 'over';
  const slot = over ? ((<div class={classes.regionSlot} data-msui-content-slot="" />) as HTMLElement) : undefined;
  const tree = DockTree({
    shell,
    bodies,
    leaf: 'content',
    leafEl: slot ?? props.content,
    rootOf: (l) => mainNode(l).root ?? { kind: 'content', id: 'content' },
    // Maximized (shell §2.1): only that pane and what holds it.
    away: (l, n) => {
      const m = alone();
      return !!m && !!mainNode(l).root && !holds(layoutIndex(l), n, m);
    },
    sources: [shell.maximized],
    motion: false,
    onBuild: mark,
  });
  const ground = over ? ((<div class={classes.regionGround} data-msui-content-ground="" />) as HTMLElement) : undefined;
  if (ground) ground.append(props.content);
  const host = ground ? ((<div class={classes.region} />) as HTMLElement) : tree;
  if (ground) {
    tree.classList.add(classes.regionTree);
    host.append(ground, tree);
    // Another pane maximized: the content away under it, as its node is in `beside`.
    watch([shell.maximized, shell.layout], () => setAttr(ground, 'hidden', (alone() ?? 'content') !== 'content'));
  } else tree.classList.add(classes.region);
  watch([several], () => setAttr(host, 'data-panes', several.value));
  // The pane under a press or the focus is the active one.
  const paneOf = (target: EventTarget | null): string | undefined => {
    // A splitter is the layout's, not the pane's it sits in: pressing, focusing or hovering it changes no pane.
    if ((target as Element | null)?.closest?.('[role="separator"]')) return undefined;
    // The content on its ground (`over`): its pane, as its slot in the tree would be.
    if (ground?.contains(target as Node | null)) return 'content';
    const node = (target as Element | null)?.closest?.('[data-pane]');
    if (!node || !tree.contains(node)) return undefined;
    const id = node.getAttribute('data-pane')!;
    if (id === 'content') return id;
    return activeOf(shell, findGroup(shell.layout.value, id)?.group);
  };
  const activate = (e: Event) => {
    const pane = paneOf(e.target);
    if (pane) shell.setActivePane(pane);
  };
  on(host, 'pointerdown', activate, { capture: true });
  // The pane's status (shell §2.1): the view feeds the model where the pointer and the focus are.
  on(host, 'focusin', (e: Event) => {
    activate(e);
    shell.setPaneFocused(paneOf(e.target));
  });
  on(host, 'focusout', (e: FocusEvent) => {
    if (!paneOf(e.relatedTarget)) shell.setPaneFocused(undefined);
  });
  on(host, 'pointerover', (e: Event) => shell.setPaneHovered(paneOf(e.target)));
  on(host, 'pointerleave', () => shell.setPaneHovered(undefined));
  watch([marked, several], () => mark(tree));
  // the app's links, made before or after this view: their sets followed
  let unlisten: (() => void) | undefined;
  effect(linksState(shell), (links) => {
    unlisten?.();
    unlisten = links ? listen(links.sets, () => mark(tree)) : undefined;
    mark(tree);
  });
  onCleanup(() => unlisten?.());
  // A view over the content (shell §2.1, Placements): the content dimmed under it (`--msui-stage-over-dim`); a card
  // dims what lies under it only, its own scrim (the stage's line and status row stay as they are).
  watch([shell.placements.over], () => {
    const o = shell.placements.over.value;
    setAttr(props.content, 'data-dimmed', !!o && !isCard(shell, o) && !overSize(shell, o));
  });
  return host;
}

/**
 * The view over the content (shell §2.1, Placements): its frame inside the content's share of the free rectangle
 * (`contentRect`), inset by `--msui-stage-edge`, over the panes and the shell's chrome, under the windows. Its ✕ places
 * it off.
 */
export function OverHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell, bodies } = props;
  const box = derive(
    shell.contentRect,
    (c) =>
      `--msui-over-x: ${c.x}px; --msui-over-y: ${c.y}px; --msui-over-w: ${c.width}px; --msui-over-h: ${c.height}px;`,
  );
  // A card (shell §2.1, An over view as a card): the content's rectangle clear of the stage's line and bottom row
  // (`contentInsets`' chrome), the card centred in it at most its `cardMax`.
  const clear = derive([shell.contentRect, shell.stageChrome], (c, k) => {
    const h = Math.max(0, c.height - k.top - k.bottom);
    return `--msui-over-x: ${c.x}px; --msui-over-y: ${c.y + k.top}px; --msui-over-w: ${c.width}px; --msui-over-h: ${h}px;`;
  });
  // Of a size (shell §2.1, An over view of a size): at the top right of the content's rectangle clear of the chrome.
  const sized = derive([shell.placements.over, shell.contentRect, shell.stageChrome], (o, c, k) => {
    const size = o ? overSize(shell, o) : undefined;
    if (!size) return undefined;
    const h = Math.max(0, c.height - k.top - k.bottom);
    const free = { width: c.width, height: h };
    const width = Math.min(c.width, regionSizeOf(size.width, 'left', free) ?? c.width);
    const height = Math.min(h, regionSizeOf(size.height, 'top', free) ?? h);
    return `--msui-over-x: ${c.x + c.width - width}px; --msui-over-y: ${c.y + k.top}px; --msui-over-w: ${width}px; --msui-over-h: ${height}px;`;
  });
  const framedBox = derive([box, sized], (b, s) => s ?? b);
  const card = derive(shell.placements.over, (o) => (o && isCard(shell, o) ? o : undefined));
  const framed = derive(shell.placements.over, (o) => (o && !isCard(shell, o) ? o : undefined));
  return (
    <>
      <Show when={card}>
        {(ref) => {
          const max = shell.view(ref)?.placements?.cardMax ?? CardMax;
          return (
            <div
              class={classes.overCard}
              data-over-view={ref}
              data-over-frame="card"
              style={clear}
              ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
            >
              <div
                class={classes.overCardSurface}
                style={`--msui-card-w: ${max.width}px; --msui-card-h: ${max.height}px;`}
              >
                <KeptFrame shell={shell} bodies={bodies} ref={ref} placement="stage" head="none" />
              </div>
            </div>
          );
        }}
      </Show>
      <Show when={framed}>{(ref) => framedOver(shell, bodies, ref, framedBox)}</Show>
      {/* in the content's place keeping its chrome (shell §2.1, A replace that keeps the content's chrome): on the
          content's ground in its rectangle clear of the stage's line and bottom row, under the bands */}
      <Show when={shell.placements.inPlace}>
        {(ref) => (
          <div
            class={classes.inPlaceView}
            data-in-place-view={ref}
            style={clear}
            ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
          >
            <KeptFrame
              shell={shell}
              bodies={bodies}
              ref={ref}
              placement="stage"
              head={shell.view(ref)?.canvas ? 'none' : 'header'}
              onClose={() => shell.place(ref, 'off', undefined, { by: 'person' })}
            />
          </div>
        )}
      </Show>
    </>
  );
}

/** Whether `ref` is drawn over the content as a card (`placements.overFrame`, shell §2.1). */
function isCard(shell: ShellModel, ref: string): boolean {
  return shell.view(ref)?.placements?.overFrame === 'card';
}

/** A framed over view's size, if its view gives one (`placements.overSize`, shell §2.1). */
function overSize(shell: ShellModel, ref: string) {
  const p = shell.view(ref)?.placements;
  return p?.overFrame === 'card' ? undefined : p?.overSize;
}

/** The framed over view (shell §2.1, Placements): its header and ✕, inset by the stage's edge. */
function framedOver(shell: ShellModel, bodies: ViewBodies, ref: string, box: ReadonlyState<string>) {
  return (
    <div
      class={classes.overView}
      data-over-view={ref}
      data-over-size={overSize(shell, ref) ? '' : undefined}
      style={box}
      ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
    >
      <KeptFrame
        shell={shell}
        bodies={bodies}
        ref={ref}
        placement="stage"
        head="header"
        onClose={() => shell.place(ref, 'off', undefined, { by: 'person' })}
      />
    </div>
  );
}

/**
 * A window's pane maximized (shell §2.1): its body out of the window, over the main area (the shell's chrome stays),
 * its frame without a header for a stage (a panel keeps its header, its ✕ shows every pane again); back in its window
 * after.
 */
export function MaximizedHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell, bodies } = props;
  const windowed = derive([shell.maximized, shell.layout], (m, l) => (m && findView(l, m)?.window ? m : undefined));
  return (
    <Show when={windowed}>
      {(ref) => (
        <div
          class={classes.maximizedPane}
          data-maximized-pane={ref}
          ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
        >
          <KeptFrame
            shell={shell}
            bodies={bodies}
            ref={ref}
            placement="stage"
            head={shell.view(ref)?.canvas ? 'none' : 'header'}
            onClose={() => shell.maximize(undefined)}
          />
        </div>
      )}
    </Show>
  );
}

/**
 * A pane's hover and focus outside the region (a window's view, a window's pane maximized), fed to the model as the
 * region's are (shell §2.1): the pointer over `el`, the focus in it.
 */
export function paneInputs(shell: ShellModel, el: HTMLElement, pane: () => string | undefined): void {
  on(el, 'pointerover', () => shell.setPaneHovered(pane()));
  on(el, 'pointerleave', () => shell.setPaneHovered(undefined));
  on(el, 'focusin', () => shell.setPaneFocused(pane()));
  on(el, 'focusout', (e: FocusEvent) => {
    if (!el.contains(e.relatedTarget as Node | null)) shell.setPaneFocused(undefined);
  });
}

/**
 * The placed view's motion (shell §2.1, Placements; styles §7.1), followed on the main area: after each placement change
 * (a microtask on, once the panes are drawn), only the placed view moves: to or from `off` a cut, into or out of `over`
 * a fade, between `beside` and `replace` (or `beside` on another side) a slide; under reduced motion a slide is a fade
 * (and the tokens' durations are 0 there: nothing plays). The kind is marked on the view's box
 * (`data-placement-motion`).
 */
export function followPlacements(shell: ShellModel, main: HTMLElement): void {
  watch([shell.placements.moved], () => {
    const m = shell.placements.moved.value;
    if (!m) return;
    queueMicrotask(() => {
      if (shell.placements.moved.value !== m) return;
      const el =
        m.to.placement === 'over'
          ? byAttr(main, 'data-over-view', m.ref)
          : byAttr(main, 'data-pane', findView(shell.layout.value, m.ref)?.group.id);
      if (!el) return;
      const reduced = typeof matchMedia === 'function' && !!matchMedia('(prefers-reduced-motion: reduce)')?.matches;
      playPlacement(el, m.motion, m.to.side ?? m.from.side, reduced);
    });
  });
}

/** The element under `root` whose `attr` is `value` (a ref may hold any character: no selector built from it). */
function byAttr(root: HTMLElement, attr: string, value: string | undefined): HTMLElement | undefined {
  if (value === undefined) return undefined;
  for (const el of root.querySelectorAll<HTMLElement>(`[${attr}]`)) if (el.getAttribute(attr) === value) return el;
  return undefined;
}

/** Plays a placement's motion on the placed view's box (`followPlacements`); the animation, when one plays. */
export function playPlacement(
  el: HTMLElement,
  motion: PlacementMotion,
  side: Side | undefined,
  reduced: boolean,
): Animation | undefined {
  const kind = motion === 'slide' && reduced ? 'fade' : motion;
  setAttr(el, 'data-placement-motion', kind === 'none' ? false : kind);
  if ((kind !== 'fade' && kind !== 'slide') || typeof el.animate !== 'function') return undefined;
  const style = getComputedStyle(el);
  const duration = milliseconds(style.getPropertyValue('--msui-motion-base'));
  if (!duration) return undefined;
  const easing = style.getPropertyValue('--msui-ease').trim() || 'ease-out';
  const d = 24;
  const [x, y] = side === 'left' ? [-d, 0] : side === 'top' ? [0, -d] : side === 'bottom' ? [0, d] : [d, 0];
  const from: Keyframe = kind === 'fade' ? { opacity: 0 } : { translate: `${x}px ${y}px` };
  return el.animate([from, {}], { duration, easing });
}
