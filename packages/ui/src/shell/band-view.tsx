/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands' view (shell §2.1, Bands): each band at its box (`ShellBands.geometry`, the model's: never measured), over
// the content (its backdrop the content's colour, fading past it over `--msui-stage-band-fade`, the faded part taking no
// pointer) or pushing it (a pane at that edge, its hairline; the region's tree inset by the pushing bands).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  bind,
  drag,
  For,
  frameState,
  observeResize,
  on,
  onCleanup,
  Show,
  setAttr,
  setStyle,
  watch,
} from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { type ContextMenuItem, openContextMenu } from '../components/context-menu/context-menu.js';
import { Button } from '../components/button/button.js';
import { Icon, type IconName } from '../components/icon/icon.js';
import { across, type BandBox, NoBands } from './bands.js';
import { putBackMenu } from './view-menu.js';
import { bandsOf, MinBandSize, type Side, type ViewRef } from './layout.js';
import { KeptFrame } from './layer-hosts.js';
import type { ShellModel } from './shell-model.js';
import type { ViewBodies } from './view-bodies.js';

const sameRefs = (a: readonly ViewRef[], b: readonly ViewRef[]) =>
  a.length === b.length && a.every((r, i) => r === b[i]);

/** The bands that show (registered, not absent, not hidden), folded or not, in their order. */
function shownBands(shell: ShellModel): ReadonlyState<readonly ViewRef[]> {
  return derive(
    [shell.layout, shell.views, shell.absent],
    (l) => bandsOf(l).flatMap((b) => (shell.shows(b.views[0]) ? [b.views[0]] : [])),
    sameRefs,
  );
}

/**
 * The bands over the main area (shell §2.1, Bands): a layer in the main area's px, over the region, under a view over
 * the content and the windows; it takes no pointer but its bands.
 */
export function BandsLayer(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell } = props;
  return (
    <div class={classes.bands} data-msui-bands="">
      <For each={shownBands(shell)} by={(ref) => ref}>
        {(ref) => <Band shell={shell} bodies={props.bodies} ref={ref} />}
      </For>
    </div>
  );
}

/** One band: its box, its mode, its body (the view's, kept across moves), its fade when over the content. */
function Band(props: { shell: ShellModel; bodies: ViewBodies; ref: ViewRef }) {
  const { shell, ref } = props;
  const box = derive(shell.bands.geometry, (g) => g.boxes.find((b) => b.ref === ref), sameBox);
  const mode = derive(box, (b) => b?.mode ?? 'over');
  const title = shell.paneTitle(ref);
  const shown = new State(false);
  const el = (
    <section class={classes.band} data-band={ref}>
      <div class={classes.bandBody} data-band-body="">
        <KeptFrame
          shell={shell}
          bodies={props.bodies}
          ref={ref}
          placement="band"
          head="none"
          open={derive(box, (b) => !!b)}
        />
      </div>
      <Show when={derive(mode, (m) => m === 'over')}>
        {() => <div class={classes.bandFade} data-band-fade="" aria-hidden="true" />}
      </Show>
      <BandResize shell={shell} ref={ref} box={box} />
      <BandEnd shell={shell} ref={ref} box={box} shown={shown} />
    </section>
  ) as HTMLElement;
  // its end's chrome while the pointer is over it or the focus in it
  const hovered = hoverOrFocus(el);
  bind(hovered, (h) => shown.set(h));
  // its menu on a right-click anywhere on it, and Shift+F10 (or the menu key) with the focus in it
  on<MouseEvent>(el, 'contextmenu', (e) => {
    if (e.defaultPrevented) return;
    e.preventDefault();
    openBandMenu(shell, ref, el, { x: e.clientX, y: e.clientY });
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    if (e.defaultPrevented || !((e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu')) return;
    e.preventDefault();
    const r = (e.target as Element).getBoundingClientRect();
    openBandMenu(shell, ref, el, { x: r.left, y: r.bottom });
  });
  bind(title, (t) => setAttr(el, 'aria-label', t));
  // The fit (shell §2.1, Bands): what its content measures across its edge, told to the model while it shows (its size
  // is its content's, at most its cap, unless the person keeps one); one observer, its size read (no layout forced).
  const frame = el.querySelector<HTMLElement>('[data-band-body] > *') ?? undefined;
  const measure = () => {
    const b = box.value;
    if (!b || !frame) return;
    const px = across(b.edge) ? frame.clientHeight : frame.clientWidth;
    if (px > 0) shell.bands.setContent(ref, px);
  };
  observeResize(frame, measure);
  onCleanup(() => shell.bands.setContent(ref, undefined));
  watch([box], () => {
    const b = box.value;
    // folded (no box): it takes no room, its button is in the corner stack
    setAttr(el, 'hidden', !b);
    if (!b) return;
    setAttr(el, 'data-edge', b.edge);
    setAttr(el, 'data-mode', b.mode);
    setStyle(el, 'left', `${b.rect.x}px`);
    setStyle(el, 'top', `${b.rect.y}px`);
    setStyle(el, 'width', `${b.rect.width}px`);
    setStyle(el, 'height', `${b.rect.height}px`);
  });
  return el;
}

/** A band's fold button's icon: toward its edge. */
export const foldIconOf = (edge: Side): IconName =>
  edge === 'top'
    ? 'chevron-up'
    : edge === 'bottom'
      ? 'chevron-down'
      : edge === 'left'
        ? 'chevron-left'
        : 'chevron-right';

const EdgeIcons: Record<Side, IconName> = {
  top: 'panel-top',
  bottom: 'panel-bottom',
  left: 'panel-left',
  right: 'panel-right',
};

/** A menu's rows are the person's acts (docking L1). */
const P = { by: 'person' } as const;

/**
 * A band's menu (shell §2.1, Bands): Fold; Over the content or Pushing it (a choice); Move to › its other edges (a
 * refused one greyed with its reason), Nearer the edge (not for the nearest); Hide (a view the person may remove; Put
 * back returns it); Put back › every hidden view. The layout rows only where the person may move it.
 */
export function bandMenu(shell: ShellModel, ref: ViewRef): ContextMenuItem[] {
  const band = shell.bands.of(ref);
  const def = shell.view(ref);
  if (!band || !def) return [];
  const t = shell.labels;
  const items: ContextMenuItem[] = [];
  items.push({
    id: 'band-fold',
    label: t.fold,
    icon: foldIconOf(band.edge),
    run: () => shell.bands.fold(ref, true, P),
  });
  if (shell.mayMove(ref)) {
    const mode = shell.bands.modeOf(ref);
    items.push(
      {
        id: 'band-over',
        label: t.bandOver,
        icon: 'layers',
        checked: mode === 'over',
        separated: true,
        run: () => shell.bands.setMode(ref, 'over', P),
      },
      {
        id: 'band-push',
        label: t.bandPush,
        icon: 'panel-top',
        checked: mode === 'push',
        run: () => shell.bands.setMode(ref, 'push', P),
      },
    );
    const edges = (['top', 'bottom', 'left', 'right'] as const).filter((e) => e !== band.edge);
    items.push({
      id: 'band-move',
      label: t.moveTo,
      icon: 'move-3d',
      separated: true,
      run: () => {},
      items: edges.map((edge) => {
        const no = shell.placements.refusal(ref, 'band', edge);
        return {
          id: `band-edge:${edge}`,
          label: t.bandEdge(edge),
          icon: EdgeIcons[edge],
          ...(no ? { disabled: no } : {}),
          run: () => shell.place(ref, 'band', edge, P),
        };
      }),
    });
    if (!shell.bands.nearest(ref)) {
      items.push({ id: 'band-nearer', label: t.bandNearer, icon: 'arrow-up', run: () => shell.bands.nearer(ref, P) });
    }
  }
  if (def.removable !== false) {
    items.push({ id: 'band-hide', label: t.hide, icon: 'eye-off', separated: true, run: () => shell.close(ref, P) });
  }
  const back = putBackMenu(shell);
  if (back) items.push(back);
  return items;
}

/** Opens a band's menu at `at` (its rows read now). */
function openBandMenu(shell: ShellModel, ref: ViewRef, from: Element, at: { x: number; y: number }): void {
  const items = bandMenu(shell, ref);
  if (items.length) openContextMenu(from.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
}

/**
 * A band's little chrome (shell §2.1, Bands): no header; at its end its title, its menu (⋯) and its fold, shown while
 * the pointer is over the band or the focus in it (`data-shown`; the keys reach them in the tab order).
 */
function BandEnd(props: {
  shell: ShellModel;
  ref: ViewRef;
  box: ReadonlyState<BandBox | undefined>;
  shown: ReadonlyState<boolean>;
}) {
  const { shell, ref, box } = props;
  const t = shell.labels;
  const title = shell.paneTitle(ref);
  const edge = derive(box, (b) => b?.edge ?? 'top');
  let menu!: HTMLElement;
  const el = (
    <div class={classes.bandEnd} data-band-end="">
      <span class={classes.bandTitle} data-band-title="">
        {title}
      </span>
      <span
        data-band-menu=""
        ref={(e: HTMLElement) => {
          menu = e;
          e.firstElementChild?.setAttribute('aria-haspopup', 'menu');
        }}
      >
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="ellipsis" />}
          title={derive(title, (x) => t.layoutMenu(x))}
          onClick={() => {
            const r = menu.getBoundingClientRect();
            openBandMenu(shell, ref, menu, { x: r.left, y: r.bottom });
          }}
        />
      </span>
      <span data-band-fold="fold">
        <Show when={edge}>
          {(e) => (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name={foldIconOf(e)} />}
              title={derive(title, (x) => t.foldBand(x))}
              onClick={() => shell.bands.fold(ref, true, P)}
            />
          )}
        </Show>
      </span>
    </div>
  ) as HTMLElement;
  bind(props.shown, (on) => setAttr(el, 'data-shown', on));
  return el;
}

/** Whether the pointer is over `band` or the focus in it: its end's chrome shows. */
function hoverOrFocus(band: HTMLElement): ReadonlyState<boolean> {
  const shown = new State(false);
  let over = false;
  let focused = false;
  const show = () => shown.set(over || focused);
  on(band, 'pointerenter', () => {
    over = true;
    show();
  });
  on(band, 'pointerleave', () => {
    over = false;
    show();
  });
  on(band, 'focusin', () => {
    focused = true;
    show();
  });
  on<FocusEvent>(band, 'focusout', (e) => {
    focused = band.contains(e.relatedTarget as Node | null);
    show();
  });
  return shown;
}

/** How a band grows along its axis as the pointer moves: away from its edge (+1 at the top and left, -1 else). */
const growth = (edge: Side) => (edge === 'top' || edge === 'left' ? 1 : -1);

/**
 * A band's inner edge (shell §2.1, Bands): a drag sets a size the person keeps (a layout write a frame at most, the
 * gesture one undo step), the arrows by 16 px (64 with Shift), a double-click fits it to its content again.
 */
function BandResize(props: { shell: ShellModel; ref: ViewRef; box: ReadonlyState<BandBox | undefined> }) {
  const { shell, ref, box } = props;
  const t = shell.labels;
  const el = (
    <div
      class={classes.bandResize}
      data-band-resize=""
      role="separator"
      tabIndex={0}
      aria-label={derive(shell.paneTitle(ref), (title) => t.resizeBand(title))}
      aria-valuemin={String(MinBandSize)}
    />
  ) as HTMLElement;
  watch([box], () => {
    const b = box.value;
    if (!b) return;
    setAttr(el, 'aria-orientation', across(b.edge) ? 'horizontal' : 'vertical');
    setAttr(el, 'aria-valuenow', String(b.size));
    setAttr(el, 'aria-valuemax', String(shell.bands.capOf(ref)));
  });
  const next = frameState(0);
  watch([next], () => {
    if (next.value > 0) shell.bands.setSize(ref, next.value, { by: 'person' });
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    const b = box.value;
    if (!b) return;
    const keys = across(b.edge) ? ['ArrowUp', 'ArrowDown'] : ['ArrowLeft', 'ArrowRight'];
    const i = keys.indexOf(e.key);
    if (i < 0) return;
    e.preventDefault();
    const step = (e.shiftKey ? 64 : 16) * (i === 0 ? -1 : 1) * growth(b.edge);
    shell.bands.setSize(ref, b.size + step, { by: 'person' });
  });
  on(el, 'dblclick', () => shell.bands.fit(ref, { by: 'person' }));
  // the drag is one act of the person's: one undo step, at its end (docking L2)
  let act: (() => void) | undefined;
  onCleanup(() => act?.());
  drag(el, {
    start: (e) => {
      const b = box.value;
      if (!b) return undefined;
      e.preventDefault();
      act = shell.layoutStep();
      el.setAttribute('data-dragging', '');
      return {
        from: across(b.edge) ? e.clientY : e.clientX,
        size: b.size,
        sign: growth(b.edge),
        across: across(b.edge),
      };
    },
    move: (e, s) => next.offer(s.size + ((s.across ? e.clientY : e.clientX) - s.from) * s.sign),
    end: (_s, how) => {
      el.removeAttribute('data-dragging');
      // the size at its end written now (the frame lane would a frame later), then the step taken
      if (how === 'up' && next.latest > 0) shell.bands.setSize(ref, next.latest, { by: 'person' });
      act?.();
      act = undefined;
    },
  });
  return el;
}

function sameBox(a: BandBox | undefined, b: BandBox | undefined): boolean {
  if (a === b) return true;
  if (!a || !b) return false;
  const r = a.rect;
  const t = b.rect;
  return (
    a.mode === b.mode &&
    a.edge === b.edge &&
    a.size === b.size &&
    a.content === b.content &&
    r.x === t.x &&
    r.y === t.y &&
    r.width === t.width &&
    r.height === t.height
  );
}

/**
 * The region's box on the main area (shell §2.1, Bands): what the pushing bands take of each edge
 * (`--msui-shell-push-*`), so the region's tree (the content and the panes beside it) ends where they begin.
 */
export function followBands(shell: ShellModel, main: HTMLElement): void {
  const push = derive(shell.bands.geometry, (g) => (g === NoBands ? NoBands.push : g.push));
  bind(push, (p) => {
    setStyle(main, '--msui-shell-push-top', `${p.top}px`);
    setStyle(main, '--msui-shell-push-right', `${p.right}px`);
    setStyle(main, '--msui-shell-push-bottom', `${p.bottom}px`);
    setStyle(main, '--msui-shell-push-left', `${p.left}px`);
  });
}
