/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands' view (shell §2.1, Bands): each band at its box (`ShellBands.geometry`, the model's: never measured), over
// the content (its backdrop the content's colour, fading past it over `--msui-stage-band-fade`, the faded part taking no
// pointer) or pushing it (a pane at that edge, its hairline; the region's tree inset by the pushing bands).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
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
import { across, type BandBox, NoBands } from './bands.js';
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
    </section>
  ) as HTMLElement;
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
