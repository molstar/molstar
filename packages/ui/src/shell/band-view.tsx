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
import { bind, For, Show, setAttr, setStyle, watch } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import { type BandBox, NoBands } from './bands.js';
import { bandsOf, type ViewRef } from './layout.js';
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
    </section>
  ) as HTMLElement;
  bind(title, (t) => setAttr(el, 'aria-label', t));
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
