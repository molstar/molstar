/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState } from '@molstar/core/reactive';
import { deepActiveElement, type MaybeReactive, observeResize, onCleanup, watch } from '../../dom/index.js';
import { openContextMenu } from '../context-menu/context-menu.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/breadcrumb.module.css.js';

/** A step of a path (a `PickStep` is one): its id and its words. */
export interface BreadcrumbStep {
  readonly id: string;
  readonly label: string;
}

/** The breadcrumb's own words (`DefaultBreadcrumbLabels`, English). */
export interface BreadcrumbLabels {
  /** The `nav`'s name. */
  path: string;
  /** The ellipsis's name, by how many steps it holds. */
  more: (n: number) => string;
}

export const DefaultBreadcrumbLabels: BreadcrumbLabels = {
  path: 'Path',
  more: (n) => (n === 1 ? '1 more step' : `${n} more steps`),
};

export interface BreadcrumbProps<S extends BreadcrumbStep = BreadcrumbStep> {
  /** The path from the root; the last is the current one. */
  steps: MaybeReactive<readonly S[]>;
  /** A step pressed (in the line or in the ellipsis's menu): the app goes there. */
  go(step: S): void;
  labels?: Partial<BreadcrumbLabels>;
  class?: string;
}

/** The steps hidden behind the ellipsis: `n` from `from` (none: `n` 0). */
export interface BreadcrumbCut {
  readonly from: number;
  readonly n: number;
}

/**
 * Where to cut a path of `count` steps so that it fits (breadcrumb §2): nothing while it fits, else a run from
 * the middle, one step more at a time, the first and the last kept; `fits(cut)` lays it out and says whether it fits.
 * The widest cut when nothing fits.
 */
export function cutToFit(count: number, fits: (cut: BreadcrumbCut) => boolean): BreadcrumbCut {
  const none = { from: 0, n: 0 };
  if (fits(none)) return none;
  const middle = count - 2;
  let cut = none;
  for (let n = 1; n <= middle; n++) {
    cut = { from: 1 + Math.floor((middle - n) / 2), n };
    if (fits(cut)) return cut;
  }
  return cut;
}

/**
 * A path's breadcrumb (breadcrumb §1): a `nav` of its steps, each a button (`go`), the last the current one
 * (`aria-current`), a chevron between; cut from the middle behind an ellipsis whose menu lists what it hides when the
 * line does not fit (fitted again as its width changes); a step's whole label on hover.
 */
export function Breadcrumb<S extends BreadcrumbStep>(props: BreadcrumbProps<S>) {
  const labels = { ...DefaultBreadcrumbLabels, ...props.labels };
  const source = props.steps;
  const read = (): readonly S[] => (isState(source) ? (source.value as readonly S[]) : (source as readonly S[]));
  const nav = (
    <nav class={props.class ? `${classes.breadcrumb} ${props.class}` : classes.breadcrumb} aria-label={labels.path} />
  ) as HTMLElement;
  let shown: readonly S[] = [];
  let closeMenu: (() => void) | undefined;
  onCleanup(() => closeMenu?.());

  const chevron = () => {
    const el = document.createElement('span');
    el.className = classes.sep;
    el.setAttribute('aria-hidden', 'true');
    el.append(Icon({ name: 'chevron-right' }));
    return el;
  };
  const button = (label: string, cls: string) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = cls;
    const text = document.createElement('span');
    text.className = classes.text;
    text.textContent = label;
    b.append(text);
    return b;
  };
  // A step's button and the chevron before it, kept by the step's id (breadcrumb §1: a pressed step that stays keeps
  // its element, so the focus on it stays); `step` is the latest record the click goes to.
  interface Kept {
    step: S;
    button: HTMLButtonElement;
    chevron: HTMLElement;
  }
  let kept = new Map<string, Kept>();
  const keptFor = (step: S) => {
    let k = kept.get(step.id);
    if (!k) {
      const b = button(step.label, classes.step);
      const made: Kept = { step, button: b, chevron: chevron() };
      b.dataset.step = step.id;
      b.addEventListener('click', () => props.go(made.step));
      kept.set(step.id, made);
      k = made;
    }
    k.step = step;
    const text = k.button.firstChild as HTMLElement;
    if (text.textContent !== step.label) text.textContent = step.label;
    k.button.dataset.tip = step.label;
    return k;
  };
  /** The nav's children made `out`, the ones that stay never moved while their order holds (a move takes the focus). */
  const place = (out: readonly Node[]) => {
    const want = new Set(out);
    for (const c of [...nav.childNodes]) if (!want.has(c)) c.remove();
    let at = nav.firstChild;
    for (const n of out) {
      if (n === at) at = at.nextSibling;
      else nav.insertBefore(n, at);
    }
  };
  // the ellipsis, one element (the focus on it stays through a fit); `hidden` is what its menu lists now
  let hidden: readonly S[] = [];
  const more = button('…', `${classes.step} ${classes.more}`);
  more.setAttribute('aria-haspopup', 'menu');
  more.dataset.ellipsis = '';
  more.addEventListener('click', () => {
    const r = more.getBoundingClientRect();
    closeMenu?.();
    closeMenu = openContextMenu(
      nav,
      { x: r.left, y: r.bottom + 2 },
      hidden.map((s) => ({ id: s.id, label: s.label, run: () => props.go(s) })),
      () => {
        closeMenu = undefined;
      },
    );
  });
  /** The line with `cut`'s steps behind the ellipsis. */
  const lay = (cut: BreadcrumbCut) => {
    const out: Node[] = [];
    shown.forEach((step, i) => {
      if (i > cut.from && i < cut.from + cut.n) return;
      const k = keptFor(step);
      if (i > 0) out.push(k.chevron);
      if (cut.n && i === cut.from) {
        hidden = shown.slice(cut.from, cut.from + cut.n);
        more.setAttribute('aria-label', labels.more(cut.n));
        more.dataset.tip = hidden.map((s) => s.label).join(' › ');
        out.push(more);
        return;
      }
      if (i === shown.length - 1) k.button.setAttribute('aria-current', 'page');
      else k.button.removeAttribute('aria-current');
      out.push(k.button);
    });
    // a focused step removed (a widen dropping the last steps) gives the focus to the new last step, never the body
    const active = deepActiveElement(nav.ownerDocument);
    const lost = !!active && nav.contains(active) && !out.includes(active);
    place(out);
    // a focused step that stays but moved (the steps reordered: a move takes the focus away) gets it back
    if (active && !lost && nav.contains(active) && deepActiveElement(nav.ownerDocument) !== active)
      active.focus({ preventScroll: true });
    if (lost) {
      const steps = nav.querySelectorAll<HTMLElement>('[data-step]');
      steps[steps.length - 1]?.focus({ preventScroll: true });
    }
  };
  const fit = () => {
    if (!nav.isConnected) return lay({ from: 0, n: 0 });
    cutToFit(shown.length, (cut) => {
      lay(cut);
      return nav.scrollWidth <= nav.clientWidth + 1;
    });
  };
  if (isState(source))
    watch([source], () => {
      shown = read();
      const ids = new Set(shown.map((x) => x.id));
      kept = new Map([...kept].filter(([id]) => ids.has(id)));
      fit();
    });
  else shown = read();
  lay({ from: 0, n: 0 });
  // laid out once connected, and again as its width or its slot's changes (a slot that grows gives a content-sized nav
  // room it would never see in its own size, breadcrumb §2)
  const observer = observeResize(nav, () => fit());
  queueMicrotask(() => {
    if (nav.parentElement) observer?.observe(nav.parentElement);
    fit();
  });
  return nav;
}
