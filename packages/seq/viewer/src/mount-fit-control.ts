/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SlimRailPx, type SectionLayout } from '@molstar/seq-core/render';
import { LoadOnce } from '@molstar/ui/load-once';
import type { SeqViewer } from './viewer.js';

// The fit control (_spec/composition.md "Composition", The fit control): one button a scroll group, shown while the group
// is not fitted (`ViewModel.fitted`), that shows the whole (`view.fit`): at the end of the section's rail, or in the
// corner of a ring or a grid. Placed after each frame, its style written only when it moves: a hover's frame makes and
// writes nothing. Its DOM is a lazy chunk (`fit-control-dom.ts`), loaded the first time it shows.

const Dom = new LoadOnce(() => import('./fit-control-dom.js'));
/** @internal The button's chunk, landed (a test awaits it before its press). */
export const loadFitControl = () => Dom.load();

/** What the control says, its key in it (`view.fit`'s first in `view.keys`). */
export function fitControlTitle(viewer: SeqViewer): string {
  const key = viewer.config.view.keys['view.fit']?.[0];
  return key ? `Show the whole sequence (${key})` : 'Show the whole sequence';
}

/** @internal A control's element, its button drawn into it once first shown. */
export class FitControl {
  readonly element: HTMLElement;
  private _shown = false;
  private _off: (() => void) | undefined;
  private _gone = false;

  /** `focus`: what takes the keyboard's focus when the control goes with it (it fitted the view). */
  constructor(
    doc: Document,
    private readonly title: string,
    private readonly run: () => void,
    private readonly focus: HTMLElement,
  ) {
    const el = doc.createElement('div');
    el.className = 'seq-fit-control';
    el.hidden = true;
    // over what is drawn: opaque in the view's own color, the button's corners; `hidden` hides it (no `display` here)
    Object.assign(el.style, {
      position: 'absolute',
      background: 'var(--msui-bg)',
      borderRadius: 'var(--msui-radius-md, 4px)',
      lineHeight: '0',
    });
    this.element = el;
  }

  show(on: boolean): void {
    if (on === this._shown) return;
    this._shown = on;
    const el = this.element;
    if (!on && el.contains(el.ownerDocument.activeElement)) this.focus.focus({ preventScroll: true });
    el.hidden = !on;
    // a load that failed is tried again the next time it shows
    if (on && !this._off)
      void Dom.load().then(
        (m) => {
          if (!this._gone) this._off ??= m.renderFitButton(el, this.title, this.run);
        },
        () => undefined,
      );
  }

  dispose(): void {
    this._gone = true;
    this._off?.();
    this.element.remove();
  }
}

/** A section's control and where it was last placed. */
interface Placed {
  readonly control: FitControl;
  section: string;
  x: number;
  y: number;
  at: string;
}

/** The control's height, CSS px (ui's `xs` button): a ruler shorter than it has it lower, never cut at the top. */
const ControlPx = 20;

/**
 * The default `ui.fitControl`: the controls over the canvas mounted in `target` (`mountCanvas`), for a viewer with
 * `view.fit` (the `navigate` behavior); the function it returns takes them away.
 */
export function fitControlMount(viewer: SeqViewer, target: HTMLElement): () => void {
  if (!viewer.commands.some((c) => c.id === 'view.fit')) return () => {};
  const canvas = target.querySelector<HTMLElement>('[role="application"]') ?? target;
  const doc = target.ownerDocument;
  const title = fitControlTitle(viewer);
  const placed: Placed[] = [];
  const add = (): Placed => {
    const p: Placed = {
      control: new FitControl(doc, title, () => viewer.runCommand('view.fit', { section: p.section }), canvas),
      section: '',
      x: Number.NaN,
      y: Number.NaN,
      at: '',
    };
    canvas.append(p.control.element);
    placed.push(p);
    return p;
  };
  const place = (p: Placed, x: number, y: number, at: string) => {
    if (p.x === x && p.y === y && p.at === at) return;
    p.x = x;
    p.y = y;
    p.at = at;
    Object.assign(p.control.element.style, { left: `${x}px`, top: `${y}px`, transform: at });
  };
  const sync = () => {
    const sections = viewer.frame?.layout.sections;
    let n = 0;
    for (let i = 0; sections && i < sections.length; i++) {
      const s = sections[i];
      if (!shows(viewer, sections, i)) continue;
      const p = placed[n] ?? add();
      n++;
      p.section = s.section.address;
      const rail = s.rail;
      if (!rail) {
        const { box } = s.placement;
        place(p, box.x + box.width, box.y, 'translate(-100%, 0)');
      } else {
        const x = rail.x + rail.width + rail.inset;
        // above the rail's row, over its ruler's end, so the window's grip stays free; a rail with no ruler has the
        // tracks' letters above it: on the rail itself
        if (rail.slim) place(p, x, rail.y, 'translate(-100%, -50%)');
        else place(p, x, Math.max(ControlPx, rail.y - SlimRailPx / 2), 'translate(-100%, -100%)');
      }
      p.control.show(true);
    }
    for (; n < placed.length; n++) placed[n].control.show(false);
  };
  const off = viewer.drawn.listen(sync);
  sync();
  return () => {
    off();
    for (const p of placed.splice(0)) p.control.dispose();
  };
}

/** Whether section `i` has a place for the control: a rail, or a ring's or a grid's corner (a text has neither). */
const hasPlace = (s: SectionLayout) => !!s.rail || (s.layout.name !== 'tracks' && s.layout.name !== 'text');

/** Whether section `i` shows its control: not fitted, it leads, and it is the first of its scroll group with a place. */
function shows(viewer: SeqViewer, sections: readonly SectionLayout[], i: number): boolean {
  const { view } = viewer;
  const s = sections[i];
  const address = s.section.address;
  if (!hasPlace(s) || view.isFitted(address) || view.isFollowing(address)) return false;
  // (an attached follower's leader has the control; a loop: a frame makes nothing)
  if (i === 0) return true;
  const group = view.groupOf(address);
  for (let j = 0; j < i; j++) if (hasPlace(sections[j]) && group.includes(sections[j].section.address)) return false;
  return true;
}
