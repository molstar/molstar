// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A section folded to one line in the viewer (_spec/behaviors.md "Behaviors", Groups: a section's fold): session state in
// the section's viewport, `folded` the opening state and a patch of it resetting the session's; `section.fold` a
// hand's move (no step, nothing to undo) kept by the next jump's step; the chevron's press (the browser's pointerdown,
// pointerup, click) and Enter on the section's line open it, the section menu's Fold folds it; the lit item the hover's.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { GroupsHooks } from '@molstar/seq-core/render/groups-hooks';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { HeadersBehavior } from '../behaviors/headers.js';
import { RecordingContext } from '../canvas/_test/recording.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { headerMenuOverlay } from '../mount-header-menu.js';
import { HeadersProvider } from '../behaviors/headers.js';
import { type UiHistory, uiHistory } from '../ui-history.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const Letters = 'MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWF';
const First = '/views/v/first';
const Second = '/views/v/second';

/** Two sections of one protein, each its letters and domains; the second opens folded (unless `open`). */
function spec(open = false) {
  const b = createSeqSpec({ title: 'folds' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: Letters, name: 'Alpha' });
  const domains = b.data.ranges('domains', {
    target: p,
    rows: { start: new Int32Array([0, 10, 30]), end: new Int32Array([8, 28, 50]), label: ['TAD', 'PRD', 'DBD'] },
  });
  b.views.view('v', (v) => {
    for (const [id, folded] of [
      ['first', false],
      ['second', !open],
    ] as const) {
      const s = v.section(id, { of: p, ...(folded ? { folded } : {}) });
      s.track('letters', {}, (t) => t.layer('l', { type: 'letters' }));
      s.track('domains', { label: 'Domains' }, (t) => t.layer('l', { type: 'ranges', data: domains }));
    }
  });
  return b.build();
}

let frames: Frames;
const viewers: SeqViewer[] = [];
beforeEach(() => {
  frames = installFrames();
  vi.stubGlobal(
    'ResizeObserver',
    class {
      observe() {}
      unobserve() {}
      disconnect() {}
    },
  );
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(600);
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return ((this as any).__ctx ??= new RecordingContext());
  });
});
afterEach(() => {
  for (const v of viewers.splice(0)) v.retire();
  frames.restore();
  document.body.textContent = '';
});

async function mount(open = false) {
  const target = document.createElement('div');
  document.body.appendChild(target);
  const base = DefaultSeqViewerSpec();
  const v = createSeqViewer(
    {
      ...base,
      ui: { canvas: true, history: uiHistory },
      behaviors: base.behaviors.map((b) =>
        b.provider === HeadersProvider ? { provider: HeadersProvider, params: { menu: headerMenuOverlay() } } : b,
      ),
    },
    target,
  );
  viewers.push(v);
  await v.load(spec(open));
  await v.settle();
  frames.flush();
  const container = target.querySelector<HTMLElement>('[role="application"]')!;
  const canvas = container.querySelector('canvas')!;
  const r = container.getBoundingClientRect();
  // pointer capture as a browser keeps it: the release and the click after it go to the capturing element
  let captured: Element | undefined;
  container.setPointerCapture = () => {
    captured = container;
  };
  container.hasPointerCapture = () => captured === container;
  container.releasePointerCapture = () => {
    captured = undefined;
  };
  const pointer = (type: string, el: Element, x: number, y: number) =>
    el.dispatchEvent(
      new PointerEvent(type, {
        clientX: r.left + x,
        clientY: r.top + y,
        bubbles: true,
        cancelable: true,
        button: 0,
        pointerId: 1,
        pointerType: 'mouse',
      }),
    );
  /** A press as the browser sends it: move, down, up, click. */
  const press = (x: number, y: number) => {
    pointer('pointermove', canvas, x, y);
    pointer('pointerdown', canvas, x, y);
    const t = captured ?? canvas;
    pointer('pointerup', t, x, y);
    captured = undefined;
    t.dispatchEvent(
      new MouseEvent('click', {
        clientX: r.left + x,
        clientY: r.top + y,
        bubbles: true,
        cancelable: true,
        button: 0,
        detail: 1,
      }),
    );
  };
  return { v, container, canvas, pointer, press };
}

const sectionOf = (v: SeqViewer, address: string) =>
  v.frame!.layout.sections.find((s) => s.section.address === address)!;
const settle = async (v: SeqViewer) => {
  await v.settle();
  frames.flush();
};

describe('a section folded to one line in the viewer', () => {
  it('opens with its `folded`; `section.fold` is session state in its viewport, no step and nothing to undo', async () => {
    const { v } = await mount();
    expect(v.view.isSectionFolded(Second)).toBe(true);
    expect(v.view.get(Second)?.folded).toBeUndefined();
    expect(sectionOf(v, Second).height).toBe(24);
    expect(sectionOf(v, First).line).toBeUndefined();
    const steps = v.view.history.value.back;
    expect(await v.execute('section.fold', { section: First })).toBe('Alpha folded');
    await settle(v);
    expect(v.view.get(First)?.folded).toBe(true);
    expect(sectionOf(v, First).line?.name).toBe('Alpha');
    // two folded sections: 48 px
    const [a, b] = v.frame!.layout.sections;
    expect(b.y + b.height - a.y).toBe(48);
    expect(v.view.history.value.back).toBe(steps);
    expect((v.spec.history as UiHistory).stack.steps.value.length).toBe(0);
    expect(await v.execute('section.fold', { section: First, folded: true })).toBe('Already so');
    expect(v.notice.value.text).toBe('section Alpha, folded');
  });

  it('`setSectionFolded` on a spec that loaded no groups chunk loads it and draws the line when it lands', async () => {
    // as a spec with no group and no `folded` leaves it: the chunk not loaded (restored after)
    const kept = { ...GroupsHooks };
    for (const k of Object.keys(GroupsHooks) as (keyof typeof GroupsHooks)[]) delete GroupsHooks[k];
    try {
      const { v } = await mount(true);
      expect(sectionOf(v, First).line).toBeUndefined();
      expect(v.view.setSectionFolded(First, true)).toBe(true);
      // asked again while it loads: already so
      expect(v.view.setSectionFolded(First, true)).toBe(false);
      await vi.waitFor(() => expect(v.view.isSectionFolded(First)).toBe(true));
      await settle(v);
      expect(sectionOf(v, First).line?.name).toBe('Alpha');
      expect(sectionOf(v, First).height).toBe(24);
      // opened while it loads: the later call wins
      for (const k of Object.keys(GroupsHooks) as (keyof typeof GroupsHooks)[]) delete GroupsHooks[k];
      expect(v.view.setSectionFolded(Second, true)).toBe(true);
      v.view.setSectionFolded(Second, false);
      await settle(v);
      await new Promise((r) => setTimeout(r, 0));
      expect(v.view.isSectionFolded(Second)).toBe(false);
    } finally {
      Object.assign(GroupsHooks, kept);
    }
  });

  it('a jump’s step keeps the folds: back restores them with the window; a patch of `folded` resets the session’s', async () => {
    const { v } = await mount();
    v.view.jump(() => v.view.setSectionFolded(Second, false), true, 'move');
    expect(v.view.isSectionFolded(Second)).toBe(false);
    expect(v.view.back()).toBe(true);
    expect(v.view.isSectionFolded(Second)).toBe(true);
    // the session opens it, then the spec's opening state changes: the session's fold dropped, the spec's shows
    await v.execute('section.fold', { section: Second, folded: false });
    expect(v.view.get(Second)?.folded).toBe(false);
    const o = await v.spec.patch('Open', { ops: [{ op: 'unset', at: ['views', 'v', 'second'], key: 'folded' }] });
    expect(o.ok && o.changed).toBe(true);
    await settle(v);
    expect(v.view.get(Second)?.folded).toBeUndefined();
    expect(v.view.isSectionFolded(Second)).toBe(false);
    // another edit keeps it
    await v.execute('section.fold', { section: First, folded: true });
    await v.spec.patch('Label', {
      ops: [{ op: 'set', at: ['views', 'v', 'first', 'domains'], key: 'label', value: 'D' }],
    });
    await settle(v);
    expect(v.view.get(First)?.folded).toBe(true);
  });

  it('the chevron’s press opens it (pointerdown, pointerup, click), selecting nothing', async () => {
    const { v, press } = await mount();
    const line = sectionOf(v, Second).line!;
    expect(line.fold).toBeDefined();
    press(line.box.x + 6, line.box.y + 12);
    // the command's run waits for the groups chunk (here already landed): a task
    await new Promise((r) => setTimeout(r, 0));
    await settle(v);
    expect(v.view.isSectionFolded(Second)).toBe(false);
    expect(sectionOf(v, Second).line).toBeUndefined();
    expect(v.selection.value.value.location.parts.length).toBe(0);
  });

  it('Enter on the section’s line opens it, the focus kept on the view; the menu’s Fold folds it', async () => {
    const { v, container } = await mount();
    container.focus();
    expect(document.activeElement).toBe(container);
    const s = v.view.resolved.value!.sections[1];
    v.selection.setCursor({
      section: Second,
      system: s.axis.system,
      position: 0,
      part: 'header',
      track: Second,
      keyboard: true,
    });
    container.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    await settle(v);
    expect(v.view.isSectionFolded(Second)).toBe(false);
    expect(document.activeElement).toBe(container);
    // the section's menu: Fold (its command `section.fold`), then Open on the folded line's
    const headers = v.behaviors.get('headers') as HeadersBehavior;
    const item = (label: string) =>
      headers
        .menuOf({ section: First, track: First })!
        .groups.flat()
        .find((i) => i.label === label)!;
    const fold = item('Fold');
    expect([fold.command, fold.args, fold.enabled]).toEqual(['section.fold', { section: First, folded: true }, true]);
    // chosen in the menu opened over the view
    expect(headers.openMenu({ section: First, track: First }, { x: 10, y: 10 })).toBe(true);
    expect(await headers.runItem(fold)).toBe('Alpha folded');
    await settle(v);
    expect(sectionOf(v, First).height).toBe(24);
    expect(item('Open').args).toEqual({ section: First, folded: false });
  });

  it('the lit item: the hovered item’s title on its folded section’s line', async () => {
    const { v, pointer, canvas } = await mount();
    const first = sectionOf(v, First);
    const domains = first.tracks.find((t) => t.track.address.endsWith('/domains'))!;
    const x = domains.box.x + domains.box.width * (15 / 53);
    pointer('pointermove', canvas, x, domains.box.y + domains.box.height / 2);
    await settle(v);
    expect(sectionOf(v, Second).line!.rest).toContain('PRD');
  });

  it('one name: the cursor’s and the hover’s words on a section’s line say the name the line shows, not its id', async () => {
    const { v } = await mount();
    const d = (await import('../describe.js')).describerFor({ ...v, layout: () => v.frame?.layout });
    const system = v.view.resolved.value!.sections[1].axis.system;
    const cursor = (section: string) => ({
      cursor: { section, system, position: 0, part: 'header' as const, track: section },
    });
    // the folded line's and the open header line's
    expect(sectionOf(v, Second).line!.name).toBe('Alpha');
    expect(sectionOf(v, First).header!.fold!.name).toBe('Alpha');
    expect(d.text(cursor(Second))).toBe('Alpha, Enter for actions');
    expect(d.text(cursor(First))).toBe('Alpha, Enter for actions');
    expect(
      d.text({ section: First, layer: First, system: undefined, position: Number.NaN, target: 'section-header' }),
    ).toMatch(/^Alpha\b/);
    const headers = v.behaviors.get('headers') as HeadersBehavior;
    const actions = headers.menuOf({ section: First, track: First })!;
    expect(JSON.stringify(actions)).not.toContain('"first"');
  });

  it('the open header’s ▾ folds it and the folded line’s ▸ opens it (the browser’s order); Enter at the open header opens its menu', async () => {
    const { v, container, press } = await mount();
    // beside the folded Second, First draws its header line: its ▾ folds it
    const h = sectionOf(v, First).header!;
    expect(h.fold?.chevron).toBe(true);
    press(h.line.x + 4, h.line.y + h.line.height / 2);
    await new Promise((r) => setTimeout(r, 0));
    await settle(v);
    expect(v.view.isSectionFolded(First)).toBe(true);
    expect(v.selection.value.value.location.parts.length).toBe(0);
    // its line's ▸ opens it again
    const line = sectionOf(v, First).line!;
    press(line.box.x + 6, line.box.y + 12);
    await new Promise((r) => setTimeout(r, 0));
    await settle(v);
    expect(v.view.isSectionFolded(First)).toBe(false);
    expect(sectionOf(v, First).header?.fold?.name).toBe('Alpha');
    // Enter at the open header's cursor: its menu, as before (no fold)
    container.focus();
    const s = v.view.resolved.value!.sections[0];
    v.selection.setCursor({
      section: First,
      system: s.axis.system,
      position: 0,
      part: 'header',
      track: First,
      keyboard: true,
    });
    container.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    await settle(v);
    expect(v.view.isSectionFolded(First)).toBe(false);
    const headers = v.behaviors.get('headers') as HeadersBehavior;
    expect(headers.menu.value?.menu.target).toEqual({ section: First });
  });
});
