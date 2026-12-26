/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A frame keeps its view's body (shell §3.1): made once, its state kept while it is hidden (a folded group, another tab
// in front), paused meanwhile, resumed when it shows; and where the focus goes when it hides (dom §7).

import { batch, State } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { createRoot, domView, flush, getScope } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView, railGroup } from '../layout.js';
import { SectionList } from '../section-list.js';
import type { ShellModel, ShellViewContext } from '../shell-model.js';
import { ViewBodies } from '../view-bodies.js';
import { key, microtasks, type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

const input = (ref: string) => m!.q<HTMLInputElement>(`[data-input="${ref}"]`)!;

/** Two groups in the right column: `layers` above, `notes` below (the lower one folds to its header). */
function mountColumn() {
  m = mountShell([
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('notes', { order: 2 }),
  ]);
  m.shell.show('layers');
  m.shell.splitBelow('notes');
  flush();
  return { m, lower: findView(m.shell.layout.value, 'notes')!.group.id };
}

describe('a kept frame (shell §3.1)', () => {
  it('a group folded to its header: its body made once, kept and paused while folded, resumed unfolded', () => {
    const { m, lower } = mountColumn();
    const probe = m.probes.notes;
    expect(probe.mounts).toBe(1);
    input('notes').value = 'draft';
    m.shell.toggleFold(lower);
    flush();
    expect(m.groupNode(lower)!.hasAttribute('data-folded')).toBe(true);
    expect(probe.scope!.active).toBe(false);
    m.shell.toggleFold(lower);
    flush();
    expect(probe.scope!.active).toBe(true);
    expect(probe.mounts).toBe(1);
    expect(probe.cleanups).toBe(0);
    expect(input('notes').value).toBe('draft');
  });

  it('what was scrolled in a body is scrolled there again when it is back in the document', async () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    flush();
    const list = input('files').parentElement!;
    list.scrollTop = 150;
    list.dispatchEvent(new Event('scroll'));
    m.shell.select('outline');
    flush();
    expect(list.isConnected).toBe(false);
    list.scrollTop = 0; // what a browser does to an element out of the document
    m.shell.select('files');
    flush();
    await Promise.resolve();
    expect(list.isConnected).toBe(true);
    expect(list.scrollTop).toBe(150);
  });

  it('opened at a section, the section shows, whatever was scrolled; once: shown again, the scroll stands', async () => {
    let el!: HTMLElement;
    const sec = { id: 'sec', title: 'Sec', slot: 's', render: domView(() => <i />) };
    const source = { sections: () => new State([sec]), sectionOpen: () => true, setSectionOpen() {} };
    const files = probeView('files', {
      home: 'left',
      order: 0,
      render: domView<ShellViewContext>(({ ctx }) => {
        el = (<div>{<SectionList shell={source} slot="s" ctx={ctx} />}</div>) as HTMLElement;
        return el;
      }),
    });
    const into = vi.fn(function (this: HTMLElement) {
      if (this.isConnected) el.scrollTop = 900;
    });
    const was = HTMLElement.prototype.scrollIntoView;
    HTMLElement.prototype.scrollIntoView = into;
    try {
      m = mountShell([files, probeView('outline', { home: 'left', order: 1 })]);
      const scrolled = (to: number) => {
        el.scrollTop = to;
        el.dispatchEvent(new Event('scroll'));
      };
      const away = async () => {
        m!.shell.show('outline');
        await microtasks();
        el.scrollTop = 0; // out of the document
      };
      m.shell.show('files');
      await microtasks();
      scrolled(150);
      await away();
      m.shell.show('files', { section: 'sec' });
      await microtasks();
      expect(el.scrollTop).toBe(900);
      expect(into).toHaveBeenCalledTimes(1);
      scrolled(200);
      await away();
      m.shell.show('files');
      await microtasks();
      expect(el.scrollTop).toBe(200);
      expect(into).toHaveBeenCalledTimes(1);
    } finally {
      HTMLElement.prototype.scrollIntoView = was;
    }
  });

  it('given back to the frame it was taken from, it is scrolled as it was before it resumes there', () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 })]);
    const { shell } = m;
    createRoot((dispose) => {
      const ui = { menuButton: false, railToggle: false, main: m!.main() };
      const bodies = new ViewBodies(shell, getScope()!, ui);
      const [from, over] = [document.createElement('div'), document.createElement('div')];
      document.body.append(from, over);
      const [a, b] = [{}, {}];
      let at: number | undefined;
      let body: HTMLElement | undefined;
      body = bodies.take('files', a, 'docked', () => (at = body?.scrollTop))!;
      from.append(body);
      over.append(bodies.take('files', b, 'docked', () => {})!);
      body.scrollTop = 150;
      body.dispatchEvent(new Event('scroll'));
      body.scrollTop = 0; // as it leaves the document
      bodies.release('files', b);
      expect(body.parentElement).toBe(from);
      expect(at).toBe(150);
      bodies.dispose();
      dispose();
    });
  });

  it('a part hidden in a body is scrolled there again once it has a box', async () => {
    const seen: (() => void)[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(tell: (e: unknown[]) => void) {
          this.observe = (target) => {
            seen.push(() => tell([{ target, contentRect: { width: 10, height: 10 } }]));
          };
        }
        observe: (target: Element) => void;
        unobserve() {}
        disconnect() {}
      },
    );
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    flush();
    const list = input('files').parentElement!;
    let [top, boxed] = [150, true];
    // as a browser: without a box it is at 0 and takes no scroll
    Object.defineProperty(list, 'scrollTop', { get: () => (boxed ? top : 0), set: (v) => boxed && (top = v) });
    list.dispatchEvent(new Event('scroll'));
    m.shell.select('outline');
    flush();
    [top, boxed] = [0, false];
    seen.length = 0;
    m.shell.select('files');
    flush();
    await Promise.resolve();
    boxed = true;
    for (const tell of seen) tell();
    expect(list.scrollTop).toBe(150);
    vi.unstubAllGlobals();
    stubResizeObserver();
  });

  it('a tab in front of it: its body kept and paused, the same one back when its tab is chosen again', () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    flush();
    input('files').value = 'draft';
    m.shell.select('outline');
    flush();
    expect(m.frame('files')).toBeNull();
    expect(m.probes.files.scope!.active).toBe(false);
    m.shell.select('files');
    flush();
    expect(m.probes.files.mounts).toBe(1);
    expect(m.probes.files.cleanups).toBe(0);
    expect(m.probes.files.scope!.active).toBe(true);
    expect(input('files').value).toBe('draft');
  });

  it('its column hidden with the rail: the body paused, resumed when the column shows again', () => {
    const { m } = mountColumn();
    m.shell.toggleRail(false);
    flush();
    expect(m.probes.layers.scope!.active).toBe(false);
    m.shell.toggleRail(true);
    flush();
    expect(m.probes.layers.scope!.active).toBe(true);
    expect(m.probes.layers.mounts).toBe(1);
  });

  it('a group that starts folded to its header makes its body when it first unfolds (dom §1)', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2 }),
    ]);
    const shell = m.shell;
    batch(() => {
      shell.show('layers');
      shell.splitBelow('notes');
      shell.toggleFold(findView(shell.layout.value, 'notes')!.group.id);
    });
    flush();
    const lower = findView(shell.layout.value, 'notes')!.group.id;
    expect(m.groupNode(lower)!.hasAttribute('data-folded')).toBe(true);
    expect(m.frame('notes')).not.toBeNull();
    expect(m.probes.notes.mounts).toBe(0);
    shell.toggleFold(lower);
    flush();
    expect(m.probes.notes.mounts).toBe(1);
    expect(m.frame('notes')!.querySelector('[data-probe="notes"]')).not.toBeNull();
  });

  it('the fold pressed from the keyboard: the focus on the same header’s unfold button, and back (dom §7)', () => {
    const { m } = mountColumn();
    const fold = m.frame('notes')!.querySelector<HTMLElement>('[aria-label="Fold Notes"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Unfold Notes"]'));
    const unfold = document.activeElement as HTMLElement;
    key(unfold, 'Enter');
    unfold.click();
    flush();
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Fold Notes"]'));
  });

  it('a column folded whole by its header’s fold: the focus on the button that brings it back (dom §7)', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('files', { home: 'left', order: 0 }),
    ]);
    m.shell.show('layers');
    m.shell.show('files');
    flush();
    // Enter on the right column's fold: into the rail, the focus on its open view's rail button
    const fold = m.frame('layers')!.querySelector<HTMLElement>('[aria-label="Fold Layers"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    expect(m.rail()!.contains(document.activeElement)).toBe(true);
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('layers');
    // a press on the left column's fold: to its strip, the focus on its view's button there
    const left = m.frame('files')!.querySelector<HTMLElement>('[aria-label="Fold Files"]')!;
    left.focus();
    left.click();
    flush();
    expect((document.activeElement as HTMLElement).hasAttribute('data-edge-button')).toBe(true);
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('files');
  });

  it('a column folded into a rail out of room: its view’s button under More, the focus on More (dom §7)', () => {
    const ro = stubResizeObserver();
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      ...['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'].map((id, i) => probeView(id, { order: i + 1 })),
    ]);
    m.shell.show('h');
    flush();
    ro.resize(m.rail()!, { height: 150 });
    expect(m.q('nav [data-rail-button][data-ref="h"]')!.hasAttribute('hidden')).toBe(true);
    const fold = m.frame('h')!.querySelector<HTMLElement>('[data-fold]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    expect(document.activeElement).toBe(m.q('nav [data-rail-more]'));
  });

  it('with the rail hidden: the left column to its strip’s button, the bottom to its handle, never the page', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('files', { home: 'left', order: 0 }),
      probeView('out', { home: 'bottom', order: 0 }),
    ]);
    m.shell.show('files');
    m.shell.show('out');
    m.shell.toggleRail(false);
    flush();
    const left = m.frame('files')!.querySelector<HTMLElement>('[data-fold]')!;
    left.focus();
    key(left, 'Enter');
    left.click();
    flush();
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('files');
    expect((document.activeElement as HTMLElement).hasAttribute('data-edge-button')).toBe(true);
    const bottom = m.frame('out')!.querySelector<HTMLElement>('[data-fold]')!;
    bottom.focus();
    key(bottom, 'Enter');
    bottom.click();
    flush();
    expect((document.activeElement as HTMLElement).hasAttribute('data-bottom-fold')).toBe(true);
    expect(m.rail()?.contains(document.activeElement) ?? false).toBe(false);
  });

  it('the bottom group folded by its header’s fold: the focus on its fold button (dom §7)', () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('out', { home: 'bottom', order: 0 })]);
    m.shell.show('out');
    flush();
    const fold = m.frame('out')!.querySelector<HTMLElement>('[aria-label="Fold Out"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    expect((document.activeElement as HTMLElement).hasAttribute('data-bottom-fold')).toBe(true);
  });

  it('a key in its body folds its group: the focus on the header’s unfold button, never the page (dom §7)', () => {
    let shell!: ShellModel;
    const notes = probeView('notes', {
      order: 2,
      // A view whose own key folds its group (an app's "Done").
      render: domView(() => (
        <button
          type="button"
          data-done=""
          onKeyDown={(e: KeyboardEvent) => {
            if (e.key === 'Escape') shell.toggleFold(findView(shell.layout.value, 'notes')!.group.id);
          }}
        >
          Done
        </button>
      )),
    });
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 }), notes]);
    shell = m.shell;
    shell.show('layers');
    shell.splitBelow('notes');
    flush();
    const done = m.q<HTMLElement>('[data-done]')!;
    done.focus();
    key(done, 'Escape');
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Unfold Notes"]'));
  });

  it('a column folded into the rail: its lower group’s body stays shown as the column slides out, not cut to a header', () => {
    const { m } = mountColumn();
    const rail = railGroup(m.shell.layout.value)!.id;
    m.shell.toggleFold(rail);
    flush();
    const kept = m.frame('notes')!.querySelector<HTMLElement>('[data-msui-kept]')!;
    expect(kept.style.display).toBe('contents');
    expect(m.probes.notes.scope!.active).toBe(false);
  });

  it('a column that starts folded: its lower group’s body is made, paused, so it slides in whole', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2 }),
    ]);
    const shell = m.shell;
    batch(() => {
      shell.show('layers');
      shell.splitBelow('notes');
      shell.toggleFold(railGroup(shell.layout.value)!.id);
    });
    flush();
    expect(m.probes.notes.mounts).toBe(1);
    expect(m.probes.notes.scope!.active).toBe(false);
  });
});
