/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A changed view's mark (shell §3.2, `ShellModel.markChanged`): a dot on the view's rail button and its tab while it
// changed out of sight, read in their names, gone when it shows; a view showing is never marked.

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { domView, flush, runInScope, ViewScope } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView } from '../layout.js';
import { ShellModel } from '../shell-model.js';
import { ViewBodies } from '../view-bodies.js';
import { key, type Mounted, mountShell, probeView } from './fixture.js';
import { standardParts } from '../standard-parts.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

const railViews = () => [
  probeView('home', { place: 'head', order: 0 }),
  probeView('layers', { order: 1 }),
  probeView('inspect', { order: 2 }),
];
/** The mark is the button's `data-changed`: its dot is the style's, no element of its own (nothing to announce). */
const railMark = (ref: string) => m!.q(`nav [data-ref="${ref}"][data-changed]`);
const tab = (ref: string) => m!.q<HTMLElement>(`[data-group] [role="tab"][data-ref="${ref}"]`)!;

describe('a changed view’s mark (shell §3.2)', () => {
  it('on its rail button while out of sight, read in its name; gone when the view shows', () => {
    m = mountShell(railViews());
    m.shell.show('layers');
    flush();
    m.shell.markChanged('inspect');
    flush();
    expect(railMark('inspect')).not.toBeNull();
    expect(railMark('inspect')!.children.length).toBe(m.q('nav [data-ref="layers"]')!.children.length);
    expect(m.q('nav [data-ref="inspect"]')!.getAttribute('aria-label')).toBe('Inspect, changed');
    expect(m.shell.changedViews.changed.value.has('inspect')).toBe(true);
    m.railButton('Inspect, changed')!.click();
    flush();
    expect(railMark('inspect')).toBeNull();
    expect(m.q('nav [data-ref="inspect"]')!.getAttribute('aria-label')).toBe('Inspect');
    expect(m.shell.changedViews.changed.value.size).toBe(0);
  });

  it('a view showing is never marked', () => {
    m = mountShell(railViews());
    m.shell.show('layers');
    flush();
    m.shell.markChanged('layers');
    flush();
    expect(railMark('layers')).toBeNull();
    expect(m.shell.changedViews.changed.value.size).toBe(0);
  });

  it('on its tab behind another, read in its name; chosen from the keyboard, it goes', () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    flush();
    m.shell.markChanged('outline');
    flush();
    expect(tab('outline').hasAttribute('data-changed')).toBe(true);
    expect(tab('outline').getAttribute('aria-label')).toBe('Outline, changed');
    expect(tab('files').hasAttribute('aria-label')).toBe(false);
    tab('files').focus();
    key(tab('files'), 'ArrowRight');
    expect(document.activeElement).toBe(tab('outline'));
    key(tab('outline'), 'Enter');
    tab('outline').click();
    flush();
    expect(m.frame('outline')).not.toBeNull();
    expect(tab('outline').hasAttribute('data-changed')).toBe(false);
    expect(tab('outline').hasAttribute('aria-label')).toBe(false);
  });

  it('a view out of sight while showing in its place (a folded group, the rail hidden) is marked, cleared when shown', () => {
    m = mountShell([...railViews(), probeView('notes', { order: 3 })]);
    m.shell.show('layers');
    m.shell.splitBelow('notes');
    flush();
    const lower = findView(m.shell.layout.value, 'notes')!.group.id;
    m.shell.toggleFold(lower);
    flush();
    m.shell.markChanged('notes');
    flush();
    expect(m.shell.changedViews.changed.value.has('notes')).toBe(true);
    expect(tab('notes')).toBeNull(); // one view: no tabs, its fold button carries it
    m.shell.toggleFold(lower);
    flush();
    expect(m.shell.changedViews.changed.value.has('notes')).toBe(false);
    m.shell.toggleRail(false);
    flush();
    m.shell.markChanged('layers');
    expect(m.shell.changedViews.changed.value.has('layers')).toBe(true);
    m.shell.toggleRail(true);
    flush();
    expect(m.shell.changedViews.changed.value.has('layers')).toBe(false);
  });

  it('a body taken by a paused frame never clears a mark, even for a moment', () => {
    const shell = new ShellModel({ parts: standardParts() });
    shell.registerViews([probeView('layers').def]);
    shell.show('layers');
    const owner = new ViewScope();
    const bodies = runInScope(
      owner,
      () => new ViewBodies(shell, owner, { menuButton: false, railToggle: false, main: document.createElement('div') }),
    );
    shell.markChanged('layers');
    const frame = {};
    bodies.take('layers', frame, 'docked', () => bodies.setActive('layers', frame, false));
    expect(shell.changedViews.changed.value.has('layers')).toBe(true);
    bodies.setActive('layers', frame, true);
    expect(shell.changedViews.changed.value.has('layers')).toBe(false);
    owner.dispose();
  });

  it('headless (no views drawn): marked, and kept until the app’s views show it', () => {
    const shell = new ShellModel({ parts: standardParts() });
    shell.registerViews([probeView('layers').def]);
    shell.markChanged('layers');
    shell.markChanged('layers');
    expect([...shell.changedViews.changed.value]).toEqual(['layers']);
  });

  it('the compact sheet hidden with the controls: its view paused and out of sight, so it can be marked', () => {
    m = mountShell(railViews(), { mode: 'compact' });
    m.shell.show('layers');
    flush();
    expect(m.probes.layers.scope!.active).toBe(true);
    m.shell.toggleRail(false);
    flush();
    expect(m.probes.layers.scope!.active).toBe(false);
    m.shell.markChanged('layers');
    expect(m.shell.changedViews.changed.value.has('layers')).toBe(true);
    m.shell.toggleRail(true);
    flush();
    expect(m.probes.layers.scope!.active).toBe(true);
    expect(m.shell.changedViews.changed.value.has('layers')).toBe(false);
  });

  it('the controls hidden by a key in the compact sheet: the focus on the toggle that brings them back (dom §7)', () => {
    let shell!: ShellModel;
    m = mountShell(
      [
        probeView('layers', {
          order: 1,
          compactBar: true,
          render: domView(() => (
            <button
              type="button"
              data-done=""
              onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && shell.toggleRail(false)}
            >
              Done
            </button>
          )),
        }),
      ],
      { mode: 'compact' },
    );
    shell = m.shell;
    shell.show('layers');
    flush();
    const done = m.q<HTMLElement>('[data-done]')!;
    done.focus();
    key(done, 'Escape');
    const toggle = m.q<HTMLElement>('[data-rail-toggle]');
    expect(toggle).not.toBeNull();
    expect(document.activeElement).toBe(toggle);
  });
});
