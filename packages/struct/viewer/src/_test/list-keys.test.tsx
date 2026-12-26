// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A list's keys (ui dom §7, `rovingOptions`): the particle inspector's Targets over a model of the test's own (no
// particle data: the view only), one Tab stop, the arrows through the targets, Enter picks, "Show all" outside the
// listbox. Snapshots' list is the same pattern's other user (snapshots-view.test.tsx, over the real panel).

import { derive, State } from '@molstar/core/reactive';
import { flush, render } from '@molstar/ui/dom';
import type { ParticleTargetInfo } from '@molstar/struct-plugin/default';
import { describe, expect, it } from 'vitest';
import type { ParticleListInspector } from '../views/particles/particle-inspector.js';
import { Targets } from '../views/particles/particle-view.js';
import { key } from './fixture.js';

const target = (id: number, kind: ParticleTargetInfo['source']['kind'] = 'pdb'): ParticleTargetInfo => ({
  id,
  name: `Target ${id}`,
  source: { kind, label: `${id}abc` },
  state: 'ok',
});

describe('the particle targets’ list (viewer › Particles › Inspector)', () => {
  it('one Tab stop: the arrows move it, Enter picks; its reset out of the Tab order, in its menu; Show all after the listbox', () => {
    const targets = new State<readonly ParticleTargetInfo[]>([target(1), target(2, 'format'), target(3), target(4)]);
    const showAll = new State(false);
    const picked = new State<number | undefined>(1);
    const resets: number[] = [];
    const i = {
      targets,
      shown: derive([targets, showAll], (ts, all) => (all ? ts : ts.slice(0, 3))),
      showAll,
      picked: derive([targets, picked], (ts, p) => ts.find((t) => t.id === p)),
      text: new State(''),
      blocked: new State(false),
      pick: (id: number) => picked.set(id),
      reset: () => void resets.push(picked.value!),
      setSource: () => undefined,
      openFile: () => undefined,
      targetLine: (t: ParticleTargetInfo) => new State(t.source.label),
    } as unknown as ParticleListInspector;
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <Targets i={i} />, host);
    flush();
    try {
      const list = host.querySelector<HTMLElement>('[role="listbox"][aria-label="Targets"]')!;
      const options = () => [...list.querySelectorAll<HTMLElement>('[role="option"]')];
      const stops = () => [...list.querySelectorAll<HTMLElement>('[tabindex]')].filter((t) => t.tabIndex >= 0);
      // the listbox holds options only; Show all is after it
      expect(list.querySelector('[role="button"]')).toBeNull();
      expect(host.querySelector('[role="button"]')?.textContent).toContain('Show all (4)');
      // one Tab stop: the picked target; the reset buttons in the rows out of the Tab order
      expect(options()).toHaveLength(3);
      expect(stops()).toEqual([options()[0]]);
      expect([...list.querySelectorAll('button')].map((b) => b.tabIndex)).toEqual([-1, -1]);
      // the arrows move the focus and the stop; Enter picks
      options()[0].focus();
      key(options()[0], 'ArrowDown');
      expect(document.activeElement).toBe(options()[1]);
      expect(stops()).toEqual([options()[1]]);
      key(options()[1], 'End');
      expect(document.activeElement).toBe(options()[2]);
      key(options()[2], 'Enter');
      expect(picked.value).toBe(3);
      expect(options()[2].getAttribute('aria-selected')).toBe('true');
      key(options()[2], 'ArrowDown');
      // the ends stop the arrows (a list's, as Snapshots')
      expect(document.activeElement).toBe(options()[2]);
      // the reset, out of the Tab order, by the keyboard: the option's menu key opens its menu, Enter runs it
      key(options()[2], 'ContextMenu');
      const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
      const item = [...menu.querySelectorAll<HTMLElement>('[role="menuitem"]')];
      expect(item.map((x) => x.textContent?.trim())).toEqual(["Back to the file's"]);
      item[0].click();
      flush();
      expect(resets).toEqual([3]);
      // a target of the file's own has nothing to go back to: no menu
      key(options()[1], 'F10', { shiftKey: true });
      expect(document.querySelector('[role="menu"]')).toBeNull();
      // Show all: the new option joins the list, still one stop
      showAll.set(true);
      flush();
      expect(options()).toHaveLength(4);
      expect(stops()).toHaveLength(1);
    } finally {
      dispose();
      host.remove();
    }
  });
});
