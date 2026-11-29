/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { BehaviorSubject, config } from 'rxjs';
import type { PluginContext } from '@molstar/plugin/context';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { DataLoci } from '@molstar/model/model/loci';
import { LociLabelManager, type LociLabelProvider } from '../loci-label.js';

function create() {
  const next = vi.fn();
  const addProvider = vi.fn();
  const plugin = {
    behaviors: { labels: { highlight: { next, observed: true } } },
    managers: { interactivity: { lociHighlights: { addProvider } } },
  } as unknown as PluginContext;
  return { manager: new LociLabelManager(plugin) };
}

function provider(priority?: number): LociLabelProvider {
  return { label: () => 'label', priority };
}

describe('LociLabelManager', () => {
  it('registers a provider once and counts repeated registration', () => {
    const { manager } = create();
    const p = provider();
    manager.addProvider(p);
    manager.addProvider(p);
    expect(manager.providers).toEqual([p]);

    manager.removeProvider(p);
    expect(manager.providers).toEqual([p]);
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);
  });

  it('ignores removal of an unknown provider', () => {
    const { manager } = create();
    const p = provider();
    manager.removeProvider(p);
    manager.addProvider(p);
    manager.removeProvider(provider());
    expect(manager.providers).toEqual([p]);
    manager.removeProvider(p);
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);

    // a removed provider does not keep a negative count
    manager.addProvider(p);
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);
  });

  it('keeps providers sorted by priority', () => {
    const { manager } = create();
    const low = provider(1);
    const high = provider(10);
    const none = provider();
    manager.addProvider(low);
    manager.addProvider(none);
    manager.addProvider(high);
    expect(manager.providers).toEqual([high, low, none]);
  });

  it('findConflict never reports a conflict and does not count', () => {
    const { manager } = create();
    const p = provider();
    expect(manager.findConflict(p)).toBeUndefined();
    manager.addProvider(p);
    expect(manager.findConflict(p)).toBeUndefined();
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);
  });

  it('clearProviders drops providers and counts', () => {
    const { manager } = create();
    const p = provider();
    manager.addProvider(p);
    manager.addProvider(p);
    manager.clearProviders();
    expect(manager.providers).toEqual([]);

    // later removals of a cleared provider are no-ops
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);

    // and registering it again starts from a fresh count
    manager.addProvider(p);
    manager.removeProvider(p);
    expect(manager.providers).toEqual([]);
  });

  it('labels the current highlights again on refresh, and sends nothing with none', () => {
    const next = vi.fn();
    let mark: ((loci: unknown, action: number, noRender?: boolean) => void) | undefined;
    const plugin = {
      behaviors: { labels: { highlight: { next, observed: true } } },
      managers: { interactivity: { lociHighlights: { addProvider: (fn: typeof mark) => (mark = fn) } } },
    } as unknown as PluginContext;
    const manager = new LociLabelManager(plugin);
    let text = 'a';
    manager.addProvider({ label: () => text });
    next.mockClear();
    manager.refresh();
    expect(next).not.toHaveBeenCalled();

    const loci = DataLoci('t', {}, [0], undefined, () => 'a');
    mark!({ loci }, MarkerAction.Highlight);
    expect(next).toHaveBeenLastCalledWith({ labels: ['a'] });
    // The label depends on more than the loci: unchanged until refreshed.
    text = 'b';
    mark!({ loci }, MarkerAction.Highlight);
    expect(next).toHaveBeenLastCalledWith({ labels: ['a'] });
    manager.refresh();
    expect(next).toHaveBeenLastCalledWith({ labels: ['b'] });
  });

  describe('the highlight event (labelled for its observers only)', () => {
    function withSubject() {
      const highlight = new BehaviorSubject<{ labels: ReadonlyArray<string> }>({ labels: [] });
      let mark: ((loci: unknown, action: number, noRender?: boolean) => void) | undefined;
      const plugin = {
        behaviors: { labels: { highlight } },
        managers: { interactivity: { lociHighlights: { addProvider: (fn: typeof mark) => (mark = fn) } } },
      } as unknown as PluginContext;
      const manager = new LociLabelManager(plugin);
      let calls = 0;
      manager.addProvider({
        label: () => {
          calls++;
          return 'a';
        },
      });
      const loci = (i: number) => DataLoci('t', {}, [i], undefined, () => 'a');
      return {
        highlight,
        manager,
        mark: (i: number) => mark!({ loci: loci(i) }, MarkerAction.Highlight),
        calls: () => calls,
      };
    }

    it('with no observer a highlight labels nothing; its value labels the current highlights when read', () => {
      const { highlight, mark, calls } = withSubject();
      for (let i = 0; i < 10; i++) mark(i);
      expect(calls()).toBe(0);
      expect(highlight.value.labels).toEqual(['a <small>|| × 10</small>']);
      expect(calls()).toBe(10);
      // read again unchanged: nothing labelled again
      expect(highlight.value.labels).toHaveLength(1);
      expect(calls()).toBe(10);
    });

    it('with an observer every highlight is labelled and sent, as before; a late observer gets the current labels', () => {
      const { highlight, mark, calls } = withSubject();
      mark(0);
      const seen: (readonly string[])[] = [];
      const sub = highlight.subscribe((e) => seen.push([...e.labels]));
      expect(seen).toEqual([['a']]);
      // a label a highlighted loci each time: one, then two
      mark(1);
      expect(calls()).toBe(3);
      expect(seen.at(-1)).toEqual(['a <small>|| × 2</small>']);
      sub.unsubscribe();
      mark(2);
      expect(calls()).toBe(3);
    });

    it('observed, then unsubscribed: a later highlight is in the value’s labels when read', () => {
      const highlight = new BehaviorSubject<{ labels: ReadonlyArray<string> }>({ labels: [] });
      let mark: ((loci: unknown, action: number, noRender?: boolean) => void) | undefined;
      const plugin = {
        behaviors: { labels: { highlight } },
        managers: { interactivity: { lociHighlights: { addProvider: (fn: typeof mark) => (mark = fn) } } },
      } as unknown as PluginContext;
      const manager = new LociLabelManager(plugin);
      manager.addProvider({ label: (l) => `#${(l as unknown as { elements: number[] }).elements[0]}` });
      const at = (i: number) => ({ loci: DataLoci('t', {}, [i], undefined, () => '') });
      const sub = highlight.subscribe(() => {});
      mark!(at(1), MarkerAction.Highlight);
      expect(highlight.value.labels).toEqual(['#1']);
      sub.unsubscribe();
      mark!(at(1), MarkerAction.RemoveHighlight, true);
      mark!(at(2), MarkerAction.Highlight);
      expect(highlight.value.labels).toEqual(['#2']);
      // a noRender mark is in it too
      mark!(at(3), MarkerAction.Highlight, true);
      expect(highlight.value.labels).toEqual(['#2', '#3']);
    });

    it('the unobserved value’s labels are not enumerable: serializing it runs no provider', () => {
      const { highlight, mark, calls } = withSubject();
      mark(0);
      expect(Object.keys(highlight.value)).toEqual([]);
      expect(JSON.stringify(highlight.value)).toBe('{}');
      expect(structuredClone(highlight.value)).toEqual({});
      expect(calls()).toBe(0);
      expect(highlight.value.labels).toEqual(['a']);
    });

    it('a provider reading the labels while labelling gets the previous ones, no recursion', () => {
      const highlight = new BehaviorSubject<{ labels: ReadonlyArray<string> }>({ labels: [] });
      let mark: ((loci: unknown, action: number, noRender?: boolean) => void) | undefined;
      const plugin = {
        behaviors: { labels: { highlight } },
        managers: { interactivity: { lociHighlights: { addProvider: (fn: typeof mark) => (mark = fn) } } },
      } as unknown as PluginContext;
      const manager = new LociLabelManager(plugin);
      const seen: (readonly string[])[] = [];
      manager.addProvider({
        label: (l) => {
          seen.push([...highlight.value.labels]);
          return `#${(l as unknown as { elements: number[] }).elements[0]}`;
        },
      });
      const at = (i: number) => ({ loci: DataLoci('t', {}, [i], undefined, () => '') });
      mark!(at(1), MarkerAction.Highlight);
      expect(highlight.value.labels).toEqual(['#1']);
      mark!(at(1), MarkerAction.RemoveHighlight, true);
      mark!(at(2), MarkerAction.Highlight);
      expect(highlight.value.labels).toEqual(['#2']);
      expect(seen).toEqual([[], ['#1']]);
    });

    it('a provider’s throw at a read is reported as rxjs reports one, the read gets the previous labels', async () => {
      vi.useFakeTimers();
      const reported: unknown[] = [];
      const before = config.onUnhandledError;
      config.onUnhandledError = (e) => reported.push(e);
      try {
        const { highlight, manager, mark } = withSubject();
        mark(0);
        expect(highlight.value.labels).toEqual(['a']);
        const error = new Error('provider');
        manager.addProvider({
          label: () => {
            throw error;
          },
        });
        mark(1);
        expect(highlight.value.labels).toEqual(['a']);
        expect(reported).toEqual([]);
        vi.runAllTimers();
        expect(reported).toEqual([error]);
        // reported once: the next read keeps the previous labels without labelling again
        expect(highlight.value.labels).toEqual(['a']);
        vi.runAllTimers();
        expect(reported).toEqual([error]);
      } finally {
        config.onUnhandledError = before;
        vi.useRealTimers();
      }
    });
  });
});
