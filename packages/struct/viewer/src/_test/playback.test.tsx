// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructViewerSpec, playbackFold, playbackPlace, StoryPlaybackBar } from '../index.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// The playback bar's host pieces (viewer › Stage › Playback): where it goes (`viewerSpec.playback.place`), the fold
// kept in the `layout` store, reduced motion, the bar in the stage's top-left corner.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  plugin.models.snapshots.add({ title: 'One' });
  plugin.models.snapshots.add({ title: 'Two' });
  await plugin.models.snapshots.apply(plugin.models.snapshots.steps.value[0].key);
});
afterAll(async () => {
  await plugin?.dispose();
});

describe('the playback bar', () => {
  it('one place at a time: auto is the card while it is open, else the corner; card, stage and off as named', () => {
    expect(playbackPlace('auto', true)).toBe('card');
    expect(playbackPlace(undefined, false)).toBe('stage');
    expect(playbackPlace('card', false)).toBeUndefined();
    expect(playbackPlace('stage', true)).toBe('stage');
    expect(playbackPlace('off', true)).toBeUndefined();
  });

  it("the fold is the viewer's: kept in the layout store by settings.set, every bar following it", async () => {
    const a = playbackFold(plugin);
    const b = playbackFold(plugin);
    expect(a.expanded.value).toBe(false);
    a.onExpand(true);
    await plugin.settle();
    expect(b.expanded.value).toBe(true);
    expect(plugin.models.settings.group('layout').value).toMatchObject({ playback: { expanded: true } });
    b.onExpand(false);
    await plugin.settle();
    expect(a.expanded.value).toBe(false);
  });

  it("presses are commands; under reduced motion a step's animation waits for its play", async () => {
    vi.stubGlobal('matchMedia', () => ({ matches: true, addEventListener() {}, removeEventListener() {} }));
    const autoplay = vi.spyOn(plugin.models.snapshots, 'setAutoplay');
    const el = document.createElement('div');
    document.body.append(el);
    const dispose = render(() => <StoryPlaybackBar plugin={plugin} />, el);
    try {
      flush();
      expect(autoplay).toHaveBeenLastCalledWith(false);
      const bar = el.querySelector('section[aria-label="Story"]')!;
      expect(bar.textContent).toContain('1 / 2');
      const seen: string[] = [];
      const sub = plugin.events.command.subscribe((e) => seen.push(e.id));
      bar.querySelector<HTMLButtonElement>('button[aria-label^="Next"]')!.click();
      await plugin.settle();
      expect(seen).toContain('snapshot.next');
      // the position opens the steps' titles: a pick applies that step
      bar.querySelector<HTMLButtonElement>('button[data-position-list]')!.click();
      flush();
      const rows = [...document.querySelectorAll<HTMLButtonElement>('[role=dialog] li button')];
      expect(rows.map((r) => r.textContent?.slice(1))).toEqual(
        plugin.models.snapshots.steps.value.map((x) => x.title || x.key),
      );
      rows[0].click();
      await plugin.settle();
      sub.unsubscribe();
      expect(seen).toContain('snapshot.apply');
      expect(plugin.models.snapshots.current.value).toBe(plugin.models.snapshots.steps.value[0].key);
    } finally {
      dispose();
      el.remove();
    }
  });

  it("in the stage's top-left corner with two steps (auto, the Story card closed); none under 'off'", async () => {
    const m = await mountViewer(plugin);
    await microtasks();
    expect(m.el.querySelector('[data-msui-stage] section[aria-label="Story"]')).toBeTruthy();
    await m.close();
    const off = await mountViewer(plugin, { ...DefaultStructViewerSpec(), playback: { place: 'off' } });
    expect(off.el.querySelector('section[aria-label="Story"]')).toBeNull();
    await off.close();
  });
});
