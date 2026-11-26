// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { mock } from '../src/_stories/support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';
import { StepsPanel } from '../src/_stories/support/real-stage.js';
import { playbackFold, playbackPlace, StoryPlaybackBar } from '../src/_stories/support/story-playback.js';

// The twin of the MolViewSpec stories' playback bar: where it goes (`viewerSpec.playback.place`), the steps panel's
// step row (the Story card's), the fold kept in the plugin's `layout` store.

let real: RealPlugin;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets(), clock: manualClock() });
  real.plugin.models.snapshots.add({ title: 'One' });
  real.plugin.models.snapshots.add({ title: 'Two' });
  await real.plugin.models.snapshots.apply(real.plugin.models.snapshots.steps.value[0].key);
});
afterAll(async () => {
  await real?.dispose();
});

const flush = () => new Promise<void>((r) => setTimeout(r, 0));

describe("the stories' playback bar", () => {
  it('one place at a time: auto is the card while it is open, else the corner; card, stage and off as named', () => {
    expect(playbackPlace('auto', true)).toBe('card');
    expect(playbackPlace(undefined, false)).toBe('stage');
    expect(playbackPlace('card', false)).toBeUndefined();
    expect(playbackPlace('stage', true)).toBe('stage');
    expect(playbackPlace('off', true)).toBeUndefined();
  });

  it("is the card's step row (inline): the steps, no buttons of the panel's own; none when it is in the corner", async () => {
    const el = mock(() => (
      <div>
        <StepsPanel real={real} bar={() => <StoryPlaybackBar real={real} variant="inline" />} />
        <StepsPanel real={real} bar={null} />
      </div>
    ));
    document.body.append(el);
    try {
      await flush();
      const rows = el.querySelectorAll('[data-real="step-row"]');
      expect(rows).toHaveLength(1);
      const bar = rows[0].querySelector('section[aria-label="Story"]')!;
      expect(bar.getAttribute('data-variant')).toBe('inline');
      expect(bar.textContent).toContain('1 / 2');
      expect(el.querySelector('[data-real="next"]')).toBeNull();
      bar.querySelector<HTMLButtonElement>('button[aria-label="Next"]')!.click();
      await real.plugin.settle();
      expect(real.surface.runs.value.at(-1)?.id).toBe('snapshot.next');
    } finally {
      el.remove();
    }
  });

  it("the fold is the viewer's: kept in the layout store by settings.set, every bar following it", async () => {
    const a = playbackFold(real);
    const b = playbackFold(real);
    expect(a.expanded.value).toBe(false);
    a.onExpand(true);
    await real.plugin.settle();
    expect(real.surface.runs.value.at(-1)?.id).toBe('settings.set');
    expect(b.expanded.value).toBe(true);
    expect(real.plugin.models.settings.group('layout').value).toMatchObject({ playback: { expanded: true } });
    b.onExpand(false);
    await real.plugin.settle();
    expect(a.expanded.value).toBe(false);
  });
});
