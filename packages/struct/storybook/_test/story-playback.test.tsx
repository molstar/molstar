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
import { StoryPlaybackBar } from '@molstar/struct-viewer';

// The twin of the MolViewSpec stories' playback bar in the steps panel's step row (the Story card's stand-in). The
// bar's own rules (its place, its fold, reduced motion) are the viewer's and tested there (`playback.test.tsx`).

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

describe("the stories' playback bar", () => {
  it("is the card's step row (inline): the steps, no buttons of the panel's own; none when it is in the corner", async () => {
    const el = mock(() => (
      <div>
        <StepsPanel real={real} bar={() => <StoryPlaybackBar plugin={real.plugin} variant="inline" />} />
        <StepsPanel real={real} bar={null} />
      </div>
    ));
    document.body.append(el);
    try {
      await real.plugin.settle();
      const rows = el.querySelectorAll('[data-real="step-row"]');
      expect(rows).toHaveLength(1);
      const bar = rows[0].querySelector('section[aria-label="Story"]')!;
      expect(bar.getAttribute('data-variant')).toBe('inline');
      expect(bar.textContent).toContain('1 / 2');
      expect(el.querySelector('[data-real="next"]')).toBeNull();
      bar.querySelector<HTMLButtonElement>('button[aria-label^="Next"]')!.click();
      await real.plugin.settle();
      expect(real.surface.runs.value.at(-1)?.id).toBe('snapshot.next');
    } finally {
      el.remove();
    }
  });
});
