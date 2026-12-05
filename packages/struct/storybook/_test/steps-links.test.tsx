// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { mock } from '../src/_stories/support/mock-frame.js';
import { mvsStoryEntries } from '../src/_stories/support/mvs-stories.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';
import { StepsPanel } from '../src/_stories/support/real-stage.js';

// The twin of the steps panel of `Viewer/MolViewSpec stories/Animation`: its first step's own description (the button
// links `[[label]](!command)`), each button a click that runs the link's command as origin `link`.

let real: RealPlugin;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets(), clock: manualClock() });
  const story = mvsStoryEntries()
    .find((e) => e.id === 'animation-example')!
    .buildStory() as {
    snapshots: { metadata: { title?: string; description?: string } }[];
  };
  // the story's own first step, and a second to move to (jsdom reads no fixture file, so no structure is loaded)
  const { title, description } = story.snapshots[0].metadata;
  real.plugin.models.snapshots.add({ title, description });
  real.plugin.models.snapshots.add({ title: 'Second' });
  await real.plugin.models.snapshots.apply(real.plugin.models.snapshots.steps.value[0].key);
});
afterAll(async () => {
  await real?.dispose();
});

const flush = () => new Promise<void>((r) => setTimeout(r, 0));

describe("the Animation story's steps panel", () => {
  it('shows the four button links as links, each running its command as origin link', async () => {
    const el = mock(() => <StepsPanel real={real} />);
    document.body.append(el);
    try {
      await flush();
      const step = el.querySelector('[data-real="step"]')!;
      expect(step.textContent).not.toContain('[');
      const buttons = [...step.querySelectorAll('a')];
      expect(buttons.map((a) => a.textContent)).toEqual([
        '🔄 Replay Intro',
        '⏵ Play Snapshots',
        '⏹ Stop Animation',
        '➡️ Next Snapshot',
      ]);
      const ran: string[] = [];
      for (const a of buttons) {
        const before = real.surface.runs.value.length;
        a.click();
        await flush();
        await real.plugin.settle();
        const run = real.surface.runs.value.slice(before).find((r) => r.origin === 'link');
        expect(run, a.textContent ?? '').toBeDefined();
        ran.push(run!.id);
      }
      expect(ran).toEqual(['snapshot.play-transition', 'snapshot.play', 'snapshot.stop', 'snapshot.next']);
    } finally {
      el.remove();
    }
  });
});
