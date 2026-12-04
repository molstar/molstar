/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { locationsRead, MvsHosts, mvsStoryEntries } from '../src/_stories/support/mvs-stories.js';

// The twins of `Viewer/MolViewSpec stories/*` are not run: the stories read the network. What is checked offline is
// that each story builds (its own `buildStory`), has steps, and reads only from the hosts the stories' read policy lists.

describe('the MolViewSpec stories on the real plugin', () => {
  const entries = mvsStoryEntries();

  it('has an entry for each story of the example', () => {
    expect(entries.map((e) => e.name)).toEqual(['Kinase', 'TATA', 'MotM 1', 'Animation', 'Audio', 'MolQL']);
  });

  for (const entry of entries) {
    it(`${entry.name}: builds, has steps, reads only the listed hosts`, () => {
      const data = entry.buildStory() as { snapshots?: { metadata: { key?: string } }[] };
      expect(data.snapshots?.length ?? 0).toBeGreaterThan(0);
      const locations = locationsRead(data);
      expect(locations.length).toBeGreaterThan(0);
      for (const location of locations) {
        expect(MvsHosts as readonly string[], location).toContain(new URL(location).host);
      }
    });
  }
});
