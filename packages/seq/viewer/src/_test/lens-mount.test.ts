// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lens in a page (_spec/models.md "Lenses"): its place mounts the canvas of its viewer; on its surface, no page of its
// own is painted and the last picture is cleared; nothing is left in the page at its end.

import { afterEach, expect, it, vi } from 'vitest';
import type { RecordingContext } from '../canvas/_test/recording.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createLenses } from '../lens.js';
import { mountCanvas } from '../mount.js';
import { createSeqViewer } from '../viewer.js';
import { stubCanvasContext } from './canvas-stub.js';
import { Protein, proteinOnGene, ProteinSection } from './fixture.js';

afterEach(() => vi.restoreAllMocks());

it('is drawn in the element its place gives it, on that element’s surface', async () => {
  stubCanvasContext();
  const first = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
  await first.load(proteinOnGene());
  first.resize(400);
  await first.settle();
  const host = document.createElement('div');
  document.body.append(host);
  const lenses = createLenses(first, {
    place: {
      kind: 'pointer',
      mount(lens) {
        const off = mountCanvas(lens.viewer, host);
        lens.viewer.resize(lens.width.value!);
        return off;
      },
    },
  });
  const lens = lenses.follower.value;
  lens.show({ section: ProteinSection, system: Protein, position: 1 });
  const canvas = host.querySelector('canvas')!;
  expect(canvas).toBeTruthy();
  const ctx = canvas.getContext('2d') as unknown as RecordingContext;
  const clear = vi.spyOn(ctx, 'clearRect');
  lens.viewer.view.setRange(lens.picture.value!.section.address, 0, 2);
  const frame = lens.viewer.draw()!;
  expect(clear).toHaveBeenCalledWith(0, 0, frame.layout.width, frame.layout.height);
  lenses.dispose();
  expect(host.childElementCount).toBe(0);
  first.retire();
  host.remove();
});
