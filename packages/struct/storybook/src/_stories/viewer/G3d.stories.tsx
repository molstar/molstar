/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// G3D (the extension's Struct* entry), over the real plugin with the part lazy as the app composes it: a `.g3d` file
// (a genome's 3D model, two haplotypes of beads) made in code in the format's own layout (a msgpack header, one
// resolution's block deflated) and opened as a person's file, which loads the part; the beads drawn, a component per
// haplotype, the hover line a genomic position.

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { encodeMsgPack } from '@molstar/core/data/msgpack';
import { deflate } from '@molstar/core/util/zip/zip';
import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/G3D', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.g3d;
const Resolution = 200000;
const Header = 64000;

/** A G3D file of two haplotypes, chromosome 1 as `n` beads each along a coil (Dip-C's names), at one resolution. */
async function g3dFile(n = 80): Promise<Uint8Array> {
  const chain = (dx: number) => ({
    start: Array.from({ length: n }, (_, i) => i * Resolution),
    x: Array.from({ length: n }, (_, i) => Math.cos(i * 0.5) * 3 + dx),
    y: Array.from({ length: n }, (_, i) => Math.sin(i * 0.5) * 3),
    z: Array.from({ length: n }, (_, i) => i * 0.25),
  });
  const payload = encodeMsgPack({ paternal: { '1(pat)': chain(0) }, maternal: { '1(mat)': chain(9) } });
  const block = await deflate(SyncRuntimeContext, new Uint8Array(payload));
  const header = encodeMsgPack({
    magic: 'G3D',
    version: 5,
    genome: 'hg38',
    name: 'example-genome',
    offsets: { [Resolution]: { offset: Header, size: block.length } },
    resolutions: [Resolution],
  });
  const out = new Uint8Array(Header + block.length);
  out.set(header, 0);
  out.set(block, Header);
  return out;
}

const story = (notes: readonly string[], size?: [string, string]) =>
  extensionStory(
    {
      entry,
      ...(size ? { width: size[0], height: size[1] } : {}),
      // the file is made when the story runs: opened as a person's file
      steps: async (c) => {
        await c.plugin.api.data.loadFiles({ files: [{ name: 'genome.g3d', bytes: await g3dFile() }] });
        await c.tick();
      },
    },
    notes,
  );

/** The genome opened: two haplotypes of beads, a component each. */
export const Opened = story([
  'check: two coils of beads (80 each) drawn as tubes, a green one and an orange one; the Scene: "G3D · 160 atoms" with "Paternal" and "Maternal" components; hover a bead: v5\'s line, "Start:" with the position and the resolution 200000.',
]);

/** Narrow: the sheet. */
export const Narrow = story(['check: at 380 px the canvas and the panel fit; nothing overflows.'], ['380px', '720px']);
