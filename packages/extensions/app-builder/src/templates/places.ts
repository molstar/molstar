/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the files of a package are, for a page written with them beside it.

/**
 * Which of Mol*'s plain scripts: `full`, or `light`, the same names without the sequence viewer, particles and WebGPU (a
 * third less).
 */
export type MolstarSize = 'light' | 'full';

/** Mol*'s plain scripts, of `molstar`'s `build/view`. */
export const MolstarScripts: Readonly<Record<MolstarSize, string>> = {
  light: 'molstar/molstar-view.light.global.js',
  full: 'molstar/molstar-view.global.js',
};
/** Those of `<mvs-story>`, of `@molstar/mvs-stories`' `build`; it has no sequence viewer in either. */
export const StoryScripts: Readonly<Record<MolstarSize, string>> = {
  light: 'mvs-story/mvs-story.light.global.js',
  full: 'mvs-story/mvs-story.global.js',
};

/** The one that a page's code needs, by what it names; a miss is told by the light one as it runs, and by `check`. */
export const sizeForCode = (code: string): MolstarSize =>
  /mountSequence|\bSequence\b|["'`]sequence\b|[Pp]article|webgpu|WebGPU/.test(code) || ParticleFile.test(code)
    ? 'full'
    : 'light';
/** A name in quotes that ends as the particle formats do, the ones that nothing else reads. */
const ParticleFile = /\.(?:star|tbl|ndjson|em|simularium|mspk)(?:\.gz)?["'`]/;
/** The one that a saved scene needs, by its tree: a page around it shows no sequence, whatever the viewer did. */
export const sizeForScene = (tree: unknown): MolstarSize => (/particle/i.test(JSON.stringify(tree)) ? 'full' : 'light');
/** The folder of the page's data, its table in `files.js`. */
export const DataFolder = 'data';
export const DataLine = `<script src="${DataFolder}/files.js"></script>`;
