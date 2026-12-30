/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the files of a package are, for a page written with them beside it.

/** Mol*'s plain script, of `molstar`'s `build/view`. */
export const MolstarScript = 'molstar/molstar-view.global.js';
/** That of `<mvs-story>`, of `@molstar/mvs-stories`' `build`. */
export const StoryScript = 'mvs-story/mvs-story.global.js';
/** The folder of the page's data, its table in `files.js`. */
export const DataFolder = 'data';
export const DataLine = `<script src="${DataFolder}/files.js"></script>`;
