/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** Builds the files of `molstar`'s `build/view` that a page loads, with no types, reference or check. */
export function buildViewFiles(options: { root: string; outDir: string }): Promise<{ start: { files: string[] } }>;
