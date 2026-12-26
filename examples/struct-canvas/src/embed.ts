/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructCanvas } from '@molstar/struct-viewer/canvas';

/** A canvas in the element with the id `target`, in its page's color, or in `background`. */
export const embed = (target: string, file: string, background?: string) =>
  createStructCanvas(target, { loads: [{ kind: 'url', url: file }], background });
