/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A param's name as its label (styles §2, sentence case): the words of a camelCase, snake_case or kebab-case name, the
// first capitalized, the rest lower, an initialism in capitals (`pixelScale` → "Pixel scale", `xr` → "XR",
// `targetFps` → "Target FPS"). Every form derives a label without its own `label` here, so all read alike.

import { splitCamelCase } from '@molstar/core/util/string';

/** Words written in capitals wherever they stand. */
const Initialisms = new Set([
  'xr',
  'vr',
  'ar',
  'ui',
  'id',
  'url',
  'api',
  'fps',
  'dpi',
  'gpu',
  'cpu',
  'rgb',
  'rgba',
  'hsl',
  'png',
  'jpeg',
  'svg',
  'pdb',
  'cif',
  'nmr',
  'em',
  'ssao',
  'wboit',
  'dpoit',
  'lod',
  '2d',
  '3d',
]);

/** Names (or words) with a spelling of their own: a product's, a technique's. */
const Spelled: Readonly<Record<string, string>> = {
  hiz: 'Hi-Z',
  webgl: 'WebGL',
  webgl1: 'WebGL 1',
  webgl2: 'WebGL 2',
  webgpu: 'WebGPU',
  webxr: 'WebXR',
};

/** `name` as a label in sentence case. */
export function nameToLabel(name: string): string {
  const whole = Spelled[name.toLowerCase()];
  if (whole) return whole;
  const words = splitCamelCase(name)
    .replace(/[_-]+/g, ' ')
    .trim()
    .split(/\s+/)
    .filter(Boolean)
    .map((w) => Spelled[w.toLowerCase()] ?? (Initialisms.has(w.toLowerCase()) ? w.toUpperCase() : w.toLowerCase()));
  if (!words.length) return name;
  words[0] = words[0][0].toUpperCase() + words[0].slice(1);
  return words.join(' ');
}
