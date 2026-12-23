/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Photo } from './album.js';

/** A photo's size, pixels. */
export const Size = { width: 960, height: 640 };

/** The photo, made up from its name: two ridges under a sun. */
export function picture(photo: Photo | undefined): string {
  const n = [...(photo?.id ?? '')].reduce((sum, c) => (sum * 31 + c.charCodeAt(0)) % 997, 7);
  const ridge = (y: number, by: number) => `M0 ${y} Q240 ${y - by} 480 ${y} T960 ${y - by / 2} V640 H0Z`;
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="960" height="640"><path fill="hsl(${n % 360} 45% 78%)" d="M0 0H960V640H0Z"/><circle cx="${120 + (n % 700)}" cy="150" r="50" fill="#fbe08a"/><path fill="#6a8d73" d="${ridge(400, n % 200)}"/><path fill="#39554a" d="${ridge(500, 160 - (n % 140))}"/></svg>`;
  return `data:image/svg+xml,${encodeURIComponent(svg)}`;
}
