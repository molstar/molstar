/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { globSync, readFileSync } from 'node:fs';
import { resolve, sep } from 'node:path';
import { describe, expect, it } from 'vitest';

// What an app may set of the look (ui styles §6) is what every part takes: no corner and no font of a part's own, in
// the CSS and in the styles written in code. (Colors: the visual-language lint. What a canvas draws: Seq*'s
// `theme.test.ts`.)

const Packages = resolve(import.meta.dirname, '../../../..');
const Sources = globSync(
  ['ui/core/src/**/*.{css,ts,tsx}', 'struct/viewer/src/**/*.{css,ts,tsx}', 'seq/viewer/src/**/*.{ts,tsx}'],
  {
    cwd: Packages,
  },
)
  .map((f) => f.split(sep).join('/'))
  .filter((f) => !/_test|_stories|_generated|styles\/foundations/.test(f));

/** A part of a page's own shape, not a corner: a pill, a line's end, by file. */
const Shapes: Readonly<Record<string, readonly string[]>> = {
  'ui/core/src/shell/shell.module.css': ['calc(var(--msui-shell-badge) / 2)'],
  'ui/core/src/components/toolbar/toolbar.module.css': ['calc(1.75 * var(--msui-unit))'],
  'ui/core/src/components/scroll-area/scroll-area.module.css': ['3px'],
  'ui/core/src/components/switch/switch.module.css': ['8px'],
  'ui/core/src/components/meter/meter.module.css': ['var(--msui-unit)'],
};
/** No corner, a circle or a pill, a 2px line's end, the parent's; or a radius of the theme, nested ones too. */
const Corner =
  /^(0 0 )?(0|50%|999px|1px|inherit|(max\(0px, calc\()?var\(--msui-(radius-(lg|md|sm)|segmented-radius)\b.*)$/;
const Font = /var\(--msui-font-(sans|mono)\b|^inherit$/;

const found = (property: RegExp, ok: (value: string, file: string) => boolean) =>
  Sources.flatMap((file) =>
    [...readFileSync(resolve(Packages, file), 'utf8').matchAll(property)]
      .map((m) => m[1].trim())
      .filter((v) => !ok(v, file))
      .map((v) => `${file}: ${v}`),
  );

describe('what an app sets of the look, every part takes', () => {
  it('its corners', () => {
    expect(
      found(
        /(?:border-radius:|borderRadius: ['"`])\s*([^;'"`}\n]+)/g,
        (v, f) => Corner.test(v) || !!Shapes[f]?.includes(v),
      ),
    ).toEqual([]);
  });

  it('its fonts', () => {
    expect(
      found(
        /(?:font-family:|\bfont: ?['"`]?|fontFamily: ['"`])\s*([^;'"`\n]*\b(?:px|rem|serif|monospace|var)\b[^;'"`\n]*)/g,
        (v) => Font.test(v),
      ),
    ).toEqual([]);
  });
});
