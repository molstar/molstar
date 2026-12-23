/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { transform } from '../../../packages/ui/core/scripts/css.mjs';
import { squeezeCss, squeezeStyles } from '../squeezed-styles.mjs';

const root = path.resolve(import.meta.dirname, '../../..');

/** What a sheet means: its parsed, minified text. */
const meaning = (css) => transform({ filename: 'x.css', code: Buffer.from(css), minify: true }).code.toString();

describe('squeezed styles', () => {
  it('drops the layout of the text, and keeps strings, values over lines and selectors', () => {
    expect(
      squeezeCss(
        '@layer a {\n.x > :first-child, .y {\n  --v: 1px;\n  content: "a: b { ; ";\n}\n\n.z {\n  color: red;\n}\n}\n',
      ),
    ).toBe('@layer a{.x > :first-child, .y{--v:1px;content:"a: b { ; "}.z{color:red}}');
    expect(squeezeCss('.x {\n  mask: a,\n    b;\n}\n')).toBe('.x{mask:a,\nb}');
  });

  it('leaves a module with no sheet as it is', () => {
    expect(squeezeStyles('export const a = 1;')).toBe('export const a = 1;');
  });

  it('means what the sheet meant, for every generated sheet', () => {
    const files = ['packages/ui/core/src', 'packages/struct/viewer/src'].flatMap((dir) =>
      readdirSync(path.join(root, dir), { recursive: true })
        .filter((f) => /_generated[\\/][^\\/]+\.css\.ts$/.test(f))
        .map((f) => path.join(root, dir, f)),
    );
    expect(files.length).toBeGreaterThan(50);
    const text = (source) =>
      source
        .slice(source.indexOf('`', source.indexOf('defineStyles(')) + 1, source.lastIndexOf('`'))
        .replace(/\\([`\\$])/g, '$1');
    for (const file of files) {
      const source = readFileSync(file, 'utf8');
      const squeezed = squeezeStyles(source);
      expect(squeezed.length, file).toBeLessThan(source.length);
      expect(meaning(text(squeezed)), file).toBe(meaning(text(source)));
    }
  });
});
