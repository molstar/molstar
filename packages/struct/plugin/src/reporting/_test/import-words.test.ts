/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { howToCompose } from '../../compose.js';
import { missingCommand, missingFormat, missingTheme } from '../brought-by.js';
import { setImportWords, typesAddress } from '../import-words.js';

const none = () => false;

describe('how a page gets what it lacks', () => {
  afterEach(() => setImportWords());

  it('is the import of its package', () => {
    expect(missingCommand('move.list', none)).toBe(
      `No command "move.list" here: the feature Move brings it (import { Move } from '@molstar/struct-plugin/default'), or use DefaultStructPluginSpec.`,
    );
    expect(howToCompose('tools', 'shape', 'mine')).toMatch(/import \{ Tools, Shape \}.* add them to/);
    expect(howToCompose('tools')).toContain(`: import { Tools } from '@molstar/struct-plugin/default' and add it`);
  });

  it('of a color theme too', () => {
    expect(missingTheme('plddt-confidence')).toBe(
      "plddt-confidence comes with the extension ModelArchive (import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin').",
    );
    expect(missingTheme('zz')).toBeUndefined();
  });

  it('is what the page’s own file says, where it came as one', () => {
    setImportWords((names, from) => `const { ${names} } = await molstar.${from.split('/').at(-1)}()`);
    expect(missingCommand('move.list', none)).toContain('(const { Move } = await molstar.default())');
    expect(howToCompose('tools')).toContain('const { Tools } = await molstar.default()');
    expect(typesAddress()).toBeUndefined();
    setImportWords((names) => names, 'https://cdn.test/molstar-view.d.ts');
    expect(typesAddress()).toBe('https://cdn.test/molstar-view.d.ts');
    setImportWords((names, from) => `const { ${names} } = await molstar.${from.split('/').at(-1)}()`);
    expect(missingFormat('KIN')).toContain('(const { Kinemage } = await molstar.struct-plugin())');
  });
});
