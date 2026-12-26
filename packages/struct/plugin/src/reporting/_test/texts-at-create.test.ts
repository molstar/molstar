/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { testStructPlugin } from '../../testing.js';
import { codeMessage } from '../codes.js';

// The catalog's rows are in the start (plugin › Codes): every message has its text, with a plugin or none.
describe('the message texts at creation (plugin › Codes)', () => {
  it('a message made with no plugin has its text, a code the catalog lacks is its own', () => {
    expect(codeMessage('struct.compose.core-missing')).toBe('A spec needs the core feature first');
    expect(codeMessage('struct.nothing.here', { id: 'a' })).toBe('struct.nothing.here');
  });

  it('a creation that fails says its text, a composition issue is listed at once, a refused run says its text', async () => {
    const feature = (id: string, depends: string[] = []) => ({ id, title: id, depends });
    await expect(testStructPlugin({ overrides: { core: null } })).rejects.toMatchObject({
      code: 'struct.compose.core-missing',
      message: 'A spec needs the core feature first',
    });

    const plugin = await testStructPlugin({ features: [feature('b', ['a']), feature('a')] as never });
    expect(plugin.issues.value.find((i) => i.code === 'struct.compose.dependency-order')?.message).toBe(
      '"a" was moved before "b", which needs it',
    );
    const out = await plugin.commands.run('scene.nothing' as never, {} as never);
    expect(out.ok).toBe(false);
    expect(JSON.stringify(out)).not.toMatch(/struct\.[a-z-]+\.[a-z-]+ \{/);
    await plugin.dispose();
  });
});
