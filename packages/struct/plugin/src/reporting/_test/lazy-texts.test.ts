/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';

// The catalog's rows load lazily (plugin › Codes): a fresh module registry, so the rows are not loaded yet. This file
// resets modules, so it runs isolated.
describe('the lazily loaded message texts (plugin › Codes)', () => {
  let codes: typeof import('../codes.js');
  let logs: typeof import('../log.js');

  beforeAll(async () => {
    vi.resetModules();
    codes = await import('../codes.js');
    logs = await import('../log.js');
  });
  afterAll(() => vi.resetModules());

  it('a message asked before the rows load is its code with its values, and the load starts', async () => {
    expect(codes.codeTextsLoaded()).toBe(false);
    expect(codes.codeMessage('struct.compose.duplicate-id', { id: 'a' })).toBe(
      'struct.compose.duplicate-id {"id":"a"}',
    );
    expect(codes.codeMessage('struct.compose.core-missing')).toBe('struct.compose.core-missing');
    await codes.loadCodeCatalog();
    expect(codes.codeTextsLoaded()).toBe(true);
    expect(codes.codeMessage('struct.compose.duplicate-id', { id: 'a' })).toBe('Two parts have the id "a"');
  });

  it('a report raised before the rows load is written with its text once they have', async () => {
    vi.resetModules();
    const c = await import('../codes.js');
    const l = await import('../log.js');
    const log = new l.StructLog({ max: 100, debug: false, mergeRepeats: 'per-run', schedule: () => {} });
    const code = 'struct.compose.duplicate-id';
    const first = c.codeMessage(code, { id: 'a' });
    expect(first).not.toBe('Two parts have the id "a"');
    expect(log.report({ code, severity: 'error', message: first })).toBeUndefined(); // held
    log.write({ text: 'later', kind: 'info' }); // after it: held too, so the order stays
    expect(log.issues.value).toEqual([]);

    await c.loadCodeCatalog();
    await Promise.resolve();
    log.model.flush();
    expect(log.entries.value.map((e) => e.text)).toEqual(['Two parts have the id "a"', 'later']);
    expect(log.issues.value.map((i) => i.message)).toEqual(['Two parts have the id "a"']);
    log.dispose();
  });
});
