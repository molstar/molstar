/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { testFeature } from '../../_test/fixture.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { StructLog } from '../log.js';

/** A log whose batched writes the test flushes on read (`entries`). */
function log(options: Partial<ConstructorParameters<typeof StructLog>[0]> = {}) {
  const l = new StructLog({ max: 1000, debug: false, mergeRepeats: 'per-run', schedule: () => {}, ...options });
  const entries = l.entries;
  Object.defineProperty(l, 'entries', {
    get: () => {
      l.model.flush();
      return entries;
    },
  });
  return l;
}

describe('the log (plugin › Reporting › Log)', () => {
  it('an entry keeps its code, context and action in ui’s entry (plugin.models.log shows them)', () => {
    const l = log();
    l.write({
      text: 'Could not read',
      kind: 'error',
      code: 'struct.test.read',
      context: { command: 'test.add', run: 1 },
      action: { label: 'Retry', command: 'test.add' },
    });
    l.model.flush();
    expect(l.entries.value[0]).toBe(l.model.entries.value[0]);
    expect(l.model.entries.value[0]).toMatchObject({
      text: 'Could not read',
      kind: 'error',
      code: 'struct.test.read',
      context: { command: 'test.add', run: 1 },
      action: { label: 'Retry', command: 'test.add' },
    });
  });

  it('EC-332: a repeated entry in one run is one entry with its count; another run’s is a new one', () => {
    const l = log();
    for (let i = 0; i < 3; i++)
      l.write({ text: 'Skipped', kind: 'warning', code: 'struct.test.skip', context: { run: 7 } });
    expect(l.entries.value).toHaveLength(1);
    expect(l.entries.value[0].count).toBe(3);
    l.endRun(7);
    l.write({ text: 'Skipped', kind: 'warning', code: 'struct.test.skip', context: { run: 7 } });
    l.write({ text: 'Skipped', kind: 'warning', code: 'struct.test.skip', context: { run: 8 } });
    // once: no count
    expect(l.entries.value.map((e) => e.count)).toEqual([3, undefined, undefined]);
  });

  it('two issues of one code and source with different text are two entries, both in `issues`', () => {
    const l = log();
    l.report({ code: 'struct.test.a', severity: 'warning', message: 'Skipped residue 12', source: '1cbs' });
    l.report({ code: 'struct.test.a', severity: 'warning', message: 'Skipped residue 40', source: '1cbs' });
    l.report({ code: 'struct.test.a', severity: 'warning', message: 'Skipped residue 40', source: '1cbs' });
    expect(l.entries.value.map((e) => [e.text, e.count])).toEqual([
      ['Skipped residue 12', undefined],
      ['Skipped residue 40', 2],
    ]);
    expect(l.issues.value.map((i) => i.message)).toEqual(['Skipped residue 12', 'Skipped residue 40']);
  });

  it('`mergeRepeats: off` keeps every entry; debug entries only with `debug`', () => {
    const l = log({ mergeRepeats: 'off' });
    for (let i = 0; i < 2; i++) l.write({ text: 'x', code: 'struct.test.x', context: { run: 1 } });
    l.write({ text: 'dbg', kind: 'debug' });
    expect(l.entries.value).toHaveLength(2);
    const d = log({ debug: true });
    d.write({ text: 'dbg', kind: 'debug' });
    expect(d.entries.value).toHaveLength(1);
  });

  it('an issue is an entry of the current open; `issues` lists the current open’s, cleared by the next', () => {
    const l = log();
    l.report({ code: 'struct.test.a', severity: 'warning', message: 'A', source: '1cbs' });
    expect(l.issues.value).toEqual([{ code: 'struct.test.a', severity: 'warning', message: 'A', source: '1cbs' }]);
    expect(l.entries.value[0]).toMatchObject({ kind: 'warning', source: '1cbs', context: { open: 0 } });
    const open = l.beginOpen();
    expect(l.issues.value).toEqual([]);
    l.report({ code: 'struct.test.b', severity: 'error', message: 'B', hint: 'Try another' });
    expect(l.issues.value.map((i) => i.code)).toEqual(['struct.test.b']);
    expect(l.entries.value[1]).toMatchObject({ context: { open }, detail: 'Try another' });
  });

  it('EC-333: an open with many issues, then another open: the first’s stay in the Log, `issues` (what "Show issues" lists) is the second’s only', () => {
    const l = log();
    for (let i = 0; i < 20; i++)
      l.report({ code: 'struct.test.a', severity: 'warning', message: `Skipped residue ${i}`, source: '1cbs' });
    expect(l.issues.value).toHaveLength(20);
    l.beginOpen();
    l.report({ code: 'struct.test.b', severity: 'error', message: 'Another', source: '2abc' });
    expect(l.issues.value.map((i) => i.message)).toEqual(['Another']);
    // the first open's issues are entries still
    expect(l.entries.value).toHaveLength(21);
    expect(l.entries.value.filter((e) => e.context?.open === 0)).toHaveLength(20);
  });

  it('bounded by `config.reporting.log.max`', () => {
    const l = log({ max: 3 });
    for (let i = 0; i < 10; i++) l.write({ text: `${i}`, code: 'struct.test.n' });
    expect(l.entries.value.map((e) => e.text)).toEqual(['7', '8', '9']);
    expect(l.entries.value.every((e) => e.code === 'struct.test.n')).toBe(true);
  });
});

describe('what a run reports', () => {
  let plugin: StructPluginInternals;
  const feature = testFeature();
  beforeAll(async () => {
    plugin = (await testStructPlugin({ features: [feature] })) as StructPluginInternals;
  });
  afterAll(() => plugin.dispose());

  it('a failed run logs its message at error with its code and run; an aborted one is not logged', async () => {
    await plugin.commands.run('test.fail', { label: 'f' });
    const ac = new AbortController();
    const started = feature.slowStarted();
    const slow = plugin.commands.run('test.slow', { label: 's' }, { signal: ac.signal });
    await started;
    ac.abort();
    await slow;
    plugin.log.model.flush();
    const errors = plugin.log.entries.value.filter((e) => e.kind === 'error' && e.context?.command);
    expect(errors).toMatchObject([
      { text: 'It failed on purpose', code: 'struct.test.failed', context: { command: 'test.fail' } },
    ]);
    expect(errors[0].context?.run).toEqual(expect.any(Number));
  });
});
