// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { flush, render } from '@molstar/ui/dom';
import { StatusLine } from '@molstar/ui/status/status-line';
import { DefaultStructViewerSpec } from '../index.js';
import { mountViewer } from './fixture.js';
import { messageKind, partLabel, statusBridge, taskLead } from '../status.js';
import { microtasks } from './fixture.js';

// A download's pill shows its progress (viewer › Stage › Status): the bytes a read reports reach the task list as the
// engine's task and its parts, and the pill shows them. The read is a recording one (no network): it reports bytes
// the way a fetch does, then waits for the test.

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');

/**
 * A read of `fixture:` URLs that reports what the test tells it and waits for `release` before it answers: `report`
 * says bytes against a length, `says` a message with no length (a compressed body), as `readResponseBody` does.
 */
function slowReads() {
  const gate = {
    release: () => undefined as void,
    report: async (_current: number, _max: number) => undefined as void,
    says: async (_message: string) => undefined as void,
  };
  class SlowAssetManager extends DefaultAssetManager {
    override resolve(asset: Asset, type: never): never {
      const file = Asset.File(new File([cif], 'big.cif'));
      const done = super.resolve(file, type);
      return Task.create('Download', async (ctx) => {
        const wait = new Promise<void>((r) => (gate.release = r));
        gate.report = async (current, max) =>
          void (await ctx.update({ message: 'Downloading...', isIndeterminate: false, current, max }));
        gate.says = async (message) => void (await ctx.update({ message, isIndeterminate: true }));
        await ctx.update({ message: 'Waiting for server...', isIndeterminate: true });
        await wait;
        return done.runAsChild(ctx);
      }) as never;
    }
  }
  return { gate, provider: () => ({ manager: new SlowAssetManager() }) };
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A load running on a read the test steers; the bridge's timers run at once (the wait is not the subject). */
async function downloading() {
  const reads = slowReads();
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: reads.provider as never,
  });
  const b = statusBridge(plugin, { timers: { setTimeout: (fn) => (fn(), 0), clearTimeout: () => undefined } });
  const load = plugin.api.data.loadUrl({ url: 'fixture:big.cif', format: 'mmcif' } as never);
  const tasks = plugin.models.tasks;
  await vi.waitFor(
    () => {
      if (!tasks.list.value.some((t) => t.id.startsWith('engine:'))) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  const engine = () => tasks.list.value.find((t) => t.id.startsWith('engine:'));
  const settled = async () => microtasks();
  return {
    b,
    plugin,
    engine,
    settled,
    gate: reads.gate,
    async finish() {
      reads.gate.release();
      await load;
      b.dispose();
    },
  };
}

describe('a download in the task list', () => {
  it('its bytes reach the list as the engine task, a determinate read as its progress, an unsized one as its message', async () => {
    const d = await downloading();
    await d.gate.report(1_200_000, 3_400_000);
    await d.settled();
    expect(d.engine()).toMatchObject({ progress: { current: 1_200_000, max: 3_400_000 } });
    await d.gate.says('Downloading... 1.20 MB');
    await d.settled();
    expect(d.engine()).toMatchObject({ progress: 'indeterminate', message: 'Downloading... 1.20 MB' });
    await d.finish();
  });
});

describe('a download on the pill', () => {
  it('a sized read: its root shows the bar and "1.2 of 3.4 MB"; a read of unknown size says its line, no bar', async () => {
    const d = await downloading();
    const root = () => d.b.status.tasks.value.find((t) => t.id.startsWith('run:'));
    await d.gate.report(1_200_000, 3_400_000);
    await d.settled();
    expect(root()).toMatchObject({ detail: '1.2 of 3.4 MB' });
    expect(root()!.progress).toBeCloseTo(1_200_000 / 3_400_000, 5);
    await d.gate.says('Downloading... 1.20 MB');
    await d.settled();
    expect(root()).toMatchObject({ detail: '1.20 MB' });
    expect(root()!.progress).toBeUndefined();
    await d.finish();
  });

  it('a small read in kB; an indeterminate task with no line says nothing, its pill a spinner', () => {
    const task = (id: string, o: object) => ({ id, label: id, cancellable: true, started: 0, ...o }) as never;
    expect(
      taskLead([
        task('run:1', {}),
        task('engine:1', { progress: { current: 20_000, max: 50_000 }, message: 'Downloading...' }),
      ]),
    ).toEqual({ progress: 0.4, detail: '20 of 50 kB' });
    expect(taskLead([task('run:1', {}), task('engine:1', { progress: 'indeterminate' })])).toEqual({});
  });

  const task = (id: string, o: object) => ({ id, label: id, cancellable: true, started: 0, ...o }) as never;
  const download = (id: string, current: number, max: number) =>
    task(id, { progress: { current, max }, message: 'Downloading...' });

  it('the root’s own progress leads before any part', () => {
    const parts = [download('engine:1', 3_000_000, 4_000_000)];
    expect(taskLead([task('run:1', {}), ...parts])).toEqual({ progress: 0.75, detail: '3.0 of 4.0 MB' });
    expect(taskLead([task('run:1', { progress: { current: 1, max: 4 } }), ...parts])).toEqual({ progress: 0.25 });
  });

  it('a download leads while it runs, never a larger parse part; the parse leads once the download is gone', () => {
    const parse = task('engine:2', { progress: { current: 10, max: 5_000_000 }, message: 'Parsing...' });
    expect(taskLead([task('run:1', {}), download('engine:1', 4_000_000, 4_000_000), parse])).toEqual({
      progress: 1,
      detail: '4.0 of 4.0 MB',
    });
    expect(taskLead([task('run:1', {}), parse]).progress).toBeCloseTo(10 / 5_000_000, 9);
  });

  it('two downloads: the latest started leads, so the bar does not jump when the larger one ends', () => {
    const first = download('engine:1', 9_000_000, 9_500_000);
    const second = download('engine:2', 100_000, 300_000);
    expect(taskLead([task('run:1', {}), first, second])).toEqual({ progress: 100 / 300, detail: '100 of 300 kB' });
    expect(taskLead([task('run:1', {}), second]).progress).toBeCloseTo(100 / 300, 9);
  });

  it('a download of files says counts: "3 of 12 files", not bytes', () => {
    const files = task('engine:1', { progress: { current: 3, max: 12 }, message: 'Downloading files...' });
    expect(taskLead([task('run:1', {}), files])).toEqual({ progress: 0.25, detail: '3 of 12 files' });
  });

  it('the data source’s own words are the ones read: bytes "Downloading...", files "Downloading files..."', () => {
    const source = readFileSync(resolve(import.meta.dirname, '../../../../core/src/util/data-source.ts'), 'utf8');
    expect(source).toContain("readResponseBody(ctx, 'Downloading...'");
    expect(source).toContain("message: 'Downloading files...', current: done, max: len");
    expect(source).toContain('`${action} ${(loaded / 1024 / 1024).toFixed(2)} MB`');
    expect([
      messageKind('Downloading...'),
      messageKind('Downloading... 1.20 MB'),
      messageKind('Downloading files...'),
    ]).toEqual(['bytes', 'bytes', 'files']);
    expect(messageKind('Parsing...')).toBeUndefined();
  });

  it('the overlay of a task that holds the app shows the same: the bytes beside its label', async () => {
    const reads = slowReads();
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      assets: reads.provider as never,
    });
    const b = statusBridge(plugin, {
      timers: { setTimeout: (fn) => (fn(), 0), clearTimeout: () => undefined },
      busyAfterMs: 0,
    });
    const load = plugin.api.data.loadUrl(
      { url: 'fixture:big.cif', format: 'mmcif' } as never,
      { holds: true } as never,
    );
    await vi.waitFor(
      () => {
        if (!plugin.models.tasks.list.value.some((t) => t.id.startsWith('engine:'))) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    await reads.gate.report(1_000_000, 4_000_000);
    await microtasks();
    expect(b.busy.value).toMatchObject({ label: 'Download file · 1.0 of 4.0 MB', progress: 0.25 });
    reads.gate.release();
    await load;
    b.dispose();
  });
});

describe('the engine’s own names are never shown', () => {
  it('a load’s pill is its run’s label and the detail: no "Update Tree", and the line has no parts; the list names the download', async () => {
    const d = await downloading();
    await d.gate.report(1_200_000, 3_400_000);
    await d.settled();
    const all = d.b.status.tasks.value;
    expect(all.map((t) => t.label)).not.toContain('Update Tree');
    expect(all.find((t) => t.id.startsWith('engine:'))?.label).toBe('Downloading');
    expect(d.b.status.tasks.value.find((t) => t.id.startsWith('run:'))).toMatchObject({ detail: '1.2 of 3.4 MB' });
    const host = document.createElement('div');
    document.body.append(host);
    render(() => <StatusLine status={d.b.status} />, host);
    flush();
    expect(host.textContent).toContain('1.2 of 3.4 MB');
    expect(host.textContent).not.toContain('Update Tree');
    expect(host.querySelector('[data-task]')!.textContent).not.toContain('Downloading 35');
    host.remove();
    await d.finish();
  });

  it('a part with no line of its own is not listed; a part that parses says "Parsing"', () => {
    const task = (id: string, o: object) =>
      ({ id, label: 'Update Tree', cancellable: true, started: 0, ...o }) as never;
    expect(partLabel(task('engine:1', {}), true)).toBeUndefined();
    expect(partLabel(task('engine:1', { message: 'Parsing...' }), true)).toBe('Parsing');
    expect(partLabel(task('engine:1', {}), false)).toBe('Update Tree');
    expect(partLabel(task('task:1', {}), true)).toBe('Update Tree');
  });
});

describe('a long pill keeps clear of the canvas’s bottom middle', () => {
  it('the stage reserves `viewerSpec.bottomRow.reservePx` (160) at the bottom centre, and the pill’s words do not shrink', async () => {
    plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
    const m = await mountViewer(plugin);
    try {
      const stage = m.el.querySelector<HTMLElement>('[style*="--msui-stage-reserve"]')!;
      expect(stage.style.getPropertyValue('--msui-stage-reserve')).toBe('160px');
      expect(DefaultStructViewerSpec().bottomRow).toEqual({ reservePx: 160 });
    } finally {
      await m.close();
    }
    // the same plugin, a second viewer (the first plugin was left undisposed when made again here)
    const wide = await mountViewer(plugin, { ...DefaultStructViewerSpec(), bottomRow: { reservePx: 240 } });
    try {
      expect(
        wide.el
          .querySelector<HTMLElement>('[style*="--msui-stage-reserve"]')!
          .style.getPropertyValue('--msui-stage-reserve'),
      ).toBe('240px');
    } finally {
      await wide.close();
    }
  });
});

describe('the label and the words', () => {
  it('an unsized download says its size alone beside the label ("Download structure · 1.20 MB"), never the verb twice; none before a size', () => {
    const task = (id: string, o: object) => ({ id, label: id, cancellable: true, started: 0, ...o }) as never;
    const unsized = (message: string) => task('engine:1', { progress: 'indeterminate', message });
    expect(taskLead([task('run:1', {}), unsized('Downloading... 25.89 MB')])).toEqual({ detail: '25.89 MB' });
    expect(taskLead([task('run:1', {}), unsized('Downloading...')])).toEqual({});
  });
});
