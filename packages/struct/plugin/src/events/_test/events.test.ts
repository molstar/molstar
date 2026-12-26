/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { filter } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { probeFeature } from '../../_test/behaviors-fixture.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { standInCanvasHost } from '../../testing-canvas.js';
import type { ClickEvent } from '../types.js';

// `plugin.events` and `plugin.on` (plugin › Events): a stream per kind over the registry's delivery, opened with its
// first subscriber; filters; the plugin's log for a throwing subscriber; `dispose` completes every stream.
const made: StructPluginInternals[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});

async function make() {
  const probe = probeFeature();
  const p = (await testStructPlugin({ features: [probe] })) as StructPluginInternals;
  made.push(p);
  return p;
}

const mods = (o: Partial<ClickEvent['modifiers']> = {}) => ({
  shift: false,
  alt: false,
  control: false,
  meta: false,
  ...o,
});

describe('plugin.events', () => {
  it('canvas: attached, resized, context lost and restored from the engine’s own subjects, detached (EC-247)', async () => {
    const p = await make();
    const seen: string[] = [];
    const sub = p.events.canvas.subscribe((e) => seen.push(`${e.kind}:${e.viewId}`));
    const standIn = standInCanvasHost();
    const view = await p.attachCanvas(standIn.host);
    const c = standIn.canvas3d as unknown as { resized: { next(v: number): void } };
    const ctx = standIn.context as unknown as {
      contextLost: { next(v: number): void };
      contextRestored: { next(v: number): void };
    };
    c.resized.next(1);
    ctx.contextLost.next(2);
    ctx.contextRestored.next(3);
    view.dispose();
    await p.settle();
    // after the detach, the engine's subjects are no longer followed
    c.resized.next(4);
    ctx.contextLost.next(5);
    sub.unsubscribe();
    const id = view.id;
    expect(seen).toEqual([
      `attached:${id}`,
      `resized:${id}`,
      `context-lost:${id}`,
      `context-restored:${id}`,
      `detached:${id}`,
    ]);
  });

  it('has a stream for every kind: command, history, log, issue, the pointer and canvas ones, an extension’s', async () => {
    const p = await make();
    for (const kind of [
      'command',
      'history',
      'hover',
      'click',
      'drag',
      'key',
      'issue',
      'log',
      'frame',
      'canvas',
    ] as const)
      expect(typeof p.events[kind].subscribe, kind).toBe('function');
    expect(p.events.hover).toBe(p.events.hover);
    const ext: unknown[] = [];
    p.events.ext.anvil.done.subscribe((e) => ext.push(e));
    p.registry.emit('ext.anvil.done', { n: 1 }, undefined);
    expect(ext).toEqual([{ n: 1 }]);
  });

  it('a command, its log line and an issue each go out as they happen', async () => {
    const p = await make();
    const seen: string[] = [];
    p.events.command.subscribe((e) => seen.push(`command ${e.id} ${e.result.ok}`));
    p.events.log.subscribe((e) => seen.push(`log ${e.text}`));
    p.events.issue.subscribe((e) => seen.push(`issue ${e.code}`));
    await p.commands.run('probe.set', { value: 2 });
    p.log.report({ code: 'struct.engine.error', severity: 'error', message: 'boom' });
    expect(seen).toContain('command probe.set true');
    expect(seen).toContain('log boom');
    expect(seen).toContain('issue struct.engine.error');
  });

  it('nothing is heard and no event is made with no subscriber; the registry hears one while it is open', async () => {
    const p = await make();
    expect(p.registry.wants('click')).toBe(false);
    const sub = p.events.click.pipe(filter((e) => e.surface === 'scene')).subscribe(() => {});
    expect(p.registry.wants('click')).toBe(true);
    expect(p.streams.observers).toBe(1);
    sub.unsubscribe();
    expect(p.registry.wants('click')).toBe(false);
    expect(p.streams.observers).toBe(0);
  });

  it('plugin.on filters by surface, button and modifiers, and returns its unlisten', async () => {
    const p = await make();
    const got: string[] = [];
    const off = p.on('click', (e) => got.push(`${e.surface} ${e.button}`), {
      surface: 'scene',
      button: 0,
      modifiers: { shift: true },
    });
    p.input.gesture({ surface: 'scene', gesture: 'click', modifiers: mods({ shift: true }) });
    p.input.gesture({ surface: 'scene', gesture: 'click', modifiers: mods() });
    p.input.gesture({ surface: 'canvas', gesture: 'click', modifiers: mods({ shift: true }) });
    p.input.gesture({ surface: 'scene', gesture: 'click', modifiers: mods({ shift: true }), button: 2 });
    expect(got).toEqual(['scene 0']);
    off();
    p.input.gesture({ surface: 'scene', gesture: 'click', modifiers: mods({ shift: true }) });
    expect(got).toEqual(['scene 0']);
  });

  it('a subscriber that throws is the plugin’s log, and the others still hear', async () => {
    const p = await make();
    const heard: number[] = [];
    p.events.key.subscribe(() => {
      throw new Error('mine');
    });
    p.on('key', () => heard.push(1));
    p.input.keyInput('x', mods(), 'canvas');
    expect(heard).toEqual([1]);
    expect(p.issues.value.map((i) => i.code)).toContain('struct.behavior.listener-threw');
  });

  it('a throwing `issue` and a throwing `log` subscriber are said once each; the plugin stays up', async () => {
    const p = await make();
    let issues = 0;
    let logs = 0;
    p.events.issue.subscribe(() => {
      issues++;
      throw new Error('issue listener');
    });
    p.events.log.subscribe(() => {
      logs++;
      throw new Error('log listener');
    });
    const seen: string[] = [];
    p.on('issue', (i) => seen.push(i.code));
    const reported = vi.spyOn(p.log, 'report');
    p.log.report({ code: 'struct.engine.error', severity: 'error', message: 'boom' });
    // the occurrence, then one report of each throw; never a report of a report
    expect(issues).toBeLessThanOrEqual(2);
    expect(logs).toBeLessThanOrEqual(3);
    const threw = reported.mock.calls.map(([i]) => i).filter((i) => i.code === 'struct.behavior.listener-threw');
    expect(threw.map((i) => i.message).sort()).toEqual([
      'A listener of issue threw: issue listener',
      'A listener of log threw: log listener',
    ]);
    expect(seen).toContain('struct.engine.error');
    // still up
    expect((await p.commands.run('probe.set', { value: 3 })).ok).toBe(true);
  });

  it('a listener that re-arms itself hears each occurrence once: a delivery reaches the listeners present at its start', async () => {
    const p = await make();
    let heard = 0;
    const arm = () => {
      const off = p.on('key', () => {
        heard++;
        off();
        arm();
      });
    };
    arm();
    p.input.keyInput('x', mods(), 'canvas');
    expect(heard).toBe(1);
    p.input.keyInput('y', mods(), 'canvas');
    expect(heard).toBe(2);
    // one removed during a delivery is not called
    const calls: string[] = [];
    let offB = () => {};
    const offA = p.on('key', () => {
      calls.push('a');
      offB();
    });
    offB = p.on('key', () => calls.push('b'));
    p.input.keyInput('z', mods(), 'canvas');
    expect(calls).toEqual(['a']);
    offA();
  });

  it('an unbound key goes out as a `key` event with its chord and scope', async () => {
    const p = await make();
    const keys: string[] = [];
    p.on('key', (e) => keys.push(`${e.scope}:${e.key}`));
    // mod+Y: no command's key (mod+Z is undo's, plugin › Keys)
    p.input.key({
      key: 'Y',
      code: 'KeyY',
      modifiers: mods({ meta: true }),
      x: 0,
      y: 0,
      pageX: 0,
      pageY: 0,
      preventDefault() {},
    });
    expect(keys).toEqual(['canvas:mod+y']);
    // held: its repeats are no presses (a mode's key would switch at each)
    p.input.key({
      key: 'Y',
      code: 'KeyY',
      modifiers: mods({ meta: true }),
      x: 0,
      y: 0,
      pageX: 0,
      pageY: 0,
      repeat: true,
      preventDefault() {},
    });
    expect(keys).toHaveLength(1);
  });

  it('dispose completes every stream; a subscribe after it completes at once', async () => {
    const p = await make();
    const completed: string[] = [];
    p.events.hover.subscribe({ complete: () => completed.push('hover') });
    p.events.command.subscribe({ next: () => {}, complete: () => completed.push('command') });
    await p.dispose();
    expect(completed.sort()).toEqual(['command', 'hover']);
    expect(p.streams.observers).toBe(0);
    let late = false;
    p.events.log.subscribe({ complete: () => (late = true) });
    expect(late).toBe(true);
  });
});
