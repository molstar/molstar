// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { Sequence, type StructSequenceModel } from '@molstar/struct-plugin/default';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { createMVSBuilder } from '@molstar/mvs-builder/tree/mvs/mvs-builder';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createMount, MolViewSpec } from '../mount.js';
import { mountSequence } from '../mount-sequence.js';

const Cif = readFileSync(join(import.meta.dirname, '../../../../../data/examples/1crn.cif'), 'utf8');
const Here = `data:text/plain;base64,${Buffer.from(Cif).toString('base64')}`;
/** A document of one structure; `url` of none: one that does not load. */
function scene(url = Here) {
  const b = createMVSBuilder();
  b.download({ url }).parse({ format: 'mmcif' }).modelStructure().component({ selector: 'polymer' }).representation();
  return b;
}
const Empty = { kind: 'single', root: { kind: 'root' }, metadata: { version: '1', timestamp: '' } } as never;
const canvasHost = () => standInCanvasHost().host as never;
let picture: HTMLElement;
let letters: HTMLElement;
beforeEach(() => {
  picture = document.body.appendChild(document.createElement('div'));
  letters = document.body.appendChild(document.createElement('div'));
});
afterEach(() => document.body.replaceChildren());

describe('mountSequence', () => {
  const mount = createMount([MolViewSpec], { features: [Sequence], canvasHost });

  it('of a view: there while the view shows a sequence, gone from an emptied one, there again', async () => {
    const view = mount(picture, scene());
    const s = mountSequence(letters, view as never);
    expect(await s.ready).toEqual({ ok: true, issues: [] });
    expect(letters.childElementCount).toBeGreaterThan(0);
    await view.update(Empty);
    await (await view.plugin)!.settle();
    await vi.waitFor(() => expect(letters.childElementCount).toBe(0));
    await view.update(scene());
    await vi.waitFor(() => expect(letters.childElementCount).toBeGreaterThan(0));
    await view.dispose();
  }, 60_000);

  it('of a view shown long before: nothing of it is made until then, and it follows from there on', async () => {
    const view = mount(picture, scene());
    await view.ready;
    const plugin = (await view.plugin)!;
    await plugin.settle();
    const { sequence } = plugin.models as unknown as { sequence: StructSequenceModel };
    expect([sequence.current, sequence.asked.value, sequence.coming.value]).toEqual([undefined, undefined, undefined]);
    expect(await mountSequence(letters, view as never).ready).toEqual({ ok: true, issues: [] });
    const first = sequence.structure.value;
    expect(first).toBeDefined();
    await view.update(Empty);
    await view.update(scene());
    await vi.waitFor(() => expect(sequence.structure.value).toBeDefined());
    await view.dispose();
  }, 60_000);

  it('of a view that shows none: said, with what the view said of it', async () => {
    const none = mount(picture, Empty);
    const { ok, issues } = await mountSequence(letters, none as never).ready;
    expect(ok).toBe(false);
    expect(issues.map((i) => i.code)).toEqual(['struct.mount.no-sequence-shown']);
    await none.dispose();
    const failed = mount(picture, scene('data:text/plain;base64,bm90aGluZw=='));
    const said = await mountSequence(letters, failed as never).ready;
    expect(said.ok).toBe(false);
    expect(said.issues.length).toBeGreaterThan(1);
    expect(said.issues[0]).toEqual((await failed.ready).issues[0]);
    // (a later scene has one: it comes)
    await failed.update(scene());
    await vi.waitFor(() => expect(letters.childElementCount).toBeGreaterThan(0));
    await failed.dispose();
  }, 60_000);

  it('a second one of a view is refused, until the first is disposed', async () => {
    const view = mount(picture, scene());
    const other = document.body.appendChild(document.createElement('div'));
    const first = mountSequence(letters, view as never);
    expect(() => mountSequence(other, view as never)).toThrow(/another element.*dispose\(\).*second view/);
    expect(() => mountSequence(letters, view as never)).toThrow(/a sequence in this element/);
    first.dispose();
    const second = mountSequence(other, view as never);
    expect((await second.ready).ok).toBe(true);
    await view.dispose();
  }, 60_000);

  it('an element with a sequence, or a scene, in it is refused, until that is disposed', async () => {
    const own = mountSequence(letters, 'MPNF');
    expect(() => mountSequence(letters, 'MPNF')).toThrow(/update\(.*dispose\(\)/);
    const view = mount(picture, Empty);
    expect(() => mountSequence(letters, view as never)).toThrow('dispose()');
    expect(() => mountSequence(picture, 'MPNF')).toThrow('element of its own');
    // (and the other way round)
    expect(() => mount(letters, Empty)).toThrow(/a sequence in this element.*element of its own/);
    expect(letters.childElementCount).toBe(0);
    own.dispose();
    await mount(letters, Empty).dispose();
    mountSequence(letters, view as never).dispose();
    mountSequence(letters, 'MPNF').dispose();
    await view.dispose();
  }, 60_000);

  it('of a view: ends with it; an update is the view’s', async () => {
    const view = mount(picture, scene());
    const s = mountSequence(letters, view as never);
    expect(await s.ready).toEqual({ ok: true, issues: [] });
    expect(letters.childElementCount).toBeGreaterThan(0);
    expect(() => s.update('MPNF')).toThrow('view.update');
    await view.dispose();
    expect(letters.childElementCount).toBe(0);
    s.dispose();
    expect((await mountSequence(letters, view as never).ready).issues[0].code).toBe('struct.mount.disposed');
  }, 30_000);

  it('of a view whose mount has no Sequence: says how to make one that has', async () => {
    const view = createMount([MolViewSpec], { canvasHost })(picture, Empty);
    const { ok, issues } = await mountSequence(letters, view as never).ready;
    expect(ok).toBe(false);
    expect(issues[0].message).toMatch(/features: \[Sequence\].*import \{ Sequence \}/);
    await view.dispose();
  }, 30_000);

  it('refuses a part and any other object at the call, with the line to write', () => {
    for (const what of [{ kind: 'structure' }, { kind: 'whatever' }, {}, [], undefined, 5])
      expect(() => mountSequence(letters, what as never)).toThrow(/mountSequence\(element, mount\('app', /);
    expect(letters.childElementCount).toBe(0);
  });

  it('refuses an entry’s id at the call, naming both ways', () => {
    expect(() => mountSequence(letters, '1cbs')).toThrow(/structure\('1cbs'\).*letters alone/);
    expect(() => mountSequence('nowhere', 'MPNF')).toThrow('nowhere');
  });
});
