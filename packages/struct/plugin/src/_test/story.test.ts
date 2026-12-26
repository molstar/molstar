/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { standInCanvasHost } from '../features/canvas/_test/stand-in.js';
import { atomLoci, click, hover } from '../features/hover/_test/pointer-fixture.js';
import { readLink } from '../features/snapshots/links.js';
import { load1cbs } from '../models/_test/scene-fixture.js';
import type { StructPluginInternals } from '../plugin.js';
import { StoryPluginSpec } from '../story.js';
import { testStructPlugin } from '../testing.js';

// What tells a story, and nothing of a viewer (plugin › Composition, A story).

let p: StructPluginInternals;
let structure: Structure;
beforeAll(async () => {
  p = (await testStructPlugin({ ...StoryPluginSpec(), replace: true })) as StructPluginInternals;
  await p.attachCanvas(standInCanvasHost().host);
  const loaded = await load1cbs(p.host.engine);
  await p.settle();
  structure = p.host.engine.state.data.cells.get(loaded.structure)!.obj!.data as Structure;
});
afterAll(() => p.dispose());

describe('the composition of a story', () => {
  it('is these features and these areas of commands: one more is a decision', () => {
    expect(
      StoryPluginSpec()
        .features.map((f) => f.id)
        .join(' '),
    ).toBe(
      'core security settings data scene structure component representation canvas camera export session look data-loads hover snapshots mvs',
    );
    const areas = new Set(p.commands.commands.value.map((c) => c.id.split('.')[0]));
    expect([...areas].sort().join(' ')).toBe(
      'annotation behavior camera canvas component contents data export highlight history hover look preset representation scene session settings snapshot storage structure',
    );
  });

  it('a click on an atom changes nothing: no cell, no camera, no step to undo; nor does a double click', async () => {
    const { engine } = p.host;
    const tree = () => JSON.stringify(engine.state.data.tree.transforms.toArray().map(([ref, t]) => [ref, t.version]));
    const camera = () => JSON.stringify(engine.canvas3d!.camera.getSettledSnapshot());
    const before = [tree(), camera(), p.models.history.steps.value.length];
    const now = () => [tree(), camera(), p.models.history.steps.value.length];
    const said: (string | undefined)[] = [];
    const off = p.on('click', (e) => void said.push(e.command));
    click(engine, atomLoci(structure, 30));
    await p.settle();
    expect(now()).toEqual(before);
    click(engine, atomLoci(structure, 30));
    click(engine, atomLoci(structure, 30));
    await p.settle();
    expect(now()).toEqual(before);
    // the background too
    click(engine, undefined);
    await p.settle();
    expect(now()).toEqual(before);
    expect(said.length).toBeGreaterThan(0);
    expect(said.filter(Boolean)).toEqual([]);
    off();
  });

  it('the pointer says what is under it', async () => {
    hover(p.host.engine, {
      current: { loci: atomLoci(structure, 30) },
      buttons: 0,
      button: 0,
      modifiers: ModifiersKeys.None,
    });
    await p.settle();
    expect(p.models.hover.current.value?.lines.length).toBeGreaterThan(0);
  });

  it('a link to a place moves the camera there; one that needs what is not here says why', () => {
    const ctx = { commands: p.commands } as never;
    expect(readLink('!focus-refs=a', ctx)).toMatchObject({
      kind: 'command',
      events: { click: [{ id: 'camera.frame' }] },
    });
    expect(readLink('!cmd=selection.clear', ctx)).toMatchObject({
      kind: 'blocked',
      reason: 'runs `selection.clear`: no such command',
    });
  });
});
