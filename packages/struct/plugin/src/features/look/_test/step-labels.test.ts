/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Look } from '../index.js';

// A step's label says what was done to what (plugin › History, Step labels): one test per kind of step that names a
// target and a theme or a style; the row's target is in the label (no repeat beside it).

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

/** The latest step: its label and target. */
const latest = () => {
  const s = p.models.history.steps.value[0];
  return { label: s.label, target: s.target };
};

describe('step labels (plugin › History, Step labels)', () => {
  it('representation.color-by: "Color all by secondary structure"', async () => {
    expect((await p.run('representation.color-by', { target: 'all', theme: 'secondary-structure' })).changed).toBe(
      true,
    );
    expect(latest()).toEqual({ label: 'Color all by secondary structure', target: undefined });
    await p.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
    expect(latest().label).toBe('Color polymer by chain ID');
  });

  it('representation.set: "Show ligand as spacefill", "Show polymer as ball & stick"', async () => {
    expect((await p.run('representation.set', { target: 'ligand', type: 'spacefill' })).changed).toBe(true);
    expect(latest()).toEqual({ label: 'Show ligand as spacefill', target: undefined });
    await p.run('representation.set', { target: 'polymer', type: 'ball-and-stick' });
    expect(latest().label).toBe('Show polymer as ball & stick');
  });

  it('representation.color: "Color ligand red"', async () => {
    expect((await p.run('representation.color', { target: 'ligand', color: 'red' })).changed).toBe(true);
    expect(latest()).toEqual({ label: 'Color ligand red', target: undefined });
  });

  it('representation.add-layer: "Add transparency layer to water", "Add emissive layer to ligand"', async () => {
    expect(
      (await p.run('representation.add-layer', { target: 'water', kind: 'transparency', value: 0.5 })).changed,
    ).toBe(true);
    expect(latest()).toEqual({ label: 'Add transparency layer to water', target: undefined });
    await p.run('representation.add-layer', { target: 'ligand', kind: 'emissive', value: 0.5 });
    expect(latest().label).toBe('Add emissive layer to ligand');
  });

  it('a cleared layer reads as clearing: "Clear transparency on water", "Clear color on ligand"', async () => {
    await p.run('representation.add-layer', { target: 'water', kind: 'transparency', value: 0.5 });
    const r = await p.run('representation.add-layer', { target: 'water', kind: 'transparency', value: 'clear' });
    expect(r.changed).toBe(true);
    expect(latest().label).toBe('Clear transparency on water');
    await p.run('representation.color', { target: 'ligand', color: 'red' });
    await p.run('representation.color', { target: 'ligand', color: 'clear' });
    expect(latest().label).toBe('Clear color on ligand');
  });

  it('structure.apply-preset with a target says what to; without, the preset’s own step', async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    expect(latest().label).toBe('Preset: Polymer and ligand');
    const structure = p.models.scene.current.value[0];
    await p.run('structure.apply-preset', { preset: 'polymer-cartoon', mode: 'replace', target: `@${structure}` });
    // a node named by its label, never its ref
    const label = p.models.scene.get(structure)!.label;
    expect(latest()).toEqual({ label: `Apply polymer cartoon to ${label}`, target: undefined });
    expect(latest().label).not.toContain('@');
    const polymer = p.models.scene.children(structure, 'components').value[0];
    await p.run('representation.color-by', { target: { select: { node: polymer.id } }, theme: 'secondary-structure' });
    expect(latest().label).toBe(`Color ${polymer.label} by secondary structure`);
  });
});
