/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { BehaviorInfo } from '../../behaviors/types.js';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SavedFile } from '../../session/index.js';
import { sessionCodecs } from '../../session/io.js';
import { sessionFeatures, sessionTestPlugin, treeOf } from '../../session/_test/fixture.js';
import type { StructFeature } from '../../spec.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { surroundingsChunk } from '../../features/focus/surroundings.js';

// The focus's surroundings (plugin › Focus › Surroundings): `focus.behavior.surroundings` on draws the focused part
// and what is around it with the engine's focus representation, off nothing; its params and the focus's options reach
// the representations; its cells are transient (plugin › Engine › Transient cells): no scene node, no step, no
// session. Listed and switched through the generic behavior commands, as Settings does.

const Id = 'focus.behavior.surroundings';
let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sessionTestPlugin({ features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]) });
});
afterAll(() => p.dispose());
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(async () => {
  await p.run('focus.clear').catch(() => undefined);
  await p.run('behavior.reset', { id: Id }).catch(() => undefined);
  await p.run('session.clear', { confirm: true });
  await clearScene(p.engine);
  await p.settle();
});

/** The data tree's focus cells, by tag. */
const focusCells = () => {
  const out: { tag: string; ref: string; params: Record<string, unknown> }[] = [];
  p.engine.state.data.cells.forEach((c, ref) => {
    const tag = c.transform.tags?.find((t) => t.startsWith('structure-focus-'));
    if (tag) out.push({ tag, ref, params: c.transform.params as Record<string, unknown> });
  });
  return out;
};
const tags = () => focusCells().map((c) => c.tag);
const behaviorInfo = async () =>
  (await p.run<readonly BehaviorInfo[]>('behavior.list')).data!.find((b) => b.id === Id)!;
const sceneIds = () => {
  const out: string[] = [];
  const visit = (id: string) => {
    out.push(id);
    for (const g of [undefined, 'components', 'other'])
      for (const c of p.models.scene.children(id, g).value) visit(c.id);
  };
  for (const r of p.models.scene.roots.value) visit(r.id);
  return out;
};

describe('the focus surroundings', () => {
  it('listed through behavior.list: its label, category Focus, on, v5’s params (from the engine)', async () => {
    const b = await behaviorInfo();
    expect(b).toMatchObject({ label: expect.any(String), category: 'Focus', state: 'on', owner: 'focus' });
    expect(b.description).toBeTruthy();
    // the definitions a Settings form draws, generic over every behavior
    const defs = (await p.run<Record<string, { type: string }>>('behavior.params', { id: Id })).data!;
    expect(defs.targetParams.type).toBe('group');
    expect(Object.keys(defs).sort()).toEqual(Object.keys(b.params).sort());
    expect(Object.keys(b.params).sort()).toEqual(
      [
        'animation',
        'clip',
        'excludeTargetFromSurroundings',
        'ignoreHydrogens',
        'ignoreHydrogensVariant',
        'ignoreLight',
        'interior',
        'material',
        'nciParams',
        'surroundingsParams',
        'targetParams',
      ].sort(),
    );
  });

  it('on: a focus draws its target and surroundings; the radius reaches them; nothing of it in Scene', async () => {
    const before = sceneIds();
    await p.run('focus.set', { target: 'ligand', surroundings: 7 });
    await p.settle();
    expect(tags()).toEqual(
      expect.arrayContaining([
        'structure-focus-target-sel',
        'structure-focus-target-repr',
        'structure-focus-surr-sel',
        'structure-focus-surr-repr',
      ]),
    );
    const surr = focusCells().find((c) => c.tag === 'structure-focus-surr-sel')!;
    expect(surr.params.label).toContain('7 Å');
    expect(sceneIds()).toEqual(before);
    expect(p.plugin.issues.value.filter((i) => i.code === 'struct.command.effect')).toEqual([]);
  });

  it('showInteractions draws the interactions (the engine’s Interactions part, pulled in)', async () => {
    await p.run('focus.set', { target: 'ligand', showInteractions: true });
    await p.settle();
    expect(tags()).toContain('structure-focus-surr-nci-repr');
  });

  it('its params reach the representations (behavior.update, as Settings does)', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    const b = await behaviorInfo();
    const target = b.params as { targetParams: { type: { name: string; params: object } } };
    await p.run('behavior.update', {
      id: Id,
      params: {
        ignoreLight: true,
        targetParams: {
          ...target.targetParams,
          type: { ...target.targetParams.type, params: { ...target.targetParams.type.params, sizeFactor: 0.5 } },
        },
      },
    });
    await p.settle();
    const repr = focusCells().find((c) => c.tag === 'structure-focus-target-repr')!;
    const type = (repr.params as { type: { params: { sizeFactor: number; ignoreLight: boolean } } }).type;
    expect(type.params).toMatchObject({ sizeFactor: 0.5, ignoreLight: true });
  });

  it('off (behavior.set-enabled): nothing drawn, the drawing gone; on again draws the focus', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(tags().length).toBeGreaterThan(0);
    await p.run('behavior.set-enabled', { id: Id, on: false });
    await p.settle();
    expect((await behaviorInfo()).state).toBe('off');
    expect(tags()).toEqual([]);
    await p.run('focus.set', { target: 'A:5' });
    await p.settle();
    expect(tags()).toEqual([]);
    await p.run('behavior.set-enabled', { id: Id, on: true });
    await p.settle();
    expect(tags()).toContain('structure-focus-surr-repr');
  });

  it('a step and its undo hold none of it; the focus drawn again after the undo', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    const added = await p.run('component.add', { target: 'A:10-20', label: 'Part', structures: [one.structure] });
    expect(added.changed).toBe(true);
    await p.settle();
    expect(p.models.scene.children(one.structure, 'components').value.some((c) => c.label === 'Part')).toBe(true);
    await p.run('history.undo');
    await p.settle();
    expect(p.models.scene.children(one.structure, 'components').value.some((c) => c.label === 'Part')).toBe(false);
    expect(tags()).toContain('structure-focus-surr-repr');
    // the redo brings the component back, the drawing kept
    await p.run('history.redo');
    await p.settle();
    expect(p.models.scene.children(one.structure, 'components').value.some((c) => c.label === 'Part')).toBe(true);
    expect(tags()).toContain('structure-focus-surr-repr');
  });

  it('a session saved while focused holds no surroundings; focus.keep makes a real component', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    const file = (await p.run<SavedFile>('session.save')).data!;
    const text = sessionCodecs.sexpr.print(await treeOf(file.bytes));
    expect(text).not.toContain('structure-focus');
    expect(text).not.toContain('[Focus]');
    // a story step neither
    await p.run('snapshot.add', {});
    const entries = p.engine.managers.snapshot.state.entries.toArray();
    const transforms = entries.at(-1)!.snapshot.data!.tree.transforms;
    expect(transforms.length).toBeGreaterThan(0);
    expect(transforms.some((t) => t.tags?.some((x) => x.startsWith('structure-focus-')))).toBe(false);
    await p.run('focus.keep');
    await p.settle();
    expect(p.models.scene.children(one.structure, 'components').value.some((c) => c.label === 'Focus')).toBe(true);
  });
});

describe('the focus surroundings, failing and going', () => {
  afterEach(() => surroundingsChunk(undefined));

  it('a failed draw is said and does not stop the drawing: a later focus draws', async () => {
    surroundingsChunk(() => Promise.reject(new Error('chunk gone')));
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(p.plugin.issues.value.at(-1)).toMatchObject({ code: 'struct.focus.surroundings-failed' });
    surroundingsChunk(undefined);
    await p.run('focus.set', { target: 'A:5' });
    await p.settle();
    expect(tags()).toContain('structure-focus-surr-repr');
  });

  it('disposed while its chunk loads: nothing made, the disposal awaits it, nothing after the engine goes', async () => {
    const q = await sessionTestPlugin({
      features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]),
    });
    await load1cbs(q.engine);
    await q.settle();
    let release!: () => void;
    const made: unknown[] = [];
    surroundingsChunk(async () => {
      await new Promise<void>((r) => (release = r));
      const m = await import('../../features/focus/surroundings-engine.js');
      return {
        ...m,
        SurroundingsDrawing: class extends m.SurroundingsDrawing {
          constructor(...a: ConstructorParameters<typeof m.SurroundingsDrawing>) {
            super(...a);
            made.push(this);
          }
        },
      };
    });
    await q.plugin.commands.run('focus.set', { target: 'ligand' });
    const gone = q.dispose();
    release();
    await gone;
    expect(made).toEqual([]);
  });
});
