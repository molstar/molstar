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
import { StateSelection } from '@molstar/core/state';
import { StructureFocusRepresentation } from '@molstar/engine/behavior/dynamic/selection/structure-focus-representation';
import { PluginSpec } from '@molstar/engine/spec';
import { Interactions } from '@molstar/engine/behavior/dynamic/custom-props/computed/interactions';
import { surroundingsChunk } from '../../features/focus/surroundings.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';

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
/** The drawing's engine behaviors (its own refs). */
const drawn = (q: SceneTestPlugin) =>
  ['struct-focus-interactions', 'struct-focus-surroundings'].filter((r) => q.engine.state.behaviors.cells.has(r));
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

  it('a target in several structures focuses each, its surroundings in each; a later focus in one empties the other (EC-72)', async () => {
    const two = await load1cbs(p.engine, '1cbs-2');
    await p.settle();
    /** The structures whose focus target selection holds atoms. */
    const targetsIn = () =>
      focusCells()
        .filter((c) => c.tag === 'structure-focus-target-sel')
        .filter((c) => (c.params.bundle as { elements: unknown[] }).elements.length > 0)
        .map((c) => p.engine.state.data.cells.get(c.ref)!.transform.parent)
        .sort();
    const r = await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(r.message).toBe('Focused in 2 structures');
    expect(p.models.focus.structures.value).toHaveLength(2);
    expect(p.engine.managers.structure.focus.current?.more).toHaveLength(1);
    expect(targetsIn()).toEqual([one.structure, two.structure].sort());
    expect(p.models.focus.current.value?.label).toMatch(/; /);
    // focused in one: the other's selection emptied (a stale structure's focus is not left drawn)
    await p.run('focus.set', { target: { structures: [one.structure], select: { keyword: 'ligand' } } });
    await p.settle();
    expect(p.models.focus.structures.value).toEqual([one.structure]);
    expect(targetsIn()).toEqual([one.structure]);
  });

  it('nothing registered before a focus asks: no engine behavior, no label provider on the hover path', async () => {
    // a fresh plugin: the shared one has focused before
    const q = await sessionTestPlugin({
      features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]),
    });
    try {
      await load1cbs(q.engine);
      await q.settle();
      expect((await q.run<readonly BehaviorInfo[]>('behavior.list')).data!.find((b) => b.id === Id)!.state).toBe('on');
      expect(drawn(q)).toEqual([]);
      // the engine labels every highlight once it has a provider (plugin › Performance)
      expect(q.engine.managers.lociLabels.providers).toEqual([]);
      await q.run('focus.set', { target: 'ligand' });
      await q.settle();
      expect(drawn(q)).toEqual(['struct-focus-interactions', 'struct-focus-surroundings']);
      expect(q.engine.managers.lociLabels.providers.length).toBe(1);
    } finally {
      await q.dispose();
    }
  });

  it('registered while a focus exists: a clear takes it down, a quick clear then focus draws again', async () => {
    const q = await sessionTestPlugin({
      features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]),
    });
    const qTags = () => {
      const out: string[] = [];
      q.engine.state.data.cells.forEach((c) => {
        const tag = c.transform.tags?.find((t) => t.startsWith('structure-focus-'));
        if (tag) out.push(tag);
      });
      return out;
    };
    try {
      await load1cbs(q.engine);
      await q.settle();
      await q.run('focus.set', { target: 'ligand' });
      await q.settle();
      expect(drawn(q)).toEqual(['struct-focus-interactions', 'struct-focus-surroundings']);
      await q.run('focus.clear');
      await q.settle();
      expect(drawn(q)).toEqual([]);
      expect(q.engine.managers.lociLabels.providers).toEqual([]);
      expect(qTags()).toEqual([]);
      // a clear and a focus at once: the queued take-down, then the drawing, the first draw kept
      await q.run('focus.set', { target: 'ligand' });
      await q.settle();
      await q.run('focus.clear');
      await q.run('focus.set', { target: 'A:5' });
      await q.settle();
      expect(drawn(q)).toEqual(['struct-focus-interactions', 'struct-focus-surroundings']);
      expect(qTags()).toContain('structure-focus-surr-repr');
      expect(q.engine.managers.lociLabels.providers.length).toBe(1);
    } finally {
      await q.dispose();
    }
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

  it('an undo brings back no drawing: a step taken while drawn, undone after Turn off, draws nothing', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    await p.run('component.add', { target: 'A:10-20', label: 'Part', structures: [one.structure] });
    await p.settle();
    await p.run('behavior.set-enabled', { id: Id, on: false });
    await p.settle();
    expect(tags()).toEqual([]);
    await p.run('history.undo');
    await p.settle();
    expect(tags()).toEqual([]);
  });

  it('the State tree hides the drawing', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(tags().length).toBeGreaterThan(0);
    const nodes = (await p.run<{ nodes: readonly { tags: readonly string[] }[] }>('state.get')).data!.nodes;
    expect(nodes.some((n) => n.tags.some((t) => t.startsWith('structure-focus-')))).toBe(false);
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

describe('the focus surroundings in story steps', () => {
  const step = async () =>
    (await p.run<{ key: string }>('snapshot.add', { include: ['data', 'behaviors', 'scene'] })).data!.key;
  const engineBehavior = () => p.engine.state.behaviors.cells.has('struct-focus-surroundings');

  it('a step holds none of its behaviors; applied after Turn off, it draws nothing', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    const key = await step();
    const saved = p.engine.managers.snapshot.state.entries.toArray().at(-1)!.snapshot.behaviour!.tree.transforms;
    expect(saved.some((t) => t.ref === 'struct-focus-surroundings')).toBe(false);
    await p.run('behavior.set-enabled', { id: Id, on: false });
    await p.settle();
    await p.run('snapshot.apply', { key });
    await p.settle();
    expect(engineBehavior()).toBe(false);
    expect(tags()).toEqual([]);
  });

  it('a step taken while off, applied with it on, ends the focus; the next one is drawn', async () => {
    await p.run('behavior.set-enabled', { id: Id, on: false });
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    const key = await step();
    await p.run('behavior.set-enabled', { id: Id, on: true });
    await p.settle();
    expect(tags()).toContain('structure-focus-surr-repr');
    await p.run('snapshot.apply', { key });
    await p.settle();
    expect(p.models.focus.current.value).toBeUndefined();
    expect(tags()).toEqual([]);
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(engineBehavior()).toBe(true);
    expect(tags()).toContain('structure-focus-surr-repr');
    // a step with the drawing on: the same
    await p.run('snapshot.apply', { key: await step() });
    await p.settle();
    expect(tags()).toEqual([]);
    await p.run('focus.set', { target: 'A:10' });
    await p.settle();
    expect(tags()).toContain('structure-focus-surr-repr');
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

  it('its chunk failing to load: the plugin is made, the behavior listed failed with the reason', async () => {
    surroundingsChunk(() => Promise.reject(new Error('chunk gone')));
    const q = await sessionTestPlugin({
      features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]),
    });
    try {
      await q.settle();
      const b = q.plugin.behaviors.list().find((x) => x.id === Id);
      expect(b).toMatchObject({ state: 'failed', issue: { code: 'struct.behavior.params-failed' } });
    } finally {
      await q.dispose();
    }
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

describe('the focus surroundings beside an engine focus representation of its own', () => {
  it('stands aside: the other one draws, Turn off removes none of its cells', async () => {
    const own: StructFeature = {
      id: 'focus-look',
      title: 'An extension’s focus look',
      engine: {
        behaviors: [PluginSpec.Behavior(StructureFocusRepresentation, { components: ['target', 'surroundings'] })],
      },
    };
    const q = await sessionTestPlugin({
      features: [...sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]), own],
    });
    try {
      await load1cbs(q.engine);
      await q.settle();
      await q.run('focus.set', { target: 'ligand' });
      await q.settle();
      const theirs = () =>
        q.engine.state.data.select(StateSelection.Generators.root.subtree().withTag('structure-focus-surr-repr'))
          .length;
      expect(theirs()).toBe(1);
      expect(q.engine.state.behaviors.cells.has('struct-focus-surroundings')).toBe(false);
      await q.run('behavior.set-enabled', { id: Id, on: false });
      await q.settle();
      expect(theirs()).toBe(1);
    } finally {
      await q.dispose();
    }
  });
});

describe("the focus's defaults are v5's", () => {
  it("the radius, the interactions on, the Interactions part's tooltip: as v5's param definitions", async () => {
    const v5 = StructureFocusRepresentation.definition.params!(undefined, p.engine) as Record<
      string,
      { defaultValue: unknown; min?: number; max?: number; step?: number }
    >;
    const ours = p.command('focus.set')!.params!({} as never, {} as never) as Record<
      string,
      { defaultValue: unknown; min?: number; max?: number; step?: number; isOptional?: boolean }
    >;
    const { min, max, step, defaultValue } = v5.expandRadius;
    expect(ours.surroundings).toMatchObject({ min, max, step, defaultValue });
    expect(v5.components.defaultValue).toContain('interactions');
    expect(ours.showInteractions.defaultValue).toBe(true);
    await p.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(p.models.focus.current.value?.options.showInteractions).toBe(true);
    expect(tags()).toContain('structure-focus-surr-nci-repr');
    const tooltip = (Interactions.definition.params!(undefined, p.engine) as { showTooltip: { defaultValue: boolean } })
      .showTooltip.defaultValue;
    const cell = [...p.engine.state.behaviors.cells.values()].find((c) => c.transform.transformer === Interactions)!;
    expect((cell.transform.params as { showTooltip: boolean }).showTooltip).toBe(tooltip);
  });
});

describe("the surroundings' defaults pass their own check", () => {
  /** The behavior's defaults and its resolved params, each checked against `behavior.params`' definitions. */
  async function problems(q: SceneTestPlugin) {
    const defs = (await q.run<PD.Params>('behavior.params', { id: Id })).data!;
    const info = (await q.run<readonly BehaviorInfo[]>('behavior.list')).data!.find((b) => b.id === Id)!;
    return {
      type: (PD.getDefaultValues(defs) as { nciParams: { type: { name: string } } }).nciParams.type.name,
      defaults: checkArgs(paramFields(defs), PD.getDefaultValues(defs)),
      resolved: checkArgs(paramFields(defs), info.params),
    };
  }

  it('without the Interactions part: the interactions type is a valid default', async () => {
    const q = await sessionTestPlugin({
      features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]),
    });
    try {
      expect(q.engine.state.hasBehavior(Interactions)).toBe(false);
      expect(await problems(q)).toEqual({ type: 'interactions', defaults: undefined, resolved: undefined });
    } finally {
      await q.dispose();
    }
  });

  it('with the Interactions part composed: the same, and its removal leaves the option', async () => {
    const own: StructFeature = {
      id: 'interactions-part',
      title: 'The Interactions part',
      engine: { behaviors: [PluginSpec.Behavior(Interactions)] },
    };
    const q = await sessionTestPlugin({
      features: [...sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]), own],
    });
    try {
      expect(q.engine.state.hasBehavior(Interactions)).toBe(true);
      expect(await problems(q)).toEqual({ type: 'interactions', defaults: undefined, resolved: undefined });
      const b = q.engine.state.behaviors.build();
      for (const c of q.engine.state.behaviors.cells.values())
        if (c.transform.transformer === Interactions) b.delete(c.transform.ref);
      await q.engine.runTask(q.engine.state.behaviors.updateTree(b));
      expect(q.engine.representation.structure.registry.has('interactions' as never)).toBe(true);
      expect(await problems(q)).toEqual({ type: 'interactions', defaults: undefined, resolved: undefined });
    } finally {
      await q.dispose();
    }
  });
});
