/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The typed API's probes (plugin › Commands › Typed): checked by `tsc -b` (the package's `files`), never run. Each
// `@ts-expect-error` line must not compile: a probe whose line compiles fails the type check, so a typed path that
// stopped narrowing is caught. Every lane that adds typed commands or API paths adds its probes here.

import type { StructCommand } from '../commands/types.js';
import type { StructPlugin } from '../plugin.js';

export async function probes(plugin: StructPlugin) {
  // Results are typed by id.
  const undone = await plugin.commands.run('history.undo');
  if (undone.ok) {
    const step: number | undefined = undone.value?.step;
    // @ts-expect-error: `history.undo` returns `{ step }`, nothing else
    undone.value?.label;
    void step;
  }

  // Required args are required; their types are checked; an unknown key is refused.
  // @ts-expect-error: `history.go` needs its `step`
  await plugin.commands.run('history.go');
  // @ts-expect-error: `step` is a number
  await plugin.commands.run('history.go', { step: 'last' });
  // @ts-expect-error: no `stp` in `history.go`'s args
  await plugin.commands.run('history.go', { stp: 1 });
  // A command without required args takes none.
  await plugin.commands.run('history.redo');

  // A dry run's value is the dry run's, not the result's.
  const dry = await plugin.commands.run('history.undo', {}, { dryRun: true });
  if (dry.ok) {
    void dry.value?.added;
    // @ts-expect-error: a dry run answers a `SceneDiff`, not the run's result
    void dry.value?.step;
  }

  // An extension's id runs untyped.
  const ext = await plugin.commands.run('anvil.add-membrane', { any: 'thing' });
  if (ext.ok) void (ext.value as { anything?: unknown })?.anything;

  // `plugin.api` is generated from the table: areas, camel-cased verbs, the same args and results.
  const moved = await plugin.api.history.go({ step: 1 });
  if (moved.ok) void moved.value?.step;
  await plugin.api.history.undo();
  // @ts-expect-error: `api.history.go` needs its args
  await plugin.api.history.go();
  // @ts-expect-error: `step` is a number
  await plugin.api.history.go({ step: '1' });
  // @ts-expect-error: no such area
  void plugin.api.nothing;
  // @ts-expect-error: no such helper in the area
  void plugin.api.history.forget;

  // Origins are Struct*'s.
  await plugin.commands.run('history.undo', {}, { origin: 'link' });
  // @ts-expect-error: not an origin
  await plugin.commands.run('history.undo', {}, { origin: 'somewhere' });

  // The scene's commands (plugin › Scene): their args and results typed.
  // @ts-expect-error: `scene.set-visibility` needs `visible`
  await plugin.commands.run('scene.set-visibility', { node: 'x' });
  // @ts-expect-error: `component.add` needs its target
  await plugin.api.component.add({ label: 'x' });
  // @ts-expect-error: a model is an index
  await plugin.api.structure.setModel({ structure: 's', model: '1' });
  // @ts-expect-error: a projection is perspective or orthographic
  await plugin.api.camera.setProjection({ projection: 'fisheye' });
  // @ts-expect-error: `representation.update` needs its path
  await plugin.api.representation.update({ ref: 'r', value: 1 });
  const added = await plugin.api.component.add({ target: 'ligand' });
  if (added.ok) void added.value?.ref;
  const described = await plugin.commands.run('scene.describe');
  if (described.ok) void described.value?.length;
  // The models are typed: the scene's nodes.
  void plugin.models.scene.roots.value[0]?.kind;

  // The looks' commands (plugin › Presets, plugin › Themes): their args and results typed.
  // @ts-expect-error: `structure.apply-preset` needs its preset
  await plugin.api.structure.applyPreset({ mode: 'replace' });
  // @ts-expect-error: a mode is keep-mine, replace or add
  await plugin.api.structure.applyPreset({ preset: 'auto', mode: 'merge' });
  const applied = await plugin.api.structure.applyPreset({ preset: 'auto' });
  if (applied.ok) void applied.value?.nodes.length;
  // @ts-expect-error: a style layer kind is color, transparency, emissive, substance or clipping (no size)
  await plugin.api.representation.addLayer({ target: 'ligand', kind: 'size', value: 1 });
  // @ts-expect-error: `representation.color` needs its color
  await plugin.api.representation.color({ target: 'ligand' });
  const colored = await plugin.api.representation.color({ target: 'ligand', color: '#ff8800' });
  if (colored.ok) void colored.value?.ref;
  // @ts-expect-error: `look.set` takes values by the look's names
  await plugin.api.look.set({ values: { visualQuality: 'high' } });
  const look = await plugin.api.look.get();
  if (look.ok) void look.value?.quality;
  // @ts-expect-error: `preset.save-current` needs a title
  await plugin.api.preset.saveCurrent({ target: 'all' });
  // The models are typed: presets, themes, looks.
  void plugin.models.presets.catalog.value[0]?.wrapped;
  void plugin.models.looks.palette.value;

  // A group's scope runs typed too.
  await plugin.commands.group('Two', async ({ run }) => {
    // @ts-expect-error: `history.go` needs its `step` inside a group too
    await run('history.go');
    return 1;
  });

  // The engine is never on the public type.
  // @ts-expect-error: the engine is private
  void plugin.engine;
}

// A command declares its effect.
// @ts-expect-error: `effect` is required
export const noEffect: StructCommand = { id: 'x.y', title: 'Y', category: 'X', run: async () => ({}) };

// A command's typed args reach its `run`.
export const typed: StructCommand<{ step: number }, { step: number }> = {
  id: 'x.z',
  title: 'Z',
  category: 'X',
  effect: 'commit',
  // @ts-expect-error: `step` is a number, not a string
  run: async ({ step }: { step: string }) => ({ data: { step: Number(step) } }),
};
