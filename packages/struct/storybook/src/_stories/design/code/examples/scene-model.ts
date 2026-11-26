/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the scene-model design's code mocks: a host's structure list over the scene model, a component from a query, an
// assembly switch, an extension's scene kind, a property on demand. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { type StructPlugin } from '@molstar/struct-plugin';
import { type SceneKind } from '@molstar/struct-plugin/models/scene-types';

declare function render(rows: readonly { id: string; label: string; visible: boolean }[]): void;

export async function exampleSceneModel(plugin: StructPlugin) {
  // A host's own structure list over the headless scene model.
  plugin.models.scene.roots.subscribe((roots) =>
    render(roots.filter((n) => n.kind === 'structure').map((s) => ({ id: s.id, label: s.label, visible: s.visible }))),
  );
  await plugin.commands.run('scene.set-visibility', { node: '1cbs-structure', visible: false });

  // A component from a query; the same again changes nothing.
  const r = await plugin.commands.run('component.add', { target: 'resn REA', label: 'Retinoic acid' });
  // Switch to an assembly: components re-resolve, looks stay; one undo step.
  await plugin.commands.run('structure.set-assembly', { structure: '1cbs-structure', assembly: '1' });

  // A property, on demand.
  await plugin.models.properties.ensure('1cbs-structure', 'secondary-structure');
  return r;
}

// An extension's scene kind.
export const MembraneKind: SceneKind = {
  kind: 'ext:membrane',
  group: 'other',
  match: (c) => c.transformer === 'anvil:membrane',
  parent: (c) => c.structureRef,
  label: () => 'Membrane',
};
