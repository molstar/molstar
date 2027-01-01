/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/parts-extension/parts`: the parts and what makes a scene of them, with no `mount`: for one's own
// `createMount([Parts, …])`. The parts themselves are in the page's start; what shows them comes with the first scene.

import type { Scene, SceneHost, SceneSpec } from '@molstar/struct-plugin/mvs';
import type { View } from '@molstar/struct-viewer/mount';
import { isOfParts, notAPart, type Part, refuse } from './parts.js';
import type { MvsOfParts } from './scene/to-mvs.js';

export {
  type AddedWord,
  angle,
  type Around,
  background,
  color,
  definePart,
  dihedral,
  distance,
  focus,
  type FocusOptions,
  type HowSuperposed,
  label,
  tooltip,
  type LabelOptions,
  type Made,
  type MeasureOptions,
  type MolQL,
  type Part,
  type PartColor,
  type PartContext,
  type PartDefinition,
  type PartNode,
  type Place,
  type PlaceComponent,
  type RepresentationType,
  rotate,
  show,
  type ShowOptions,
  spin,
  type SpinOptions,
  structure,
  type StructureInfo,
  type StructureSource,
  superpose,
  type Superposed,
  transform,
  type TransformParams,
  translate,
  type Where,
  words,
} from './parts.js';
export type { MvsOfParts } from './scene/to-mvs.js';

/** Parts as a page's scene, for one's own `createMount([Parts, …])`. */
export const Parts: SceneSpec<Part> = {
  id: 'parts',
  // (one part is enough to be asked: what is wrong among the others is then said in the parts' words)
  is: (v): v is Part => isOfParts(v),
  example: "structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'))",
  areas: async () => (await import('./parts-in-words.js')).partsInWords(),
  open(host: SceneHost): Scene<Part> {
    let scene: Promise<Scene<Part>> | undefined;
    let shown: Scene<Part> | undefined;
    return {
      about: (ref) => shown?.about?.(ref),
      get beside() {
        return shown?.beside ?? [];
      },
      async show(values, when) {
        for (const v of values) {
          const why = notAPart(v);
          if (why) throw refuse(why);
        }
        scene ??= import('./scene/scene.js').then((m) => new m.PartsScene(host));
        scene.catch(() => (scene = undefined));
        shown = await scene;
        return shown.show(values, when);
      },
    };
  },
};

/** The picture as MolViewSpec, once it is shown: to keep, to open elsewhere. */
export async function toMVS(view: Pick<View<never>, 'plugin' | 'ready'>): Promise<MvsOfParts> {
  await view.ready;
  const { documentOf } = await import('./scene/to-mvs.js');
  return documentOf(await view.plugin);
}
