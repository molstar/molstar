/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { StateTransform } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import type { PluginContext } from '@molstar/engine/context';
import { type ParticleLayer, type ParticleLayersSpec, setParticleLayers } from './particle-layers.js';

// A particle list's molecules in more detail the nearer they are: a surface, then a cartoon, and ball & stick over the
// cartoon up close; the list's color for all of it, the elements' in ball & stick.

/** The size on screen (Å a pixel covers) at `distance` (Å) of a 45° field of view on a canvas 1000 pixels high */
const toScreen = (distance: number) => VisualBands.toScreen(distance, Math.PI / 4, 1000);

/** The share of each switch the layers and the colors fade over */
const Overlap = 0.4;

export const ParticleDetailParams = {
  surface: PD.Select(
    'gaussian-surface',
    PD.arrayToOptions(['gaussian-surface', 'blob-surface', 'molecular-surface'] as const),
    { description: 'What a molecule is drawn as from afar.' },
  ),
  cartoonUntil: PD.Numeric(
    300,
    { min: 10, max: 100000, step: 10 },
    {
      label: 'Cartoon until (Å)',
      description:
        'Nearer a molecule is a cartoon, or spheres where it has no trace, farther a surface. By size on screen: where a pixel covers what it does at this distance with a 45° field of view on a canvas 1000 pixels high.',
    },
  ),
  sticksUntil: PD.Numeric(
    100,
    { min: 0, max: 100000, step: 10 },
    {
      label: 'Ball & stick until (Å)',
      description:
        'Nearer a molecule is ball & stick too, with element colors, over its cartoon; by size on screen as the cartoon. 0: never.',
    },
  ),
  fallbackSize: PD.Numeric(
    0.7,
    { min: 0.1, max: 1, step: 0.05 },
    {
      label: 'Sphere size',
      description:
        "The radius factor of the atoms of a molecule without a trace (a lipid, a ligand), drawn as spheres in the cartoon's place.",
    },
  ),
  lodTolerance: PD.Numeric(
    4,
    { min: 0, max: 8, step: 0.5 },
    {
      label: 'LOD tolerance',
      description:
        'The pixels a surface or cartoon drawn at a coarser level may be off by: fewer is finer and slower. 0: one level.',
    },
  ),
  pageStore: PD.Select<'auto' | 'on'>(
    'auto',
    [
      ['auto', 'Auto'],
      ['on', 'On'],
    ],
    { description: 'Keep the particles in pages on the GPU (WebGPU). Auto: where the list is read by tiles.' },
  ),
};
export type ParticleDetailProps = PD.Values<typeof ParticleDetailParams>;

/** The layers of a list in more detail the nearer: what `showParticleDetail` shows */
export function getParticleDetailSpec(
  props: ParticleDetailProps,
  colorTheme: ParticleLayer['colorTheme'],
): ParticleLayersSpec {
  const { surface, cartoonUntil, sticksUntil, fallbackSize, lodTolerance, pageStore } = props;
  const layer = (structure: ParticleLayer['structure']): ParticleLayer => ({
    // no caps: a surface cut by the camera shows its inside, its copies next to it
    structure: { lodTolerance, solidInterior: false, ...structure },
    params: { lodFadeBy: 'fragment' },
    colorTheme,
  });
  // the cartoon at least as far as ball & stick: these over it
  const until = toScreen(Math.max(cartoonUntil, sticksUntil));
  const near = toScreen(sticksUntil);
  return {
    handOver: {
      layers: [layer({ type: 'cartoon', fallbackSize }), layer({ type: surface })],
      boundaries: [until],
      overlap: Overlap,
      unit: 'screen',
    },
    ...(near > 0
      ? {
          overlays: [
            {
              layer: layer({ type: 'ball-and-stick' }),
              lod: VisualBands.handOverScreen([near], Overlap)[0],
              unit: 'screen' as const,
            },
          ],
          // the elements' colors as ball & stick shows, by the same curve; a carbon's the list's, so that a molecule
          // keeps its color as its sticks come
          colorLevels: {
            levels: [{ coloring: 'element' as const, until: near, carbonColor: 'particle' as const }],
            overlap: Overlap,
          },
        }
      : {}),
    pageStore,
    // the surface: what a list opened is seen as, from afar
    first: 1,
  };
}

/**
 * Shows the molecules of a particle list (`parent`: the list, or its tile view) in more detail the nearer they are, all
 * by `colorTheme`: its layers (`setParticleLayers`), set again where they are there. Returns their refs
 */
export function showParticleDetail(
  plugin: PluginContext,
  parent: StateTransform.Ref,
  colorTheme: ParticleLayer['colorTheme'],
  props: Partial<ParticleDetailProps> = {},
) {
  const spec = getParticleDetailSpec({ ...PD.getDefaultValues(ParticleDetailParams), ...props }, colorTheme);
  return setParticleLayers(plugin, parent, spec);
}
