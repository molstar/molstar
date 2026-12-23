/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StateAction, type StateObjectCell, StateObjectRef, StateSelection } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { SsaoMultiScaleParams, SsaoParams } from '@molstar/graphics/canvas3d/passes/params';
import { PluginCommands } from '@molstar/engine/commands';
import type { PluginContext } from '@molstar/engine/context';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import {
  clearParticleLayers,
  type ParticleLayer,
  type ParticleLayersSpec,
  setParticleLayers,
} from '@molstar/engine/state/helpers/particle-layers';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { getComplexVisualsPlan, type ParticleFormatData } from '@molstar/engine/state/formats/particles/provider';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';

// A testbed, temporary: a particle list's look made of several representations by distance and layering, through
// `setParticleLayers`, on the page store or off it. Not part of the viewer's features.

const Types = PD.arrayToOptions(['spacefill', 'cartoon', 'gaussian-surface', 'blob-surface', 'molecular-surface']);
const type = (value: string, label: string) => PD.Select<string>(value, Types, { label });

const Params = {
  effect: PD.MappedStatic('banded', {
    banded: PD.Group(
      {
        near: type('spacefill', 'Near'),
        middle: type('cartoon', 'Middle'),
        far: type('gaussian-surface', 'Far'),
        nearEnd: PD.Numeric(100, { min: 1, max: 100000, step: 10 }, { label: 'Near to middle at (Å)' }),
        farStart: PD.Numeric(1000, { min: 1, max: 100000, step: 10 }, { label: 'Middle to far at (Å)' }),
        overlap: PD.Numeric(50, { min: 0, max: 10000, step: 10 }, { label: 'Overlap (Å)' }),
      },
      { isFlat: true },
    ),
    overlay: PD.Group(
      {
        under: type('cartoon', 'Under'),
        over: type('gaussian-surface', 'Over'),
        overAlpha: PD.Numeric(0.3, { min: 0, max: 1, step: 0.05 }, { label: 'Over opacity' }),
        overFrom: PD.Numeric(0, { min: 0, max: 100000, step: 10 }, { label: 'Over from (Å)' }),
        overFade: PD.Numeric(0, { min: 0, max: 10000, step: 10 }, { label: 'Over fades in over (Å)' }),
      },
      { isFlat: true },
    ),
    one: PD.Group({ type: type('spacefill', 'Type') }, { isFlat: true }),
    clear: PD.Group({}),
  }),
  pageStore: PD.Select<'auto' | 'on'>('auto', [
    ['auto', 'Auto (tiled lists of spheres)'],
    ['on', 'On (every list)'],
  ]),
  lodFadeBy: PD.Select<'instance' | 'fragment'>(
    'fragment',
    [
      ['instance', 'The copy'],
      ['fragment', 'The fragment'],
    ],
    {
      label: 'Fade by',
      description: "Where a layer's range fades: by the copy's distance (a copy switches whole) or each fragment's",
    },
  ),
  colorBy: PD.Select<'list' | 'layer'>(
    'list',
    [
      ['list', "The list's"],
      ['layer', 'A color a layer'],
    ],
    { label: 'Color', description: "The list's first representation's theme, or a color a layer: which draws where" },
  ),
  lodTolerance: PD.Numeric(
    8,
    { min: 0, max: 8, step: 0.5 },
    { label: 'LOD tolerance', description: 'The pixels a surface or cartoon drawn at a coarser level may be off by' },
  ),
  siteColorRadius: PD.Interval(
    [24, 64],
    { min: 0, max: 64, step: 1 },
    {
      label: 'Element colors (px)',
      description:
        "The radius of an atom on screen, in pixels, from which spacefill's element colors blend in, and from which they are whole. Above an atom's size where the near layer ends, or they change with the layer",
    },
  ),
  solidInterior: PD.Boolean(false, {
    label: 'Surface interior',
    description: 'A solid cap where the near plane or a clip object cuts a target',
  }),
};

type ColorTheme = ParticleLayer['colorTheme'];

/** a list's color theme as its own representations had it, by its object: they are removed once the layers are made */
const listColorThemes = new WeakMap<object, ColorTheme>();

/** the representations of the list not made here */
function getOtherCells(plugin: PluginContext, parent: string): StateObjectCell[] {
  return plugin.state.data
    .select(StateSelection.Generators.ofTransformer(ParticlesRepresentation3D, parent))
    .filter((c) => c.transform.parent === parent && !c.transform.tags?.includes(Tag));
}

/**
 * the color theme of the list's first representation not made here, now or before, else the one a list is opened with:
 * the layers look as the list did
 */
function getListColorTheme(list: ParticleList, others: readonly StateObjectCell[]) {
  const theme = (others[0]?.transform.params as { colorTheme?: ColorTheme } | undefined)?.colorTheme;
  if (theme) listColorThemes.set(list, theme);
  return theme ?? listColorThemes.get(list) ?? { name: getComplexVisualsPlan(list).colorTheme, params: {} };
}

/** what the effects are looked at with: one sample a pixel, multi-scale occlusion, nothing clipped far away */
function setCanvas(plugin: PluginContext) {
  return PluginCommands.Canvas3D.SetSettings(plugin, {
    settings: (props) => {
      props.multiSample.mode = 'off';
      props.cameraClipping.far = false;
      const { occlusion } = props.postprocessing;
      const params = occlusion.name === 'on' ? occlusion.params : PD.getDefaultValues(SsaoParams);
      if (occlusion.name === 'on' && occlusion.params.multiScale.name === 'on') return;
      props.postprocessing.occlusion = {
        name: 'on',
        params: { ...params, multiScale: { name: 'on', params: PD.getDefaultValues(SsaoMultiScaleParams) } },
      };
    },
  });
}

const Tag = 'visual-effect-test';

/** the layers' colors by `colorBy` layer: near to far, then the overlays */
const LayerColors = [0xe41a1c, 0x4daf4a, 0x377eb8];

function getSpec(params: PD.Values<typeof Params>, colorTheme: ParticleLayer['colorTheme']): ParticleLayersSpec {
  const byLayer = params.colorBy === 'layer';
  const { lodFadeBy, lodTolerance, solidInterior, siteColorRadius } = params;
  const siteColor = { name: 'element', params: { carbonColor: 'particle', radius: siteColorRadius } };
  let index = 0;
  const layer = (t: string, params?: Record<string, unknown>): ParticleLayer => ({
    structure: { type: t, lodTolerance, solidInterior, ...(t === 'spacefill' ? { siteColor } : undefined) },
    params: { ...params, lodFadeBy },
    colorTheme: byLayer
      ? { name: 'uniform', params: { value: LayerColors[index++ % LayerColors.length] } }
      : colorTheme,
  });
  const e = params.effect;
  switch (e.name) {
    case 'banded':
      return {
        handOver: {
          layers: [layer(e.params.near), layer(e.params.middle), layer(e.params.far)],
          boundaries: [e.params.nearEnd, e.params.farStart],
          overlap: e.params.overlap,
        },
        pageStore: params.pageStore,
      };
    case 'overlay':
      return {
        overlays: [
          { layer: layer(e.params.under) },
          {
            layer: layer(e.params.over, { alpha: e.params.overAlpha }),
            lod: e.params.overFrom > 0 ? Vec3.create(e.params.overFrom, 0, e.params.overFade) : undefined,
          },
        ],
        pageStore: params.pageStore,
      };
    case 'one':
      return { overlays: [{ layer: layer(e.params.type) }], pageStore: params.pageStore };
    default:
      return {};
  }
}

async function showEffect(
  plugin: PluginContext,
  ref: string,
  list: ParticleList,
  params: PD.Values<typeof Params>,
  colorTheme?: ColorTheme,
) {
  if (params.effect.name === 'clear') return clearParticleLayers(plugin, ref, Tag);
  await setCanvas(plugin);
  const others = getOtherCells(plugin, ref);
  await setParticleLayers(plugin, ref, getSpec(params, colorTheme ?? getListColorTheme(list, others)), Tag);
  // the others removed once the layers show: a scene emptied resets the camera
  if (others.length === 0) return;
  const update = plugin.build();
  for (const c of others) update.delete(c.transform.ref);
  await update.commit();
}

const VisualEffectTest = StateAction.build({
  display: {
    name: 'Visual Effect (test)',
    description:
      'A testbed: several representations of the list by distance and layering, on the page store or off it.',
  },
  from: SO.Particle.List,
  params: () => Params,
})(({ a, ref, params }, plugin: PluginContext) =>
  Task.create('Visual Effect (test)', () => showEffect(plugin, ref, a.data, params)),
);

/**
 * The particle pack format with the testbed's effect at its defaults for the pack's visuals (temporary); a pack of no
 * targets, which the effect draws nothing of, with its own
 */
export const VisualEffectTestPackProvider: typeof ParticlePackProvider = {
  ...ParticlePackProvider,
  visuals: (async (plugin: PluginContext, data: ParticleFormatData) => {
    const cell = StateObjectRef.resolveAndCheck(plugin.state.data, data.list);
    if (!cell?.obj || !getComplexVisualsPlan(cell.obj.data).hasTargets)
      return ParticlePackProvider.visuals!(plugin, data);
    await showEffect(plugin, cell.transform.ref, cell.obj.data, PD.getDefaultValues(Params));
  }) as typeof ParticlePackProvider.visuals,
  stream: async (plugin, asset, options) => {
    const before = new Set(plugin.state.data.cells.keys());
    if (!(await ParticlePackProvider.stream!(plugin, asset, { visuals: false }))) return false;
    if (!options.visuals) return true;
    for (const cell of [...plugin.state.data.cells.values()]) {
      const ref = cell.transform.ref;
      if (before.has(ref) || !cell.obj) continue;
      if (SO.Particle.List.is(cell.obj)) {
        await VisualEffectTestPackProvider.visuals!(plugin, { format: ref, list: ref });
      } else if (SO.Particle.TileSet.is(cell.obj)) {
        // read as the view wants its tiles: colored by what its catalog has, as the format's own visuals
        const { entityInfo, compartmentInfo } = cell.obj.data.set.catalog;
        const name =
          entityInfo && compartmentInfo
            ? 'particle-hierarchy'
            : entityInfo
              ? 'particle-entity'
              : compartmentInfo
                ? 'particle-compartment'
                : 'particle-index';
        const view = await plugin.build().to(ref).apply(ParticleTilesView, {}).commit();
        if (!view.data) continue;
        await showEffect(plugin, view.ref, view.data, PD.getDefaultValues(Params), { name, params: {} });
      }
    }
    return true;
  },
};

/** The testbed's registry entry: its action on a particle list */
export const VisualEffectTestEntry: PluginRegistryEntry = { actions: [VisualEffectTest] };
