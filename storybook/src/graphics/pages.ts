/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pages of the Graphics stories: one scene each, and the settings that change what is seen of it.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int';
import { Clip } from '@molstar/core/util/clip';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import {
  BloomParams,
  ClipGhostParams,
  DofParams,
  OutlineParams,
  type ShadowParams,
  SsaoParams,
} from '@molstar/graphics/canvas3d/passes/params';
import { Representation } from '@molstar/graphics/repr/representation';
import { Shape, ShapeGroup } from '@molstar/model/model/shape/shape';
import { check, color, group, type Page, select, slider } from './page.js';
import { Geometries, type GeometryKind, type GeometryName, Palette, shape, solidsShape, sphereGrid } from './scenes.js';
import type { Scene } from './stage.js';

const { renderer, postprocessing } = DefaultCanvas3DParams;
const Dark = { renderer: { ...renderer, backgroundColor: Color(0x101114) } };

const percent = (v: number) => `${Math.round(v * 100)} %`;

// geometries

export interface GeometrySettings {
  kind: GeometryName;
  size: number;
  alpha: number;
}
export const geometrySettings = (kind: GeometryName = 'spheres'): GeometrySettings => ({ kind, size: 0.5, alpha: 1 });

export async function geometryScene(s: GeometrySettings, graphics: Parameters<GeometryKind['objects']>[0]) {
  const kind: GeometryKind = Geometries[s.kind];
  const props = {
    ...(kind.size ? { sizeFactor: kind.size[0] + s.size * (kind.size[1] - kind.size[0]) } : {}),
    ...(s.alpha < 1 ? { alpha: s.alpha } : {}),
  };
  return {
    objects: await kind.objects(graphics, props),
    props: kind.dark ? Dark : undefined,
    zoom: kind.zoom ?? 1,
  } satisfies Scene;
}

export const GeometriesPage: Page<GeometrySettings> = {
  title: 'Geometries',
  text: 'What a scene is made of. Drag to turn, scroll to come nearer.',
  settings: () => {
    const { size } = Geometries.spheres;
    return { ...geometrySettings(), size: (size[2] - size[0]) / (size[1] - size[0]) };
  },
  controls: (s, changed) => {
    const names = Object.fromEntries(Object.entries(Geometries).map(([k, g]) => [k, g.name])) as Record<
      GeometryName,
      string
    >;
    const text = document.createElement('p');
    text.textContent = Geometries[s.kind].text;
    const size = slider(
      'Size',
      [0, 1, 0.01],
      s.size,
      (v) => {
        s.size = v;
        changed();
      },
      percent,
    );
    return [
      select('Geometry', names, s.kind, (v) => {
        s.kind = v;
        text.textContent = Geometries[v].text;
        size.style.display = (Geometries[v] as GeometryKind).size ? '' : 'none';
        changed(true);
      }),
      text,
      size,
      slider(
        'Opacity',
        [0.05, 1, 0.01],
        s.alpha,
        (v) => {
          s.alpha = v;
          changed();
        },
        percent,
      ),
    ];
  },
  scene: (s, stage) => geometryScene(s, stage.graphics!),
};

// transparency

export type TransparencyMode = 'blended' | 'wboit' | 'dpoit';
export interface TransparencySettings {
  mode: TransparencyMode;
  alpha: number;
  iterations: number;
}
export const Transparencies: Record<TransparencyMode, { name: string; text: string }> = {
  blended: {
    name: 'Blended',
    text: 'Objects over each other in the order they are drawn: cheapest, wrong where they cross.',
  },
  wboit: {
    name: 'Weighted',
    text: 'Averaged by depth (weighted, order-independent): no order needed, close to right.',
  },
  dpoit: { name: 'Depth peeling', text: 'Layer after layer from both ends: right for as many layers as are peeled.' },
};
export const transparencySettings = (mode: TransparencyMode = 'dpoit'): TransparencySettings => ({
  mode,
  alpha: 0.5,
  iterations: 4,
});

export async function transparencyScene(s: TransparencySettings): Promise<Scene> {
  const props = { alpha: s.alpha };
  return {
    transparency: s.mode,
    props: { dpoitIterations: s.iterations },
    objects: [
      await solidsShape(props),
      await shape('ball', sphereGrid(2, 3.4), { colors: Palette.slice(4), props: { ...props, sizeFactor: 1.2 } }),
    ],
    zoom: 1.6,
  };
}

export const TransparencyPage: Page<TransparencySettings> = {
  title: 'Transparency',
  text: 'Three ways to draw what is seen through, on shapes that cross each other.',
  settings: transparencySettings,
  controls: (s, changed) => {
    const text = document.createElement('p');
    text.textContent = Transparencies[s.mode].text;
    const names = Object.fromEntries(Object.entries(Transparencies).map(([k, t]) => [k, t.name]));
    const layers = slider('Peels', [1, 10, 1], s.iterations, (v) => {
      s.iterations = v;
      changed();
    });
    return [
      select('Mode', names as Record<TransparencyMode, string>, s.mode, (v) => {
        s.mode = v;
        text.textContent = Transparencies[v].text;
        layers.style.display = v === 'dpoit' ? '' : 'none';
        changed();
      }),
      text,
      slider(
        'Opacity',
        [0.05, 0.95, 0.01],
        s.alpha,
        (v) => {
          s.alpha = v;
          changed();
        },
        percent,
      ),
      layers,
    ];
  },
  scene: transparencyScene,
};

// light and effects

export const Effects = {
  occlusion: { name: 'Occlusion', text: 'Corners and gaps darker, where less light from around arrives.' },
  shadow: { name: 'Shadow', text: 'Contact shadows, from the depth of the picture.' },
  outline: { name: 'Outline', text: 'A line where the depth steps.' },
  bloom: { name: 'Bloom', text: 'A glow about what gives light of its own.' },
  dof: { name: 'Depth of field', text: 'What is off the plane in focus is blurred.' },
  illumination: { name: 'Illumination', text: 'Light traced from surface to surface, better with every frame.' },
};
export type EffectName = keyof typeof Effects;

export interface EffectSettings {
  on: Record<EffectName, boolean>;
  occlusionDistance: number;
  shadowReach: number;
  outlineWidth: number;
  outlineColor: Color;
  bloomStrength: number;
  dofReach: number;
  dofFocus: number;
}
export const effectSettings = (...on: EffectName[]): EffectSettings => ({
  on: {
    occlusion: on.includes('occlusion'),
    shadow: on.includes('shadow'),
    outline: on.includes('outline'),
    bloom: on.includes('bloom'),
    dof: on.includes('dof'),
    illumination: on.includes('illumination'),
  },
  occlusionDistance: 3,
  shadowReach: 3,
  outlineWidth: 0.004,
  outlineColor: Color(0x000000),
  bloomStrength: 1.5,
  dofReach: 0.02,
  dofFocus: 3,
});

const Off = { name: 'off' as const, params: {} };
const optional = <P extends object>(on: boolean, params: P) => (on ? { name: 'on' as const, params } : Off);

export async function effectScene(s: EffectSettings): Promise<Scene> {
  const { on } = s;
  const glow = on.bloom;
  return {
    objects: [
      await solidsShape(),
      await shape('lamp', sphereGrid(1, 1), {
        colors: [Color(0xffc24d)],
        names: ['the lamp'],
        props: { sizeFactor: 0.7, emissive: glow ? 1 : 0 },
      }),
    ],
    props: {
      ...(glow ? Dark : {}),
      postprocessing: {
        ...postprocessing,
        occlusion: optional(on.occlusion, { ...PD.getDefaultValues(SsaoParams), distance: s.occlusionDistance }),
        shadow: optional(on.shadow, { steps: 32, maxDistance: s.shadowReach, tolerance: 0.05 } satisfies PD.Values<
          typeof ShadowParams
        >),
        outline: optional(on.outline, {
          ...PD.getDefaultValues(OutlineParams),
          width: s.outlineWidth,
          color: s.outlineColor,
        }),
        bloom: optional(on.bloom, { ...PD.getDefaultValues(BloomParams), strength: s.bloomStrength, reach: 0.1 }),
        dof: optional(on.dof, {
          ...PD.getDefaultValues(DofParams),
          blurReach: s.dofReach,
          inFocus: s.dofFocus,
          focusRange: 4,
        }),
      },
      illumination: { ...DefaultCanvas3DParams.illumination, enabled: on.illumination },
    },
    zoom: 1.6,
  };
}

export const EffectsPage: Page<EffectSettings> = {
  title: 'Light and effects',
  text: 'Each on its own or together, on one scene.',
  settings: () => effectSettings('occlusion', 'outline'),
  controls: (s, changed) => {
    const number = (
      name: string,
      key: 'occlusionDistance' | 'shadowReach' | 'outlineWidth' | 'bloomStrength' | 'dofReach' | 'dofFocus',
      range: [number, number, number],
    ) =>
      slider(name, range, s[key], (v) => {
        s[key] = v;
        changed();
      });
    const own: Partial<Record<EffectName, HTMLElement[]>> = {
      occlusion: [number('Reach', 'occlusionDistance', [1, 16, 0.5])],
      shadow: [number('Reach', 'shadowReach', [1, 8, 1])],
      outline: [
        number('Width', 'outlineWidth', [0, 0.01, 0.0005]),
        color('Color', s.outlineColor, (v) => {
          s.outlineColor = v;
          changed();
        }),
      ],
      bloom: [number('Strength', 'bloomStrength', [0, 5, 0.1])],
      dof: [number('Blur', 'dofReach', [0, 0.06, 0.001]), number('In focus at', 'dofFocus', [-6, 6, 0.1])],
    };
    return (Object.keys(Effects) as EffectName[]).map((k) => {
      const box = check('On', s.on[k], (v) => {
        s.on[k] = v;
        changed();
      });
      const text = document.createElement('span');
      text.textContent = Effects[k].text;
      return group(Effects[k].name, text, box, ...(own[k] ?? []));
    });
  },
  scene: effectScene,
};

// clipping

export type ClipType = Exclude<keyof typeof Clip.Type, 'none'>;
export interface ClipSettings {
  type: ClipType;
  invert: boolean;
  variant: Clip.Variant;
  x: number;
  angle: number;
  ghost: boolean;
  interior: boolean;
}
export const clipSettings = (settings: Partial<ClipSettings> = {}): ClipSettings => ({
  type: 'plane',
  invert: false,
  variant: 'pixel',
  x: 0.8,
  angle: 90,
  ghost: false,
  interior: true,
  ...settings,
});

export async function clipScene(s: ClipSettings): Promise<Scene> {
  const size = s.type === 'infiniteCone' ? 1 : 5;
  const clip = {
    variant: s.variant,
    objects: [
      {
        type: s.type,
        invert: s.invert,
        position: Vec3.create(s.x, 0, 0),
        rotation: { axis: Vec3.create(0, 0, 1), angle: s.angle },
        scale: Vec3.create(size, size, size),
        transform: Mat4.identity(),
      },
    ],
  };
  return {
    objects: [
      await shape('sphere', sphereGrid(4, 2), {
        props: { clip, sizeFactor: 0.95, solidInterior: s.interior, doubleSided: !s.interior },
      }),
    ],
    props: { clipGhost: optional(s.ghost, PD.getDefaultValues(ClipGhostParams)) },
    // to the cut
    from: Vec3.create(-0.9, 0.45, 1),
  };
}

export const ClippingPage: Page<ClipSettings> = {
  title: 'Clipping',
  text: 'Shapes that cut the scene open.',
  settings: clipSettings,
  controls: (s, changed) => {
    const set =
      <K extends keyof ClipSettings>(key: K) =>
      (v: ClipSettings[K]) => {
        s[key] = v;
        changed();
      };
    return [
      select<ClipType>(
        'Cut by a',
        { plane: 'Plane', sphere: 'Sphere', cube: 'Cube', cylinder: 'Cylinder', infiniteCone: 'Cone' },
        s.type,
        set('type'),
      ),
      slider('Moved to', [-5, 5, 0.1], s.x, set('x')),
      slider('Turned by', [-180, 180, 1], s.angle, set('angle'), (v) => `${v}°`),
      check('The other side', s.invert, set('invert')),
      check('Cut surfaces filled', s.interior, set('interior')),
      check('What is cut away as a ghost', s.ghost, set('ghost')),
    ];
  },
  scene: clipScene,
};

// marking and picking

export interface MarkSettings {
  highlight: Color;
  select: Color;
  edges: number;
}
export const markSettings = (): MarkSettings => ({
  highlight: Color(0xff3d8b),
  select: Color(0x1f6fff),
  edges: 0.006,
});

export async function markScene(s: MarkSettings, marked: Map<number, MarkerAction>): Promise<Scene> {
  const solid = await solidsShape();
  return {
    objects: [solid],
    props: {
      marking: {
        ...DefaultCanvas3DParams.marking,
        enabled: true,
        highlightEdgeColor: s.highlight,
        selectEdgeColor: s.select,
        edgeWidth: s.edges,
      },
      renderer: { ...renderer, backgroundColor: Color(0xf6f6f4), highlightColor: s.highlight, selectColor: s.select },
    },
    zoom: 1.6,
    shown: (canvas3d) => {
      const [all] = solid.getAllLoci();
      if (!all || !(Shape.isLoci(all) || ShapeGroup.isLoci(all))) return;
      for (const [id, action] of marked) {
        const loci = ShapeGroup.Loci(all.shape, [{ ids: OrderedSet.ofSingleton(id), instance: 0 }]);
        canvas3d.mark({ loci, repr: solid }, action);
      }
    },
  };
}

export const MarkingPage: Page<MarkSettings & { selected: Map<number, MarkerAction> }> = {
  title: 'Marking and picking',
  text: 'Point at a shape to highlight it and see its name; click to select it, click again to let it go.',
  settings: () => ({ ...markSettings(), selected: new Map([[2, MarkerAction.Select]]) }),
  controls: (s, changed) => [
    color('Highlight', s.highlight, (v) => {
      s.highlight = v;
      changed();
    }),
    color('Selection', s.select, (v) => {
      s.select = v;
      changed();
    }),
    slider('Edges', [0.0005, 0.01, 0.0005], s.edges, (v) => {
      s.edges = v;
      changed();
    }),
  ],
  scene: (s) => markScene(s, s.selected),
  opened: (stage, note, s) => {
    const canvas3d = stage.canvas3d!;
    let last = Representation.Loci.Empty;
    canvas3d.interaction.hover.subscribe(({ current }) => {
      if (Representation.Loci.areEqual(last, current)) return;
      canvas3d.mark(last, MarkerAction.RemoveHighlight);
      canvas3d.mark(current, MarkerAction.Highlight);
      last = current;
      const { loci } = current;
      note.textContent = ShapeGroup.isLoci(loci) ? loci.shape.getLabel(OrderedSet.min(loci.groups[0].ids), 0) : '';
    });
    canvas3d.interaction.click.subscribe(({ current }) => {
      const { loci } = current;
      if (!ShapeGroup.isLoci(loci)) return;
      canvas3d.mark(current, MarkerAction.Toggle);
      const id = OrderedSet.min(loci.groups[0].ids);
      if (!s.selected.delete(id)) s.selected.set(id, MarkerAction.Select);
    });
  },
};
