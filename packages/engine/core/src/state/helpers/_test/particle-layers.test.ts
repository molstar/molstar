/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import { ParticleSites, ParticleSiteTrace, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import {
  getParticleLayerBands,
  getParticleLayerColorJumps,
  getParticleLayerColors,
  type ParticleLayer,
  type ParticleLayersSpec,
} from '../particle-layers.js';
import { getParticleDetailSpec, ParticleDetailParams, type ParticleDetailProps } from '../particle-detail.js';

const layer = (type: string): ParticleLayer => ({ structure: { type } });

describe('getParticleLayerBands', () => {
  it('gives the hand-over its bands near to far, then the overlays theirs', () => {
    const near = layer('spacefill');
    const mid = layer('cartoon');
    const far = layer('gaussian-surface');
    const over = layer('blob-surface');
    const bands = getParticleLayerBands({
      handOver: { layers: [near, mid, far], boundaries: [60, 400], overlap: 20 },
      overlays: [{ layer: over }, { layer: over, lod: Vec3.create(100, 0, 50) }],
    });
    expect(bands.map((b) => b.layer)).toEqual([near, mid, far, over, over]);
    expect(bands.slice(0, 3).map((b) => b.lod)).toEqual(VisualBands.handOver([60, 400], 20));
    expect(bands[3].lod).toEqual(Vec3.create(0, 0, 0));
    expect(bands[4].lod).toEqual(Vec3.create(100, 0, 50));
    // every pixel of the hand-over by one layer
    expect(
      VisualBands.check(
        bands.slice(0, 3).map((b) => b.lod),
        0,
        1000,
      ),
    ).toEqual([]);
  });

  it('gives a hand-over by size on screen its bands and their unit, an overlay its own', () => {
    const layers = [layer('spacefill'), layer('cartoon')];
    const bands = getParticleLayerBands({
      handOver: { layers, boundaries: [0.1], overlap: 0.4, unit: 'screen' },
      overlays: [{ layer: layer('blob-surface') }],
    });
    expect(bands.map((b) => b.unit)).toEqual(['screen', 'screen', 'screen']);
    expect(bands.slice(0, 2).map((b) => b.lod)).toEqual(VisualBands.handOverScreen([0.1], 0.4));
  });

  it('refuses a hand-over whose layers are not one more than its boundaries', () => {
    expect(() =>
      getParticleLayerBands({ handOver: { layers: [layer('spacefill')], boundaries: [60], overlap: 20 } }),
    ).toThrow();
  });
});

describe("the fallbacks of a particle list's layers", () => {
  const cartoon = layer('cartoon');
  const surface = layer('gaussian-surface');
  const sticks = layer('ball-and-stick');
  const near = VisualBands.handOverScreen([0.1], 0.4)[0];
  const getFallbacks = (spec: Partial<ParticleLayersSpec>, over: ParticleLayer = sticks) =>
    getParticleLayerBands({
      handOver: { layers: [cartoon, surface], boundaries: [0.3], overlap: 0.4, unit: 'screen' },
      overlays: [{ layer: over, lod: near, unit: 'screen' }],
      ...spec,
    });
  const check = (bands: Vec3[]) => VisualBands.check(bands, 0.001, 2, 0.001, 'screen');

  it('show where no other layer draws the target itself, every pixel by one of them', () => {
    const [c, s, b] = getFallbacks({});
    // a lipid: the surface, then the cartoon's spheres, then ball & stick; its cartoon stays on for the others
    expect(c.lod[0]).toBe(VisualBands.BehindCamera);
    expect(c.fallbackLod![0]).toBeGreaterThan(0);
    expect(check([b.lod, c.fallbackLod!, s.lod])).toEqual([]);
    // beads: ball & stick has none of them itself, so the cartoon's spheres end there all the same: one of the two
    expect(b.fallbackLod).toEqual(b.lod);
    expect(check([b.fallbackLod!, c.fallbackLod!, s.lod])).toEqual([]);
    expect(s.fallbackLod).toBeUndefined();
  });

  it('show over the whole range of a layer without others', () => {
    const [c] = getFallbacks({ overlays: [] });
    expect(c.fallbackLod).toEqual(c.lod);
    const [alone] = getFallbacks({ handOver: undefined, overlays: [{ layer: cartoon }] });
    expect(alone.fallbackLod).toEqual(VisualBands.Always);
  });

  it('show under a layer one sees through, or of another unit', () => {
    for (const glass of [
      { ...surface, params: { alpha: 0.3 } },
      { ...surface, structure: { ...surface.structure, xrayShaded: true } },
    ]) {
      const [c] = getFallbacks({ overlays: [{ layer: glass }] });
      expect(c.fallbackLod).toEqual(c.lod);
    }
    const [c] = getFallbacks({ overlays: [{ layer: sticks, lod: Vec3.create(-1, 100, 20) }] });
    expect(c.fallbackLod).toEqual(c.lod);
    // at every distance: the same in either unit
    expect(getFallbacks({ overlays: [{ layer: layer('spacefill') }] })[0].fallbackLod).toEqual(VisualBands.Never);
  });

  it('are in the unit of the others where the layer is at every distance', () => {
    const lod = VisualBands.handOverScreen([0.1], 0.4)[0];
    const over = { layer: sticks, lod, unit: 'screen' as const };
    for (const spec of [
      { handOver: undefined, overlays: [{ layer: cartoon }, over] },
      { handOver: undefined, overlays: [{ layer: cartoon, lod: VisualBands.Always }, over] },
      { handOver: { layers: [cartoon], boundaries: [], overlap: 0 }, overlays: [over] },
    ]) {
      const [c, b] = getFallbacks(spec);
      expect(c.unit).toBe('screen');
      expect(c.lod).toEqual(VisualBands.Always);
      expect(VisualBands.check([b.lod, c.fallbackLod!], 0.01, 2, 0.01, 'screen')).toEqual([]);
    }
  });

  it('show once of two layers of a type', () => {
    const [first, , second] = getFallbacks({ overlays: [{ layer: layer('cartoon'), unit: 'screen' }] });
    expect(first.fallbackLod).toEqual(first.lod);
    // the second's over the rest of its range, less the surface's: none left
    expect(second.fallbackLod).toEqual(VisualBands.Never);
  });
});

describe('Automatic Detail of a particle list', () => {
  const get = (props: Partial<ParticleDetailProps>) =>
    getParticleDetailSpec({ ...PD.getDefaultValues(ParticleDetailParams), ...props }, { name: 'uniform', params: {} });
  const at = (distance: number) => VisualBands.toScreen(distance, Math.PI / 4, 1000);
  const getShown = (spec: ParticleLayersSpec, distance: number, of: 'lod' | 'fallbackLod') =>
    getParticleLayerBands(spec)
      .filter((b) => VisualBands.share(b[of] ?? b.lod, at(distance), b.unit) === 1)
      .map((b) => b.layer.structure.type);

  it('is a surface, then a cartoon, and ball & stick over it, its fallback in between', () => {
    const spec = get({});
    expect(getShown(spec, 1000, 'lod')).toEqual(['gaussian-surface']);
    expect(getShown(spec, 200, 'lod')).toEqual(['cartoon']);
    expect(getShown(spec, 50, 'lod')).toEqual(['cartoon', 'ball-and-stick']);
    expect(getShown(spec, 1000, 'fallbackLod')).toEqual(['gaussian-surface']);
    expect(getShown(spec, 200, 'fallbackLod')).toEqual(['cartoon']);
    expect(getShown(spec, 50, 'fallbackLod')).toEqual(['ball-and-stick']);
    // a molecule keeps its color as its layer changes, its elements' come with its sticks
    expect(getParticleLayerColorJumps(spec)).toEqual([]);
  });

  it('has the cartoon at least as far as ball & stick, and no sticks where asked', () => {
    expect(getShown(get({ cartoonUntil: 50, sticksUntil: 200 }), 150, 'lod')).toEqual(['cartoon', 'ball-and-stick']);
    const spec = get({ sticksUntil: 0 });
    expect(getShown(spec, 5, 'lod')).toEqual(['cartoon']);
    expect(getShown(spec, 5, 'fallbackLod')).toEqual(['cartoon']);
    expect(spec.colorLevels).toBeUndefined();
  });
});

describe('colors of particle layers', () => {
  const { Kind } = ParticleSiteTrace;
  const trace = { count: 1, kinds: Uint8Array.of(Kind.Helix) } as unknown as ParticleSiteTrace;
  // a pack's target: elements by type, a trace, no residues' names
  const sites = ParticleSites.ofQuantized(
    1,
    {
      data: new Int16Array(4),
      origin: Vec3(),
      scale: 1,
      typeRadii: Float32Array.of(1.5),
      typeElements: Uint8Array.of(7),
    },
    undefined,
    undefined,
    undefined,
    trace,
  );
  const targets: ParticleTarget[] = [{ kind: 'sites', sites }];
  const spec: ParticleLayersSpec = {
    handOver: {
      layers: [layer('spacefill'), layer('cartoon'), layer('gaussian-surface')],
      boundaries: [0.1, 1],
      overlap: 0.4,
      unit: 'screen',
    },
    colorLevels: {
      levels: [
        { coloring: 'secondary-structure', until: 1 },
        { coloring: 'element', until: 0.05 },
      ],
      overlap: 0.4,
    },
  };
  const { layers } = spec.handOver!;
  const colors = (l: ParticleLayer, size: number, of?: ParticleTarget[]) =>
    getParticleLayerColors(spec, l, size, of).map((c) => [c.coloring, c.share]);

  it('are the levels near to far, then its theme; by targets those they have', () => {
    const of = (element: number, structure: number, theme: number) => [
      ['element', element],
      ['secondary-structure', structure],
      ['theme', theme],
    ];
    expect(colors(layers[0], 0.01)).toEqual(of(1, 0, 0));
    expect(colors(layers[0], 0.5)).toEqual(of(0, 1, 0));
    expect(colors(layers[0], 0.5, targets)).toEqual(of(0, 0, 1));
    expect(colors(layers[1], 0.01, targets)).toEqual(of(0, 1, 0));
    expect(colors(layers[2], 0.01, targets)).toEqual(of(1, 0, 0));
    expect(colors(layer('blob-surface'), 0.01, targets)).toEqual(of(0, 0, 1));
    expect(getParticleLayerColors({}, layers[0], 1)).toEqual([{ coloring: 'theme', share: 1 }]);
    // a carbon of its particle's own color shows the theme's, whatever level is next
    const carbon = ParticleSites.ofQuantized(1, { ...sites.quantized!, typeElements: Uint8Array.of(6) });
    for (const [carbonColor, shown] of [
      ['particle', 'theme'],
      ['next', 'particle-index'],
    ] as const) {
      const levels = [
        { coloring: 'element', until: 1, carbonColor },
        { coloring: 'particle-index', until: 10 },
      ] as const;
      const by = getParticleLayerColors({ colorLevels: { levels } }, layers[0], 0.1, [
        { kind: 'sites', sites: carbon },
      ]);
      expect(by.filter((c) => c.share > 0)).toEqual([{ coloring: shown, share: 1 }]);
    }
    // a layer's own in their place
    const own = { structure: { type: 'spacefill', colorLevels: [{ coloring: 'element', until: 10 }] } };
    expect(getParticleLayerColors(spec, own, 5)).toEqual([
      { coloring: 'element', share: 1 },
      { coloring: 'theme', share: 0 },
    ]);
    const none = { structure: { type: 'spacefill', colorLevels: [] } };
    expect(getParticleLayerColors(spec, none, 0.01)).toEqual([{ coloring: 'theme', share: 1 }]);
  });

  it('tell where a hand-over changes the color with the layer', () => {
    expect(getParticleLayerColorJumps(spec)).toEqual([]);
    const jumps = getParticleLayerColorJumps(spec, targets);
    expect(jumps.map((j) => j.boundary)).toEqual([0, 1]);
    expect(jumps[0].size).toBeCloseTo(0.1, 6);
    expect(jumps[1].size).toBeGreaterThan(0.8);
    expect(jumps[1].size).toBeLessThanOrEqual(1);
    // from the theme to all secondary structure; from some of it to none, most a little before the boundary
    expect(jumps[0].change).toBeCloseTo(1, 6);
    expect(jumps[1].change).toBeGreaterThan(0.49);
    expect(jumps[1].change).toBeLessThan(0.65);
    // by distance: at a view's scale
    const byDistance = { ...spec, handOver: { ...spec.handOver!, unit: 'distance' as const, boundaries: [100, 1000] } };
    expect(() => getParticleLayerColorJumps(byDistance, targets)).toThrow();
    const own = { ...byDistance.handOver, overlap: 40 };
    const [first, second] = getParticleLayerColorJumps({ ...byDistance, handOver: own }, targets, 1e-3);
    expect([first.boundary, first.size, first.change]).toEqual([0, expect.closeTo(0.1, 6), expect.closeTo(1, 6)]);
    expect(second.boundary).toBe(1);
    expect(second.size).toBeGreaterThan(0.98);
    // a layer missing
    const missing = { ...spec, handOver: { ...spec.handOver!, layers: layers.slice(0, 2) } };
    expect(() => getParticleLayerColorJumps(missing, targets)).toThrow(/one more layer expected/);
  });

  it('tell a change in the overlap though the level ends before the boundary, not where it ends before the overlap', () => {
    const until = (end: number): ParticleLayersSpec => ({
      handOver: {
        layers: [layer('spacefill'), layer('blob-surface')],
        boundaries: [1],
        overlap: 0.4,
        unit: 'screen',
      },
      colorLevels: { levels: [{ coloring: 'element', until: end }], overlap: 0 },
    });
    expect(getParticleLayerColorJumps(until(0.95), targets)[0].change).toBeGreaterThan(0.5);
    expect(getParticleLayerColorJumps(until(0.79), targets)).toEqual([]);
  });

  it('refuse levels that would not show as given', () => {
    const at = (levels: NonNullable<ParticleLayersSpec['colorLevels']>['levels'], overlap?: number) => () =>
      getParticleLayerColors({ colorLevels: { levels, overlap } }, layers[0], 1);
    const element = { coloring: 'element' as const, until: 1 };
    expect(at([element])).not.toThrow();
    expect(at([{ ...element, until: 0 }])).toThrow();
    expect(at([{ ...element, until: Infinity }])).toThrow();
    expect(at(new Array(5).fill(element))).toThrow();
    expect(at([element], 1.5)).toThrow();
  });
});
