/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { PluginContext } from '@molstar/engine/context';
import { DefaultRegistry } from '@molstar/engine/default-registry';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { OpenFiles } from '../../../actions/file.js';
import { ParticleDetailParams } from '../../../helpers/particle-detail.js';
import { PluginStateObject as SO } from '../../../objects.js';
import { ParticlesRepresentation3D } from '../../../transforms/particles/representation.js';
import { TransformParticleList } from '../../../transforms/particles/transform.js';
import { ShowParticleDetail } from '../detail.js';

// What opening a list of molecules shows: more detail the nearer, where some target has atoms

/** three sites a target, of atoms or beads */
const createSites = (element?: number): ParticleTarget => ({
  kind: 'sites',
  sites: {
    count: 3,
    positions: Float32Array.of(0, 0, 0, 1.5, 0, 0, 0, 1.5, 0),
    radii: new Float32Array(3).fill(1.7),
    ...(element ? { elements: new Uint8Array(3).fill(element) } : {}),
  },
});

/** 60 particles of `target`; one more without a target, asked for */
function createList(target: ParticleTarget, hasUntargeted = false): ParticleList {
  const n = 60 + (hasUntargeted ? 1 : 0);
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) coordinates.set([(i * 37) % 101, (i * 53) % 97, (i * 11) % 89], i * 3);
  return {
    label: 'list',
    count: n,
    targets: new Int32Array(n).fill(1).fill(2, 60),
    targetInfo: new Map([[1, { name: 'one', entity: 0 }]]),
    targetMapping: new Map([[1, target]]),
    entities: new Int32Array(n),
    entityInfo: new Map([[0, { name: 'e0' }]]),
    coordinates,
    rotations: new Float32Array(n * 4).map((_, k) => (k % 4 === 3 ? 1 : 0)),
    getParticleLabel: (i) => `p${i}`,
    sourceData: { kind: 'test', name: 'test', data: undefined },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

describe('the detail a particle list of molecules is shown in', () => {
  let plugin: PluginContext;
  beforeEach(async () => {
    plugin = new PluginContext({ behaviors: [], registry: [...DefaultRegistry, ...ParticlesRegistry] });
    await plugin.init();
  });
  afterEach(() => {
    vi.restoreAllMocks();
    plugin.dispose();
  });

  const open = (bytes: Uint8Array) =>
    plugin.runTask(
      plugin.state.data.applyAction(OpenFiles, {
        files: [Asset.File(new File([bytes as BlobPart], 'cell.mspk'))],
        format: { name: 'auto', params: {} },
        visuals: true,
      }),
    );
  /** the representations: their type, or their targets' type, and color */
  const getShown = () => {
    const out: string[] = [];
    plugin.state.data.cells.forEach((cell) => {
      if (cell.transform.transformer !== ParticlesRepresentation3D) return;
      expect(cell.status).toBe('ok');
      const { type, colorTheme } = cell.transform.params as any;
      out.push(`${type.name === 'target' ? type.params.structure.type : type.name} ${colorTheme.name}`);
    });
    return out.sort();
  };
  const Layers = ['ball-and-stick', 'cartoon', 'gaussian-surface'].map((t) => `${t} particle-entity`);

  it("is the layers' for a pack of atoms, read whole or by range, the particles without a target as spheres", async () => {
    await open(writeParticlePack(createList(createSites(6))));
    expect(getShown()).toEqual(Layers);
    await plugin.clear();
    await open(writeParticlePack(createList(createSites(6), true)));
    expect(getShown()).toEqual([...Layers, 'spacefill particle-entity']);
    await plugin.clear();
    await open(writeParticlePack(createList(createSites(6)), { tiles: 4 }));
    expect(getShown()).toEqual(Layers);
  });

  it('is one of spheres for a pack of beads, whole or by range, and one with templates', async () => {
    await open(writeParticlePack(createList(createSites())));
    expect(getShown()).toEqual(['spacefill particle-entity']);
    await plugin.clear();
    await open(writeParticlePack(createList(createSites()), { tiles: 4 }));
    expect(getShown()).toEqual(['spacefill particle-entity']);
    await plugin.clear();
    await open(writeParticlePack(createList({ kind: 'particles', particles: createList(createSites(6)) })));
    expect(getShown()).toEqual(['spacefill particle-entity']);
  });

  it('is set by the action in place of what draws the list, in its color, again with other settings', async () => {
    await open(writeParticlePack(createList(createSites(6), true)));
    const list = [...plugin.state.data.cells.values()].find((c) => SO.Particle.List.is(c.obj))!;
    const apply = (props: object) =>
      plugin.runTask(
        plugin.state.data.applyAction(
          ShowParticleDetail,
          { ...PD.getDefaultValues(ParticleDetailParams), ...props },
          list.transform.ref,
        ),
      );
    await apply({ surface: 'blob-surface', sticksUntil: 0 });
    expect(getShown()).toEqual([
      'blob-surface particle-entity',
      'cartoon particle-entity',
      'spacefill particle-entity',
    ]);

    // one representation of the targets, colored by hand
    const update = plugin.build();
    for (const c of plugin.state.data.cells.values())
      if (c.transform.transformer === ParticlesRepresentation3D) update.delete(c.transform.ref);
    update.to(list.transform.ref).apply(ParticlesRepresentation3D, {
      type: { name: 'target', params: {} },
      colorTheme: { name: 'uniform', params: {} },
    } as never);
    await update.commit();
    expect(getShown()).toEqual(['spacefill uniform']);
    await apply({});
    expect(getShown()).toEqual(Layers.map((l) => l.replace('particle-entity', 'uniform')));
  });

  it('is set again, not once more, on a list with a transform on it, by either', async () => {
    await open(writeParticlePack(createList(createSites(6))));
    const list = [...plugin.state.data.cells.values()].find((c) => SO.Particle.List.is(c.obj))!.transform.ref;
    const moved = await plugin.build().to(list).insert(TransformParticleList, {}).commit();
    expect(getShown()).toEqual(Layers);
    for (const ref of [list, moved.ref]) {
      const params = { ...PD.getDefaultValues(ParticleDetailParams), sticksUntil: 0 };
      await plugin.runTask(plugin.state.data.applyAction(ShowParticleDetail, params, ref));
      expect(getShown()).toHaveLength(2);
    }
  });

  it('does not throw on a list whose transform failed', async () => {
    await open(writeParticlePack(createList(createSites(6))));
    const list = [...plugin.state.data.cells.values()].find((c) => SO.Particle.List.is(c.obj))!.transform.ref;
    vi.spyOn(Particle, 'transform').mockImplementation(() => {
      throw new Error('not to be moved');
    });
    const failed = await plugin.build().to(list).insert(TransformParticleList, {}).commit();
    expect(plugin.state.data.cells.get(failed.ref)!.obj).toBeUndefined();
    await plugin.runTask(
      plugin.state.data.applyAction(ShowParticleDetail, PD.getDefaultValues(ParticleDetailParams), list),
    );
  });

  it('is offered on a list with atoms, not on one of beads', async () => {
    const isOffered = () => {
      const list = [...plugin.state.data.cells.values()].find((c) => SO.Particle.List.is(c.obj))!;
      return plugin.state.data.actions.fromCell(list, plugin).includes(ShowParticleDetail);
    };
    await open(writeParticlePack(createList(createSites(6))));
    expect(isOffered()).toBe(true);
    await plugin.clear();
    await open(writeParticlePack(createList(createSites())));
    expect(isOffered()).toBe(false);
  });
});
