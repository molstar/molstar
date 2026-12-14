/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { Task } from '@molstar/core/task';
import type { CifBlock, CifFile } from '@molstar/io/reader/cif/data-model';
import { type ParticleTarget, ParticleSites } from '../../model/particles/particle-list.js';
import { Structure, StructureElement, StructureProperties, Unit } from '../../model/structure.js';
import { trajectoryFromMmCIF } from '../structure/mmcif.js';
import { createStructureSiteTrace } from './site-trace.js';

/**
 * The sites targets of an mmCIF's particles with their polymers' trace (`ParticleSites.trace`): a model built of the
 * file for it (the reader's sites are read without one), so asked for (`MmcifAssemblyParticleListOptions.traces`). A
 * target a model (`chains` undefined: PetWorld's, the target's id the model's index) or a chain of the first model
 * (`chains`: a target's `label_asym_id`). A target without polymers stays as it is
 */
export async function addMmcifSiteTraces(
  ctx: RuntimeContext,
  cifFile: CifFile,
  block: CifBlock,
  targets: ReadonlyMap<number, ParticleTarget>,
  chains: ReadonlyMap<number, string> | undefined,
): Promise<Map<number, ParticleTarget>> {
  const trajectory = await trajectoryFromMmCIF(block, cifFile).runInContext(ctx);
  const getStructure = async (index: number) => {
    if (index >= trajectory.frameCount) return undefined;
    return Structure.ofModel(await Task.resolveInContext(trajectory.getFrameAtIndex(index), ctx));
  };
  const out = new Map<number, ParticleTarget>();
  const withTrace = async (id: number, target: ParticleTarget, structure: Structure, units?: Unit[]) => {
    if (target.kind !== 'sites' || (units && units.length === 0)) return;
    const trace = await createStructureSiteTrace(ctx, structure, units);
    if (trace.count > 0) out.set(id, { ...target, sites: ParticleSites.withTrace(target.sites, trace) });
  };
  if (chains) {
    const structure = await getStructure(0);
    const byChain = new Map<string, Unit[]>();
    if (structure) {
      const l = StructureElement.Location.create(structure);
      for (const unit of structure.units) {
        l.unit = unit;
        l.element = unit.elements[0];
        const asym = Unit.isAtomic(unit)
          ? StructureProperties.chain.label_asym_id(l)
          : StructureProperties.coarse.asym_id(l);
        const units = byChain.get(asym);
        if (units) units.push(unit);
        else byChain.set(asym, [unit]);
      }
    }
    for (const [id, target] of targets) {
      out.set(id, target);
      const chain = chains.get(id);
      if (structure && chain !== undefined) await withTrace(id, target, structure, byChain.get(chain) ?? []);
    }
  } else {
    for (const [id, target] of targets) {
      out.set(id, target);
      const structure = await getStructure(id);
      if (structure) await withTrace(id, target, structure);
    }
  }
  return out;
}
