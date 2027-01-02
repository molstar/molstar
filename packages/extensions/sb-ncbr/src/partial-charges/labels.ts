/**
 * Copyright (c) 2023-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Dominik Tichý <tichydominik451@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import type { LociLabel } from '@molstar/engine/state/manager/loci-label';
import { readTypeId, SbNcbrPartialChargesPropertyProvider, hasPartialChargesCategories } from './property.js';
import { Loci } from '@molstar/model/model/loci';
import { PluginContext } from '@molstar/engine/context';
import type { LociLabelProvider } from '@molstar/engine/state/manager/loci-label';

export function SbNcbrPartialChargesLociLabelProvider(ctx: PluginContext): LociLabelProvider {
  return {
    label: (loci: Loci) => {
      if (!StructureElement.Loci.is(loci)) return;

      const loc = StructureElement.Loci.getFirstLocation(loci);
      // the charges are of atoms
      if (!loc || !Unit.isAtomic(loc.unit)) return;

      const { model } = loc.unit;
      if (!hasPartialChargesCategories(model)) return;
      const data = SbNcbrPartialChargesPropertyProvider.get(model).value;
      if (!data) return;

      const granularity = ctx.managers.interactivity.props.granularity;
      if (granularity !== 'element' && granularity !== 'residue') {
        return;
      }

      const atomId = StructureProperties.atom.id(loc);
      const { typeIdToAtomIdToCharge, typeIdToResidueToCharge } = data;

      const typeId = readTypeId(model);
      const showResidueCharge = granularity === 'residue';
      const charge = showResidueCharge
        ? typeIdToResidueToCharge.get(typeId)?.get(atomId)
        : typeIdToAtomIdToCharge.get(typeId)?.get(atomId);
      const label = granularity === 'residue' ? 'Residue charge' : 'Atom charge';

      return `<strong>${label}: ${charge?.toFixed(4) || 'undefined'}</strong>`;
    },
    group: (label: LociLabel): string => (label as string).toString().replace(/Model [0-9]+/g, 'Models'),
  };
}
