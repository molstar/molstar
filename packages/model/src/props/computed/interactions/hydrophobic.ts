/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Fred Ludlow <Fred.Ludlow@astx.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 *
 * based in part on NGL (https://github.com/arose/ngl)
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure, Unit, StructureElement } from '@molstar/model/model/structure';
import { type FeaturesBuilder, Features } from './features.js';
import { typeSymbol, eachBondedAtom, isHydrogen } from '../chemistry/util.js';
import { Elements } from '@molstar/model/model/structure/model/properties/atomic/types';
import { FeatureType, FeatureGroup, InteractionType } from './common.js';
import type { ContactProvider } from './contacts.js';
import { HydrophobicParams } from './params.js';

type HydrophobicProps = PD.Values<HydrophobicParams>;

/**
 * Hydropbobic atoms
 * - Carbon only bonded to carbon or hydrogen
 * - Fluorine
 */
function addHydrophobicAtom(structure: Structure, unit: Unit.Atomic, builder: FeaturesBuilder) {
  const { elements } = unit;
  const { x, y, z } = unit.model.atomicConformation;

  for (let i = 0 as StructureElement.UnitIndex, il = elements.length; i < il; ++i) {
    const element = typeSymbol(unit, i);
    let flag = false;
    if (element === Elements.C) {
      flag = true;
      eachBondedAtom(structure, unit, i, (unitB, indexB) => {
        if (typeSymbol(unitB, indexB) !== Elements.C && !isHydrogen(unitB, indexB)) flag = false;
      });
    } else if (element === Elements.F) {
      flag = true;
    }

    if (flag) {
      builder.add(FeatureType.HydrophobicAtom, FeatureGroup.None, x[elements[i]], y[elements[i]], z[elements[i]], i);
    }
  }
}

function isHydrophobicContact(ti: FeatureType, tj: FeatureType) {
  return ti === FeatureType.HydrophobicAtom && tj === FeatureType.HydrophobicAtom;
}

function testHydrophobic(
  structure: Structure,
  infoA: Features.Info,
  infoB: Features.Info,
  distanceSq: number,
): InteractionType | undefined {
  const typeA = infoA.types[infoA.feature];
  const typeB = infoB.types[infoB.feature];

  if (!isHydrophobicContact(typeA, typeB)) return;

  const indexA = infoA.members[infoA.offsets[infoA.feature]];
  const indexB = infoB.members[infoB.offsets[infoB.feature]];
  if (typeSymbol(infoA.unit, indexA) === Elements.F && typeSymbol(infoB.unit, indexB) === Elements.F) return;

  return InteractionType.Hydrophobic;
}

//

export const HydrophobicAtomProvider = Features.Provider([FeatureType.HydrophobicAtom], addHydrophobicAtom);

export const HydrophobicProvider: ContactProvider<HydrophobicParams> = {
  name: 'hydrophobic',
  params: HydrophobicParams,
  createTester: (props: HydrophobicProps) => {
    return {
      maxDistance: props.distanceMax,
      requiredFeatures: new Set([FeatureType.HydrophobicAtom]),
      acceptsTypes: isHydrophobicContact,
      getType: (structure, infoA, infoB, distanceSq) => testHydrophobic(structure, infoA, infoB, distanceSq),
    };
  },
};
