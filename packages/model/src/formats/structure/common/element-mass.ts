/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Himanshu Raj <himanshuraj6771@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { ElementAtomWeights } from '@molstar/model/model/structure/model/properties/atomic/measures';
import { type ElementSymbol, getElementFromAtomicNumber } from '@molstar/model/model/structure/model/types';

/**
 * Array of element symbols and their corresponding atomic masses, sorted by mass.
 */
const ElementMassesByMass: [ElementSymbol, number][] = [];
for (const key in ElementAtomWeights) {
  const mass = ElementAtomWeights[Number(key)];
  if (mass !== undefined) {
    ElementMassesByMass.push([getElementFromAtomicNumber(Number(key)), mass]);
  }
}
ElementMassesByMass.sort((a, b) => a[1] - b[1]);

/**
 * How far (amu) a mass written for an element may be from its atomic weight: rounded to two digits, or an older table's.
 * Less than what sets apart a united atom from an element: CH2 (14.027) from N by 0.02, C2H4 (28.054) from Si by 0.031.
 */
const MassTolerance = 0.015;

/**
 * Resolve the element symbol for a given atomic mass: the closest element's when the mass is its atomic weight as files
 * write it, rounded to an integer included (12 is C). Else `undefined`: a mass near an element's may be a united atom's
 * or a bead's.
 *
 * @param mass atomic mass to resolve, in amu
 * @param tolerance max allowed percentage difference between the given mass and the closest element mass, for the heavy
 * elements (the lighter ones have `MassTolerance`)
 */
export function getElementSymbolFromMass(mass: number, tolerance = 0.05): ElementSymbol | undefined {
  if (!Number.isFinite(mass) || mass <= 0) return undefined;

  let minDiff = Infinity;
  let closestSymbol: ElementSymbol | undefined;
  let closestMass = 0;

  for (const [symbol, elementMass] of ElementMassesByMass) {
    const diff = Math.abs(elementMass - mass);
    if (diff < minDiff) {
      minDiff = diff;
      closestSymbol = symbol;
      closestMass = elementMass;
    } else if (diff > minDiff) {
      // Array is sorted by mass, so the difference can only increase from here.
      break;
    }
  }

  const matches =
    minDiff <= Math.max(MassTolerance, (closestMass * tolerance) / 100) || mass === Math.round(closestMass);
  return matches ? closestSymbol : undefined;
}
