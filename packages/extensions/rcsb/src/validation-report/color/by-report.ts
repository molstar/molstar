/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Color } from '@molstar/core/util/color';
import type { LocationColor } from '@molstar/graphics/theme/color';
import { Bond, type ElementIndex, type Model, StructureElement, Unit } from '@molstar/model/model/structure';
import type { Structure } from '@molstar/model/model/structure';
import { type ValidationReport, ValidationReportProvider } from '../prop.js';

type ElementColor = (element: ElementIndex) => Color;

/**
 * Atoms, and the halves of bonds as their atoms, by the report of their own model; `missing` where there is none, and
 * for coarse elements: a report is by the residues of atoms.
 */
export function colorByReport(
  structure: Structure | undefined,
  missing: Color,
  create: (report: ValidationReport, model: Model) => ElementColor,
): LocationColor {
  const colors = new Map<Model, ElementColor>();
  for (const m of structure?.models ?? []) {
    const { value } = ValidationReportProvider.get(m);
    if (value) colors.set(m, create(value, m));
  }
  if (colors.size === 0) return () => missing;

  let model: Model | undefined;
  let ofModel: ElementColor | undefined;
  const getColor = (unit: Unit, element: ElementIndex) => {
    if (!Unit.isAtomic(unit)) return missing;
    if (unit.model !== model) {
      model = unit.model;
      ofModel = colors.get(model);
    }
    return ofModel ? ofModel(element) : missing;
  };
  return (location) => {
    if (StructureElement.Location.is(location)) return getColor(location.unit, location.element);
    if (Bond.isLocation(location)) return getColor(location.aUnit, location.aUnit.elements[location.aIndex]);
    return missing;
  };
}
