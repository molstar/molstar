/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  MultiStructureSelectionFromExpression,
  StructureSelectionFromExpression,
} from '@molstar/plugin/state/transforms/structure/selection';

function expectPlain(value: unknown) {
  expect(typeof value).not.toBe('function');
  expect(JSON.parse(JSON.stringify(value))).toEqual(value);
}

describe('selection transformers: default params', () => {
  it('the expression default of a selection is an expression, not the builder', () => {
    const params = (StructureSelectionFromExpression as any).definition.params();
    expectPlain(params.expression.defaultValue);
  });

  it('the expression default of a multi-structure selection element is an expression', () => {
    const params = (MultiStructureSelectionFromExpression as any).definition.params();
    expectPlain(params.selections.element.expression.defaultValue);
  });
});
