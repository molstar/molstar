/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { resetEdits } from '../views/scene/inspector-reset.js';

// The inspector header's reset (styles §8.5): its consumers are every node the Scene inspector draws with a full form
// (a representation, a volume's, a particle list's: `scene-view.test.tsx` presses it on a representation).

const Params = {
  type: PD.MappedStatic('cartoon', {
    cartoon: PD.Group({ alpha: PD.Numeric(1), quality: PD.Text('auto') }),
    spacefill: PD.Group({ alpha: PD.Numeric(1), sizeFactor: PD.Numeric(1) }),
  }),
  colorTheme: PD.MappedStatic('uniform', { uniform: PD.Group({ value: PD.Numeric(0) }) }),
  visuals: PD.Boolean(true),
  hidden: PD.Numeric(3, {}, { isHidden: true }),
};

describe('resetEdits', () => {
  it('none while every param is its default (the type its case defaults)', () => {
    expect(resetEdits(Params, PD.getDefaultValues(Params))).toEqual([]);
    expect(
      resetEdits(Params, {
        ...PD.getDefaultValues(Params),
        type: { name: 'spacefill', params: { alpha: 1, sizeFactor: 1 } },
      }),
    ).toEqual([]);
  });

  it("a case's params back to that case's defaults, the choice kept; a plain param to its default", () => {
    const v = {
      ...PD.getDefaultValues(Params),
      type: { name: 'spacefill', params: { alpha: 0.5, sizeFactor: 1 } },
      visuals: false,
    };
    expect(resetEdits(Params, v)).toEqual([
      { path: 'type', value: { name: 'spacefill', params: { alpha: 1, sizeFactor: 1 } } },
      { path: 'visuals', value: true },
    ]);
  });

  it("what decides the drawing kept: a volume's isoValue (1.5σ against the 2σ default) shows no reset and stays in one", () => {
    const Iso = {
      type: PD.MappedStatic('isosurface', {
        isosurface: PD.Group({ isoValue: PD.Numeric(2), alpha: PD.Numeric(1) }),
      }),
    };
    expect(resetEdits(Iso, { type: { name: 'isosurface', params: { isoValue: 1.5, alpha: 1 } } })).toEqual([]);
    expect(resetEdits(Iso, { type: { name: 'isosurface', params: { isoValue: 1.5, alpha: 0.3 } } })).toEqual([
      { path: 'type', value: { name: 'isosurface', params: { isoValue: 1.5, alpha: 1 } } },
    ]);
  });

  it('the colors kept (a look paints with its own palette), and hidden params left alone', () => {
    const v = { ...PD.getDefaultValues(Params), colorTheme: { name: 'uniform', params: { value: 7 } }, hidden: 9 };
    expect(resetEdits(Params, v)).toEqual([]);
    expect(resetEdits(Params, v, [])).toEqual([
      { path: 'colorTheme', value: { name: 'uniform', params: { value: 0 } } },
    ]);
  });
});
