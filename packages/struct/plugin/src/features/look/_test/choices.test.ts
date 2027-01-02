/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { TrajectoryIndexColorThemeProvider } from '@molstar/graphics/theme/color/trajectory-index';
import { Model } from '@molstar/model/model/structure';
import { modelsOfCif, structureOfModels } from '../../../testing.js';
import { hemeCif } from '../../../testing-cifs.js';
import { ThemeApplies } from '../choices.js';

describe('where a theme not loaded yet applies', () => {
  it('Trajectory Index: where any model is of a trajectory, as the theme says', async () => {
    const [[alone], [frame]] = [await modelsOfCif(hemeCif()), await modelsOfCif(hemeCif())];
    Model.TrajectoryInfo.set(frame, { index: 1, size: 2 });
    for (const [models, applies] of [
      [[alone], false],
      [[alone, frame], true],
      [[frame, alone], true],
    ] as const) {
      const structure = await structureOfModels(...models);
      expect(ThemeApplies['trajectory-index'](structure)).toBe(applies);
      expect(TrajectoryIndexColorThemeProvider.isApplicable({ structure })).toBe(applies);
    }
  });
});
