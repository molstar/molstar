/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { GroupControl } from '../parameters.js';

const params = { severity: PD.Numeric(1, { min: 0, max: 1, step: 0.1 }) };
const group = PD.Group(params, { presets: [[{ severity: 0.6 }, 'Moderate']] });

describe('a group with presets', () => {
  it("shows its presets button inside a mapped param's case (an effect's on/off), as on its own", () => {
    const props = { name: 'on', param: group, value: { severity: 1 }, onChange: () => {}, isDisabled: false };
    expect(renderToStaticMarkup(<GroupControl {...props} />)).toContain('Presets');
    expect(renderToStaticMarkup(<GroupControl {...props} inMapped />)).toContain('Presets');
    // without presets: none
    const plain = { ...props, param: PD.Group(params) };
    expect(renderToStaticMarkup(<GroupControl {...plain} inMapped />)).not.toContain('Presets');
  });
});
