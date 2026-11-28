/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, type Canvas3DProps } from '../canvas3d.js';
import { describeDisplayRange, getLightMode, type LightMode, lightModeProps } from '../light-mode.js';

const defaults = () => PD.getDefaultValues(Canvas3DParams) as Canvas3DProps;

/** `p` with the canvas props of `mode` set, and the display range it sets */
function withMode(p: Canvas3DProps, mode: LightMode) {
  const { canvas, context } = lightModeProps(mode)!;
  const props: Canvas3DProps = {
    ...p,
    renderer: { ...p.renderer, ...canvas.renderer },
    postprocessing: { ...p.postprocessing, ...canvas.postprocessing } as Canvas3DProps['postprocessing'],
  };
  return { props, displayRange: context.displayRange };
}

describe('the light mode', () => {
  it('is classic by default, and each mode read back from what it sets', () => {
    expect(getLightMode(defaults(), 'standard')).toBe('classic');
    for (const mode of ['classic', 'natural', 'hdr'] as const) {
      const { props, displayRange } = withMode(defaults(), mode);
      expect(getLightMode(props, displayRange)).toBe(mode);
    }
    const hdr = lightModeProps('hdr')!;
    expect(hdr.canvas.renderer?.colorSpace).toBe('linear');
    expect(hdr.context.displayRange).toBe('auto');
    expect(hdr.canvas.postprocessing?.toneMapping).toMatchObject({ name: 'on', params: { operator: 'neutral' } });
    expect(lightModeProps('custom')).toBeUndefined();
  });

  it('is custom where one of its settings is changed by hand', () => {
    const { props: natural } = withMode(defaults(), 'natural');
    const tm = natural.postprocessing.toneMapping as Extract<
      Canvas3DProps['postprocessing']['toneMapping'],
      { name: 'on' }
    >;
    const tweaked = { ...tm, params: { ...tm.params, exposure: 0.5 } };
    const exposed = { ...natural, postprocessing: { ...natural.postprocessing, toneMapping: tweaked } };
    expect(getLightMode(exposed, 'standard')).toBe('custom');
    expect(getLightMode(natural, 'extended')).toBe('custom');
    expect(getLightMode({ ...natural, renderer: { ...natural.renderer, colorSpace: 'display' } }, 'standard')).toBe(
      'custom',
    );
  });

  it('says the display range in effect and why', () => {
    expect(describeDisplayRange('standard', { displayRange: 'standard', hdrScreen: true })).toBe('HDR: off');
    expect(describeDisplayRange('auto', { displayRange: 'extended', hdrScreen: true })).toBe('HDR: on (this screen)');
    expect(describeDisplayRange('auto', { displayRange: 'standard', hdrScreen: false })).toContain('not HDR');
    expect(describeDisplayRange('auto', { displayRange: 'standard', hdrScreen: true })).toContain('needs WebGPU');
    expect(describeDisplayRange('extended', { displayRange: 'extended', hdrScreen: false })).toContain('forced');
  });
});
