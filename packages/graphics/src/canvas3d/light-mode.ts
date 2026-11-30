/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps, DisplayRangeSetting, PartialCanvas3DProps } from './canvas3d.js';
import { ToneMappingParams, type ToneMappingProps } from './effects/params.js';

// The light mode (one light setting): three of the colour and light settings' combinations that make
// sense, as one choice; a preset over the canvas's colour space (`renderer.colorSpace`) and tone mapping
// (`postprocessing.toneMapping`) and its context's display range (`Canvas3DContext.Props.displayRange`: the drawing
// buffer's), not a setting of its own: the mode is read from them, `custom` where they are none of the three

export type LightMode = 'classic' | 'natural' | 'hdr' | 'custom';

export const LightModeParam = PD.Select<LightMode>(
  'classic',
  [
    ['classic', 'Classic'],
    ['natural', 'Natural'],
    ['hdr', 'HDR'],
    ['custom', 'Custom'],
  ],
  {
    label: 'Light',
    description:
      'Classic: as Mol* always drew. Natural: lighting and blending in linear light, bright light rolled off by tone mapping (neutral). HDR: as natural, and on an HDR screen the light above white shown brighter than white. Custom: the colour space, tone mapping or display range set otherwise',
  },
);

/** Tone mapping as the natural and HDR modes set it: on, neutral, its exposure and white at their defaults */
const ModeToneMapping: ToneMappingProps = { name: 'on', params: PD.getDefaultValues(ToneMappingParams) };

type Preset = { colorSpace: 'display' | 'linear'; toneMapping: ToneMappingProps; displayRange: DisplayRangeSetting };

const Presets: { [M in Exclude<LightMode, 'custom'>]: Preset } = {
  classic: { colorSpace: 'display', toneMapping: { name: 'off', params: {} }, displayRange: 'standard' },
  natural: { colorSpace: 'linear', toneMapping: ModeToneMapping, displayRange: 'standard' },
  hdr: { colorSpace: 'linear', toneMapping: ModeToneMapping, displayRange: 'auto' },
};

function sameToneMapping(a: ToneMappingProps | undefined, b: ToneMappingProps) {
  if (!a || a.name !== b.name) return false;
  if (a.name === 'off') return true;
  const p = a.params;
  const q = (b as Extract<ToneMappingProps, { name: 'on' }>).params;
  return p.operator === q.operator && p.exposure === q.exposure && p.white === q.white;
}

/**
 * The light mode of the canvas's props `p` and its context's display range: the preset they are, `custom` where none
 */
export function getLightMode(
  p: Pick<Canvas3DProps, 'renderer' | 'postprocessing'>,
  displayRange: DisplayRangeSetting,
): LightMode {
  for (const mode of ['classic', 'natural', 'hdr'] as const) {
    const preset = Presets[mode];
    if (
      p.renderer.colorSpace === preset.colorSpace &&
      displayRange === preset.displayRange &&
      sameToneMapping(p.postprocessing.toneMapping, preset.toneMapping)
    ) {
      return mode;
    }
  }
  return 'custom';
}

/** What a light mode sets: the canvas's props and its context's display range */
export interface LightModeProps {
  readonly canvas: PartialCanvas3DProps;
  readonly context: { readonly displayRange: DisplayRangeSetting };
}

/** What `mode` sets (`LightModeProps`); none for `custom` (kept as they are) */
export function lightModeProps(mode: LightMode): LightModeProps | undefined {
  if (mode === 'custom') return undefined;
  const preset = Presets[mode];
  return {
    canvas: {
      renderer: { colorSpace: preset.colorSpace },
      postprocessing: { toneMapping: structuredClone(preset.toneMapping) },
    },
    context: { displayRange: preset.displayRange },
  };
}

/**
 * The display range in effect, said for the settings: `asked` the context's setting, `context` the canvas context
 * (`Canvas3DContext.displayRange`, in effect; `hdrScreen`)
 */
export function describeDisplayRange(
  asked: DisplayRangeSetting,
  context: { readonly displayRange?: string; readonly hdrScreen?: boolean } | undefined,
): string {
  if (asked === 'standard') return 'HDR: off';
  if (context?.displayRange === 'extended') {
    return context.hdrScreen ? 'HDR: on (this screen)' : 'HDR: forced on, but this screen is not HDR';
  }
  if (!context?.hdrScreen) return 'HDR: not available (this screen is not HDR)';
  return 'HDR: not available (needs WebGPU and a browser that shows a canvas above white)';
}

/**
 * The image format an export takes in `mode` until one is picked: JPEG HDR (a gain map JPEG) in the HDR mode, whose
 * light above white a standard image would clip; PNG otherwise
 */
export function lightModeImageFormat(mode: LightMode, transparent = false): 'png' | 'jpeg-hdr' {
  // JPEG keeps no alpha: a transparent image stays PNG
  return mode === 'hdr' && !transparent ? 'jpeg-hdr' : 'png';
}
