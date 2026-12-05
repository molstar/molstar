/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { VisualTestCase } from '../framework/test-case.js';
import { OverlayCases } from './overlay.js';
import { PostprocessingCases } from './postprocessing.js';
import { RendererCases } from './renderer.js';

// The linear colour space (`RendererProps.colorSpace`): cases of the other groups again in linear light,
// colours decoded where the shaders read them and encoded by the output step; judged by eye against the same cases in
// display values (`color-space/linear/<id>` beside `<id>`)

/** the cases drawn again in linear light: what mixes colours (lighting, transparency, fog, occlusion, samples, light) */
const LinearOf = [
  'postprocessing/none/primitives',
  'postprocessing/occlusion/default',
  'postprocessing/occlusion/transparent',
  'postprocessing/outline/default',
  'postprocessing/bloom/emissive',
  'postprocessing/bloom/emissive-wide',
  'postprocessing/glow-light/emissive',
  'postprocessing/tone-mapping/bloom',
  'postprocessing/output/flat-background',
  'renderer/camera/fog',
  'renderer/multisample/on',
  'renderer/illumination/default',
  'renderer/illumination/multisample',
  'renderer/marking/highlight-select',
  'renderer/marking/mark-tones',
  // the helpers: the overlay after the output step in display values (the renderer's colours too), as in display
  'overlay/occlusion/x-ray',
  'overlay/handles',
  'screen/axes/canvas',
];

function linear(c: VisualTestCase): VisualTestCase {
  const canvasProps = c.canvasProps ?? {};
  return {
    ...c,
    id: `color-space/linear/${c.id}`,
    description: `${c.id} in linear light`,
    // the group's own: the cases' tags (smoke) not taken over
    tags: undefined,
    canvasProps: { ...canvasProps, renderer: { ...canvasProps.renderer, colorSpace: 'linear' } },
  };
}

/**
 * the cases drawn again on a canvas in the extended range (`Canvas3DContext.Props.displayRange`): its frames keep the
 * light above 1 to the drawing buffer (where the browser confirms it), the capture an image's, standard: each the same
 * as its case (the canvas's paths drawn without errors, an export not changed by them)
 */
const ExtendedOf = [
  'postprocessing/bloom/emissive-wide',
  'postprocessing/tone-mapping/bloom',
  'renderer/multisample/on',
  'renderer/illumination/default',
  'overlay/handles',
];

function extended(c: VisualTestCase): VisualTestCase {
  return {
    ...c,
    id: `color-space/extended/${c.id}`,
    description: `${c.id} on a canvas in the extended range`,
    tags: undefined,
    contextProps: { ...c.contextProps, displayRange: 'extended' },
    // the canvas's frames before the capture
    frames: Math.max(c.frames ?? 0, 2),
  };
}

const byId = new Map([...PostprocessingCases, ...RendererCases, ...OverlayCases].map((c) => [c.id, c]));

function caseOf(id: string) {
  const c = byId.get(id);
  if (!c) throw new Error(`no visual case '${id}' to draw again`);
  return c;
}

export const ColorSpaceCases: VisualTestCase[] = [
  ...LinearOf.map((id) => linear(caseOf(id))),
  ...ExtendedOf.map((id) => extended(caseOf(id))),
];
