/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Backgrounds' Struct* plugin part (the design's Backgrounds; plugin › Canvas › Background styles): v5's four styles
// (Off, Light Radial Gradient, Normal Cells Image, Purple Nebula Skybox) offered beside the background's own params, its
// Presets. Eager: the part is the styles' names and their files' addresses, a few hundred bytes; the images are lazy by
// nature, read by the engine only when a style that names them is drawn.

import type { StructExtension } from '@molstar/struct-plugin';
import type { BackgroundStyle } from '@molstar/struct-plugin/features/canvas/model';

// from https://visualsonline.cancer.gov/details.cfm?imageid=2304, public domain
import image_cells from './images/cells.jpg';
// created with http://alexcpeterson.com/spacescape/
import face_nebula_nx from './skyboxes/nebula/nebula_left2.jpg';
import face_nebula_ny from './skyboxes/nebula/nebula_bottom4.jpg';
import face_nebula_nz from './skyboxes/nebula/nebula_back6.jpg';
import face_nebula_px from './skyboxes/nebula/nebula_right1.jpg';
import face_nebula_py from './skyboxes/nebula/nebula_top3.jpg';
import face_nebula_pz from './skyboxes/nebula/nebula_front5.jpg';

export const BackgroundsId = 'backgrounds';

/** v5's styles (its `Backgrounds` behavior's `PluginConfig.Background.Styles`), the same names and values. */
export const BackgroundStyles: readonly BackgroundStyle[] = [
  { id: 'backgrounds.off', label: 'Off', style: { name: 'off', params: {} } },
  {
    id: 'backgrounds.light-radial-gradient',
    label: 'Light Radial Gradient',
    style: {
      name: 'radialGradient',
      params: { centerColor: 0xffffff, edgeColor: 0x808080, ratio: 0.2, coverage: 'viewport' },
    },
  },
  {
    id: 'backgrounds.cells',
    label: 'Normal Cells Image',
    style: {
      name: 'image',
      params: {
        source: { name: 'url', params: image_cells },
        lightness: 0,
        saturation: 0,
        opacity: 1,
        blur: 0,
        coverage: 'viewport',
      },
    },
  },
  {
    id: 'backgrounds.nebula',
    label: 'Purple Nebula Skybox',
    style: {
      name: 'skybox',
      params: {
        faces: {
          name: 'urls',
          params: {
            nx: face_nebula_nx,
            ny: face_nebula_ny,
            nz: face_nebula_nz,
            px: face_nebula_px,
            py: face_nebula_py,
            pz: face_nebula_pz,
          },
        },
        lightness: 0,
        saturation: 0,
        opacity: 1,
        blur: 0.3,
        rotation: { x: 0, y: 0, z: 0 },
      },
    },
  },
];

/** Backgrounds: compose it in `extensions`; its styles are the canvas background's Presets (no viewer part). */
export const Backgrounds: StructExtension = {
  id: BackgroundsId,
  title: 'Backgrounds',
  // a composition without the canvas feature has no background to offer them to
  init: (ctx) => ctx.models.canvas?.addBackgroundStyles(BackgroundStyles),
};
