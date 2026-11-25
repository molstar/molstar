/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Per view: the look (the session's, committed) and the device (a preference); the camera model; animations as
// providers; one image path with its dry run; the export model. Follows the canvas design (with the plugin-context design,
// Views).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { CameraState } from './commands.js';

type ColorValue = number | string;

/** The look of a view: `scene.canvas[viewId]` in the session, edited by `canvas.set`. The engine's params, by section. */
export interface CanvasLook {
  background: {
    color: ColorValue;
    transparent: boolean;
    /** off, horizontal gradient, radial gradient, image, skybox; extensions' styles. */
    style: { name: string; params?: object };
  };
  lighting: {
    /** Inclination 150°, azimuth 320°, intensity 0.6. */
    light: readonly { inclination: number; azimuth: number; color: ColorValue; intensity: number }[];
    ambient: { color: ColorValue; intensity: number };
    exposure: number;
  };
  occlusion: { on: boolean; params?: object };
  shadow: { on: boolean; params?: object };
  outline: { on: boolean; params?: object };
  depthOfField: { on: boolean; params?: object };
  bloom: { on: boolean; params?: object };
  fog: { on: boolean; intensity?: number };
  illumination: { on: boolean; params?: object };
  marking: {
    highlightColor: ColorValue;
    selectColor: ColorValue;
    highlightStrength: number;
    selectStrength: number;
    params?: object;
  };
  /** `fov` in degrees. */
  /** Stereo is the device's (`DeviceSettings.stereo`). */
  camera: { projection: 'perspective' | 'orthographic'; fov: number };
  clipping: { radius: number; far: number; minNear: number; radiusFactor: number };
}

/** The device's settings: `plugin.models.settings`, never in a session, never undone (`settings.set { area: 'device' }`). */
export interface DeviceSettings {
  pixelScale: number;
  resolutionMode: string;
  pickScale: number;
  backend: 'auto' | 'webgpu' | 'webgl2' | 'webgl1';
  powerPreference: 'default' | 'high-performance' | 'low-power';
  antialiasing: string;
  sampleCount: number;
  illuminationBudget: number;
  frameRateCap: number;
  renderWhileHidden: boolean;
  xr: 'auto' | 'always' | 'never';
  controls: { rotateSpeed: number; zoomSpeed: number; invert: boolean };
  stereo: boolean;
}

/** `plugin.models.camera.view(id)` and `StructView.camera`: commands write it, it writes Canvas3D. */
export type ViewCamera = ReadonlyState<CameraState>;

export interface CameraModel {
  view(id?: string): ViewCamera;
  /** The camera history for `camera.back`, by view. */
  history(id?: string): ReadonlyState<readonly CameraState[]>;
}

/** `plugin.models.animation`: view state (chosen, params saved in `view`), playing and progress transient. */
export interface AnimationModel {
  readonly available: ReadonlyState<readonly { name: string; label: string }[]>;
  readonly current: ReadonlyState<{ name: string; params: object } | undefined>;
  readonly playing: ReadonlyState<boolean>;
  readonly progress: ReadonlyState<number>;
}

export type ImageSizePreset = 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k';

/** One request for every picture: the screenshot, the preview, a video frame, `StructView.image()`. */
export interface ImageRequest {
  /** Default: the focused view, else 'main'. */
  view?: string;
  /** mm, in: a print size at a DPI (`config.export.image.dpi`). */
  size: ImageSizePreset | { width: number; height: number; unit?: 'px' | 'mm' | 'in'; dpi?: number };
  /** Fractions of the frame. */
  crop?: 'none' | 'auto' | { x: number; y: number; width: number; height: number };
  /** PNG, WebP. */
  transparent?: boolean;
  /** legend: the color themes in use. */
  overlays?: { axes?: boolean; scale?: boolean; legend?: boolean };
  /** 'rgba': raw pixels, for an encoder of the host's (video). */
  format?: 'png' | 'jpeg' | 'webp' | 'rgba';
  /** JPEG, WebP. */
  quality?: number;
  signal?: AbortSignal;
}

export type ImageResult = Blob | Uint8Array;

/** A dry run of `export.image`: resolved, not rendered. */
export interface ExportPlan {
  width: number;
  height: number;
  /** The tile grid's size; 1 when untiled. */
  tiles: number;
  /** The effects a tiled render turns off. */
  off: readonly string[];
  /** The memory estimate. */
  bytes: number;
}

/** `plugin.models.export`: view state, never saved. */
export interface ExportModel {
  /** The request being edited; the output, Image or Animation, with the animation's settings. */
  readonly request: ReadonlyState<ImageRequest & { output: 'image' | 'animation'; animation?: object }>;
  /** Its resolution (the dry run), or the refusal with the bound. */
  readonly plan: ReadonlyState<ExportPlan | { refused: string } | undefined>;
  readonly preview: ReadonlyState<'idle' | 'rendering' | 'settled' | 'stale'>;
  readonly queue: ReadonlyState<{
    running?: { label: string; done: number; of: number; unit: 'tiles' | 'frames' };
    waiting: readonly string[];
  }>;
}
