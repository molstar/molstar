/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DContext, Canvas3DParams, type Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { StructPlugin } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { DeviceParams } from '../device.js';
import { CanvasPropSides, engineLook, lookOf } from '../look.js';
import { applyProps, propsOfLook } from '../view-props.js';
import { standInCanvasHost } from './stand-in.js';

// v5's Viewport (its `ParameterControls` over every `Canvas3DParams` and `Canvas3DContext.Params`): every param is the
// look's or the device's, and reachable (plugin › Canvas › Look and device).

type Any = Record<string, any>;
const C = Canvas3DParams as unknown as Record<string, PD.Any>;
const Defaults = PD.getDefaultValues(Canvas3DParams) as unknown as Any;
const DeviceDefaults = PD.getDefaultValues(DeviceParams) as unknown as Any;

/** Another value of a param than `v` (the first leaf changed in a group, another case of a mapped one). */
function other(p: PD.Any, v: any): any {
  switch (p.type) {
    case 'number':
      if (p.max === undefined) return v === 0 ? 1 : v / 2;
      return v === p.max ? p.min : p.max;
    case 'boolean':
      return !v;
    case 'select': {
      const o = (p.options as [unknown, string][]).find(([k]) => k !== v);
      return o ? o[0] : v;
    }
    case 'color':
      return v === 0x123456 ? 0x654321 : 0x123456;
    case 'vec3':
      return [1, 2, 3];
    case 'interval':
      return [v[0], v[1] - 1];
    case 'group': {
      for (const [k, q] of Object.entries((p as PD.Group<any>).params)) {
        if ((q as PD.Any).isHidden) continue;
        const n = other(q as PD.Any, v?.[k]);
        if (JSON.stringify(n) !== JSON.stringify(v?.[k])) return { ...v, [k]: n };
      }
      return v;
    }
    case 'mapped': {
      const m = p as PD.Mapped<any>;
      const name = (m.select.options as [string, string][]).map(([k]) => k).find((k) => k !== v.name)!;
      const params = PD.getDefaultValues((m.map(name) as PD.Group<any>).params);
      return { name, params: other(m.map(name), params) };
    }
    default:
      return v;
  }
}

/** Every leaf of the engine's props, by `CanvasPropSides` (a group of one side by its items). */
function leaves(side: 'look' | 'device') {
  const out: [path: string, param: PD.Any][] = [];
  for (const [key, s] of Object.entries(CanvasPropSides as Record<string, unknown>)) {
    const p = C[key];
    if (typeof s === 'string') {
      if (s !== side) continue;
      if (p.type === 'group')
        for (const [i, q] of Object.entries((p as PD.Group<any>).params)) out.push([`${key}.${i}`, q as PD.Any]);
      else out.push([key, p]);
    } else
      for (const [i, t] of Object.entries(s as Record<string, string>))
        if (t === side) out.push([`${key}.${i}`, (p as PD.Group<any>).params[i]]);
  }
  return out;
}

/** The device's defaults that are not the engine's: the checkers behind a transparent background, on; the axes' place. */
const OwnDefaults: Readonly<Record<string, unknown>> = {
  checkeredTransparentBackground: true,
  'camera.helper': DeviceDefaults.cameraHelper,
};

const at = (props: Any, path: string) => path.split('.').reduce((o, k) => o?.[k], props);
const over = (key: string, item: string, v: unknown) => ({ [key]: { ...DeviceDefaults[key], [item]: v } });

/** The device's setting that reaches an engine prop: v5's Viewport item → `settings.set { area: 'device' }`. */
function route(path: string, v: any): Any {
  const [g, i] = path.split('.');
  switch (g) {
    case 'camera':
      if (i === 'stereo') return { stereo: v.name === 'on', stereoCamera: v.params };
      if (i === 'helper') return { cameraHelper: v };
      if (i === 'manualReset') return { manualReset: v };
      break;
    case 'cameraResetDurationMs':
      return over('cameraReset', 'durationMs', v);
    case 'cameraResetEasing':
      return over('cameraReset', 'easing', v);
    case 'cameraResetTrajectory':
      return over('cameraReset', 'trajectory', v);
    case 'multiSample':
    case 'hiZ':
    case 'interaction':
    case 'pointer':
      return over(g, i, v);
    case 'xr':
      return over('xrView', i, v);
    case 'postprocessing':
      return i === 'sharpening' ? { sharpening: v } : over('postprocessing', i, v);
    case 'illumination':
      return i === 'maxIterations' ? { illuminationBudget: v } : over('illuminationPace', i, v);
    case 'renderer':
      return i === 'pickingAlphaThreshold' ? { pickingAlphaThreshold: v } : over('rendering', i, v);
    case 'trackball':
      return i === 'rotateSpeed' || i === 'zoomSpeed' || i === 'animate' ? { [i]: v } : over('trackball', i, v);
    default:
      if (i === undefined && g in DeviceParams) return { [g]: v };
  }
  throw new Error(`No device setting reaches ${path}`);
}

let p: StructPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
beforeAll(async () => {
  p = await testStructPlugin();
  standIn = standInCanvasHost();
  await p.attachCanvas(standIn.host);
  await p.settle();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  p.models.settings.set('device', DeviceDefaults);
  await p.settle();
});

const set = async (values: Any) => {
  await p.commands.run('settings.set', { area: 'device', values });
  await p.settle();
};

describe("v5's Viewport: every canvas param the look's or the device's, and reachable", () => {
  it("every device prop of the engine has a device setting (v5's defaults) that reaches it", async () => {
    const device = leaves('device');
    expect(device.length).toBeGreaterThan(40);
    for (const [path, param] of device) {
      const base = path in OwnDefaults ? OwnDefaults[path] : at(Defaults, path);
      const v = other(param, base);
      expect(v, path).not.toEqual(base);
      await set(route(path, v));
      expect(at(standIn.props, path), path).toEqual(v);
      p.models.settings.set('device', DeviceDefaults);
      await p.settle();
      // v5's default back (the device's own where it has one)
      expect(at(standIn.props, path), path).toEqual(base);
    }
    expect(DeviceDefaults.checkeredTransparentBackground).toBe(true);
  });

  it("every canvas context param (v5's second form) is a device setting", async () => {
    for (const [k, param] of Object.entries(Canvas3DContext.Params)) {
      const v = other(param as PD.Any, (Canvas3DContext.DefaultProps as Any)[k]);
      await set({ [k]: v });
      expect(standIn.contextProps[k], k).toBe(v);
      expect(DeviceDefaults[k], k).toBe((Canvas3DContext.DefaultProps as Any)[k]);
    }
  });

  it("every look prop of the engine is the look's: read into it and written back (`canvas.set`'s path)", () => {
    for (const [path, param] of leaves('look')) {
      const v = other(param, at(Defaults, path));
      if (JSON.stringify(v) === JSON.stringify(at(Defaults, path))) continue;
      const [g, i] = path.split('.');
      const props = applyProps(Defaults as Canvas3DProps, { [g]: i ? { ...Defaults[g], [i]: v } : v } as never);
      const back = applyProps(Defaults as Canvas3DProps, propsOfLook(lookOf(props), Defaults as Canvas3DProps));
      expect(at(back, path), path).toEqual(v);
    }
  });
});

describe('the device, by group: set and read back through the engine', () => {
  it('postprocessing: on and its antialiasing (SMAA by default)', async () => {
    expect(standIn.props.postprocessing.antialiasing.name).toBe('smaa');
    await set({ postprocessing: { enabled: false, antialiasing: { name: 'fxaa', params: {} } } });
    expect(standIn.props.postprocessing.enabled).toBe(false);
    expect(standIn.props.postprocessing.antialiasing.name).toBe('fxaa');
  });

  it('transparency and picking: the checkered background, depth peeling passes, volumes, pick padding and alpha', async () => {
    await set({
      checkeredTransparentBackground: false,
      dpoitIterations: 4,
      volumeResolutionScale: 1,
      pickPadding: 1,
      pickingAlphaThreshold: 0.2,
    });
    expect(standIn.props).toMatchObject({
      checkeredTransparentBackground: false,
      dpoitIterations: 4,
      volumeResolutionScale: 1,
      pickPadding: 1,
      renderer: { pickingAlphaThreshold: 0.2 },
    });
  });

  it('a transparent background shows checkers on the canvas by default (the device may turn them off)', async () => {
    await p.commands.run('canvas.set', { look: { background: { transparent: true } } });
    await p.settle();
    expect(standIn.props).toMatchObject({ transparentBackground: true, checkeredTransparentBackground: true });
    await set({ checkeredTransparentBackground: false });
    expect(standIn.props).toMatchObject({ transparentBackground: true, checkeredTransparentBackground: false });
    await p.commands.run('canvas.set', { look: { background: { transparent: false } } });
    await p.settle();
  });

  it("the camera's reset: duration and easing (v5's 250 ms, linear), manual reset", async () => {
    expect(DeviceDefaults.cameraReset).toMatchObject({ durationMs: 250, easing: 'linear' });
    await set({
      cameraReset: { ...DeviceDefaults.cameraReset, durationMs: 600, easing: 'cubic-in-out' },
      manualReset: true,
    });
    expect(standIn.props).toMatchObject({ cameraResetDurationMs: 600, cameraResetEasing: 'cubic-in-out' });
    expect(standIn.props.camera.manualReset).toBe(true);
  });

  it("the trackball's others: pan and move speeds, fly mode, damping; the speeds and spin kept", async () => {
    await set({
      rotateSpeed: 8,
      trackball: { ...DeviceDefaults.trackball, panSpeed: 2, flyMode: true, staticMoving: false },
    });
    expect(standIn.props.trackball).toMatchObject({ rotateSpeed: 8, panSpeed: 2, flyMode: true, staticMoving: false });
  });

  it("stereo's eyes: separation and focus, while stereo is on", async () => {
    await set({ stereo: true, stereoCamera: { eyeSeparation: 0.05, focus: 12 } });
    expect(standIn.props.camera.stereo).toEqual({ name: 'on', params: { eyeSeparation: 0.05, focus: 12 } });
    await set({ stereo: false });
    expect(standIn.props.camera.stereo.name).toBe('off');
  });
});
