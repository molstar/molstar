/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { produce } from '@molstar/core/util/produce';
import { throttleTime } from 'rxjs';
import { Canvas3DContext, Canvas3DParams, type Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import {
  describeDisplayRange,
  getLightMode,
  LightModeParam,
  lightModeProps,
} from '@molstar/graphics/canvas3d/light-mode';
import { PluginCommands } from '@molstar/engine/commands';
import { PluginConfig } from '@molstar/engine/config';
import { StateTransform } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import { deepClone } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamMapping } from '@molstar/core/util/param-mapping';
import type { Mutable } from '@molstar/core/util/type-helpers';
import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';
import type { PluginUIContext } from '@molstar/plugin-ui-v5/context';
import { ParameterMappingControl } from '@molstar/plugin-ui-v5/controls/parameters';
import { limitCanvasSettings } from './canvas-features.js';
import { ViewportHelpContent } from './help.js';

export class SimpleSettingsControl extends PluginUIComponent {
  componentDidMount() {
    if (!this.plugin.canvas3d) return;

    this.subscribe(this.plugin.events.canvas3d.settingsUpdated, () => this.forceUpdate());
    this.subscribe(this.plugin.events.canvas3d.backendChanged, () => this.forceUpdate());

    this.subscribe(
      this.plugin.canvas3d!.camera.stateChanged.pipe(throttleTime(500, undefined, { leading: true, trailing: true })),
      (state) => {
        if (state.radiusMax !== undefined || state.radius !== undefined) {
          this.forceUpdate();
        }
      },
    );
  }

  render() {
    if (!this.plugin.canvas3d) return null;
    return (
      <>
        <ParameterMappingControl mapping={SimpleSettingsMapping} />
        <ViewportHelpContent />
      </>
    );
  }
}

const LayoutOptions = {
  sequence: 'Sequence',
  log: 'Log',
  left: 'Left Panel',
  right: 'Right Panel',
};
type LayoutOptions = keyof typeof LayoutOptions;

const BackendLabels: Record<string, string> = { webgpu: 'WebGPU', webgl2: 'WebGL 2', webgl: 'WebGL 1' };

const SimpleSettingsParams = {
  animate: Canvas3DParams.trackball.params.animate,
  camera: Canvas3DParams.camera,
  background: PD.Group(
    {
      color: PD.Color(Color(0xfcfbf9), { label: 'Background', description: 'Custom background color' }),
      transparent: PD.Boolean(false),
      style: Canvas3DParams.postprocessing.params.background,
    },
    { pivot: 'color' },
  ),
  lighting: PD.Group(
    {
      light: LightModeParam,
      occlusion: Canvas3DParams.postprocessing.params.occlusion,
      shadow: Canvas3DParams.postprocessing.params.shadow,
      outline: Canvas3DParams.postprocessing.params.outline,
      dof: Canvas3DParams.postprocessing.params.dof,
      fog: Canvas3DParams.cameraFog,
    },
    { isFlat: true },
  ),
  clipping: PD.Group<any>(
    {
      ...Canvas3DParams.cameraClipping.params,
    },
    { pivot: 'radius' },
  ),
  layout: PD.MultiSelect([] as LayoutOptions[], PD.objectToOptions(LayoutOptions)),
  advanced: PD.Group({
    illumination: Canvas3DParams.illumination,
    multiSample: Canvas3DParams.multiSample,
    hiZ: Canvas3DParams.hiZ,
    sharpening: Canvas3DParams.postprocessing.params.sharpening,
    bloom: Canvas3DParams.postprocessing.params.bloom,
    toneMapping: Canvas3DParams.postprocessing.params.toneMapping,
    colorSpace: Canvas3DParams.renderer.params.colorSpace,
    resolutionMode: Canvas3DContext.Params.resolutionMode,
    pixelScale: Canvas3DContext.Params.pixelScale,
    transparency: Canvas3DContext.Params.transparency,
    displayRange: Canvas3DContext.Params.displayRange,
    stats: Canvas3DParams.stats,
    backend: PD.Select<string>('', [], {
      label: 'Graphics Backend',
      description: 'Switching creates the representations again',
      isHidden: true,
    }),
  }),
};

type SimpleSettingsParams = typeof SimpleSettingsParams;
const SimpleSettingsMapping = ParamMapping({
  params: (ctx: PluginUIContext) => {
    const params = PD.clone(SimpleSettingsParams);
    // the effects the canvas does not draw (`PluginContext.canvas3dEffects`) hidden
    const effects = ctx.canvas3dEffects;
    for (const group of [params.lighting.params, params.advanced.params] as Record<string, PD.Any>[]) {
      for (const id of ['occlusion', 'shadow', 'outline', 'dof', 'sharpening', 'bloom', 'toneMapping']) {
        if (group[id] && !effects.has(id)) group[id] = { ...group[id], isHidden: true };
      }
    }
    // the optional passes the context does not compose hidden, what the device can't draw disabled
    limitCanvasSettings(ctx, [params.lighting.params, params.advanced.params] as Record<string, PD.Any>[]);
    const controls = ctx.spec.components?.controls;
    if (controls) {
      const options: [LayoutOptions, string][] = [];
      if (controls.top !== 'none') options.push(['sequence', LayoutOptions.sequence]);
      if (controls.bottom !== 'none') options.push(['log', LayoutOptions.log]);
      if (controls.left !== 'none') options.push(['left', LayoutOptions.left]);
      if (controls.right !== 'none') options.push(['right', LayoutOptions.right]);
      params.layout.options = options;
    }
    const bgStyles = ctx.config.get(PluginConfig.Background.Styles) || [];
    if (bgStyles.length > 0) {
      Object.assign(params.background.params.style, {
        presets: deepClone(bgStyles),
        isFlat: false, // so the presets menu is shown
      });
    }
    // the display range in effect beside the light mode and the display range (`describeDisplayRange`)
    const asked = ctx.canvas3dContext?.props.displayRange;
    if (asked) {
      const status = describeDisplayRange(asked, ctx.canvas3dContext);
      for (const [group, key] of [
        [params.lighting.params, 'light'],
        [params.advanced.params, 'displayRange'],
      ] as [Record<string, PD.Any>, string][]) {
        group[key] = { ...group[key], description: `${group[key].description} (${status})` };
      }
    }
    const backends = ctx.graphicsBackends;
    if (backends.length > 1) {
      const ids = Array.from(new Set(backends.map((b) => b.id)));
      Object.assign(params.advanced.params.backend, {
        options: ids.map((id) => [id, BackendLabels[id] ?? id]),
        isHidden: false,
      });
    }
    return params;
  },
  target(ctx: PluginUIContext) {
    const c = ctx.spec.components?.controls;
    const r = ctx.layout.state.regionState;
    const layout: SimpleSettingsParams['layout']['defaultValue'] = [];
    if (r.top !== 'hidden' && (!c || c.top !== 'none')) layout.push('sequence');
    if (r.bottom !== 'hidden' && (!c || c.bottom !== 'none')) layout.push('log');
    if (r.left !== 'hidden' && (!c || c.left !== 'none')) layout.push('left');
    if (r.right !== 'hidden' && (!c || c.right !== 'none')) layout.push('right');
    const { pixelScale, transparency, resolutionMode, displayRange } = ctx.canvas3dContext?.props!;
    const backend: string = ctx.canvas3d?.graphics.capabilities.backend ?? '';
    return { canvas: ctx.canvas3d?.props!, layout, resolutionMode, pixelScale, transparency, displayRange, backend };
  },
})({
  values(props, ctx) {
    const { canvas } = props;
    const renderer = canvas.renderer;

    return {
      layout: props.layout,
      animate: canvas.trackball.animate,
      camera: canvas.camera,
      background: {
        color: renderer.backgroundColor,
        transparent: canvas.transparentBackground,
        style: canvas.postprocessing.background,
      },
      lighting: {
        light: getLightMode(canvas, props.displayRange),
        occlusion: canvas.postprocessing.occlusion,
        shadow: canvas.postprocessing.shadow,
        outline: canvas.postprocessing.outline,
        dof: canvas.postprocessing.dof,
        fog: canvas.cameraFog,
      },
      clipping: {
        ...canvas.cameraClipping,
      },
      advanced: {
        illumination: canvas.illumination,
        multiSample: canvas.multiSample,
        hiZ: canvas.hiZ,
        sharpening: canvas.postprocessing.sharpening,
        bloom: canvas.postprocessing.bloom,
        toneMapping: canvas.postprocessing.toneMapping,
        colorSpace: canvas.renderer.colorSpace,
        resolutionMode: props.resolutionMode,
        pixelScale: props.pixelScale,
        transparency: props.transparency,
        displayRange: props.displayRange,
        stats: canvas.stats,
        backend: props.backend,
      },
    };
  },
  update(s, props) {
    const canvas = props.canvas as Mutable<Canvas3DProps>;
    // the light mode before the change: a mode picked sets its settings over Advanced's (`lightModeProps`)
    const mode = getLightMode(canvas, props.displayRange);
    canvas.trackball.animate = s.animate;
    canvas.camera = s.camera;
    canvas.transparentBackground = s.background.transparent;
    canvas.renderer.backgroundColor = s.background.color;
    canvas.postprocessing.occlusion = s.lighting.occlusion;
    canvas.postprocessing.shadow = s.lighting.shadow;
    canvas.postprocessing.outline = s.lighting.outline;
    canvas.postprocessing.background = s.background.style;
    canvas.cameraFog = s.lighting.fog;
    canvas.cameraClipping = {
      radius: s.clipping.radius,
      near: s.clipping.near,
      far: s.clipping.far,
      minNear: s.clipping.minNear,
    };
    canvas.illumination = s.advanced.illumination;
    canvas.multiSample = s.advanced.multiSample;
    canvas.stats = s.advanced.stats;
    canvas.hiZ = s.advanced.hiZ;
    canvas.postprocessing.sharpening = s.advanced.sharpening;
    canvas.postprocessing.bloom = s.advanced.bloom;
    canvas.postprocessing.toneMapping = s.advanced.toneMapping;
    canvas.renderer.colorSpace = s.advanced.colorSpace;
    canvas.postprocessing.dof = s.lighting.dof;
    const preset = s.lighting.light !== mode ? lightModeProps(s.lighting.light) : undefined;
    if (preset) {
      canvas.renderer.colorSpace = preset.canvas.renderer!.colorSpace!;
      canvas.postprocessing.toneMapping = preset.canvas.postprocessing!.toneMapping!;
    }

    props.layout = s.layout;
    props.resolutionMode = s.advanced.resolutionMode;
    props.pixelScale = s.advanced.pixelScale;
    props.transparency = s.advanced.transparency;
    props.displayRange = preset ? preset.context.displayRange : s.advanced.displayRange;
    props.backend = s.advanced.backend;
  },
  async apply(props, ctx) {
    // the context's props first, silently: the canvas's emit the settings once, both set (a light mode in between
    // read as custom)
    ctx.setCanvas3DContextProps(
      {
        resolutionMode: props.resolutionMode,
        pixelScale: props.pixelScale,
        transparency: props.transparency,
        displayRange: props.displayRange,
      },
      { silent: true },
    );
    await PluginCommands.Canvas3D.SetSettings(ctx, { settings: props.canvas });

    const hideLeft = props.layout.indexOf('left') < 0;
    const state = produce(ctx.layout.state, (s) => {
      s.regionState.top = props.layout.indexOf('sequence') >= 0 ? 'full' : 'hidden';
      s.regionState.bottom = props.layout.indexOf('log') >= 0 ? 'full' : 'hidden';
      s.regionState.left = hideLeft
        ? 'hidden'
        : ctx.behaviors.layout.leftPanelTabName.value === 'none'
          ? 'collapsed'
          : 'full';
      s.regionState.right = props.layout.indexOf('right') >= 0 ? 'full' : 'hidden';
    });
    await PluginCommands.Layout.Update(ctx, { state });

    if (hideLeft) {
      PluginCommands.State.SetCurrentObject(ctx, { state: ctx.state.data, ref: StateTransform.RootRef });
    }

    if (props.backend && props.backend !== ctx.canvas3d?.graphics.capabilities.backend) {
      const backends = ctx.graphicsBackends.filter((b) => b.id === props.backend);
      if (!(await ctx.setGraphicsBackends(backends))) {
        ctx.log.error(`Could not switch to the graphics backend '${props.backend}'`);
      }
      ctx.events.canvas3d.settingsUpdated.next(void 0);
    }
  },
});
