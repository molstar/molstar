/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ICamera } from '@molstar/graphics/canvas3d/camera';
import type { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import {
  type EffectIO,
  type EffectLight,
  type EffectStatus,
  type EffectView,
  type ScreenEffect,
  updateBounds,
} from '@molstar/graphics/canvas3d/effects/effect';
import { getHdrColorType } from '@molstar/graphics/canvas3d/passes/hdr';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { MaxLightCount, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { acquireRuntimeProgram, type RuntimeProgram } from '@molstar/graphics/gl/runtime-program';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { checkBackgroundParams, createParamsValues, paramsSchema, updateParamsValues } from './params.js';
import { DefaultShaderBackgroundPresets, type ShaderBackgroundPreset } from './presets.js';
import {
  type BackgroundLanguage,
  getSourceReads,
  type SourceReads,
  toUserLine,
  userLineOffset,
  wrapSource,
} from './wrapper.js';
// the composite of a background drawn at a fraction of the view, per backend (a build of one backend stubs the other's)
import './composite.glsl-programs.js';
import './composite.wgsl-programs.js';

/** The effect's key in the canvas props' `postprocessing` */
export const ShaderBackgroundId = 'shaderBackground';

/** A preset chosen, by its id, and the values of its params (`ShaderBackgroundPreset.params`) */
export interface ShaderBackgroundPresetValue {
  readonly name: string;
  readonly params: Record<string, unknown>;
}

function getParams(presets: readonly ShaderBackgroundPreset[]) {
  const map: Record<string, PD.Group<any>> = {};
  for (const p of presets) map[p.id] = PD.Group(p.params ?? {}, { isFlat: true });
  return {
    preset: PD.MappedStatic(presets[0]?.id ?? '', map, {
      options: presets.map((p) => [p.id, p.label] as [string, string]),
      description: 'The background, and what it lets change: a session keeps its name and values, not its code',
    }) as PD.Mapped<ShaderBackgroundPresetValue>,
    follow: PD.Boolean(true, {
      description: 'Turns and moves with the camera: off, it stays as seen from a fixed view whatever the camera does',
    }),
    animate: PD.Boolean(true, { description: 'Runs with the time: off, it shows the time below' }),
    speed: PD.Numeric(1, { min: 0, max: 10, step: 0.05 }, { hideIf: (p) => !p.animate, immediateUpdate: true }),
    time: PD.Numeric(0, { min: 0, max: 1000, step: 0.1 }, { hideIf: (p) => p.animate, immediateUpdate: true }),
    frameRate: PD.Numeric(
      30,
      { min: 1, max: 120, step: 1 },
      { description: 'The most frames a second it asks for when only it changes', hideIf: (p) => !p.animate },
    ),
    resolution: PD.Numeric(
      1,
      { min: 0.25, max: 1, step: 0.05 },
      { description: 'Drawn at a fraction of the view and scaled up: for costly shaders of smooth images' },
    ),
  };
}

export type ShaderBackgroundParams = ReturnType<typeof getParams>;
export type ShaderBackgroundValues = PD.Values<ShaderBackgroundParams>;
export type ShaderBackgroundProps = { name: 'on'; params: ShaderBackgroundValues } | { name: 'off'; params: {} };

/**
 * Where a canvas's shader background is (`getShaderBackgroundState`): compiling, ready (what the code reads), or an
 * error (a preset not listed, or the compile: the lines in the preset's code, for an app's own presets)
 */
export type ShaderBackgroundState =
  | { readonly state: 'off' | 'compiling' }
  | { readonly state: 'ready'; readonly language: BackgroundLanguage; readonly reads: SourceReads }
  | {
      readonly state: 'error';
      readonly language?: BackgroundLanguage;
      readonly errors: readonly { readonly message: string; readonly line?: number; readonly column?: number }[];
    };

const Off: ShaderBackgroundState = { state: 'off' };
/**
 * The states per context, by the props they are of (`stateKey`): a plan for other props (`Canvas3D.prepare`, a
 * snapshot's precompile) writes its own, not the live one's
 */
const States = new WeakMap<GraphicsContext, Map<string, ShaderBackgroundState>>();

/** what a state is of: the preset, and whether drawn at a fraction of the view (another program) */
function stateKey(props: ShaderBackgroundProps) {
  return props.name === 'on' ? `${props.params.preset.name}|${props.params.resolution >= 1 ? 1 : 0}` : 'off';
}

const Languages: Readonly<Record<BackgroundLanguage, string>> = { glsl: 'GLSL', wgsl: 'WGSL' };

/** The state said for the settings (`ScreenEffect.status`): undefined where it draws or is off */
export function statusOf(state: ShaderBackgroundState): EffectStatus | undefined {
  switch (state.state) {
    case 'off':
    case 'ready':
      return undefined;
    case 'compiling':
      return { state: 'pending', message: 'Compiling the shader.' };
    case 'error': {
      const compiled = state.language !== undefined;
      const message = compiled
        ? `The ${Languages[state.language!]} code does not compile.`
        : `${state.errors[0]?.message ?? 'The code cannot be used'}.`.replace(/\.\.$/, '.');
      return compiled ? { state: 'error', message, errors: state.errors } : { state: 'error', message };
    }
  }
}

/** Where the shader background of `props` is on the canvas of `graphics` (its last plan's): for the settings */
export function getShaderBackgroundState(
  graphics: GraphicsContext,
  props: ShaderBackgroundProps,
): ShaderBackgroundState {
  if (props.name !== 'on') return Off;
  return States.get(graphics)?.get(stateKey(props)) ?? Off;
}

function setShaderBackgroundState(
  graphics: GraphicsContext,
  props: ShaderBackgroundProps,
  state: ShaderBackgroundState,
) {
  let states = States.get(graphics);
  if (!states) States.set(graphics, (states = new Map()));
  states.set(stateKey(props), state);
}

/**
 * The background's time per context, in s since it first drew there (the canvas's clock is absolute: its ms since the
 * page or process started, past single precision's steps in a shader after a while): its origin, the clock and the
 * background's time of the last frame of a view, which an image pass (no view) draws at; and where the speed last
 * changed, so that the time goes on from there, not jumps (`offsetClock`, `offsetTime`)
 */
interface Clock {
  origin: number;
  last: number;
  time: number;
  speed: number;
  offsetClock: number;
  offsetTime: number;
}
const Clocks = new WeakMap<GraphicsContext, Clock>();

/**
 * The background's time of a frame of `graphics` at `speed` (`viewTime`: the view's, in ms; undefined: an image
 * pass's, the last view frame's)
 */
function getClockTime(graphics: GraphicsContext, viewTime: number | undefined, speed: number) {
  let clock = Clocks.get(graphics);
  if (viewTime === undefined) return clock?.time ?? 0;
  if (!clock) {
    clock = { origin: viewTime, last: 0, time: 0, speed, offsetClock: 0, offsetTime: 0 };
    Clocks.set(graphics, clock);
  }
  if (clock.speed !== speed) {
    clock.offsetTime += (clock.last - clock.offsetClock) * clock.speed;
    clock.offsetClock = clock.last;
    clock.speed = speed;
  }
  clock.last = (viewTime - clock.origin) / 1000;
  clock.time = clock.offsetTime + (clock.last - clock.offsetClock) * speed;
  return clock.time;
}

/** The pointer of the last view frame per context (uv of its view, bottom-left), which an image pass draws with */
const LastPointers = new WeakMap<GraphicsContext, Vec2>();

const BaseSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  uBgTime: UniformSpec('f'),
  uBgDelta: UniformSpec('f'),
  uBgFrame: UniformSpec('f'),
  uBgPointer: UniformSpec('v2'),
  uBgPointerDown: UniformSpec('b'),
  uBgCameraPosition: UniformSpec('v3'),
  uBgCameraDirection: UniformSpec('v3'),
  uBgCameraUp: UniformSpec('v3'),
  /** what the camera looks at: with its position, the distance a preset lays its layers at (`BackgroundInput.cameraTarget`) */
  uBgCameraTarget: UniformSpec('v3'),
  /** the scene's lights (`EffectIO.light`): their count, directions in view space, colours, and the ambient colour */
  uBgLightCount: UniformSpec('i'),
  uBgLightDirection: UniformSpec('v3[]', undefined, undefined, MaxLightCount),
  uBgLightColor: UniformSpec('v3[]', undefined, undefined, MaxLightCount),
  uBgAmbientColor: UniformSpec('v3'),
  uBgRayRight: UniformSpec('v3'),
  uBgRayUp: UniformSpec('v3'),
  uBgView: UniformSpec('m4'),
  uBgProjection: UniformSpec('m4'),
  uBgNear: UniformSpec('f'),
  uBgFar: UniformSpec('f'),
  uBgFov: UniformSpec('f'),
  uBgOrthographic: UniformSpec('b'),
  uBgLinear: UniformSpec('b'),
  uBgOutputLinear: UniformSpec('b'),
};
/** the inputs' uniforms, and those of the preset's params (`uBgParam_<name>`, `paramsSchema`) */
type SchemaValues = Values<typeof BaseSchema> & Record<string, ValueCell<any>>;

function createValues(
  input: EffectIO['input'],
  width: number,
  height: number,
  preset: ShaderBackgroundPreset,
): SchemaValues {
  return {
    ...createParamsValues(preset.params),
    ...QuadValues,
    tColor: ValueCell.create(input),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uViewport: ValueCell.create(Vec4()),
    uBgTime: ValueCell.create(0),
    uBgDelta: ValueCell.create(0),
    uBgFrame: ValueCell.create(0),
    uBgPointer: ValueCell.create(Vec2()),
    uBgPointerDown: ValueCell.create(false),
    uBgCameraPosition: ValueCell.create(Vec3()),
    uBgCameraDirection: ValueCell.create(Vec3.create(0, 0, -1)),
    uBgCameraUp: ValueCell.create(Vec3.create(0, 1, 0)),
    uBgCameraTarget: ValueCell.create(Vec3.create(0, 0, -1)),
    uBgLightCount: ValueCell.create(0),
    uBgLightDirection: ValueCell.create(new Array<number>(MaxLightCount * 3).fill(0)),
    uBgLightColor: ValueCell.create(new Array<number>(MaxLightCount * 3).fill(0)),
    uBgAmbientColor: ValueCell.create(Vec3()),
    uBgRayRight: ValueCell.create(Vec3.create(1, 0, 0)),
    uBgRayUp: ValueCell.create(Vec3.create(0, 1, 0)),
    uBgView: ValueCell.create(Mat4.identity()),
    uBgProjection: ValueCell.create(Mat4.identity()),
    uBgNear: ValueCell.create(0.1),
    uBgFar: ValueCell.create(100),
    uBgFov: ValueCell.create(Math.PI / 4),
    uBgOrthographic: ValueCell.create(false),
    uBgLinear: ValueCell.create(false),
    uBgOutputLinear: ValueCell.create(false),
  };
}

const forward = Vec3();
const right = Vec3();
const up = Vec3();

/** The camera's inputs: its basis, and the rays' span at the view's aspect (perspective rays, as a skybox's) */
/** The view of a background that does not follow the camera: from +z, a unit away, toward the origin, y up */
const FixedEye = Vec3.create(0, 0, 1);
const FixedTarget = Vec3.create(0, 0, 0);
const FixedUp = Vec3.create(0, 1, 0);
const fixedView = Mat4.lookAt(Mat4(), FixedEye, FixedTarget, FixedUp);

/** The camera's inputs, or a fixed view's (`follow` off) with the camera's field of view and projection */
function updateCamera(values: SchemaValues, camera: ICamera, aspect: number, follow: boolean) {
  const { fov, mode } = camera.state;
  const position = follow ? camera.state.position : FixedEye;
  const target = follow ? camera.state.target : FixedTarget;
  const cameraUp = follow ? camera.state.up : FixedUp;
  Vec3.normalize(forward, Vec3.sub(forward, target, position));
  Vec3.normalize(right, Vec3.cross(right, forward, cameraUp));
  Vec3.cross(up, right, forward);
  const tanHalf = Math.tan(fov / 2);
  ValueCell.update(values.uBgCameraPosition, Vec3.copy(values.uBgCameraPosition.ref.value, position));
  ValueCell.update(values.uBgCameraDirection, Vec3.copy(values.uBgCameraDirection.ref.value, forward));
  ValueCell.update(values.uBgCameraUp, Vec3.copy(values.uBgCameraUp.ref.value, up));
  ValueCell.update(values.uBgCameraTarget, Vec3.copy(values.uBgCameraTarget.ref.value, target));
  ValueCell.update(values.uBgRayRight, Vec3.scale(values.uBgRayRight.ref.value, right, tanHalf * aspect));
  ValueCell.update(values.uBgRayUp, Vec3.scale(values.uBgRayUp.ref.value, up, tanHalf));
  ValueCell.update(values.uBgView, Mat4.copy(values.uBgView.ref.value, follow ? camera.view : fixedView));
  ValueCell.update(values.uBgProjection, Mat4.copy(values.uBgProjection.ref.value, camera.projection));
  ValueCell.updateIfChanged(values.uBgNear, camera.near);
  ValueCell.updateIfChanged(values.uBgFar, camera.far);
  ValueCell.updateIfChanged(values.uBgFov, fov);
  ValueCell.updateIfChanged(values.uBgOrthographic, mode === 'orthographic');
}

/** The lights where the frame tells none (an effect drawn without a renderer): Mol*'s default, one key light */
const DefaultLight: EffectLight = {
  count: 1,
  // the renderer's convention, the way the light travels: Mol*'s default, inclination 150° and azimuth 320°
  direction: [0.383, -0.321, -0.866],
  color: [0.6, 0.6, 0.6],
  ambient: [0.4, 0.4, 0.4],
};

/** The scene's lights into the uniforms: changed only where they did */
function updateLight(values: SchemaValues, light: EffectLight = DefaultLight) {
  const count = Math.min(light.count, MaxLightCount);
  ValueCell.updateIfChanged(values.uBgLightCount, count);
  for (const [cell, from] of [
    [values.uBgLightDirection, light.direction],
    [values.uBgLightColor, light.color],
  ] as const) {
    const to = cell.ref.value as number[];
    let changed = false;
    for (let k = 0; k < count * 3; ++k) {
      if (to[k] !== from[k]) {
        to[k] = from[k];
        changed = true;
      }
    }
    if (changed) ValueCell.update(cell, to);
  }
  const ambient = values.uBgAmbientColor.ref.value;
  if (ambient[0] !== light.ambient[0] || ambient[1] !== light.ambient[1] || ambient[2] !== light.ambient[2]) {
    ValueCell.update(values.uBgAmbientColor, Vec3.set(ambient, light.ambient[0], light.ambient[1], light.ambient[2]));
  }
}

/**
 * The pointer in uv of the view (bottom-left), and whether a button is held over it; an image pass (no view) the last
 * view frame's, no button held
 */
function updatePointer(
  graphics: GraphicsContext,
  values: SchemaValues,
  view: EffectView | undefined,
  viewport: EffectIO['viewport'],
) {
  const uv = values.uBgPointer.ref.value;
  if (!view) {
    const last = LastPointers.get(graphics);
    if (last) ValueCell.update(values.uBgPointer, Vec2.copy(uv, last));
    ValueCell.updateIfChanged(values.uBgPointerDown, false);
    return;
  }
  const { pointer } = view;
  const u = (pointer.x - viewport.x) / viewport.width;
  const v = 1 - (pointer.y - viewport.y) / viewport.height;
  ValueCell.update(values.uBgPointer, Vec2.set(uv, u, v));
  ValueCell.updateIfChanged(values.uBgPointerDown, pointer.inside && pointer.buttons !== 0);
  let last = LastPointers.get(graphics);
  if (!last) LastPointers.set(graphics, (last = Vec2()));
  Vec2.set(last, u, v);
}

/** The composite of a background drawn at a fraction of the view (`resolution` below 1): the scene over it */
const CompositeShaderCode = ShaderCode('shader-background-composite');

const CompositeSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tBackground: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uSceneTexSizeInv: UniformSpec('v2'),
  /** of the background's target, for its bounded read (`bounded`, `read_tBackground`) */
  uTexSizeInv: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  /** the view's rectangle in the background's target */
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
};
type CompositeValues = Values<typeof CompositeSchema>;

/** the program and renderable of one code in one language */
interface Drawn {
  readonly code: string;
  readonly preset: ShaderBackgroundPreset;
  /** the scene composited by the program (`resolution` 1), else by `CompositeShaderCode` */
  readonly composite: boolean;
  readonly language: BackgroundLanguage;
  readonly lineCount: number;
  /** the wrapper's line breaks before the code (`userLineOffset`: its params' struct among them) */
  readonly lineOffset: number;
  readonly reads: SourceReads;
  readonly program: RuntimeProgram;
  readonly renderable: ComputeRenderable<SchemaValues>;
  readonly values: SchemaValues;
}

/** a code whose render item could not be made (its source not preprocessed): its errors, not made again */
interface Failed {
  readonly code: string;
  readonly composite: boolean;
  readonly failed: readonly { readonly message: string }[];
}

/** the programs kept of codes not drawn by a view (a snapshot's precompile, the last preset) beyond those drawn */
const KeptPrograms = 4;

/** a view's frames of the background: their count since its code changed, the last one's time, its next one's timer */
interface ViewFrames {
  code: string | undefined;
  frame: number;
  lastTime: number | undefined;
  timer: ReturnType<typeof setTimeout> | undefined;
}

/**
 * A background drawn by a fragment shader, one of `presets` (the default's, or an app's own: code that ships with it,
 * never a user's): an underlay (`ScreenEffect.underlay`), the scene composited over it; live where its code reads the
 * time, drawn again on pointer moves where it reads the pointer. A preset's code is a `background` function of a
 * `BackgroundInput` (`wrapper.ts`) in GLSL for WebGL and WGSL for WebGPU. It draws once its program compiled
 * (`GraphicsContext.getProgramStatus`), never blocking a frame; its state for the settings:
 * `getShaderBackgroundState`
 */
export function createShaderBackgroundEffect(
  presets: readonly ShaderBackgroundPreset[] = DefaultShaderBackgroundPresets,
): ScreenEffect<ShaderBackgroundProps> {
  for (const preset of presets) {
    const invalid = checkBackgroundParams(preset.params);
    if (invalid) throw new Error(`Shader background preset '${preset.id}': ${invalid}`);
  }
  const params = getParams(presets);
  const param = PD.MappedStatic(
    'off',
    { on: PD.Group(params), off: PD.Group({}) },
    {
      cycle: true,
      label: 'Shader Background',
      description: 'A background drawn by a shader: a sky, stars, clouds, ...',
      hideIf: (p) => p.enabled === false,
    },
  );

  const byId = new Map(presets.map((p) => [p.id, p]));
  /** what each preset's code reads per language, made once (the pointer's asked per move) */
  const readsOf = new Map(
    presets.map((p) => [p, { glsl: getSourceReads(p.glsl), wgsl: getSourceReads(p.wgsl) }] as const),
  );
  const presetOf = (props: ShaderBackgroundProps) =>
    props.name === 'on' ? byId.get(props.params.preset.name) : undefined;

  return {
    id: ShaderBackgroundId,
    param,
    stage: 'optics',
    classes: ['background'],
    order: 0,
    phase: 'output',
    underlay: true,
    reads: [],
    programs: [],
    isEnabled: (props) => props.name === 'on',
    readsPointer: (props) => {
      // the backend not known here: either language's code reading it
      const preset = presetOf(props);
      if (!preset) return false;
      const reads = readsOf.get(preset)!;
      return reads.glsl.pointer || reads.wgsl.pointer;
    },
    status: (graphics, props) =>
      props.name === 'on' ? statusOf(getShaderBackgroundState(graphics, props)) : undefined,
    // the preset's, where it tells it (of its params' values where it depends on them)
    luminance: (props) => {
      const luminance = presetOf(props)?.luminance;
      if (typeof luminance !== 'function') return luminance;
      return props.name === 'on' ? luminance(props.params.preset.params) : undefined;
    },
    create(ctx) {
      const { graphics } = ctx;
      const language: BackgroundLanguage = graphics.capabilities.backend === 'webgpu' ? 'wgsl' : 'glsl';
      /**
       * the programs by code and composite (`entryKey`), least recently used first: those the views drew last
       * (`drawnBy`) kept, the others up to `KeptPrograms` (a plan for other props makes its own, never in place of the
       * live one's)
       */
      const entries = new Map<string, Drawn | Failed>();
      /** the entry each view drew last (an image pass: `undefined`) */
      const drawnBy = new Map<EffectView | undefined, string>();
      const views = new WeakMap<EffectView, ViewFrames>();
      const imageFrames: ViewFrames = { code: undefined, frame: 0, lastTime: undefined, timer: undefined };
      const timers = new Set<ReturnType<typeof setTimeout>>();
      /** the background's target at a fraction of the view, and the composite reading it (made on first use) */
      let low: RenderTarget | undefined;
      let compositor: { renderable: ComputeRenderable<CompositeValues>; values: CompositeValues } | undefined;
      let width = ctx.width;
      let height = ctx.height;

      /** the code and its params' struct (two presets of one code may differ in their params) */
      const paramsKey = (preset: ShaderBackgroundPreset) =>
        Object.entries(preset.params ?? {})
          .map(([name, p]) => `${name}:${p.type}`)
          .join(',');
      const entryKey = (preset: ShaderBackgroundPreset, code: string, composite: boolean) =>
        `${composite ? 1 : 0}|${paramsKey(preset)}|${code}`;

      const dispose = (entry: Drawn | Failed) => {
        if ('failed' in entry) return;
        entry.renderable.dispose();
        entry.program.release();
      };

      /** the entries beyond `KeptPrograms` released, least recently used first, never one a view drew last */
      const trim = () => {
        if (entries.size <= KeptPrograms + drawnBy.size) return;
        const drawn = new Set(drawnBy.values());
        for (const [key, entry] of entries) {
          if (entries.size <= KeptPrograms + drawnBy.size) return;
          if (drawn.has(key)) continue;
          dispose(entry);
          entries.delete(key);
        }
      };

      const make = (preset: ShaderBackgroundPreset, reads: SourceReads, composite: boolean): Drawn | Failed => {
        const code = preset[language];
        const source = wrapSource(language, code, composite, preset.params);
        const program = acquireRuntimeProgram('shader-background', { [language]: source });
        const values = createValues(ctx.input, width, height, preset);
        const schema = { ...BaseSchema, ...paramsSchema(preset.params) };
        try {
          const item = graphics.createComputeRenderItem('triangles', program.shaderCode, schema, values);
          return {
            code,
            preset,
            composite,
            language,
            lineCount: code.split('\n').length,
            lineOffset: userLineOffset(language, preset.params),
            reads,
            program,
            renderable: createComputeRenderable(item, values),
            values,
          };
        } catch (e) {
          // WebGL makes its program with the item: a source it cannot preprocess (a directive it does not know) throws
          program.release();
          return { code, composite, failed: [{ message: e instanceof Error ? e.message : String(e) }] };
        }
      };

      /** the entry of `preset`'s code and `composite`, made where there is none; now the most recently used */
      const getEntry = (preset: ShaderBackgroundPreset, reads: SourceReads, composite: boolean) => {
        const key = entryKey(preset, preset[language], composite);
        let entry = entries.get(key);
        if (entry) {
          entries.delete(key);
        } else {
          entry = make(preset, reads, composite);
        }
        entries.set(key, entry);
        trim();
        return entry;
      };

      /** the drawn program of `props` where it is ready to draw; else why not, as the state of `props` */
      const prepare = (props: ShaderBackgroundProps): Drawn | undefined => {
        const setState = (state: ShaderBackgroundState) => setShaderBackgroundState(graphics, props, state);
        if (props.name !== 'on') return undefined;
        const preset = byId.get(props.params.preset.name);
        if (!preset) {
          // a preset of an app or extension not here, set directly (a session's is normalized to the default)
          setState({ state: 'error', errors: [{ message: `no preset '${props.params.preset.name}'` }] });
          return undefined;
        }
        // at a fraction of the view where its composite is there (both backends have it): else at full size
        const composite = props.params.resolution >= 1 || !getCompositor();
        const entry = getEntry(preset, readsOf.get(preset)![language], composite);
        if ('failed' in entry) {
          setState({ state: 'error', language, errors: entry.failed });
          return undefined;
        }
        const { shaderCode } = entry.program;
        const compositeStatus = () => (composite ? 'ready' : graphics.getProgramStatus(CompositeShaderCode).state);
        let status = graphics.getProgramStatus(shaderCode);
        // WebGPU makes its modules on the first draw or ahead of it: ahead (its pipelines: the prepare of new props,
        // `Canvas3D.setProps`, plans with them once the module compiled, and frames wait for them)
        if (status.state === 'unused' || compositeStatus() === 'unused') {
          graphics.resources.linkPrograms(['compute']);
          status = graphics.getProgramStatus(shaderCode);
        }
        switch (status.state) {
          case 'ready':
            // the composite's program too, where it draws
            if (compositeStatus() !== 'ready') {
              setState({ state: 'compiling' });
              return undefined;
            }
            setState({ state: 'ready', language, reads: entry.reads });
            return entry;
          case 'error': {
            const { lineCount, lineOffset } = entry;
            const errors = status.errors.map((e) => {
              const line = toUserLine(lineOffset, e.line, lineCount);
              return line === undefined ? { message: e.message } : { message: e.message, line, column: e.column };
            });
            setState({ state: 'error', language, errors });
            return undefined;
          }
          default:
            setState({ state: 'compiling' });
            return undefined;
        }
      };

      /** the composite of a background at a fraction of the view, made on first use; undefined where unsupported */
      function getCompositor() {
        if (compositor) return compositor;
        if (!graphics.isProgramSupported(CompositeShaderCode)) return undefined;
        const values: CompositeValues = {
          ...QuadValues,
          tColor: ValueCell.create(ctx.input),
          tBackground: ValueCell.create(ctx.input),
          uSceneTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
          uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
          uViewport: ValueCell.create(Vec4()),
          uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
        };
        const item = graphics.createComputeRenderItem('triangles', CompositeShaderCode, { ...CompositeSchema }, values);
        compositor = { renderable: createComputeRenderable(item, values), values };
        return compositor;
      }

      /** the view's rectangle at `scale` (whole pixels, at least one), into `out` */
      const scaled = (out: { -readonly [K in keyof Viewport]: number }, v: Viewport, scale: number) => {
        out.x = Math.floor(v.x * scale);
        out.y = Math.floor(v.y * scale);
        out.width = Math.max(1, Math.round(v.width * scale));
        out.height = Math.max(1, Math.round(v.height * scale));
        return out;
      };
      const lowViewport = { x: 0, y: 0, width: 1, height: 1 };

      /**
       * the background's target at `scale` of the chain's size, of a type keeping its light where `hdr`; resized and
       * retyped where `drawing` only (a plan for other props leaves the live one as it is)
       */
      const getLow = (scale: number, hdr: boolean, drawing: boolean) => {
        const w = Math.max(1, Math.round(width * scale));
        const h = Math.max(1, Math.round(height * scale));
        const type = hdr ? getHdrColorType(graphics) : 'uint8';
        if (!low) {
          low = ctx.targets.createRenderTarget(w, h, 'none', type, 'linear');
        } else if (drawing) {
          if (low.getWidth() !== w || low.getHeight() !== h) low.setSize(w, h);
          if (low.getType() !== type) low.setType(type);
        }
        return low;
      };

      const framesOf = (view: EffectView | undefined) => {
        if (!view) return imageFrames;
        let frames = views.get(view);
        if (!frames) views.set(view, (frames = { code: undefined, frame: 0, lastTime: undefined, timer: undefined }));
        return frames;
      };

      /**
       * another frame of the view's output after `1 / frameRate` s, once (the image moves with the time): over the kept
       * image, the scene not drawn again where the view keeps one (`EffectView.requestOutputFrame`); per view
       */
      const scheduleFrame = (view: EffectView, frames: ViewFrames, frameRate: number) => {
        if (frames.timer !== undefined) return;
        const timer = setTimeout(() => {
          timers.delete(timer);
          frames.timer = undefined;
          view.requestOutputFrame();
        }, 1000 / Math.max(1, frameRate));
        frames.timer = timer;
        timers.add(timer);
      };

      return {
        isSupported: (props) => prepare(props) !== undefined,
        plan(b, io, props) {
          const d = prepare(props);
          if (!d || props.name !== 'on') return;
          const { values } = d;
          if (values.tColor.ref.value !== io.input) {
            ValueCell.update(values.tColor, io.input);
            d.renderable.update();
          }
          const p = props.params;
          const { viewport } = io;
          // the background's own rectangle: the view's, or at a fraction of it in a target of its own
          // the preset's colours light where it says so (`ShaderBackgroundPreset.output`), not a setting
          const outputLinear = d.preset.output === 'linear';
          const hdr = !!io.linear || outputLinear;
          const target = d.composite ? undefined : getLow(p.resolution, hdr, b.drawing);
          const rect = target ? scaled(lowViewport, viewport, p.resolution) : viewport;
          if (b.drawing) {
            const { view } = io;
            drawnBy.set(view, entryKey(d.preset, d.code, d.composite));
            const frames = framesOf(view);
            if (frames.code !== d.code) {
              frames.code = d.code;
              frames.frame = 0;
            }
            ValueCell.update(
              values.uViewport,
              Vec4.set(values.uViewport.ref.value, rect.x, rect.y, rect.width, rect.height),
            );
            // the canvas's time since the background first drew; an image's: the last view frame's, and where the
            // image has a time of its own (a video's frame, `EffectIO.time`) that much further on
            const time = !p.animate
              ? p.time
              : view || io.time === undefined
                ? getClockTime(graphics, view?.time, p.speed)
                : getClockTime(graphics, undefined, p.speed) + (io.time / 1000) * p.speed;
            const { lastTime } = frames;
            ValueCell.updateIfChanged(values.uBgDelta, lastTime === undefined ? 0 : Math.max(0, time - lastTime));
            ValueCell.updateIfChanged(values.uBgTime, time);
            frames.lastTime = time;
            ValueCell.updateIfChanged(values.uBgFrame, frames.frame++);
            updatePointer(graphics, values, view, viewport);
            // a value of before the switch (a session's, a kept one) follows, as the default
            updateCamera(values, io.camera, viewport.width / Math.max(1, viewport.height), p.follow !== false);
            updateLight(values, io.light);
            ValueCell.updateIfChanged(values.uBgLinear, !!io.linear);
            ValueCell.updateIfChanged(values.uBgOutputLinear, outputLinear);
            // the preset's params: uniforms of the same program, never compiled again for a change
            updateParamsValues(values, d.preset.params, p.preset.params);
            // at speed 0 the time stands still: no frames asked for
            if (p.animate && p.speed > 0 && d.reads.time && view) scheduleFrame(view, frames, p.frameRate);
          }
          if (!target) {
            b.fullscreen(d.renderable, io.output, io.viewport, { label: 'shader background' });
            return;
          }
          b.fullscreen(d.renderable, target, rect, { label: 'shader background' });
          const c = getCompositor()!;
          const cv = c.values;
          if (cv.tColor.ref.value !== io.input || cv.tBackground.ref.value !== target.texture) {
            ValueCell.update(cv.tColor, io.input);
            ValueCell.update(cv.tBackground, target.texture);
            c.renderable.update();
          }
          if (b.drawing) {
            const tw = target.getWidth();
            const th = target.getHeight();
            ValueCell.update(cv.uSceneTexSizeInv, Vec2.set(cv.uSceneTexSizeInv.ref.value, 1 / width, 1 / height));
            ValueCell.update(cv.uTexSizeInv, Vec2.set(cv.uTexSizeInv.ref.value, 1 / tw, 1 / th));
            ValueCell.update(
              cv.uViewport,
              Vec4.set(cv.uViewport.ref.value, viewport.x, viewport.y, viewport.width, viewport.height),
            );
            updateBounds(cv.uBounds, rect, tw, th);
          }
          b.fullscreen(c.renderable, io.output, io.viewport, { label: 'shader background composite' });
        },
        setSize(w, h) {
          width = w;
          height = h;
          for (const entry of entries.values()) {
            if ('failed' in entry) continue;
            const v = entry.values.uTexSizeInv;
            ValueCell.update(v, Vec2.set(v.ref.value, 1 / w, 1 / h));
          }
        },
        getByteCount: () => low?.getByteCount() ?? 0,
        dispose() {
          for (const timer of timers) clearTimeout(timer);
          timers.clear();
          for (const entry of entries.values()) dispose(entry);
          entries.clear();
          drawnBy.clear();
          compositor?.renderable.dispose();
          compositor = undefined;
          low?.destroy();
          low = undefined;
          States.delete(graphics);
        },
      };
    },
  };
}

/** The shader background with the default presets (`DefaultShaderBackgroundPresets`) */
export const ShaderBackgroundEffect = createShaderBackgroundEffect();
