/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ICamera } from '@molstar/graphics/canvas3d/camera';
import type { EffectIO, EffectView, ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { acquireRuntimeProgram, type RuntimeProgram } from '@molstar/graphics/gl/runtime-program';
import { DefaultShaderBackgroundPresets, type ShaderBackgroundPreset } from './presets.js';
import { type ResolvedSource, resolveSource, type ShaderBackgroundSource } from './sources.js';
import { type BackgroundLanguage, getSourceReads, type SourceReads, toUserLine, wrapSource } from './wrapper.js';

/** The effect's key in the canvas props' `postprocessing` */
export const ShaderBackgroundId = 'shaderBackground';

function getParams(presets: readonly ShaderBackgroundPreset[]) {
  const first = presets[0];
  return {
    source: PD.MappedStatic(
      'preset',
      {
        preset: PD.Group({
          id: PD.Select(
            first?.id ?? '',
            presets.map((p) => [p.id, p.label] as [string, string]),
            { description: 'The background, by name: a session keeps the name, not the code' },
          ),
        }),
        custom: PD.Group({
          glsl: PD.Text(first?.glsl ?? '', {
            multiline: true,
            label: 'GLSL',
            description: 'For WebGL: `vec4 background(BackgroundInput i)`',
          }),
          wgsl: PD.Text(first?.wgsl ?? '', {
            multiline: true,
            label: 'WGSL',
            description: 'For WebGPU: `fn background(i: BackgroundInput) -> vec4<f32>`',
          }),
        }),
        url: PD.Group({
          url: PD.Text('', { description: 'A .glsl, .wgsl or .json ({ glsl, wgsl }) file' }),
        }),
      },
      { description: 'A preset, code of your own, or a file' },
    ),
    animate: PD.Boolean(true, { description: 'Runs with the time: off, it shows the time below' }),
    speed: PD.Numeric(1, { min: 0, max: 10, step: 0.05 }, { hideIf: (p) => !p.animate, immediateUpdate: true }),
    time: PD.Numeric(0, { min: 0, max: 1000, step: 0.1 }, { hideIf: (p) => p.animate, immediateUpdate: true }),
    frameRate: PD.Numeric(
      30,
      { min: 1, max: 120, step: 1 },
      { description: 'The most frames a second it asks for when only it changes', hideIf: (p) => !p.animate },
    ),
    output: PD.Select('display', PD.arrayToOptions(['display', 'linear'] as const), {
      description: 'Display: the colours as shown (sRGB). Linear: light, above 1 kept where the image keeps it',
    }),
  };
}

export type ShaderBackgroundParams = ReturnType<typeof getParams>;
export type ShaderBackgroundValues = PD.Values<ShaderBackgroundParams>;
export type ShaderBackgroundProps = { name: 'on'; params: ShaderBackgroundValues } | { name: 'off'; params: {} };

/**
 * Where a canvas's shader background is (`getShaderBackgroundState`): its code loading, unsupported by the backend (no
 * code in its language), compiling, ready (what the code reads), or an error (loading, a check, or the compile: the
 * lines in the user's code)
 */
export type ShaderBackgroundState =
  | { readonly state: 'off' | 'loading' | 'compiling' }
  | { readonly state: 'unsupported'; readonly language: BackgroundLanguage }
  | { readonly state: 'ready'; readonly language: BackgroundLanguage; readonly reads: SourceReads }
  | {
      readonly state: 'error';
      readonly language?: BackgroundLanguage;
      readonly errors: readonly { readonly message: string; readonly line?: number; readonly column?: number }[];
    };

const Off: ShaderBackgroundState = { state: 'off' };
const States = new WeakMap<GraphicsContext, ShaderBackgroundState>();

/** Where the shader background of the canvas of `graphics` is (its last frame's): for the settings */
export function getShaderBackgroundState(graphics: GraphicsContext): ShaderBackgroundState {
  return States.get(graphics) ?? Off;
}

/** The canvas's time of the last frame drawn per context, in s: an image pass (no view) draws at it */
const LastTimes = new WeakMap<GraphicsContext, number>();

const Schema = {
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
type SchemaValues = Values<typeof Schema>;

function createValues(input: EffectIO['input'], width: number, height: number): SchemaValues {
  return {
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
function updateCamera(values: SchemaValues, camera: ICamera, aspect: number) {
  const { position, target, up: cameraUp, fov, mode } = camera.state;
  Vec3.normalize(forward, Vec3.sub(forward, target, position));
  Vec3.normalize(right, Vec3.cross(right, forward, cameraUp));
  Vec3.cross(up, right, forward);
  const tanHalf = Math.tan(fov / 2);
  ValueCell.update(values.uBgCameraPosition, Vec3.copy(values.uBgCameraPosition.ref.value, position));
  ValueCell.update(values.uBgCameraDirection, Vec3.copy(values.uBgCameraDirection.ref.value, forward));
  ValueCell.update(values.uBgCameraUp, Vec3.copy(values.uBgCameraUp.ref.value, up));
  ValueCell.update(values.uBgRayRight, Vec3.scale(values.uBgRayRight.ref.value, right, tanHalf * aspect));
  ValueCell.update(values.uBgRayUp, Vec3.scale(values.uBgRayUp.ref.value, up, tanHalf));
  ValueCell.update(values.uBgView, Mat4.copy(values.uBgView.ref.value, camera.view));
  ValueCell.update(values.uBgProjection, Mat4.copy(values.uBgProjection.ref.value, camera.projection));
  ValueCell.updateIfChanged(values.uBgNear, camera.near);
  ValueCell.updateIfChanged(values.uBgFar, camera.far);
  ValueCell.updateIfChanged(values.uBgFov, fov);
  ValueCell.updateIfChanged(values.uBgOrthographic, mode === 'orthographic');
}

/** The pointer in uv of the view (bottom-left), and whether a button is held over it */
function updatePointer(values: SchemaValues, view: EffectView | undefined, viewport: EffectIO['viewport']) {
  if (!view) return;
  const { pointer } = view;
  const u = (pointer.x - viewport.x) / viewport.width;
  const v = 1 - (pointer.y - viewport.y) / viewport.height;
  ValueCell.update(values.uBgPointer, Vec2.set(values.uBgPointer.ref.value, u, v));
  ValueCell.updateIfChanged(values.uBgPointerDown, pointer.inside && pointer.buttons !== 0);
}

/** the program and renderable of one code in one language */
interface Drawn {
  readonly code: string;
  readonly language: BackgroundLanguage;
  readonly lineCount: number;
  readonly reads: SourceReads;
  readonly program: RuntimeProgram;
  readonly renderable: ComputeRenderable<SchemaValues>;
  readonly values: SchemaValues;
}

/**
 * A background drawn by a fragment shader of the user's (a preset, custom code, or a file): an underlay
 * (`ScreenEffect.underlay`), the scene composited over it; live where its code reads the time, drawn again on pointer
 * moves where it reads the pointer. Its code is a `background` function of a `BackgroundInput` (`wrapper.ts`) per
 * language: GLSL on WebGL, WGSL on WebGPU; a backend without code in its language skips it. It draws once its
 * program compiled (`GraphicsContext.getProgramStatus`), never blocking a frame; its state for the settings:
 * `getShaderBackgroundState`. `presets` are the ones its `source: preset` offers
 */
export function createShaderBackgroundEffect(
  presets: readonly ShaderBackgroundPreset[] = DefaultShaderBackgroundPresets,
): ScreenEffect<ShaderBackgroundProps> {
  const params = getParams(presets);
  const param = PD.MappedStatic(
    'off',
    { on: PD.Group(params), off: PD.Group({}) },
    {
      cycle: true,
      label: 'Shader Background',
      description: "A background drawn by a shader: a preset's, your own code or a file's",
      hideIf: (p) => p.enabled === false,
    },
  );

  const noTrack = () => {};
  /** the code's reads by code (the pointer's, asked per move) */
  const readsOf = new Map<string, SourceReads>();
  const getReads = (code: string) => {
    let reads = readsOf.get(code);
    if (!reads) {
      if (readsOf.size > 32) readsOf.clear();
      reads = getSourceReads(code);
      readsOf.set(code, reads);
    }
    return reads;
  };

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
      if (props.name !== 'on') return false;
      const resolved = resolveSource(props.params.source as ShaderBackgroundSource, presets, noTrack);
      if (resolved.state !== 'ready') return false;
      const { glsl, wgsl } = resolved.sources;
      return (glsl !== undefined && getReads(glsl).pointer) || (wgsl !== undefined && getReads(wgsl).pointer);
    },
    create(ctx) {
      const { graphics } = ctx;
      const language: BackgroundLanguage = graphics.capabilities.backend === 'webgpu' ? 'wgsl' : 'glsl';
      const track = (promise: Promise<void>) => {
        graphics.resources.pending.track(promise, 'shader background source');
      };
      let drawn: Drawn | undefined;
      let width = ctx.width;
      let height = ctx.height;
      let lastTime: number | undefined;
      let frame = 0;
      let timer: ReturnType<typeof setTimeout> | undefined;

      const setState = (state: ShaderBackgroundState) => States.set(graphics, state);

      const release = () => {
        if (!drawn) return;
        drawn.renderable.dispose();
        drawn.program.release();
        drawn = undefined;
      };

      const make = (code: string): Drawn => {
        const program = acquireRuntimeProgram('shader-background', { [language]: wrapSource(language, code) });
        const values = createValues(ctx.input, width, height);
        const item = graphics.createComputeRenderItem('triangles', program.shaderCode, { ...Schema }, values);
        return {
          code,
          language,
          lineCount: code.split('\n').length,
          reads: getReads(code),
          program,
          renderable: createComputeRenderable(item, values),
          values,
        };
      };

      /** the drawn program of `props` where it is ready to draw; else why not, as the state */
      const prepare = (props: ShaderBackgroundProps): Drawn | undefined => {
        if (props.name !== 'on') {
          setState(Off);
          return undefined;
        }
        const resolved: ResolvedSource = resolveSource(props.params.source as ShaderBackgroundSource, presets, track);
        if (resolved.state === 'loading') {
          setState({ state: 'loading' });
          return undefined;
        }
        if (resolved.state === 'error') {
          release();
          setState({ state: 'error', errors: [{ message: resolved.message }] });
          return undefined;
        }
        const code = resolved.sources[language];
        if (code === undefined) {
          release();
          setState({ state: 'unsupported', language });
          return undefined;
        }
        if (drawn?.code !== code) {
          release();
          drawn = make(code);
          frame = 0;
        }
        const { shaderCode } = drawn.program;
        let status = graphics.getProgramStatus(shaderCode);
        // WebGPU makes its programs on the first draw or ahead of it: ahead, so that no draw is skipped half-done
        if (status.state === 'unused') {
          graphics.resources.linkPrograms(['compute']);
          status = graphics.getProgramStatus(shaderCode);
        }
        switch (status.state) {
          case 'ready':
            setState({ state: 'ready', language, reads: drawn.reads });
            return drawn;
          case 'error': {
            const { lineCount } = drawn;
            const errors = status.errors.map((e) => {
              const line = toUserLine(language, e.line, lineCount);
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

      /** another frame of the view after `1 / frameRate` s, once (the image moves with the time) */
      const scheduleFrame = (view: EffectView, frameRate: number) => {
        if (timer !== undefined) return;
        timer = setTimeout(() => {
          timer = undefined;
          view.requestFrame();
        }, 1000 / Math.max(1, frameRate));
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
          if (b.drawing) {
            const p = props.params;
            const { viewport } = io;
            ValueCell.update(
              values.uViewport,
              Vec4.set(values.uViewport.ref.value, viewport.x, viewport.y, viewport.width, viewport.height),
            );
            // the canvas's time, or the last of its frames (an image pass's)
            const viewTime = io.view ? io.view.time / 1000 : LastTimes.get(graphics);
            if (io.view) LastTimes.set(graphics, viewTime!);
            const time = p.animate ? (viewTime ?? 0) * p.speed : p.time;
            ValueCell.updateIfChanged(values.uBgDelta, lastTime === undefined ? 0 : Math.max(0, time - lastTime));
            ValueCell.updateIfChanged(values.uBgTime, time);
            lastTime = time;
            ValueCell.updateIfChanged(values.uBgFrame, frame++);
            updatePointer(values, io.view, viewport);
            updateCamera(values, io.camera, viewport.width / Math.max(1, viewport.height));
            ValueCell.updateIfChanged(values.uBgLinear, !!io.linear);
            ValueCell.updateIfChanged(values.uBgOutputLinear, p.output === 'linear');
            if (p.animate && d.reads.time && io.view) scheduleFrame(io.view, p.frameRate);
          }
          b.fullscreen(d.renderable, io.output, io.viewport, { label: 'shader background' });
        },
        setSize(w, h) {
          width = w;
          height = h;
          if (drawn) {
            const v = drawn.values.uTexSizeInv;
            ValueCell.update(v, Vec2.set(v.ref.value, 1 / w, 1 / h));
          }
        },
        getByteCount: () => 0,
        dispose() {
          if (timer !== undefined) clearTimeout(timer);
          timer = undefined;
          release();
          States.delete(graphics);
        },
      };
    },
  };
}

/** The shader background with the default presets (`DefaultShaderBackgroundPresets`) */
export const ShaderBackgroundEffect = createShaderBackgroundEffect();
