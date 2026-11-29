/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The user's code wrapped into the fragment stage of a runtime program (`gl/runtime-program`): the inputs it reads
// (`BackgroundInput`), the call of its `background` function, the colour decoded where the space is linear, the scene
// composited over it (premultiplied). The user's code declares no uniforms; its errors are mapped to its own lines

import { countLineBreaks } from '@molstar/graphics/gl/runtime-program';

/** A preset's code, per language: a `background` function of a `BackgroundInput` returning the colour (rgba) */
export interface BackgroundSources {
  readonly glsl?: string;
  readonly wgsl?: string;
}

export type BackgroundLanguage = keyof BackgroundSources;

/** What the user's code reads of the inputs: whether it changes with time, or with the pointer */
export interface SourceReads {
  readonly time: boolean;
  readonly pointer: boolean;
}

/** `code` without its comments, their line breaks kept: in one pass, so that a comment's opener inside another is its */
export function stripComments(code: string) {
  return code.replace(/\/\*[\s\S]*?\*\/|\/\/[^\n]*/g, (m) => m.replace(/[^\n]/g, ' '));
}

/**
 * What `code` reads of the inputs, by the members it names (`.time`, `.delta`, `.frame`; `.pointer`,
 * `.pointerDown`) outside comments: a source naming none of the time inputs draws once, as a still background
 */
export function getSourceReads(code: string): SourceReads {
  const text = stripComments(code);
  return {
    time: /\.\s*(time|delta|frame)\b/.test(text),
    pointer: /\.\s*(pointer|pointerDown)\b/.test(text),
  };
}

const GlslPrefix = `precision highp float;
precision highp int;

struct BackgroundInput {
    vec2 uv;
    vec2 pixel;
    vec2 resolution;
    vec3 ray;
    float time;
    float delta;
    float frame;
    vec2 pointer;
    bool pointerDown;
    vec3 cameraPosition;
    vec3 cameraDirection;
    vec3 cameraUp;
    mat4 view;
    mat4 projection;
    float near;
    float far;
    float fov;
    bool orthographic;
};

`;

const GlslSuffix = `

vec3 bgSrgbToLinear(vec3 c) {
    vec3 x = max(c, vec3(0.0));
    vec3 lo = x * 0.0773993808;
    vec3 hi = pow(x * 0.9478672986 + vec3(0.0521327014), vec3(2.4));
    return mix(hi, lo, vec3(lessThanEqual(x, vec3(0.04045))));
}

// past 1 as below it (the light above 1 kept where the image keeps it, as tone mapping's encode)
vec3 bgLinearToSrgb(vec3 c) {
    vec3 x = max(c, vec3(0.0));
    vec3 lo = x * 12.92;
    vec3 hi = 1.055 * pow(x, vec3(1.0 / 2.4)) - vec3(0.055);
    return mix(hi, lo, vec3(lessThanEqual(x, vec3(0.0031308))));
}

void main() {
    vec2 pixel = gl_FragCoord.xy - uViewport.xy;
    BackgroundInput i;
    i.uv = pixel / uViewport.zw;
    i.pixel = pixel;
    i.resolution = uViewport.zw;
    vec2 ndc = i.uv * 2.0 - 1.0;
    i.ray = normalize(uBgCameraDirection + ndc.x * uBgRayRight + ndc.y * uBgRayUp);
    i.time = uBgTime;
    i.delta = uBgDelta;
    i.frame = uBgFrame;
    i.pointer = uBgPointer;
    i.pointerDown = uBgPointerDown;
    i.cameraPosition = uBgCameraPosition;
    i.cameraDirection = uBgCameraDirection;
    i.cameraUp = uBgCameraUp;
    i.view = uBgView;
    i.projection = uBgProjection;
    i.near = uBgNear;
    i.far = uBgFar;
    i.fov = uBgFov;
    i.orthographic = uBgOrthographic;
    vec4 color = background(i);
    // into the chain's space: display values decoded where it is linear, light encoded where it is not
    if (uBgLinear && !uBgOutputLinear) color.rgb = bgSrgbToLinear(color.rgb);
    else if (!uBgLinear && uBgOutputLinear) color.rgb = bgLinearToSrgb(color.rgb);
    color.rgb *= color.a;
    vec4 scene = texture2D(tColor, gl_FragCoord.xy * uTexSizeInv);
    gl_FragColor = scene + color * (1.0 - scene.a);
}
`;

const WgslPrefix = `struct BackgroundInput {
    uv: vec2<f32>,
    pixel: vec2<f32>,
    resolution: vec2<f32>,
    ray: vec3<f32>,
    time: f32,
    delta: f32,
    frame: f32,
    pointer: vec2<f32>,
    pointerDown: bool,
    cameraPosition: vec3<f32>,
    cameraDirection: vec3<f32>,
    cameraUp: vec3<f32>,
    view: mat4x4<f32>,
    projection: mat4x4<f32>,
    near: f32,
    far: f32,
    fov: f32,
    orthographic: bool,
};

`;

const WgslSuffix = `

fn bgSrgbToLinear(c: vec3<f32>) -> vec3<f32> {
    let x = max(c, vec3<f32>(0.0));
    return select(pow(x * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), x * 0.0773993808, x <= vec3<f32>(0.04045));
}

// past 1 as below it (the light above 1 kept where the image keeps it, as tone mapping's encode)
fn bgLinearToSrgb(c: vec3<f32>) -> vec3<f32> {
    let x = max(c, vec3<f32>(0.0));
    return select(1.055 * pow(x, vec3<f32>(1.0 / 2.4)) - vec3<f32>(0.055), x * 12.92, x <= vec3<f32>(0.0031308));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let vp = uObject.uViewport;
    // from the view's bottom-left, as on WebGL
    let pixel = vec2<f32>(in.position.x - vp.x, vp.w - (in.position.y - vp.y));
    var i: BackgroundInput;
    i.uv = pixel / vp.zw;
    i.pixel = pixel;
    i.resolution = vp.zw;
    let ndc = i.uv * 2.0 - 1.0;
    i.ray = normalize(uObject.uBgCameraDirection + ndc.x * uObject.uBgRayRight + ndc.y * uObject.uBgRayUp);
    i.time = uObject.uBgTime;
    i.delta = uObject.uBgDelta;
    i.frame = uObject.uBgFrame;
    i.pointer = uObject.uBgPointer;
    i.pointerDown = uObject.uBgPointerDown != 0u;
    i.cameraPosition = uObject.uBgCameraPosition;
    i.cameraDirection = uObject.uBgCameraDirection;
    i.cameraUp = uObject.uBgCameraUp;
    i.view = uObject.uBgView;
    i.projection = uObject.uBgProjection;
    i.near = uObject.uBgNear;
    i.far = uObject.uBgFar;
    i.fov = uObject.uBgFov;
    i.orthographic = uObject.uBgOrthographic != 0u;
    var color = background(i);
    // into the chain's space: display values decoded where it is linear, light encoded where it is not
    if (uObject.uBgLinear != 0u && uObject.uBgOutputLinear == 0u) {
        color = vec4<f32>(bgSrgbToLinear(color.rgb), color.a);
    } else if (uObject.uBgLinear == 0u && uObject.uBgOutputLinear != 0u) {
        color = vec4<f32>(bgLinearToSrgb(color.rgb), color.a);
    }
    let premultiplied = vec4<f32>(color.rgb * color.a, color.a);
    let scene = textureLoad(tColor, vec2<i32>(in.position.xy), 0);
    return scene + premultiplied * (1.0 - scene.a);
}
`;

/** The line breaks before the user's code in the wrapped source of `language` */
export const UserLineOffset: Readonly<Record<BackgroundLanguage, number>> = {
  glsl: countLineBreaks(GlslPrefix),
  wgsl: countLineBreaks(WgslPrefix),
};

const GlslComposite = `    vec4 scene = texture2D(tColor, gl_FragCoord.xy * uTexSizeInv);
    gl_FragColor = scene + color * (1.0 - scene.a);
`;
const WgslComposite = `    let scene = textureLoad(tColor, vec2<i32>(in.position.xy), 0);
    return scene + premultiplied * (1.0 - scene.a);
`;

/**
 * The fragment stage of the runtime program for the user's `code` in `language`: the scene composited over the colour
 * (`composite`), or the colour alone, premultiplied (into a target of its own: `resolution` below 1, the scene
 * composited by `shader-background-composite`)
 */
export function wrapSource(language: BackgroundLanguage, code: string, composite = true) {
  if (language === 'glsl') {
    const suffix = composite ? GlslSuffix : GlslSuffix.replace(GlslComposite, '    gl_FragColor = color;\n');
    return `${GlslPrefix}${code}${suffix}`;
  }
  const suffix = composite ? WgslSuffix : WgslSuffix.replace(WgslComposite, '    return premultiplied;\n');
  return `${WgslPrefix}${code}${suffix}`;
}

/**
 * A line of the wrapped source of `language` (`ProgramError.line`) in the user's code of `lineCount` lines; undefined
 * where it is in the wrapper (an error the user's code caused there, e.g. no `background` function)
 */
export function toUserLine(language: BackgroundLanguage, line: number | undefined, lineCount: number) {
  if (line === undefined) return undefined;
  const user = line - UserLineOffset[language];
  return user >= 1 && user <= lineCount ? user : undefined;
}
