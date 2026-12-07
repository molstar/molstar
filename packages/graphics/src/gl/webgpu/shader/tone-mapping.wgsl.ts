/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { dither_wgsl } from './chunks/dither.wgsl.js';
import { quad_vert_wgsl, texture_read_bounded_wgsl } from './chunks/quad.wgsl.js';

/** The output step, as `tone_mapping_frag` (`uOperator` -1: a clamp; `uExtended`: the exposure alone) */
export const tone_mapping_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}
${dither_wgsl}

fn srgbToLinear(c: vec3<f32>) -> vec3<f32> {
    return select(pow((c + 0.055) / 1.055, vec3<f32>(2.4)), c / 12.92, c < vec3<f32>(0.04045));
}

fn linearToSrgb(c: vec3<f32>) -> vec3<f32> {
    return select(1.055 * pow(c, vec3<f32>(1.0 / 2.4)) - 0.055, c * 12.92, c < vec3<f32>(0.0031308));
}

// AgX (Blender's, by Filament's fit on Rec. 2020 primaries; the matrices by column)
const SrgbToRec2020 = mat3x3<f32>(
    vec3<f32>(0.6274, 0.0691, 0.0164),
    vec3<f32>(0.3293, 0.9195, 0.0880),
    vec3<f32>(0.0433, 0.0113, 0.8956)
);
const Rec2020ToSrgb = mat3x3<f32>(
    vec3<f32>(1.6605, -0.1246, -0.0182),
    vec3<f32>(-0.5876, 1.1329, -0.1006),
    vec3<f32>(-0.0728, -0.0083, 1.1187)
);
const AgxInset = mat3x3<f32>(
    vec3<f32>(0.856627153315983, 0.137318972929847, 0.11189821299995),
    vec3<f32>(0.0951212405381588, 0.761241990602591, 0.0767994186031903),
    vec3<f32>(0.0482516061458583, 0.101439036467562, 0.811302368396859)
);
const AgxOutset = mat3x3<f32>(
    vec3<f32>(1.1271005818144368, -0.1413297634984383, -0.14132976349843826),
    vec3<f32>(-0.11060664309660323, 1.157823702216272, -0.11060664309660294),
    vec3<f32>(-0.016493938717834573, -0.016493938717834257, 1.2519364065950405)
);

fn agx(color: vec3<f32>) -> vec3<f32> {
    var c = AgxInset * (SrgbToRec2020 * color);
    // log2 from -12.47 to 4.03 stops (middle grey 0.18, 10 stops below, 6.5 above)
    c = clamp((log2(max(c, vec3<f32>(1e-10))) + 12.47393) / 16.49999, vec3<f32>(0.0), vec3<f32>(1.0));
    let x2 = c * c;
    let x4 = x2 * x2;
    c = 15.5 * x4 * x2 - 40.14 * x4 * c + 31.96 * x4 - 6.868 * x2 * c + 0.4298 * x2 + 0.1191 * c - 0.00232;
    c = pow(max(AgxOutset * c, vec3<f32>(0.0)), vec3<f32>(2.2));
    return clamp(Rec2020ToSrgb * c, vec3<f32>(0.0), vec3<f32>(1.0));
}

// ACES (Stephen Hill's fit of the RRT and ODT; the matrices by column)
const AcesInput = mat3x3<f32>(
    vec3<f32>(0.59719, 0.07600, 0.02840),
    vec3<f32>(0.35458, 0.90834, 0.13383),
    vec3<f32>(0.04823, 0.01566, 0.83777)
);
const AcesOutput = mat3x3<f32>(
    vec3<f32>(1.60475, -0.10208, -0.00327),
    vec3<f32>(-0.53108, 1.10813, -0.07276),
    vec3<f32>(-0.07367, -0.00605, 1.07602)
);

fn aces(color: vec3<f32>) -> vec3<f32> {
    let c = AcesInput * (color / 0.6);
    let m = (c * (c + 0.0245786) - 0.000090537) / (c * (0.983729 * c + 0.4329510) + 0.238081);
    return clamp(AcesOutput * m, vec3<f32>(0.0), vec3<f32>(1.0));
}

// neutral (Khronos PBR Neutral)
fn neutral(color: vec3<f32>) -> vec3<f32> {
    let x = min(color.r, min(color.g, color.b));
    let offset = select(0.04, x - 6.25 * x * x, x < 0.08);
    var c = color - offset;
    let peak = max(c.r, max(c.g, c.b));
    if (peak < 0.76) {
        return c;
    }
    let d = 0.24;
    let newPeak = 1.0 - d * d / (peak + d - 0.76);
    c = c * (newPeak / peak);
    let g = 1.0 - 1.0 / (0.15 * (peak - newPeak) + 1.0);
    return mix(c, vec3<f32>(newPeak), g);
}

// extended Reinhard on luminance (Reinhard et al. 2002): the scaled white to 1, the colour scaled with its luminance
fn reinhard(c: vec3<f32>) -> vec3<f32> {
    let l = dot(c, vec3<f32>(0.2126, 0.7152, 0.0722));
    if (l <= 0.0) {
        return c;
    }
    let w = uObject.uScale * uObject.uWhite;
    return c * ((1.0 + l / (w * w)) / (1.0 + l));
}

fn toneMap(c: vec3<f32>) -> vec3<f32> {
    let op = uObject.uOperator;
    if (op == 0) {
        return agx(c);
    }
    if (op == 1) {
        return aces(c);
    }
    if (op == 3) {
        return reinhard(c);
    }
    return neutral(c);
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let color = read_tColor(in.position.xy * uObject.uTexSizeInv);
    let inputLinear = uObject.uInputLinear != 0u;
    if (uObject.uExtended != 0u) {
        // the extended range: the light kept above 1, scaled by the exposure, encoded (sRGB extended past 1)
        let ea = clamp(color.a, 0.0, 1.0);
        let es = max(select(color.rgb, color.rgb / ea, ea > 0.0), vec3<f32>(0.0));
        let el = select(srgbToLinear(es), es, inputLinear);
        return vec4<f32>(linearToSrgb(el * uObject.uScale) * ea, ea);
    }
    if (uObject.uOperator < 0) {
        // clamped, without the alpha; linear light encoded to sRGB; dithered for the 8 bits it is written to
        let clamped = clamp(color, vec4<f32>(0.0), vec4<f32>(1.0));
        let ca = clamped.a;
        var cs = clamp(select(clamped.rgb, clamped.rgb / ca, ca > 0.0), vec3<f32>(0.0), vec3<f32>(1.0));
        if (inputLinear) {
            cs = linearToSrgb(cs);
        }
        return vec4<f32>(ditherDisplay(cs, in.position.xy + uObject.uFrameOffset) * ca, ca);
    }
    let a = clamp(color.a, 0.0, 1.0);
    // mapped without the alpha (premultiplied colour), premultiplied again after; light above 1 kept (HDR); decoded
    // where the input is display values
    let straight = max(select(color.rgb, color.rgb / a, a > 0.0), vec3<f32>(0.0));
    var c = select(srgbToLinear(straight), straight, inputLinear);
    // white kept white: by the curve at the scaled white
    let s = uObject.uScale;
    c = toneMap(c * s) / max(toneMap(vec3<f32>(s * uObject.uWhite)), vec3<f32>(1e-4));
    // dithered for the 8 bits it is written to: the gradients of the light (a glow, fog) not stepped
    let shown = ditherDisplay(linearToSrgb(clamp(c, vec3<f32>(0.0), vec3<f32>(1.0))), in.position.xy + uObject.uFrameOffset);
    return vec4<f32>(shown * a, a);
}
`;
