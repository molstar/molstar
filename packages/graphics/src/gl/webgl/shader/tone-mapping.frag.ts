/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { bounded_uv_glsl } from './chunks/bounded-uv.glsl.js';
import { dither_glsl } from './chunks/dither.glsl.js';

/**
 * The output step (`ToneMappingEffect`): light above 1 mapped to display values. `uOperator` -1: a
 * clamp (the premultiplied colour to 0..1, as an 8-bit store); else the colour without its alpha decoded to linear
 * (sRGB), scaled by the exposure, through AgX, ACES, neutral or Reinhard, divided by the curve at the scaled `uWhite` (white
 * kept white at 1), encoded again and premultiplied. `uExtended`: no curve or clamp, the exposure alone (`uScale`)
 */
export const tone_mapping_frag = `
precision highp float;
precision highp int;

${bounded_uv_glsl}
${dither_glsl}

vec3 srgbToLinear(const in vec3 c) {
    return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c));
}

vec3 linearToSrgb(const in vec3 c) {
    return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(vec3(0.0031308), c));
}

// AgX (Blender's, by Filament's fit on Rec. 2020 primaries; the matrices by column)
const mat3 SrgbToRec2020 = mat3(
    vec3(0.6274, 0.0691, 0.0164),
    vec3(0.3293, 0.9195, 0.0880),
    vec3(0.0433, 0.0113, 0.8956)
);
const mat3 Rec2020ToSrgb = mat3(
    vec3(1.6605, -0.1246, -0.0182),
    vec3(-0.5876, 1.1329, -0.1006),
    vec3(-0.0728, -0.0083, 1.1187)
);
const mat3 AgxInset = mat3(
    vec3(0.856627153315983, 0.137318972929847, 0.11189821299995),
    vec3(0.0951212405381588, 0.761241990602591, 0.0767994186031903),
    vec3(0.0482516061458583, 0.101439036467562, 0.811302368396859)
);
const mat3 AgxOutset = mat3(
    vec3(1.1271005818144368, -0.1413297634984383, -0.14132976349843826),
    vec3(-0.11060664309660323, 1.157823702216272, -0.11060664309660294),
    vec3(-0.016493938717834573, -0.016493938717834257, 1.2519364065950405)
);

vec3 agx(vec3 c) {
    c = AgxInset * (SrgbToRec2020 * c);
    // log2 from -12.47 to 4.03 stops (middle grey 0.18, 10 stops below, 6.5 above)
    c = clamp((log2(max(c, 1e-10)) + 12.47393) / 16.49999, 0.0, 1.0);
    vec3 x2 = c * c;
    vec3 x4 = x2 * x2;
    c = 15.5 * x4 * x2 - 40.14 * x4 * c + 31.96 * x4 - 6.868 * x2 * c + 0.4298 * x2 + 0.1191 * c - 0.00232;
    c = pow(max(AgxOutset * c, 0.0), vec3(2.2));
    return clamp(Rec2020ToSrgb * c, 0.0, 1.0);
}

// ACES (Stephen Hill's fit of the RRT and ODT; the matrices by column)
const mat3 AcesInput = mat3(
    vec3(0.59719, 0.07600, 0.02840),
    vec3(0.35458, 0.90834, 0.13383),
    vec3(0.04823, 0.01566, 0.83777)
);
const mat3 AcesOutput = mat3(
    vec3(1.60475, -0.10208, -0.00327),
    vec3(-0.53108, 1.10813, -0.07276),
    vec3(-0.07367, -0.00605, 1.07602)
);

vec3 aces(vec3 c) {
    c = AcesInput * (c / 0.6);
    c = (c * (c + 0.0245786) - 0.000090537) / (c * (0.983729 * c + 0.4329510) + 0.238081);
    return clamp(AcesOutput * c, 0.0, 1.0);
}

// neutral (Khronos PBR Neutral)
vec3 neutral(vec3 c) {
    float x = min(c.r, min(c.g, c.b));
    float offset = x < 0.08 ? x - 6.25 * x * x : 0.04;
    c -= offset;
    float peak = max(c.r, max(c.g, c.b));
    if (peak < 0.76) return c;
    float d = 0.24;
    float newPeak = 1.0 - d * d / (peak + d - 0.76);
    c *= newPeak / peak;
    float g = 1.0 - 1.0 / (0.15 * (peak - newPeak) + 1.0);
    return mix(c, vec3(newPeak), g);
}

// extended Reinhard on luminance (Reinhard et al. 2002): the scaled white to 1, the colour scaled with its luminance
vec3 reinhard(vec3 c) {
    float l = dot(c, vec3(0.2126, 0.7152, 0.0722));
    if (l <= 0.0) return c;
    float w = uScale * uWhite;
    return c * ((1.0 + l / (w * w)) / (1.0 + l));
}

vec3 toneMap(const in vec3 c) {
    if (uOperator == 0) return agx(c);
    if (uOperator == 1) return aces(c);
    if (uOperator == 3) return reinhard(c);
    return neutral(c);
}

void main() {
    vec4 color = texture2D(tColor, bounded(gl_FragCoord.xy * uTexSizeInv));
    if (uExtended) {
        // the extended range: the light kept above 1, scaled by the exposure, encoded (sRGB extended past 1)
        float ea = clamp(color.a, 0.0, 1.0);
        vec3 es = max(ea > 0.0 ? color.rgb / ea : color.rgb, 0.0);
        vec3 el = uInputLinear ? es : srgbToLinear(es);
        gl_FragColor = vec4(linearToSrgb(el * uScale) * ea, ea);
        return;
    }
    if (uOperator < 0) {
        // clamped, without the alpha; linear light encoded to sRGB; dithered for the 8 bits it is written to
        vec4 clamped = clamp(color, 0.0, 1.0);
        float ca = clamped.a;
        vec3 cs = clamp(ca > 0.0 ? clamped.rgb / ca : clamped.rgb, 0.0, 1.0);
        if (uInputLinear) cs = linearToSrgb(cs);
        gl_FragColor = vec4(ditherDisplay(cs, gl_FragCoord.xy + uFrameOffset) * ca, ca);
        return;
    }
    float a = clamp(color.a, 0.0, 1.0);
    // mapped without the alpha (premultiplied colour), premultiplied again after; light above 1 kept (HDR); decoded
    // where the input is display values
    vec3 straight = max(a > 0.0 ? color.rgb / a : color.rgb, 0.0);
    vec3 c = uInputLinear ? straight : srgbToLinear(straight);
    // white kept white: by the curve at the scaled white
    c = toneMap(c * uScale) / max(toneMap(vec3(uScale * uWhite)), 1e-4);
    // dithered for the 8 bits it is written to: the gradients of the light (a glow, fog) not stepped
    gl_FragColor = vec4(ditherDisplay(linearToSrgb(clamp(c, 0.0, 1.0)), gl_FragCoord.xy + uFrameOffset) * a, a);
}
`;
