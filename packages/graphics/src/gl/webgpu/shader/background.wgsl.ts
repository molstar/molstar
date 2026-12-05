/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { dither_wgsl } from './chunks/dither.wgsl.js';

/**
 * Background at the far plane: skybox (cube texture), image, or horizontal and radial gradients. Fragment coordinates
 * with a top-left origin as the viewport; images and cube faces sampled in upload order.
 */
export const background_wgsl = /* wgsl */ `
struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) vPosition: vec4<f32>,
};

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;
    out.vPosition = vec4<f32>(in.aPosition, 1.0, 1.0);
    out.position = out.vPosition;
    return out;
}

${dither_wgsl}

/**
 * a gradient's colour, dithered and rounded to 8 bits where drawn in display values (the output step leaves an 8-bit
 * value as it is, over half-float); in linear light (uLinearColor) the output
 * step dithers, where the image is rounded to 8 bits; p the pixel in the frame (its viewport, a tile's frame), so that
 * the noise of a tiled image is the untiled one's
 */
fn gradientOut(c: vec3<f32>, p: vec2<f32>) -> vec4<f32> {
    if (uObject.uLinearColor == 0u) {
        return vec4<f32>(ditherTo8Bit(c, p), 1.0);
    }
    return backgroundOut(vec4<f32>(c, 1.0));
}

fn saturateColor(c: vec3<f32>, amount: f32) -> vec3<f32> {
    // https://www.w3.org/TR/WCAG21/#dfn-relative-luminance
    let W = vec3<f32>(0.2125, 0.7154, 0.0721);
    let intensity = vec3<f32>(dot(c, W));
    return mix(intensity, c, 1.0 + amount);
}

fn lightenColor(c: vec3<f32>, amount: f32) -> vec3<f32> {
    return c + amount;
}

// in linear light where the scene is (uLinearColor)
fn backgroundOut(c: vec4<f32>) -> vec4<f32> {
    if (uObject.uLinearColor == 0u) {
        return c;
    }
    let x = max(c.rgb, vec3<f32>(0.0));
    let linear = select(pow(x * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), x * 0.0773993808, x <= vec3<f32>(0.04045));
    return vec4<f32>(linear, c.a);
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let texSize = uObject.uTexSize;
    let viewport = uObject.uViewport;
    let viewportAdjusted = uObject.uViewportAdjusted != 0u;
    // window coordinates, top-left origin as the viewport
    let fragCoord = in.position.xy;

    #if defined(dVariant_skybox)
        let t = uObject.uViewDirectionProjectionInverse * in.vPosition;
        let color = textureSampleLevel(tSkybox, sLinearMipmap, uObject.uRotation * normalize(t.xyz / t.w), uObject.uBlur * 8.0);
        return backgroundOut(vec4<f32>(lightenColor(saturateColor(color.rgb, uObject.uSaturation), uObject.uLightness), uObject.uOpacity));
    #elif defined(dVariant_image)
        var coords: vec2<f32>;
        if (viewportAdjusted) {
            coords = ((fragCoord - viewport.xy) * (texSize / viewport.zw) / uObject.uImageScale) + uObject.uImageOffset;
        } else {
            coords = (fragCoord / uObject.uImageScale) + uObject.uImageOffset;
        }
        let color = textureSampleLevel(tImage, sLinearMipmap, coords, uObject.uBlur * 8.0);
        return backgroundOut(vec4<f32>(lightenColor(saturateColor(color.rgb, uObject.uSaturation), uObject.uLightness), uObject.uOpacity));
    #elif defined(dVariant_horizontalGradient)
        var d: f32;
        // from the bottom
        if (viewportAdjusted) {
            d = 2.0 - ((fragCoord.y - viewport.y) / viewport.w) - (uObject.uGradientRatio * 2.0);
        } else {
            d = 2.0 - (fragCoord.y / texSize.y) - (uObject.uGradientRatio * 2.0);
        }
        let color = mix(uObject.uGradientColorB, uObject.uGradientColorA, clamp(d, 0.0, 1.0));
        return gradientOut(color, fragCoord - viewport.xy);
    #elif defined(dVariant_radialGradient)
        var d: f32;
        if (viewportAdjusted) {
            d = distance(vec2<f32>(0.5), (fragCoord - viewport.xy) * (texSize / viewport.zw) / texSize) + uObject.uGradientRatio - 0.5;
        } else {
            d = distance(vec2<f32>(0.5), fragCoord / texSize) + uObject.uGradientRatio - 0.5;
        }
        let color = mix(uObject.uGradientColorB, uObject.uGradientColorA, 1.0 - clamp(d, 0.0, 1.0));
        return gradientOut(color, fragCoord - viewport.xy);
    #else
        return vec4<f32>(0.0);
    #endif
}
`;
