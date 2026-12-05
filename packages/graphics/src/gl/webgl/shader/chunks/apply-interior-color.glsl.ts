/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

export const apply_interior_color = `
if (interior) {
    #ifdef dLinearColor
        material.rgb = mix(material.rgb, sRGBToLinear(uInteriorColor).rgb, uInteriorColor.a);
    #else
        material.rgb = mix(material.rgb, uInteriorColor.rgb, uInteriorColor.a);
    #endif

    float isf = clamp(uInteriorSubstance.a, 0.0, 0.99); // clamp to avoid artifacts
    metalness = mix(metalness, uInteriorSubstance.r, isf);
    roughness = mix(roughness, uInteriorSubstance.g, isf);
    bumpiness = mix(bumpiness, uInteriorSubstance.b, isf);

    #ifdef dTransparentBackfaces_opaque
        material.a = 1.0;
    #endif
}
`;
