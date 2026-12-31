/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { EnvironmentRoughLevel, NormalChangeRoughness } from '../../../renderer/environment-light.js';

/** The light of the room around the scene (`_spec/environment.md`), a factor on the ambient light; its uniforms in `block` */
export const environment_light_wgsl = (block: 'uGlobal' | 'uObject') => /* wgsl */ `
#if defined(dEnvironment_diffuse) || defined(dEnvironment_mirrored)
    // what a surface gets of it over pi (\`EnvironmentLight.diffuse\`), by its \`normal\` in view space
    fn environmentLight(normal: vec3<f32>) -> vec3<f32> {
        let d = (${block}.uEnvironmentTransform * vec4<f32>(normal, 0.0)).xyz;
        let light = ${block}.uEnvironmentLight[0]
            + ${block}.uEnvironmentLight[1] * d.y + ${block}.uEnvironmentLight[2] * d.z + ${block}.uEnvironmentLight[3] * d.x
            + ${block}.uEnvironmentLight[4] * (d.x * d.y) + ${block}.uEnvironmentLight[5] * (d.y * d.z)
            + ${block}.uEnvironmentLight[6] * (3.0 * d.z * d.z - 1.0)
            + ${block}.uEnvironmentLight[7] * (d.x * d.z) + ${block}.uEnvironmentLight[8] * (d.x * d.x - d.y * d.y);
        return max(light, vec3<f32>(0.0));
    }
#endif
`;

/** Where a surface mirrors the room: what is declared for it and what calls that have to agree, called or not */
export const mirrors_environment =
  'defined(dEnvironment_mirrored) && !defined(dGeometryType_directVolume) && !defined(dCelShaded) && !defined(dIgnoreLight)';

/** What a surface mirrors of it */
export const mirrored_light_wgsl = /* wgsl */ `
#if ${mirrors_environment}
    // how much the surface's normal changes over a pixel: it mirrors as much more, so as if it were rougher
    var<private> normalChange: f32 = 0.0;

    // that of a round surface of \`radius\` (\`normal\` and \`viewPosition\` as the lights have them)
    fn roundNormalChange(normal: vec3<f32>, viewPosition: vec3<f32>, radius: f32) -> f32 {
        let pixelSize = 2.0 * mix(abs(viewPosition.z), 1.0, uGlobal.uIsOrtho) / (uGlobal.uProjection[1][1] * uGlobal.uViewport.w);
        return pixelSize / (radius * max(dot(normal, normalize(viewPosition)), 0.1));
    }

    // from \`direction\` in view space
    fn mirroredLight(direction: vec3<f32>, roughness: f32) -> vec3<f32> {
        let d = (uGlobal.uEnvironmentTransform * vec4<f32>(direction, 0.0)).xyz;
        let level = min(roughness + ${NormalChangeRoughness} * normalChange, 1.0) * ${EnvironmentRoughLevel.toFixed(1)};
        return textureSampleLevel(tEnvironment, sLinearMipmap, d, level).rgb;
    }
#endif
`;

export const round_normal_change_wgsl = (radius: string, isFlat: string) => /* wgsl */ `
    #if ${mirrors_environment}
        if (!${isFlat}) {
            normalChange = roundNormalChange(normal, viewPosition, ${radius});
        }
    #endif
`;

/** A cap's: it is flat, whatever is behind it */
export const flat_normal_change_wgsl = /* wgsl */ `
    #if ${mirrors_environment}
        normalChange = 0.0;
    #endif
`;

/** By \`normal\`, a varying of a mesh's vertices: where the control flow is uniform still, for the derivatives */
export const mesh_normal_change_wgsl = (normal: string) => /* wgsl */ `
    #if ${mirrors_environment} && !defined(dFlatShaded)
        let meshNormal = normalize(${normal});
        let meshNormalChange = max(abs(dpdx(meshNormal)), abs(dpdy(meshNormal)));
        normalChange = max(meshNormalChange.x, max(meshNormalChange.y, meshNormalChange.z));
    #endif
`;
