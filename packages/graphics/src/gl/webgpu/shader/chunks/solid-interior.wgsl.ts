/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { flat_normal_change_wgsl } from './environment-light.wgsl.js';

/**
 * A surface's caps of a solid interior (a mesh's, a tube's; `dSolidInterior`), in its fragment stage: the back faces
 * seen through the cut (the near plane or a clip object), drawn where the stencil of the mark pass
 * (`uSolidInteriorPass` 2) counts more back than front faces, at the cut (pass 1). Declares `capPass`, and the
 * fragment's `fragmentDepth`, `viewPosition` and `modelPosition` (a cap's at the cut); the mark pass returns from it.
 * Reads `out`, `in.vViewPosition`, `in.vModelPosition` and `clipFlag`
 */
export const solid_interior_cap_wgsl = /* wgsl */ `
var fragmentDepth = in.position.z;
let capPass = uDraw.uSolidInteriorPass != 0;
var viewPosition = in.vViewPosition;
var modelPosition = in.vModelPosition;
if (capPass) {
    let nearZ = -uGlobal.uNear * 1.0001;
    let vp = in.vViewPosition;
    let nearPosition = vec3<f32>(mix(vp.xy * (nearZ / vp.z), vp.xy, uGlobal.uIsOrtho), nearZ);
    var s = 0.0;
    #if defined(dClipObjects)
        if (uDraw.uSolidInteriorClip >= 0) {
            // exempt parts are not cut by this clip object, so they neither count nor fill
            if (clipIgnored(uDraw.uSolidInteriorClip, clipFlag)) {
                discard;
            }
            let nearModelPosition = (uGlobal.uInvView * vec4<f32>(nearPosition, 1.0)).xyz;
            s = clipCapExit(nearModelPosition / uGlobal.uModelScale, in.vModelPosition / uGlobal.uModelScale, uGlobal.uDepthBack != 0u);
            if (s < 0.0 || s > 1.0) {
                discard;
            }
        }
    #endif
    if (uDraw.uSolidInteriorPass == 2) {
        // stencil marks only
        out.fragDepth = fragmentDepth;
        return out;
    }
    viewPosition = mix(nearPosition, in.vViewPosition, s);
    modelPosition = (uGlobal.uInvView * vec4<f32>(viewPosition, 1.0)).xyz;
    fragmentDepth = mix(calcDepth(viewPosition), in.position.z, 0.0001);
    // beyond the far plane (depth is reversed)
    if (fragmentDepth < 0.0) {
        discard;
    }
}
`;

/** After the surface's `normal`: a cap's, facing the view at the near plane, a clip object's at its cut */
export const solid_interior_cap_normal_wgsl = /* wgsl */ `
if (capPass) {
    ${flat_normal_change_wgsl}
    normal = vec3<f32>(0.0, 0.0, -1.0);
    #if defined(dClipObjects)
        if (uDraw.uSolidInteriorClip >= 0) {
            let invView = uGlobal.uInvView;
            let invView3 = mat3x3<f32>(invView[0].xyz, invView[1].xyz, invView[2].xyz);
            normal = normalize(clipCapNormal(modelPosition / uGlobal.uModelScale) * invView3);
        }
    #endif
}
`;

/** After the pick's output: a cap picks the whole instance */
export const solid_interior_cap_pick_wgsl = /* wgsl */ `
if (capPass) {
    // PickingId.Null (white, the clear): the cap picks the whole instance
    out.group = vec4<f32>(1.0);
}
`;
