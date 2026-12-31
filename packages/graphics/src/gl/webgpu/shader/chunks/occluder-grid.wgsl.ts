/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { clip_storage_wgsl } from './clip.wgsl.js';

/** An occluder grid (`OccluderGridSchema`): its cells, and the clip objects of what it is of */
export const occluder_grid_wgsl = /* wgsl */ `
${clip_storage_wgsl('uObject.uClipData', '0u', 'uObject.uClipCount')}

/** the optical density (1/Å) of grid cell \`c\` (its slices along z side by side in \`tGrid\`) */
fn gridDensity(c: vec3<i32>) -> f32 {
    let n = vec3<i32>(uObject.uGridDims);
    let columns = i32(uObject.uGridColumns);
    return textureLoad(tGrid, vec2<i32>(c.x + (c.z % columns) * n.x, c.y + (c.z / columns) * n.y), 0).r;
}
`;
