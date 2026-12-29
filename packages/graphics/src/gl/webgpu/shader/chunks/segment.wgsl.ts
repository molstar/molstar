/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { GhostNearLevel } from '../../../renderable.js';
import { SegmentTexels } from '../../../renderable/schema.js';

/**
 * Segment data of merged render items (`dSegmented`, see `SegmentSchema`): the group count and offsets per instance
 * (`aSegment.xyz`), the invariant bounding sphere (the object's otherwise) and the level scales by the instance's segment
 * (`aSegment.w`, `SegmentTexels` elements of `tSegment` per segment)
 */
export const segment_wgsl = /* wgsl */ `
fn invariantBoundingSphere(in: VertexInput) -> vec4<f32> {
    #if defined(dSegmented)
        return read_tSegment(i32(in.aSegment.w) * ${SegmentTexels});
    #else
        return uObject.uInvariantBoundingSphere;
    #endif
}

#if defined(dSegmented)
    /**
     * the segment's group count, groupInstance offset and group offset; a page store's surface's group offset the
     * object's own (\`tSegment\`): the store's segment data is one for all its objects, a member drawn by several (its
     * levels in several arenas), each with its groups elsewhere; and so a page store's sticks', drawn beside their balls
     */
    fn segmentGroups(in: VertexInput) -> vec3<i32> {
        #if defined(dCulledPaged) && (defined(dIsoArena) || defined(dGeometryType_cylinders))
            let b = read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 4);
            return vec3<i32>(in.aSegment.xy, i32(b.x) * 65536 + i32(b.y));
        #else
            return in.aSegment.xyz;
        #endif
    }

    /**
     * the segment's value of level \`j\` (0 to 7) of a pair of texels: levels 0 to 3 in texel \`low\`, 4 to 7 in
     * \`high\` (\`SegmentSchema.tSegment\`); past them the segment's level of a clip ghost's draw (\`getGhostLevels\`)
     */
    fn segmentLevelValue(in: VertexInput, low: i32, high: i32, j: i32) -> f32 {
        let base = i32(in.aSegment.w) * ${SegmentTexels};
        var k = clamp(j, 0, 7);
        if (j >= ${GhostNearLevel}) {
            k = (i32(read_tSegment(base + 7).w) >> u32(4 * (j - ${GhostNearLevel}))) & 7;
        }
        if (k < 4) {
            return read_tSegment(base + low)[k];
        }
        return read_tSegment(base + high)[k - 4];
    }

    /** the segment's radius scale of lod level \`j\` */
    fn segmentLod(in: VertexInput, j: i32) -> f32 {
        return segmentLevelValue(in, 1, 8, j);
    }

    /** the segment's stride of lod level \`j\` (spheres', points': quad \`p\` draws item \`p * stride\`) */
    fn segmentStride(in: VertexInput, j: i32) -> f32 {
        return segmentLevelValue(in, 2, 9, j);
    }

    /**
     * the segment's page table's base in the vertex arena's table buffer (merged texture meshes in the arena: in place
     * of the strides), by the list's level: a level may be a surface of its own (\`LodLevelsValue.isoBases\`)
     */
    fn segmentIsoTableBase(in: VertexInput) -> u32 {
        return u32(segmentLevelValue(in, 2, 9, uDraw.uLodLevel));
    }

    /**
     * the segment's first vertex in the merged data by vertex (merged texture meshes in the arena: their data indexed by
     * a vertex's index in its surface, \`isoLocalIndex\`; in place of the first item), high and low 16 bits
     */
    fn segmentIsoVertexBase(in: VertexInput) -> i32 {
        let b = read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 3);
        return i32(b.x) * 65536 + i32(b.y);
    }

    /** the segment's first item in the merged items (spheres', points'), its high and low 16 bits exact as floats */
    fn segmentItem(in: VertexInput) -> i32 {
        let b = read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 3);
        return i32(b.x) * 65536 + i32(b.y);
    }

    /**
     * the segment's items by its counted pattern, their count and first (items drawn by class: \`dItemClasses\`), high
     * and low 16 bits each exact as floats
     */
    fn segmentClassItems(in: VertexInput) -> vec2<i32> {
        let b = read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 12);
        return vec2<i32>(i32(b.x) * 65536 + i32(b.y), i32(b.z) * 65536 + i32(b.w));
    }

    /** the segment's first entry of the merged size table (spheres' \`siteType\` sizes) */
    fn segmentSizeBase(in: VertexInput) -> i32 {
        return i32(read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 3).z);
    }

    /** the segment's first texel of the merged table of colors by type (\`isSiteColorTable\`) */
    fn segmentSiteColorBase(in: VertexInput) -> i32 {
        return i32(read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 3).w);
    }

    /** the segment's quantized centers' origin (xyz) and scale (spheres' \`dSites\`) */
    fn segmentSites(in: VertexInput) -> vec4<f32> {
        return read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 4);
    }

    /** as \`segmentSites\`, of the centers the segment's cylinders are between */
    fn segmentCylinderSites(in: VertexInput) -> vec4<f32> {
        return read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 9);
    }

    /**
     * the index of data per vertex and instance of the merged \`instance\` and \`vertex\`: the segment's offset plus the
     * instance times its vertex count (high and low 16 bits each, exact as floats) plus the vertex
     */
    fn segmentVertexInstanceIndex(in: VertexInput, instance: i32, vertex: i32) -> i32 {
        let s = read_tSegment(i32(in.aSegment.w) * ${SegmentTexels} + 5);
        return i32(s.x) * 65536 + i32(s.y) + instance * (i32(s.z) * 65536 + i32(s.w)) + vertex;
    }

    /** the segment's offset along a mesh's normals of lod level \`j\` (Å, outwards above 0: \`LodLevelsValue\`'s \`offset\`) */
    fn segmentLevelOffset(in: VertexInput, j: i32) -> f32 {
        return segmentLevelValue(in, 6, 10, j);
    }

    /**
     * the segment's own starts of its levels 1 to 7 by size on screen (spheres', points', ranges of each member's own
     * starts; Å a pixel covers, 0: the object's), into distances by \`uLodView\` (\`memberLodRange\`)
     */
    fn segmentLevelStarts(in: VertexInput) -> array<f32, 7> {
        let base = i32(in.aSegment.w) * ${SegmentTexels};
        let a = read_tSegment(base + 7);
        let b = read_tSegment(base + 11);
        return array<f32, 7>(a.x, a.y, a.z, b.x, b.y, b.z, b.w);
    }
#endif
`;
