/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// A page store's members' stages (`particle-store.md` §2): a member's row (16 B) and a row a stage (32 B), the one
// source of their layout (the cull's WGSL, `paged_stages_wgsl`, generated from these offsets). A member's stages by
// their own ranges: each stage's near end in its row, a stage to the next one's.

/** words of a member's row (a vec4): its first stage row, its count and flags, its sphere's offset (`MemberOffset`) */
export const PagedMemberRowWords = 4;
export const MemberFirst = 0;
export const MemberInfo = 1;
/**
 * where its bounding sphere's center is from its particle (unturned, at scale 1), over its reach: three snorm16, two
 * words. The sphere's radius is its reach less the offset's length (the reach is their sum)
 */
export const MemberOffset = 2;
/** a member's info word: its stage count in the low 4 bits, its flags above */
export const MemberCountMask = 0xf;
/** its level by an instance's nearest point (a mesh's, a tube's: their levels draws of their own) */
export const MemberNearest = 0x10;

/** words of a stage's row */
export const PagedStageRowWords = 8;
/** the object that draws it (its kind by it), first and count in the member's geometry */
export const StageObject = 0;
export const StageFirst = 1;
export const StageCount = 2;
/** its near end (a distance, f32): drawn from it to the next stage's */
export const StageNear = 3;
/** f32: its scale or correction, its corrected reach, its largest sphere at its scale (the raster's size test) */
export const StageScale = 4;
export const StageReach = 5;
export const StageLargest = 6;
export const StageFlags = 7;
/** made: drawn where mapped; may stand in: drawn for a finer stage not made; the anchor: the coarsest shape kept, always made */
export const StageMade = 1;
export const StageStandIn = 2;
export const StageAnchor = 4;
/**
 * the flags' bits of its band (`LodLevelsValue.fade`, 8 bits of a share): over that share of its near end before it, a
 * copy at the finer stage is drawn at this one too, each fragment by one (`levels-of-detail.md` §1). Set by whoever
 * sets up its ranges (none: it switches)
 */
export const StageFadeShift = 8;
export const StageFadeMask = 0xff;

/** the flags' bits of how its object's draws use a band's share (`LodFadeModes`' code: 0 a dither) */
export const StageModeShift = 16;
export const StageModeMask = 0x3;

/**
 * the flags' bits of where its band's share is taken (`LodFadeBys`' code: 0 by the copy, the cull's; else by each part
 * drawn, its draws' from the band's ends, `levelBandCode`)
 */
export const StageByShift = 18;
export const StageByMask = 0x3;

/**
 * the flags' bits of the class its object draws it by (the index in its object's classes, `StageRowsPart.classSizes`,
 * plus one, 0 none): the copies at this stage go into its object's region of the stage's level and class, drawn by one
 * draw (`particle-store.md` §2)
 */
export const StageClassShift = 20;
export const StageClassMask = 0xf;
/** the classes a level of an object at most (`StageClassMask`): its regions and records a level so many */
export const StoreClasses = StageClassMask;

/** a stage row's class (`StageClassShift`: its object's classes' index, -1 none) */
export function getStageClass(rows: Uint32Array, r: number) {
  return ((rows[r * PagedStageRowWords + StageFlags] >>> StageClassShift) & StageClassMask) - 1;
}

/** a band share (0–1) in the flags' 8 bits, at most `limit`: its steps, as the cull reads it */
export function getStageFadeSteps(fade: number, limit = 1) {
  const steps = Math.round(Math.min(1, Math.max(0, fade)) * StageFadeMask);
  return steps / StageFadeMask > limit ? Math.max(0, Math.floor(limit * StageFadeMask)) : steps;
}

/** a stage's band share (0–1, `getStageFadeSteps`) and its object's fade mode (`LodFadeModes`' code) as its flags' bits */
export function getStageFadeBits(fade: number, mode = 0, by = 0) {
  const steps = getStageFadeSteps(fade) & StageFadeMask;
  // where the band is taken only with a band: no programs with a band by part where none is drawn
  return (
    (steps << StageFadeShift) |
    ((mode & StageModeMask) << StageModeShift) |
    ((steps > 0 ? by & StageByMask : 0) << StageByShift)
  );
}

/** no stage (`drawnStage`'s search) */
export const EmptyStage = 15;
/** a member's stages at most */
export const MaxMemberStages = 15;

/** A store's stage rows (`PagedCuller.setStageRows`): a member's row a member, its stages' rows from its first */
export interface PagedStageRows {
  readonly members: Uint32Array;
  readonly stages: Uint32Array;
}

/** member `m`'s row into `out`: its first stage row, its stage count and flags */
export function setMemberRow(out: Uint32Array, m: number, first: number, count: number, flags: number) {
  const o = m * PagedMemberRowWords;
  out[o + MemberFirst] = first;
  out[o + MemberInfo] = (Math.min(count, MaxMemberStages) & MemberCountMask) | (flags & ~MemberCountMask);
}

/** `v` in [-1, 1] as a snorm16's bits */
const toSnorm16 = (v: number) => Math.round(Math.max(-1, Math.min(1, v)) * 32767) & 0xffff;

/** member `m`'s sphere's offset (`MemberOffset`) of `x`, `y`, `z` in Å, of reach `reach`, into its row */
export function setMemberOffset(out: Uint32Array, m: number, x: number, y: number, z: number, reach: number) {
  const o = m * PagedMemberRowWords + MemberOffset;
  const k = reach > 0 ? 1 / reach : 0;
  out[o] = toSnorm16(x * k) | (toSnorm16(y * k) << 16);
  out[o + 1] = toSnorm16(z * k);
}

export interface StageRow {
  object: number;
  first: number;
  count: number;
  scale: number;
  reach: number;
  largest: number;
  flags: number;
}

const f32 = new Float32Array(1);
const u32 = new Uint32Array(f32.buffer);
const bitsOf = (v: number) => {
  f32[0] = v;
  return u32[0];
};
const floatOf = (b: number) => {
  u32[0] = b;
  return f32[0];
};

/** stage row `r` into `out`, drawn from `near` (a distance) */
export function setStageRow(out: Uint32Array, r: number, row: StageRow, near: number) {
  const o = r * PagedStageRowWords;
  out[o + StageObject] = row.object;
  out[o + StageFirst] = row.first;
  out[o + StageCount] = row.count;
  out[o + StageNear] = bitsOf(near);
  out[o + StageScale] = bitsOf(row.scale);
  out[o + StageReach] = bitsOf(row.reach);
  out[o + StageLargest] = bitsOf(row.largest);
  out[o + StageFlags] = row.flags;
}

/** a stage row's f32 word */
export function getStageFloat(stages: Uint32Array, r: number, word: number) {
  return floatOf(stages[r * PagedStageRowWords + word]);
}

/**
 * The object that draws member `m`'s stage `j` (its row's, `StageObject`): a stage past the member's last its last's, a
 * member of none its first row's. An object's record of the member at `j` draws where it
 * is that object (one pick a copy, one object's record: `particle-store.md` §2)
 */
export function getStageRowObject(rows: PagedStageRows, m: number, j: number) {
  const o = m * PagedMemberRowWords;
  const count = rows.members[o + MemberInfo] & MemberCountMask;
  const r = rows.members[o + MemberFirst] + Math.max(0, Math.min(j, count - 1));
  return r * PagedStageRowWords < rows.stages.length ? rows.stages[r * PagedStageRowWords + StageObject] : 0;
}

/**
 * member `m`'s stage `j`'s class (`getStageClass`: the index in its object's classes, -1 none or past its stages): its copies drawn by
 * its object's class draw, its own record none
 */
export function getStageRowClass(rows: PagedStageRows, m: number, j: number) {
  const o = m * PagedMemberRowWords;
  if (o >= rows.members.length) return -1;
  const count = rows.members[o + MemberInfo] & MemberCountMask;
  if (j >= count) return -1;
  const r = rows.members[o + MemberFirst] + j;
  return (r + 1) * PagedStageRowWords <= rows.stages.length ? getStageClass(rows.stages, r) : -1;
}

/** whether member `m`'s stage `j` is its anchor (`StageAnchor`: its coarsest, or the one row of a member of none) */
export function isStageAnchor(rows: PagedStageRows, m: number, j: number) {
  const o = m * PagedMemberRowWords;
  const count = rows.members[o + MemberInfo] & MemberCountMask;
  if (j >= Math.max(1, count)) return false;
  const r = (rows.members[o + MemberFirst] + j) * PagedStageRowWords + StageFlags;
  return r < rows.stages.length && (rows.stages[r] & StageAnchor) !== 0;
}

/**
 * The stage drawn for stage `s` of member `m` (`drawnStage` in WGSL): itself where made; else the next coarser made
 * one where it may stand in, else the next finer made one, else that coarser one (the anchor at last: never a hole)
 */
export function getDrawnStage(members: Uint32Array, stages: Uint32Array, m: number, s: number) {
  const o = m * PagedMemberRowWords;
  const count = members[o + MemberInfo] & MemberCountMask;
  const first = members[o + MemberFirst];
  if (s >= count) return s;
  const flags = (i: number) => stages[(first + i) * PagedStageRowWords + StageFlags];
  if (flags(s) & StageMade) return s;
  let coarser = -1;
  for (let c = s + 1; c < count; ++c) {
    if (flags(c) & StageMade) {
      coarser = c;
      break;
    }
  }
  if (coarser >= 0 && flags(coarser) & StageStandIn) return coarser;
  for (let f = s - 1; f >= 0; --f) if (flags(f) & StageMade) return f;
  return coarser >= 0 ? coarser : s;
}

/**
 * The CPU's model of the cull's pick (`pickStage` in WGSL): member `m`'s stage at distance `d` (view depth, spread and
 * by its nearest point as the cull's); -1 none (before its first's near end)
 */
export function getPickedStage(rows: PagedStageRows, m: number, d: number) {
  const { members, stages } = rows;
  const o = m * PagedMemberRowWords;
  const count = members[o + MemberInfo] & MemberCountMask;
  if (count === 0) return 0;
  let s = -1;
  const first = members[o + MemberFirst];
  for (let i = 0; i < count; ++i) {
    if (d >= getStageFloat(stages, first + i, StageNear)) s = i;
    else break;
  }
  return s < 0 ? -1 : getDrawnStage(members, stages, m, s);
}

/** The stage rows in WGSL (`tables` the cull's): a member's row, a stage's words, the drawn stage */
export const paged_stages_wgsl = /* wgsl */ `
const MemberNearest = ${MemberNearest}u;
const StageMade = ${StageMade}u;
const StageStandIn = ${StageStandIn}u;
const EmptyStage = ${EmptyStage}u;

struct MemberRow {
    first: u32,
    count: u32,
    flags: u32,
    /** its sphere's center from its particle over its reach (\`MemberOffset\`) */
    offset: vec3<f32>,
};

fn memberRow(member: u32) -> MemberRow {
    let v = tables[u32(uParams.uMemberRowsBase) + member];
    var r: MemberRow;
    r.first = v[${MemberFirst}];
    r.count = v[${MemberInfo}] & ${MemberCountMask}u;
    r.flags = v[${MemberInfo}] & ~${MemberCountMask}u;
    r.offset = vec3<f32>(unpack2x16snorm(v[${MemberOffset}]), unpack2x16snorm(v[${MemberOffset + 1}]).x);
    return r;
}

/** word \`w\` of stage row \`row\` (two vec4s a row) */
fn stageWord(row: u32, w: u32) -> u32 {
    return tables[u32(uParams.uStageRowsBase) + row * 2u + w / 4u][w % 4u];
}

fn stageFloat(row: u32, w: u32) -> f32 {
    return bitcast<f32>(stageWord(row, w));
}

/** its object's fade mode (\`StageModeShift\`: 0 a dither, 1 none, 2 its size) */
fn stageMode(row: u32) -> u32 {
    return (stageWord(row, ${StageFlags}u) >> ${StageModeShift}u) & ${StageModeMask}u;
}

/** where its band's share is taken (\`StageByShift\`: 0 by the copy) */
fn stageBy(row: u32) -> u32 {
    return (stageWord(row, ${StageFlags}u) >> ${StageByShift}u) & ${StageByMask}u;
}

/** its class plus one (\`StageClassShift\`: 0 none) */
fn stageClass(row: u32) -> u32 {
    return (stageWord(row, ${StageFlags}u) >> ${StageClassShift}u) & ${StageClassMask}u;
}

/** its band's share of its near end (\`StageFadeShift\`: 0 none) */
fn stageFade(row: u32) -> f32 {
    return f32((stageWord(row, ${StageFlags}u) >> ${StageFadeShift}u) & ${StageFadeMask}u) / ${StageFadeMask}.0;
}

/**
 * the stage drawn for stage s: itself where made; else the next coarser made one where it may stand in, else the next
 * finer made one, else that coarser one (the anchor at last: never a hole)
 */
fn drawnStage(r: MemberRow, s: u32) -> u32 {
    if (s >= r.count || (stageWord(r.first + s, ${StageFlags}u) & StageMade) != 0u) {
        return s;
    }
    var coarser = EmptyStage;
    for (var c = s + 1u; c < r.count; c++) {
        if ((stageWord(r.first + c, ${StageFlags}u) & StageMade) != 0u) {
            coarser = c;
            break;
        }
    }
    if (coarser != EmptyStage && (stageWord(r.first + coarser, ${StageFlags}u) & StageStandIn) != 0u) {
        return coarser;
    }
    for (var f = i32(s) - 1; f >= 0; f--) {
        if ((stageWord(r.first + u32(f), ${StageFlags}u) & StageMade) != 0u) {
            return u32(f);
        }
    }
    return select(coarser, s, coarser == EmptyStage);
}
`;
