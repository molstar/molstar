/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The bonds of a target's sites as a particle pack holds them, a few bytes a bond: a bond is of its lower site, told by
 * the offset of its other one (how many places further along: small, the sites in spatial order). Per site two bits of
 * how many bonds are its own, per bond the offset as a varint (seven bits a byte, the low ones first, the top bit where
 * more follow). A count of 3 is three or more: the rest of it a varint before the site's offsets. A varint is read from
 * the start of its stream, so every `ParticleBondBlockSites` sites are a block with a start of its own: blocks are read
 * apart, a GPU thread each. In words, little-endian:
 *
 * - per block its first bond and its first byte in the stream
 * - the counts, 16 sites a word
 * - the stream, zeros to a whole word
 */
export interface ParticlePackedBonds {
  readonly count: number;
  readonly data: Uint32Array;
}

export const ParticleBondBlockSites = 64;

/** Where the parts of the packed bonds of `siteCount` sites start, in words (the blocks' at 0) */
export function getParticlePackedBondsLayout(siteCount: number) {
  const blocks = Math.ceil(siteCount / ParticleBondBlockSites);
  const counts = blocks * 2;
  return { blocks, counts, stream: counts + Math.ceil(siteCount / 16) };
}

const varintBytes = (v: number) => (v < 0x80 ? 1 : v < 0x4000 ? 2 : v < 0x200000 ? 3 : v < 0x10000000 ? 4 : 5);

const StepSites = 32768;

/** `bonds` (pairs of sites, each once) packed, a step a few milliseconds */
export function* packParticleBondsSteps(
  siteCount: number,
  bonds: { readonly count: number; readonly a: ArrayLike<number>; readonly b: ArrayLike<number> },
): Generator<undefined, ParticlePackedBonds> {
  const { count, a, b } = bonds;
  if (count === 0) return { count: 0, data: new Uint32Array(0) };
  // by the lower site (a counting sort), a site's by their offset
  const starts = new Uint32Array(siteCount + 1);
  for (let i = 0; i < count; ++i) starts[Math.min(a[i], b[i]) + 1] += 1;
  yield;
  for (let s = 0; s < siteCount; ++s) starts[s + 1] += starts[s];
  const next = starts.slice(0, siteCount);
  const offsets = new Uint32Array(count);
  yield;
  for (let i = 0; i < count; ++i) {
    const s = Math.min(a[i], b[i]);
    const offset = Math.abs(a[i] - b[i]);
    let k = next[s]++;
    for (; k > starts[s] && offsets[k - 1] > offset; --k) offsets[k] = offsets[k - 1];
    offsets[k] = offset;
    if (i % StepSites === StepSites - 1) yield;
  }
  let byteLength = 0;
  for (let i = 0; i < count; ++i) byteLength += varintBytes(offsets[i]);
  for (let s = 0; s < siteCount; ++s) {
    const n = starts[s + 1] - starts[s];
    if (n >= 3) byteLength += varintBytes(n - 3);
  }
  yield;

  const layout = getParticlePackedBondsLayout(siteCount);
  const data = new Uint32Array(layout.stream + Math.ceil(byteLength / 4));
  const bytes = new Uint8Array(data.buffer, layout.stream * 4);
  let at = 0;
  const write = (v: number) => {
    while (v >= 0x80) {
      bytes[at++] = (v & 0x7f) | 0x80;
      v >>>= 7;
    }
    bytes[at++] = v;
  };
  for (let s = 0; s < siteCount; ++s) {
    if (s % ParticleBondBlockSites === 0) {
      const o = (s / ParticleBondBlockSites) * 2;
      data[o] = starts[s];
      data[o + 1] = at;
    }
    const n = starts[s + 1] - starts[s];
    if (n > 0) {
      data[layout.counts + (s >>> 4)] |= Math.min(n, 3) << ((s & 15) * 2);
      if (n >= 3) write(n - 3);
      for (let k = starts[s]; k < starts[s + 1]; ++k) write(offsets[k]);
    }
    if (s % StepSites === StepSites - 1) yield;
  }
  return { count, data };
}

/** The bonds `packed` of sites `[from, to)` (`from` a block's first) in order: `add(bond, site, other)`, the lower first */
export function forEachParticlePackedBond(
  siteCount: number,
  packed: ParticlePackedBonds,
  add: (bond: number, site: number, other: number) => void,
  from = 0,
  to = siteCount,
) {
  const { count, data } = packed;
  if (count === 0 || from >= to) return;
  if (from % ParticleBondBlockSites !== 0) throw new Error('packed bonds read from within a block');
  const layout = getParticlePackedBondsLayout(siteCount);
  const bytes = new Uint8Array(data.buffer, data.byteOffset + layout.stream * 4, (data.length - layout.stream) * 4);
  let bond = data[(from / ParticleBondBlockSites) * 2];
  let at = data[(from / ParticleBondBlockSites) * 2 + 1];
  const read = () => {
    let v = 0;
    for (let shift = 0; ; shift += 7) {
      const byte = bytes[at++];
      v |= (byte & 0x7f) << shift;
      if (byte < 0x80 || at >= bytes.length) return v >>> 0;
    }
  };
  for (let s = from; s < to; ++s) {
    let n = (data[layout.counts + (s >>> 4)] >>> ((s & 15) * 2)) & 3;
    if (n === 3) n += read();
    // never more than there are (bytes not as packed)
    for (let k = 0; k < n && bond < count; ++k) add(bond++, s, s + read());
  }
}
