/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The gain-map JPEG ("Ultra HDR", JPEG/R): a standard JPEG any viewer shows, and a gain map appended after it saying how
// much brighter each pixel is on an HDR screen. As Android's Ultra HDR Image Format v1.1 and libultrahdr write it:
// Adobe's `hdrgm` XMP and ISO 21496-1 metadata in both images, the CIPA Multi-Picture Format (MPF) index in the primary.
// The JPEGs themselves are the caller's (the browser's encoder or another): this module computes the gain map's pixels
// and assembles the file.

/** The gain map's metadata, the boosts and headroom as log2 (as `hdrgm` stores them) */
export interface GainMapMetadata {
  /** log2 of the least boost in the map (a gain of 0 in it) */
  readonly gainMapMin: number;
  /** log2 of the most boost in the map (a gain of 1 in it) */
  readonly gainMapMax: number;
  readonly gamma: number;
  readonly offsetSdr: number;
  readonly offsetHdr: number;
  /** log2 of the display headroom from which the map starts to apply */
  readonly hdrCapacityMin: number;
  /** log2 of the display headroom at which it applies fully */
  readonly hdrCapacityMax: number;
}

/** A gain map's pixels: rgba8, rows from the top, one gain per channel (alpha 255), and its metadata */
export interface GainMap {
  readonly width: number;
  readonly height: number;
  readonly data: Uint8Array;
  readonly metadata: GainMapMetadata;
}

/** The offsets added to the SDR and HDR values before their ratio (Ultra HDR's 1/64: dark pixels kept sane) */
const Offset = 1 / 64;

function srgbToLinear(c: number) {
  return c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4;
}

export interface GainMapOptions {
  /** the most light above white kept, linear (4: two stops); the boost clamped to it */
  readonly maxBoost?: number;
  /** the map's size as a divisor of the image's (1: the same size; 4: Android's default) */
  readonly scale?: number;
}

/**
 * The gain map from an image's standard rendition (`sdr`, rgba8 sRGB, straight alpha) and its HDR one (`hdr`, rgba
 * floats, sRGB encoded and extended past 1, straight alpha), rows from the top, both `width` by `height`. Per channel
 * `log2((hdr + 1/64) / (sdr + 1/64))` in linear light, between the image's least and most boost (the most at most
 * `maxBoost`), gamma 1; a block of `scale` pixels averaged. Undefined where no pixel is brighter than its standard
 * rendition (nothing for an HDR screen to show)
 */
export function computeGainMap(
  sdr: ArrayLike<number>,
  hdr: ArrayLike<number>,
  width: number,
  height: number,
  options: GainMapOptions = {},
): GainMap | undefined {
  const maxBoostLog2 = Math.log2(Math.max(1, options.maxBoost ?? 4));
  const scale = Math.max(1, Math.floor(options.scale ?? 1));
  const mapWidth = Math.max(1, Math.ceil(width / scale));
  const mapHeight = Math.max(1, Math.ceil(height / scale));
  // the log2 gains per map pixel and channel, averaged over its block
  const gains = new Float32Array(mapWidth * mapHeight * 3);
  const counts = new Uint32Array(mapWidth * mapHeight);
  for (let y = 0; y < height; ++y) {
    const my = Math.floor(y / scale);
    for (let x = 0; x < width; ++x) {
      const m = my * mapWidth + Math.floor(x / scale);
      const i = (y * width + x) * 4;
      for (let c = 0; c < 3; ++c) {
        const s = srgbToLinear(sdr[i + c] / 255);
        const h = srgbToLinear(Math.max(0, hdr[i + c]));
        gains[m * 3 + c] += Math.log2((h + Offset) / (s + Offset));
      }
      counts[m] += 1;
    }
  }
  let min = Infinity;
  let max = -Infinity;
  for (let m = 0; m < counts.length; ++m) {
    for (let c = 0; c < 3; ++c) {
      const g = (gains[m * 3 + c] /= counts[m]);
      if (g < min) min = g;
      if (g > max) max = g;
    }
  }
  max = Math.min(max, maxBoostLog2);
  // nothing brighter than standard (a thousandth of a stop: rounding)
  if (!(max > 1e-3)) return undefined;
  min = Math.min(min, 0);
  const data = new Uint8Array(mapWidth * mapHeight * 4);
  const range = max - min;
  for (let m = 0; m < counts.length; ++m) {
    for (let c = 0; c < 3; ++c) {
      const r = Math.min(1, Math.max(0, (gains[m * 3 + c] - min) / range));
      data[m * 4 + c] = Math.floor(r * 255 + 0.5);
    }
    data[m * 4 + 3] = 255;
  }
  return {
    width: mapWidth,
    height: mapHeight,
    data,
    metadata: {
      gainMapMin: min,
      gainMapMax: max,
      gamma: 1,
      offsetSdr: Offset,
      offsetHdr: Offset,
      hdrCapacityMin: 0,
      hdrCapacityMax: max,
    },
  };
}

/**
 * The HDR value of a channel from its standard value (`sdr`, linear), its gain map value (`gain`, 0 to 1) and the
 * metadata, at a display `weight` (0: standard, 1: the full headroom): the reader's recombination (Ultra HDR v1.1), for
 * checking a map
 */
export function applyGainMap(sdr: number, gain: number, metadata: GainMapMetadata, weight = 1) {
  const g = metadata.gamma === 1 ? gain : gain ** (1 / metadata.gamma);
  const logBoost = metadata.gainMapMin * (1 - g) + metadata.gainMapMax * g;
  return (sdr + metadata.offsetSdr) * 2 ** (logBoost * weight) - metadata.offsetHdr;
}

// the container

const XmpNamespace = 'http://ns.adobe.com/xap/1.0/';
const IsoNamespace = 'urn:iso:std:iso:ts:21496:-1';
/** ISO 21496-1 flags: the metadata in the base image's colour space (a single channel: the multi-channel bit unset) */
const IsoUseBaseColorSpace = 0x40;

/** A number as XMP writes it: plain decimal, no exponent */
function xmpNumber(v: number) {
  const s = v.toFixed(6).replace(/\.?0+$/, '');
  return s === '-0' ? '0' : s;
}

function primaryXmp(gainMapLength: number) {
  return (
    '<x:xmpmeta xmlns:x="adobe:ns:meta/" x:xmptk="Adobe XMP Core 5.1.2">' +
    '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#">' +
    '<rdf:Description rdf:about=""' +
    ' xmlns:Container="http://ns.google.com/photos/1.0/container/"' +
    ' xmlns:Item="http://ns.google.com/photos/1.0/container/item/"' +
    ' xmlns:hdrgm="http://ns.adobe.com/hdr-gain-map/1.0/"' +
    ' hdrgm:Version="1.0">' +
    '<Container:Directory><rdf:Seq>' +
    '<rdf:li rdf:parseType="Resource"><Container:Item Item:Semantic="Primary" Item:Mime="image/jpeg"/></rdf:li>' +
    '<rdf:li rdf:parseType="Resource"><Container:Item Item:Semantic="GainMap" Item:Mime="image/jpeg"' +
    ` Item:Length="${gainMapLength}"/></rdf:li>` +
    '</rdf:Seq></Container:Directory>' +
    '</rdf:Description></rdf:RDF></x:xmpmeta>'
  );
}

function gainMapXmp(m: GainMapMetadata) {
  return (
    '<x:xmpmeta xmlns:x="adobe:ns:meta/" x:xmptk="Adobe XMP Core 5.1.2">' +
    '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#">' +
    '<rdf:Description rdf:about="" xmlns:hdrgm="http://ns.adobe.com/hdr-gain-map/1.0/"' +
    ' hdrgm:Version="1.0"' +
    ` hdrgm:GainMapMin="${xmpNumber(m.gainMapMin)}"` +
    ` hdrgm:GainMapMax="${xmpNumber(m.gainMapMax)}"` +
    ` hdrgm:Gamma="${xmpNumber(m.gamma)}"` +
    ` hdrgm:OffsetSDR="${xmpNumber(m.offsetSdr)}"` +
    ` hdrgm:OffsetHDR="${xmpNumber(m.offsetHdr)}"` +
    ` hdrgm:HDRCapacityMin="${xmpNumber(m.hdrCapacityMin)}"` +
    ` hdrgm:HDRCapacityMax="${xmpNumber(m.hdrCapacityMax)}"` +
    ' hdrgm:BaseRenditionIsHDR="False"/>' +
    '</rdf:RDF></x:xmpmeta>'
  );
}

const latin1 = (s: string) => Uint8Array.from(s, (c) => c.charCodeAt(0));

/** A marker segment: `FF marker`, its length (2 bytes, big-endian, counting itself), the payload */
function segment(marker: number, payload: Uint8Array) {
  const length = payload.length + 2;
  if (length > 0xffff) throw new Error(`a JPEG segment of ${length} bytes: at most 65535`);
  const out = new Uint8Array(length + 2);
  out[0] = 0xff;
  out[1] = marker;
  out[2] = length >> 8;
  out[3] = length & 0xff;
  out.set(payload, 4);
  return out;
}

/** An identifier, NUL terminated, then `data` */
function withId(id: string, data: Uint8Array) {
  const out = new Uint8Array(id.length + 1 + data.length);
  out.set(latin1(id));
  out.set(data, id.length + 1);
  return out;
}

const xmpSegment = (xmp: string) => segment(0xe1, withId(XmpNamespace, new TextEncoder().encode(xmp)));

/**
 * `v` as a fraction (numerator, denominator) by continued fractions, the first convergent that is exact or the last
 * whose numerator stays within `maxNumerator` (libultrahdr's `floatToUnsignedFractionImpl`)
 */
export function toFraction(v: number, maxNumerator: number): [number, number] {
  const a = Math.abs(v);
  if (!Number.isFinite(a) || a > maxNumerator) throw new Error(`${v}: not a fraction within ${maxNumerator}`);
  if (a === 0) return [0, 1];
  // the denominator (unsigned 32-bit) whose numerator stays within `maxNumerator`: for a signed one also below 1 (a
  // denominator up to 2^32 - 1 there overflowed the int32 numerator, its sign flipped)
  const maxD = Math.min(0xffffffff, Math.floor(maxNumerator / a));
  let d = 1;
  let previousD = 0;
  let current = a - Math.floor(a);
  let n = Math.round(a);
  for (let i = 0; i < 39; ++i) {
    const exact = d * a;
    if (exact > maxNumerator) break;
    n = Math.round(exact);
    if (n === exact) break;
    current = 1 / current;
    const nextD = previousD + Math.floor(current) * d;
    if (nextD > maxD) break;
    previousD = d;
    d = nextD;
    current -= Math.floor(current);
    n = Math.round(d * a);
  }
  return [v < 0 ? -n : n, d];
}

/** The ISO 21496-1 metadata of the gain map image (a single channel, big-endian; the headrooms and boosts log2) */
export function isoGainMapMetadata(m: GainMapMetadata) {
  const out = new Uint8Array(61);
  const view = new DataView(out.buffer);
  let o = 0;
  const u16 = (v: number) => {
    view.setUint16(o, v);
    o += 2;
  };
  const unsigned = (v: number) => {
    const [n, d] = toFraction(v, 0xffffffff);
    view.setUint32(o, n);
    view.setUint32(o + 4, d);
    o += 8;
  };
  const signed = (v: number) => {
    const [n, d] = toFraction(v, 0x7fffffff);
    view.setInt32(o, n);
    view.setUint32(o + 4, d);
    o += 8;
  };
  u16(0); // minimum version
  u16(0); // writer version
  out[o++] = IsoUseBaseColorSpace;
  unsigned(m.hdrCapacityMin); // base HDR headroom
  unsigned(m.hdrCapacityMax); // alternate HDR headroom
  signed(m.gainMapMin);
  signed(m.gainMapMax);
  unsigned(m.gamma);
  signed(m.offsetSdr); // base offset
  signed(m.offsetHdr); // alternate offset
  return out;
}

/** The MPF index: two images, big-endian ("MM"), the gain map's offset from the TIFF header */
function mpfSegment(primarySize: number, gainMapSize: number, gainMapOffset: number) {
  const payload = new Uint8Array(86);
  const view = new DataView(payload.buffer);
  payload.set(latin1('MPF\0'), 0);
  payload.set([0x4d, 0x4d, 0x00, 0x2a], 4);
  view.setUint32(8, 8); // the index IFD, from the TIFF header
  view.setUint16(12, 3); // entries
  // MPF version: undefined, 4 bytes, "0100"
  view.setUint16(14, 0xb000);
  view.setUint16(16, 7);
  view.setUint32(18, 4);
  payload.set(latin1('0100'), 22);
  // number of images: long, 1, 2
  view.setUint16(26, 0xb001);
  view.setUint16(28, 4);
  view.setUint32(30, 1);
  view.setUint32(34, 2);
  // MP entries: undefined, 2 x 16 bytes, at 50 from the TIFF header
  view.setUint16(38, 0xb002);
  view.setUint16(40, 7);
  view.setUint32(42, 32);
  view.setUint32(46, 50);
  view.setUint32(50, 0); // no attribute IFD
  // the primary: a JPEG, the representative image, at 0
  view.setUint32(54, 0x00030000);
  view.setUint32(58, primarySize);
  view.setUint32(62, 0);
  // the gain map: a JPEG
  view.setUint32(70, 0);
  view.setUint32(74, gainMapSize);
  view.setUint32(78, gainMapOffset);
  return segment(0xe2, payload);
}

function concat(parts: readonly Uint8Array[]) {
  let length = 0;
  for (const p of parts) length += p.length;
  const out = new Uint8Array(length);
  let o = 0;
  for (const p of parts) {
    out.set(p, o);
    o += p.length;
  }
  return out;
}

function assertJpeg(bytes: Uint8Array, name: string) {
  if (bytes.length < 4 || bytes[0] !== 0xff || bytes[1] !== 0xd8) throw new Error(`${name}: not a JPEG`);
}

/** The end of the leading APP0 (JFIF) segment of `jpeg`, or 2 (after the SOI) without one */
function afterJfif(jpeg: Uint8Array) {
  if (jpeg[2] === 0xff && jpeg[3] === 0xe0) return 4 + ((jpeg[4] << 8) | jpeg[5]);
  return 2;
}

/**
 * The gain-map JPEG of a `primary` JPEG (the standard image) and a `gainMap` JPEG (its pixels from `computeGainMap`)
 * with `metadata`. The primary: SOI, its JFIF segment, the container's XMP (`hdrgm:Version`, the directory naming the
 * gain map's length), ISO 21496-1's version block, the MPF index, then the rest of the primary; after it the gain map:
 * SOI, its `hdrgm` XMP, its ISO 21496-1 metadata, then the rest of the gain map JPEG
 */
export function writeGainMapJpeg(primary: Uint8Array, gainMap: Uint8Array, metadata: GainMapMetadata): Uint8Array {
  assertJpeg(primary, 'the primary image');
  assertJpeg(gainMap, 'the gain map');
  const gainMapFile = concat([
    gainMap.subarray(0, 2),
    xmpSegment(gainMapXmp(metadata)),
    segment(0xe2, withId(IsoNamespace, isoGainMapMetadata(metadata))),
    gainMap.subarray(2),
  ]);
  const head = primary.subarray(0, afterJfif(primary));
  const xmp = xmpSegment(primaryXmp(gainMapFile.length));
  const iso = segment(0xe2, withId(IsoNamespace, new Uint8Array(4)));
  const rest = primary.subarray(head.length);
  // the MPF's size is fixed: the primary's size known before its values
  const mpfAt = head.length + xmp.length + iso.length;
  const primarySize = mpfAt + 90 + rest.length;
  // the TIFF header: after the marker, the length and "MPF\0"
  const tiff = mpfAt + 8;
  const mpf = mpfSegment(primarySize, gainMapFile.length, primarySize - tiff);
  return concat([head, xmp, iso, mpf, rest, gainMapFile]);
}
