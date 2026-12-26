/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small binary trajectories written field by field, for tests whose times, boxes and positions are known.

/** Big-endian values one after another, as XDR and NetCDF write them. */
function writer() {
  const bytes: number[] = [];
  const put = (n: number, write: (dv: DataView) => void) => {
    const dv = new DataView(new ArrayBuffer(n));
    write(dv);
    for (let i = 0; i < n; i++) bytes.push(dv.getUint8(i));
  };
  return {
    int: (...v: number[]) => v.forEach((x) => put(4, (dv) => dv.setInt32(0, x))),
    float: (...v: number[]) => v.forEach((x) => put(4, (dv) => dv.setFloat32(0, x))),
    double: (...v: number[]) => v.forEach((x) => put(8, (dv) => dv.setFloat64(0, x))),
    /** padded to 4 bytes */
    text: (t: string) => {
      for (const c of t) bytes.push(c.charCodeAt(0));
      while (bytes.length % 4) bytes.push(0);
    },
    get size() {
      return bytes.length;
    },
    done: () => new Uint8Array(bytes),
  };
}

/** An XTC of one atom at the origin (up to 9 atoms are not compressed) in a box of 1 nm, a frame per time (ps). */
export function xtc(times: number[]) {
  const w = writer();
  times.forEach((time, i) => {
    w.int(1995, 1, i);
    w.float(time);
    w.float(1, 0, 0, 0, 1, 0, 0, 0, 1);
    w.int(1);
    w.float(0, 0, 0);
  });
  return w.done();
}

export interface TrrRecord {
  /** ps */
  time: number;
  /** nm, 9 values */
  box?: number[];
  /** nm, nm/ps, kJ/mol/nm: 3 values an atom, each may be missing */
  x?: number[];
  v?: number[];
  f?: number[];
}

/** A TRR in single or double precision: a record holds the blocks it is given. */
export function trr(records: TrrRecord[], { double = false } = {}) {
  const w = writer();
  const real = double ? w.double : w.float;
  const size = (block?: number[]) => (block?.length ?? 0) * (double ? 8 : 4);
  for (const { time, box, x, v, f } of records) {
    const natoms = (x ?? v ?? f ?? []).length / 3;
    w.int(1993, 13, 12);
    w.text('GMX_trn_file');
    // ir, e, box, vir, pres, top, sym, x, v, f, natoms, step, nre
    w.int(0, 0, size(box), 0, 0, 0, 0, size(x), size(v), size(f), natoms, 0, 0);
    real(time, 0);
    for (const block of [box, x, v, f]) if (block) real(...block);
  }
  return w.done();
}

export interface NetcdfOptions {
  /** The `time` variable, none when not given (then `frames` counts them) */
  times?: number[];
  frames?: number;
  timeUnits?: string;
  timeScale?: number;
  /** 3 values an atom, the same in every frame; the atoms are at the origin */
  velocities?: number[];
  velocityUnits?: string;
  velocityScale?: number;
  forces?: number[];
  forceUnits?: string;
  /** per frame, Å and degrees */
  cellLengths?: number[];
  cellAngles?: number[];
}

/** An AMBER NetCDF trajectory (version 3, classic) of atoms at the origin: one, or as many as have velocities or forces. */
export function netcdf(o: NetcdfOptions) {
  const Char = 2;
  const Float = 5;
  const Double = 6;
  const frames = o.times?.length ?? o.frames ?? 1;
  const atoms = (o.velocities ?? o.forces ?? [0, 0, 0]).length / 3;
  type Attribute = [name: string, value: string | number];
  interface Variable {
    name: string;
    dimensions: number[];
    attributes: Attribute[];
    type: number;
    size: number;
    values: (frame: number) => number[];
  }
  const variables: Variable[] = [];
  if (o.times) {
    const attributes: Attribute[] = [['units', o.timeUnits ?? 'picosecond']];
    if (o.timeScale !== undefined) attributes.push(['scale_factor', o.timeScale]);
    variables.push({ name: 'time', dimensions: [0], attributes, type: Float, size: 4, values: (i) => [o.times![i]] });
  }
  variables.push({
    name: 'coordinates',
    dimensions: [0, 1, 2],
    attributes: [['units', 'angstrom']],
    type: Float,
    size: atoms * 12,
    values: () => new Array(atoms * 3).fill(0),
  });
  for (const [name, value, units, scale] of [
    ['velocities', o.velocities, o.velocityUnits ?? 'angstrom/picosecond', o.velocityScale],
    ['forces', o.forces, o.forceUnits ?? 'kilocalorie/mole/angstrom', undefined],
  ] as const) {
    if (!value) continue;
    const attributes: Attribute[] = [['units', units]];
    if (scale !== undefined) attributes.push(['scale_factor', scale]);
    variables.push({ name, dimensions: [0, 1, 2], attributes, type: Float, size: atoms * 12, values: () => value });
  }
  for (const [name, value] of [
    ['cell_lengths', o.cellLengths],
    ['cell_angles', o.cellAngles],
  ] as const) {
    if (value)
      variables.push({ name, dimensions: [0, 2], attributes: [], type: Double, size: 24, values: () => value });
  }

  const header = (offsets: number[]) => {
    const w = writer();
    w.text('CDF\x01');
    w.int(frames);
    // dimensions: frame (the record one, of size 0), atom, spatial
    w.int(10, 3);
    for (const [name, size] of [
      ['frame', 0],
      ['atom', atoms],
      ['spatial', 3],
    ] as const) {
      w.int(name.length);
      w.text(name);
      w.int(size);
    }
    w.int(0, 0); // no global attributes
    w.int(11, variables.length);
    variables.forEach((v, i) => {
      w.int(v.name.length);
      w.text(v.name);
      w.int(v.dimensions.length, ...v.dimensions);
      if (v.attributes.length === 0) w.int(0, 0);
      else {
        w.int(12, v.attributes.length);
        for (const [name, value] of v.attributes) {
          w.int(name.length);
          w.text(name);
          if (typeof value === 'string') {
            w.int(Char, value.length);
            w.text(value);
          } else {
            w.int(Double, 1);
            w.double(value);
          }
        }
      }
      w.int(v.type, v.size, offsets[i]);
    });
    return w;
  };
  const start = header(variables.map(() => 0)).size;
  let at = start;
  const w = header(variables.map((v) => (at += v.size) - v.size));
  for (let i = 0; i < frames; i++) {
    for (const v of variables) (v.type === Double ? w.double : w.float)(...v.values(i));
  }
  return w.done();
}
