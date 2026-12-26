/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Himanshu Raj <himanshuraj6771@gmail.com>
 */

import type { Column } from '@molstar/core/data/db';

interface LammpsUnitStyle {
  mass: string;
  distance: string;
  time: string;
  energy: string;
  velocity: string;
  force: string;
  torque: string;
  temperature: string;
  pressure: string;
  viscosity: string;
  charge: string;
  dipole?: string;
  electricField?: string;
  density: string;
  /** To Å */
  scale: number;
  /** To Å/ps; 1 where the coordinates are left as they are too */
  velocityScale: number;
  /** To kcal/mol/Å; 1 where the coordinates are left as they are too */
  forceScale: number;
}

export const lammpsUnitStyles: { [key: string]: LammpsUnitStyle } = {
  lj: {
    mass: 'unitless',
    distance: 'unitless',
    time: 'unitless',
    energy: 'unitless',
    velocity: 'unitless',
    force: 'unitless',
    torque: 'unitless',
    temperature: 'unitless',
    pressure: 'unitless',
    viscosity: 'unitless',
    charge: 'unitless',
    density: 'unitless',
    scale: 1.0,
    velocityScale: 1,
    forceScale: 1,
  },
  real: {
    mass: 'grams/mole',
    distance: 'Angstroms',
    time: 'femtoseconds',
    energy: 'Kcal/mol',
    velocity: 'Angstroms/femtosecond',
    force: 'Kcal/mol-Angstrom',
    torque: 'Kcal/mol',
    temperature: 'Kelvin',
    pressure: 'atmospheres',
    viscosity: 'Poise',
    charge: 'multiple of electron charge',
    dipole: 'charge*Angstroms',
    electricField: 'volts/Angstrom',
    density: 'g/cm^3',
    scale: 1.0,
    velocityScale: 1000,
    forceScale: 1,
  },
  metal: {
    mass: 'grams/mole',
    distance: 'Angstroms',
    time: 'picoseconds',
    energy: 'eV',
    velocity: 'Angstroms/picosecond',
    force: 'eV/Angstrom',
    torque: 'eV',
    temperature: 'Kelvin',
    pressure: 'bars',
    viscosity: 'Poise',
    charge: 'multiple of electron charge',
    dipole: 'charge*Angstroms',
    electricField: 'volts/Angstrom',
    density: 'g/cm^3',
    scale: 1.0,
    velocityScale: 1,
    forceScale: 23.0605,
  },
  si: {
    mass: 'kilograms',
    distance: 'meters',
    time: 'seconds',
    energy: 'Joules',
    velocity: 'meters/second',
    force: 'Newtons',
    torque: 'Newton-meters',
    temperature: 'Kelvin',
    pressure: 'Pascals',
    viscosity: 'Pascal*second',
    charge: 'Coulombs',
    dipole: 'Coulombs*meters',
    electricField: 'volts/meter',
    density: 'kg/m^3',
    scale: 1.0, // leave as is
    velocityScale: 1,
    forceScale: 1,
  },
  cgs: {
    mass: 'grams',
    distance: 'centimeters',
    time: 'seconds',
    energy: 'ergs',
    velocity: 'centimeters/second',
    force: 'dynes',
    torque: 'dyne-centimeters',
    temperature: 'Kelvin',
    pressure: 'dyne/cm^2',
    viscosity: 'Poise',
    charge: 'statcoulombs',
    dipole: 'statcoul-cm',
    electricField: 'statvolt/cm',
    density: 'g/cm^3',
    scale: 1.0, // leave as is
    velocityScale: 1,
    forceScale: 1,
  },
  electron: {
    mass: 'atomic mass units',
    distance: 'Bohr',
    time: 'femtoseconds',
    energy: 'Hartrees',
    velocity: 'Bohr/femtosecond',
    force: 'Hartrees/Bohr',
    temperature: 'Kelvin',
    pressure: 'Pascals',
    charge: 'multiple of electron charge',
    dipole: 'Debye',
    electricField: 'volts/cm',
    density: 'unitless',
    torque: '',
    viscosity: '',
    scale: 0.529177,
    velocityScale: 529.177,
    forceScale: 627.5095 / 0.529177,
  },
  micro: {
    mass: 'picograms',
    distance: 'micrometers',
    time: 'microseconds',
    energy: 'picogram-micrometer^2/microsecond^2',
    velocity: 'micrometers/microsecond',
    force: 'picogram-micrometer/microsecond^2',
    torque: 'picogram-micrometer^2/microsecond^2',
    temperature: 'Kelvin',
    pressure: 'picogram/(micrometer-microsecond^2)',
    viscosity: 'picogram/(micrometer-microsecond)',
    charge: 'picocoulombs',
    dipole: 'picocoulomb-micrometer',
    electricField: 'volt/micrometer',
    density: 'pg/μm^3',
    scale: 1.0, // leave as is
    velocityScale: 1,
    forceScale: 1,
  },
  nano: {
    mass: 'attograms',
    distance: 'nanometers',
    time: 'nanoseconds',
    energy: 'attogram-nanometer^2/nanosecond^2',
    velocity: 'nanometers/nanosecond',
    force: 'attogram-nanometer/nanosecond^2',
    torque: 'attogram-nanometer^2/nanosecond^2',
    temperature: 'Kelvin',
    pressure: 'attogram/(nanometer-nanosecond^2)',
    viscosity: 'attogram/(nanometer-nanosecond)',
    charge: 'multiple of electron charge',
    dipole: 'charge-nanometer',
    electricField: 'volt/nanometer',
    density: 'ag/nm^3',
    scale: 10.0,
    velocityScale: 0.01,
    forceScale: 0.0143933,
  },
};

export const UnitStyles = ['real', 'metal', 'si', 'cgs', 'electron', 'micro', 'nano', 'lj'] as const;
export type UnitStyle = (typeof UnitStyles)[number];

export interface LammpsDataFile {
  readonly atoms: {
    readonly count: number;
    readonly atomId: Column<number>;
    readonly moleculeId: Column<number>;
    readonly atomType: Column<number>;
    readonly charge: Column<number>;
    readonly x: Column<number>;
    readonly y: Column<number>;
    readonly z: Column<number>;
  };
  readonly bonds: {
    readonly count: number;
    readonly bondId: Column<number>;
    readonly bondType: Column<number>;
    readonly atomIdA: Column<number>;
    readonly atomIdB: Column<number>;
  };
  readonly masses?: {
    readonly count: number;
    readonly atomType: Column<number>;
    readonly mass: Column<number>;
    readonly symbol: Column<string>;
  };
  readonly box?: LammpsBox;
}

export interface LammpsBox {
  /** The box's corner (xlo, ylo, zlo) */
  lower: [number, number, number];
  /** Its edge lengths (xhi - xlo, yhi - ylo, zhi - zlo) */
  length: [number, number, number];
  /** A triclinic box's tilt factors xy, xz, yz: its vectors a = (lx, 0, 0), b = (xy, ly, 0), c = (xz, yz, lz); 0 for an
   * orthogonal one */
  tilt: [number, number, number];
  /** Per dimension: pp (periodic), f (fixed), s or m (shrink-wrapped) */
  periodicity: [string, string, string];
}

export interface LammpsFrame {
  count: number;
  atomMode: string;
  atomId: Column<number>;
  moleculeId: Column<number>;
  atomType: Column<number>;
  /** The element column (when dumped): what the run's author named each atom type, any text */
  element?: Column<string>;
  x: Column<number>;
  y: Column<number>;
  z: Column<number>;
  /** The box image each atom is in (`ix iy iz`, when dumped): how many box vectors it crossed since the run's start */
  image?: { ix: Column<number>; iy: Column<number>; iz: Column<number> };
  /** When dumped, in the run's units */
  velocities?: { vx: Column<number>; vy: Column<number>; vz: Column<number> };
  /** When dumped, in the run's units */
  forces?: { fx: Column<number>; fy: Column<number>; fz: Column<number> };
}

export interface LammpsTrajectoryFile {
  /** The run's units, when the dump states them (`dump_modify units yes`) */
  units?: UnitStyle;
  frames: LammpsFrame[];
  times: number[];
  bounds: LammpsBox[];
  timeOffset: number;
  deltaTime: number;
}
