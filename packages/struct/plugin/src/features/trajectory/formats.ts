/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The readers a trajectory needs beside mmCIF, PDB and GRO (the loads' own; plugin › Loading › Trajectories):
// topologies, coordinates, periodic boxes; and the rest of v5's structure files (CIF core, PDBQT, PQR, XYZ, LAMMPS
// data, MOL, SDF, MOL2: PubChem's entries are MOL). Registered with the engine by the feature's `init`, from this chunk: a composition without the
// feature, the minimal one, carries none of them.

import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { Dcd } from '@molstar/engine/state/formats/coordinates/dcd';
import { LammpsTrajectory } from '@molstar/engine/state/formats/coordinates/lammps';
import { Nctraj } from '@molstar/engine/state/formats/coordinates/nctraj';
import { Trr } from '@molstar/engine/state/formats/coordinates/trr';
import { Xsc } from '@molstar/engine/state/formats/coordinates/xsc';
import { Xtc } from '@molstar/engine/state/formats/coordinates/xtc';
import { CifCore } from '@molstar/engine/state/formats/trajectory/cif-core';
import { LammpsData, LammpsTrajectoryData } from '@molstar/engine/state/formats/trajectory/lammps';
import { Mol } from '@molstar/engine/state/formats/trajectory/mol';
import { Mol2 } from '@molstar/engine/state/formats/trajectory/mol2';
import { Pdbqt, Pqr } from '@molstar/engine/state/formats/trajectory/pdb';
import { Sdf } from '@molstar/engine/state/formats/trajectory/sdf';
import { Xyz } from '@molstar/engine/state/formats/trajectory/xyz';
import { Prmtop } from '@molstar/engine/state/formats/topology/prmtop';
import { Psf } from '@molstar/engine/state/formats/topology/psf';
import { Top } from '@molstar/engine/state/formats/topology/top';

export const TrajectoryFormats: readonly PluginRegistryEntry[] = [
  Psf,
  Prmtop,
  Top,
  Dcd,
  Xtc,
  Trr,
  Nctraj,
  LammpsTrajectory,
  Xsc,
  CifCore,
  Pdbqt,
  Pqr,
  Xyz,
  LammpsData,
  LammpsTrajectoryData,
  Mol,
  Sdf,
  Mol2,
];
