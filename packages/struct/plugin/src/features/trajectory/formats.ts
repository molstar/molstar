/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The readers a trajectory needs beside mmCIF (plugin › Loading › Trajectories): models, topologies, coordinates,
// periodic boxes. Registered with the engine by the feature's `init`, from this chunk: a composition without the
// feature, the minimal one, carries none of them.

import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { Dcd } from '@molstar/plugin/state/formats/coordinates/dcd';
import { LammpsTrajectory } from '@molstar/plugin/state/formats/coordinates/lammps';
import { Nctraj } from '@molstar/plugin/state/formats/coordinates/nctraj';
import { Trr } from '@molstar/plugin/state/formats/coordinates/trr';
import { Xsc } from '@molstar/plugin/state/formats/coordinates/xsc';
import { Xtc } from '@molstar/plugin/state/formats/coordinates/xtc';
import { Prmtop } from '@molstar/plugin/state/formats/topology/prmtop';
import { Psf } from '@molstar/plugin/state/formats/topology/psf';
import { Top } from '@molstar/plugin/state/formats/topology/top';
import { Gro } from '@molstar/plugin/state/formats/trajectory/gro';
import { Pdb } from '@molstar/plugin/state/formats/trajectory/pdb';

export const TrajectoryFormats: readonly PluginRegistryEntry[] = [
  Pdb,
  Gro,
  Psf,
  Prmtop,
  Top,
  Dcd,
  Xtc,
  Trr,
  Nctraj,
  LammpsTrajectory,
  Xsc,
];
