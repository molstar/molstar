/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Registers every built-in transformer id (for snapshot restore and tools such as state-docs), except the particle
// ones: importing `@molstar/engine/particles-registry` registers those (particles are opt-in).
// Importing this module has side effects only; it exports nothing.

import '@molstar/engine/state/formats/cif';
import '@molstar/engine/state/formats/coordinates/dcd';
import '@molstar/engine/state/formats/coordinates/lammps';
import '@molstar/engine/state/formats/coordinates/nctraj';
import '@molstar/engine/state/formats/coordinates/trr';
import '@molstar/engine/state/formats/coordinates/xtc';
import '@molstar/engine/state/formats/shape/gaussian-splat';
import '@molstar/engine/state/formats/shape/obj';
import '@molstar/engine/state/formats/shape/ply';
import '@molstar/engine/state/formats/shape/vtp';
import '@molstar/engine/state/formats/topology/prmtop';
import '@molstar/engine/state/formats/topology/psf';
import '@molstar/engine/state/formats/topology/top';
import '@molstar/engine/state/formats/trajectory/cif-core';
import '@molstar/engine/state/formats/trajectory/gro';
import '@molstar/engine/state/formats/trajectory/lammps';
import '@molstar/engine/state/formats/trajectory/mmcif';
import '@molstar/engine/state/formats/trajectory/mol';
import '@molstar/engine/state/formats/trajectory/mol2';
import '@molstar/engine/state/formats/trajectory/pdb';
import '@molstar/engine/state/formats/trajectory/sdf';
import '@molstar/engine/state/formats/trajectory/xyz';
import '@molstar/engine/state/formats/volume/ccp4';
import '@molstar/engine/state/formats/volume/cube';
import '@molstar/engine/state/formats/volume/density-server';
import '@molstar/engine/state/formats/volume/dsn6';
import '@molstar/engine/state/formats/volume/dx';
import '@molstar/engine/state/formats/volume/mtz';
import '@molstar/engine/state/formats/volume/segmentation';
import '@molstar/engine/state/formats/volume/structure-factors';
import '@molstar/engine/state/transforms/data/fetch';
import '@molstar/engine/state/transforms/data/json';
import '@molstar/engine/state/transforms/misc/group';
import '@molstar/engine/state/transforms/shape/box';
import '@molstar/engine/state/transforms/shape/representation';
import '@molstar/engine/state/transforms/structure/animation';
import '@molstar/engine/state/transforms/structure/bounding-box';
import '@molstar/engine/state/transforms/structure/effects/clipping';
import '@molstar/engine/state/transforms/structure/effects/emissive';
import '@molstar/engine/state/transforms/structure/effects/overpaint';
import '@molstar/engine/state/transforms/structure/effects/substance';
import '@molstar/engine/state/transforms/structure/effects/theme-strength';
import '@molstar/engine/state/transforms/structure/effects/transparency';
import '@molstar/engine/state/transforms/structure/effects/wiggle';
import '@molstar/engine/state/transforms/structure/hierarchy';
import '@molstar/engine/state/transforms/structure/measurement';
import '@molstar/engine/state/transforms/structure/representation';
import '@molstar/engine/state/transforms/structure/selection';
import '@molstar/engine/state/transforms/structure/unitcell';
import '@molstar/engine/state/transforms/volume/ops';
import '@molstar/engine/state/transforms/volume/representation';
