/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { looksLikeMmcifParticles } from '@molstar/model/formats/particles/mmcif-sniff';
import { ParticlePackMagic } from '@molstar/model/formats/particles/pack-magic';
import { Sniffable } from '@molstar/core/util/sniffable';
import { DataFormatDeclaration } from '@molstar/engine/state/formats/provider';
import { ParticlesFormatCategory } from './category.js';

// How each particle format is named and told, apart from its reader: an application that loads the readers at their
// first use (`lazyDataFormat`) knows a particle file, and that a CIF is none, without them.

export const RelionStarParticlesDeclaration = DataFormatDeclaration({
  name: 'relion_star_particles',
  label: 'RELION STAR Particles',
  description: 'RELION STAR Particles',
  category: ParticlesFormatCategory,
  stringExtensions: ['star'],
  sniffsResponse: true,
});

export const DynamoTblParticlesDeclaration = DataFormatDeclaration({
  name: 'dynamo_tbl_particles',
  label: 'Dynamo TBL Particles',
  description: 'Dynamo TBL Particles',
  category: ParticlesFormatCategory,
  stringExtensions: ['tbl'],
});

export const CryoEtDataPortalNdjsonParticlesDeclaration = DataFormatDeclaration({
  name: 'cryoet_ndjson_particles',
  label: 'CryoET NDJSON Particles',
  description: 'CryoET NDJSON Particles',
  category: ParticlesFormatCategory,
  stringExtensions: ['ndjson'],
});

export const ArtiatomiEmParticlesDeclaration = DataFormatDeclaration({
  name: 'artiatomi_em_particles',
  label: 'Artiatomi EM Particles',
  description: 'Artiatomi EM Particles',
  category: ParticlesFormatCategory,
  binaryExtensions: ['em'],
});

export const MmcifParticlesDeclaration = DataFormatDeclaration({
  name: 'mmcif_particles',
  label: 'mmCIF Particles',
  description: 'mmCIF Particles (CellPack / PetWorld assemblies)',
  category: ParticlesFormatCategory,
  stringExtensions: ['cif'],
  sniffsResponse: true,
  binaryExtensions: ['bcif'],
  /**
   * Higher than the default (0) mmCIF/CifCore trajectory providers so that CellPack/PetWorld
   * assemblies are recognized ahead of them during auto-detection, regardless of registration order.
   */
  priority: 10,
  isApplicable: (info, data) => looksLikeMmcifParticles(info, data),
});

export const SimulariumParticlesDeclaration = DataFormatDeclaration({
  name: 'simularium_particles',
  label: 'Simularium Particles',
  description: 'Simularium Particles',
  category: ParticlesFormatCategory,
  binaryExtensions: ['simularium'],
});

export const ParticlePackDeclaration = DataFormatDeclaration({
  name: 'particle_pack',
  label: 'Particle Pack',
  description: 'Particle Pack (a particle list and its targets, read as views)',
  category: ParticlesFormatCategory,
  binaryExtensions: ['mspk'],
  sniffsResponse: true,
  isApplicable: (_info, data) => Sniffable.of(data).sniffBytes(ParticlePackMagic, 0),
});

/** Every particle format's declaration, in the order of `BuiltInParticlesFormats`. */
export const ParticleFormatDeclarations = [
  RelionStarParticlesDeclaration,
  DynamoTblParticlesDeclaration,
  CryoEtDataPortalNdjsonParticlesDeclaration,
  ArtiatomiEmParticlesDeclaration,
  MmcifParticlesDeclaration,
  SimulariumParticlesDeclaration,
  ParticlePackDeclaration,
] as const;
