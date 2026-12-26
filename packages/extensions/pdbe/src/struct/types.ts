/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PDBe's Struct* shapes (the package's `_spec`): ids and the commands' args and results the stub and the loaded part
// share. No engine code: the stub imports this module only.

import type { Ref } from '@molstar/struct-plugin';

export const PDBeId = 'pdbe';
export const QualityThemeName = 'pdbe-structure-quality-report';
export const QualityLabelId = 'pdbe.quality';
/** The sequence track of the report's issues (plugin › Sequence › Tracks). */
export const QualityTrackId = 'pdbe.issues';

export const PDBeCommandIds = {
  preferredAssembly: 'pdbe.preferred-assembly',
  domains: 'pdbe.domains',
} as const;

/** PDBe's API (v5's model server's addresses), each followed by `/<entry id>`. */
export const PDBeApi = {
  summary: 'https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary',
  domains: 'https://www.ebi.ac.uk/pdbe/api/mappings/sequence_domains',
} as const;

export interface StructureArgs {
  readonly structure: Ref;
}

/** `pdbe.preferred-assembly`: the assembly PDBe prefers, from the file's `pdbe_preferred_assembly` or PDBe's API. */
export interface PreferredAssembly {
  readonly assembly: string;
  readonly from: 'file' | 'PDBe';
}

/** A row of `pdbe.domains` (v5's `pdbe_struct_ref_domain`): a domain's range on a chain. */
export interface DomainRow {
  readonly db: string;
  readonly code: string;
  readonly identifier: string;
  readonly name: string;
  readonly entity: string;
  readonly chain: string;
  readonly begin: number;
  readonly end: number;
}
