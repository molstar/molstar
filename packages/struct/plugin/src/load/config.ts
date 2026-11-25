/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The loading area's configuration (plugin › Configuration): `config.data`, `config.files`, `config.mvs`,
// `config.trajectory`.

/** Where a database's entries are read: a URL template (`{id}` as given, `{ID}` upper, `{id_lower}` lower case). */
export interface EntrySourceConfig {
  readonly label: string;
  /** By provider (`config.data.providers.pdb` picks the PDB's), or one template for every provider. */
  readonly url: string | Readonly<Record<string, string>>;
  readonly format: string;
  readonly binary: boolean;
}

export interface DataConfig {
  data: {
    /** The database providers: `pdb`: `pdbe` (Mol*'s default) or `rcsb`. */
    providers: { pdb: string };
    /** The databases `data.load-entry` reads, by source id. */
    entries: Readonly<Record<string, EntrySourceConfig>>;
    /** Ids shorter than this are dropped unless numeric (EC-53): 4. */
    minIdLength: number;
  };
  files: {
    /** Several MolViewSpec files in one gesture: `merge` (the later ones' snapshots appended) or `first`. */
    mvsMultiple: 'merge' | 'first';
  };
  mvs: {
    /** The Mol* MolViewSpec extensions: on (files written for Mol* use them). */
    extensions: boolean;
  };
  trajectory: {
    /** Playback: `loop`, `palindrome` or `once`. */
    mode: 'loop' | 'palindrome' | 'once';
    /** 5: one pass over every frame. */
    secondsPerPass: number;
  };
}

export function DataConfigDefaults(): DataConfig {
  return {
    data: {
      providers: { pdb: 'pdbe' },
      entries: {
        pdb: {
          label: 'PDB',
          url: {
            pdbe: 'https://www.ebi.ac.uk/pdbe/entry-files/download/{id_lower}.bcif',
            rcsb: 'https://models.rcsb.org/{ID}.bcif',
          },
          format: 'mmcif',
          binary: true,
        },
        'pdb-ihm': { label: 'PDB-IHM', url: 'https://pdb-ihm.org/cif/{id_lower}.cif', format: 'mmcif', binary: false },
        afdb: {
          label: 'AlphaFold DB',
          url: 'https://alphafold.ebi.ac.uk/files/AF-{ID}-F1-model_v4.cif',
          format: 'mmcif',
          binary: false,
        },
        'model-archive': {
          label: 'Model Archive',
          url: 'https://modelarchive.org/doi/10.5452/{id_lower}.cif',
          format: 'mmcif',
          binary: false,
        },
      },
      minIdLength: 4,
    },
    files: { mvsMultiple: 'merge' },
    mvs: { extensions: true },
    trajectory: { mode: 'loop', secondsPerPass: 5 },
  };
}
