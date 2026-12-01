/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The loading area's configuration (plugin › Configuration): `config.data`, `config.files`, `config.mvs`,
// `config.trajectory`. The entry sources are v5's `DownloadStructure` sources, server by server and file by file
// (plugin › Loading › Entries).

/**
 * One file of an entry: its URL template (`{id}` as given, `{ID}` upper, `{id_lower}` lower case, `{id_hash}` the PDB's
 * divided folder, the lower-case middle two characters; `{<arg>}` a load's arg, `{detail}`).
 */
export interface EntryFile {
  /** Its name in a choice ("Updated (bcif)"). */
  readonly label?: string;
  readonly url: string;
  /** What a download of it is called, v5's ("PDBe: {id} (updated cif)"; the template's placeholders). */
  readonly name?: string;
  /** Default the source's. */
  readonly binary?: boolean;
  /**
   * The template is a JSON index's (AlphaFold DB's prediction API): the file is the address in its first item's field
   * of this name, read through the read policy like the index.
   */
  readonly index?: string;
}

/** A choice of files a server offers (PDBe's variant, an encoding): the arg that names it, its label and default. */
export interface EntryChoice {
  /** The load's arg: `variant` (PDBe's), `encoding` (`cif`, `bcif`), `type` (a map's 2Fo-Fc or Fo-Fc). */
  readonly arg: string;
  readonly label: string;
  readonly default: string;
  readonly files: Readonly<Record<string, EntryFile>>;
}

/** A server of an entry source: one file, or a choice of files. */
export interface EntryServer {
  readonly label: string;
  readonly file?: EntryFile;
  readonly choice?: EntryChoice;
}

/** A database's entries (`config.data.entries`, `config.data.volume.sources`). */
export interface EntrySourceConfig {
  readonly label: string;
  /** What it loads (v5's: "Loads the predicted model if available"). */
  readonly description?: string;
  /** The id field: its label, description and an example id, the field's default (v5's). */
  readonly id?: { readonly label: string; readonly description?: string; readonly example?: string };
  /**
   * One template for every provider, or one by provider (`config.data.providers.pdb` picks it): a host's plain source.
   * Set, it is read instead of `servers`.
   */
  readonly url?: string | Readonly<Record<string, string>>;
  /** What a download of its one template is called, v5's ("SWISS-MODEL: {id}"). */
  readonly name?: string;
  /** The servers, by id: the default is `config.data.providers.pdb` where the source has it, else the first. */
  readonly servers?: Readonly<Record<string, EntryServer>>;
  /** The id as the database's files name it (PDB-IHM's `PDBDEV_` padding; a version suffix dropped). */
  readonly idOf?: (id: string) => string;
  /** What a download is called when a template cannot say it (PDB-IHM's: a PDB id's or the `PDBDEV_` id). */
  readonly labelOf?: (id: string) => string;
  readonly format: string;
  readonly binary: boolean;
}

export interface DataConfig {
  data: {
    /** The database providers: `pdb`: `pdbe` (Mol*'s default), `rcsb` or `pdbj`. */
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
    /** 5: one pass over every frame (`timing: 'fixed'`). */
    secondsPerPass: number;
    /** `forward` (v5's): a backward loop or pass runs from the last frame. */
    direction: 'forward' | 'backward';
    /** v5's duration: `fixed` (a pass in `secondsPerPass`), `computed` (`targetFps`), `sequential` (`maxFps`). */
    timing: 'fixed' | 'computed' | 'sequential';
    /** 30: frames a second, a pass as long as its frames take (`computed`). */
    targetFps: number;
    /** 30: at most so many frames a second, every frame shown (`sequential`). */
    maxFps: number;
  };
}

/** `cif` or `bcif` of one template each (PDB-IHM's, RCSB's encoding). */
const encodings = (cif: string, bcif: string, name?: string): EntryChoice => ({
  arg: 'encoding',
  label: 'Encoding',
  default: 'bcif',
  files: {
    cif: { label: 'cif', url: cif, binary: false, ...(name ? { name: `${name} (cif)` } : {}) },
    bcif: { label: 'bcif', url: bcif, binary: true, ...(name ? { name: `${name} (bcif)` } : {}) },
  },
});

/** A PDB id (`1abc`) as is, else a PDB-IHM `PDBDEV_` id padded to eight digits (v5's). */
function pdbIhmId(id: string): string {
  if (/^[1-9][A-Z0-9]{3}$/i.test(id)) return id.toLowerCase();
  const upper = id.toUpperCase();
  return upper.startsWith('PDBDEV_') ? upper : `PDBDEV_${upper.padStart(8, '0')}`;
}

/** A PDB-IHM download's name, v5's: `PDB-IHM: <PDB id>`, else the `PDBDEV_` id. */
function pdbIhmLabel(id: string): string {
  const upper = id.toUpperCase();
  return /^[1-9][A-Z0-9]{3}$/.test(upper) ? `PDB-IHM: ${upper}` : pdbIhmId(id);
}

/** The sources of v5's `DownloadStructure`, its labels, descriptions and example ids. */
export function DataConfigDefaults(): DataConfig {
  return {
    data: {
      providers: { pdb: 'pdbe' },
      entries: {
        pdb: {
          label: 'PDB',
          id: { label: 'PDB Id(s)', description: 'One or more comma/space separated PDB ids.', example: '1tqn' },
          servers: {
            pdbe: {
              label: 'PDBe',
              choice: {
                arg: 'variant',
                label: 'Variant',
                default: 'updated-bcif',
                files: {
                  'updated-bcif': {
                    label: 'Updated (bcif)',
                    url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/{id_lower}.bcif',
                    binary: true,
                    name: 'PDBe: {id} (updated cif)',
                  },
                  updated: {
                    label: 'Updated',
                    url: 'https://www.ebi.ac.uk/pdbe/static/entry/{id_lower}_updated.cif',
                    binary: false,
                    name: 'PDBe: {id} (updated cif)',
                  },
                  archival: {
                    label: 'Archival',
                    url: 'https://www.ebi.ac.uk/pdbe/static/entry/{id_lower}.cif',
                    binary: false,
                    name: 'PDBe: {id} (cif)',
                  },
                },
              },
            },
            rcsb: {
              label: 'RCSB PDB',
              choice: encodings(
                'https://files.rcsb.org/download/{ID}.cif',
                'https://models.rcsb.org/{ID}.bcif',
                'RCSB PDB: {id}',
              ),
            },
            pdbj: {
              label: 'PDBj',
              file: {
                url: 'https://data.pdbjlc1.pdbj.org/pub/pdb/data/structures/divided/mmCIF/{id_hash}/{id_lower}.cif',
                binary: false,
                name: 'PDBj: {id} (cif)',
              },
            },
          },
          format: 'mmcif',
          binary: true,
        },
        'pdb-ihm': {
          label: 'PDB-IHM',
          id: { label: 'PDB-IHM Id(s)', description: 'One or more comma/space separated ids.', example: '8zzc' },
          servers: {
            'pdb-ihm': {
              label: 'PDB-IHM',
              choice: encodings('https://pdb-ihm.org/cif/{id}.cif', 'https://pdb-ihm.org/bcif/{id}.bcif'),
            },
          },
          idOf: pdbIhmId,
          labelOf: pdbIhmLabel,
          format: 'mmcif',
          binary: false,
        },
        swissmodel: {
          label: 'SWISS-MODEL',
          description: 'Loads the best homology model or experimental structure',
          id: { label: 'UniProtKB AC(s)', description: 'One or more comma/space separated ACs.', example: 'Q9Y2I8' },
          url: 'https://swissmodel.expasy.org/repository/uniprot/{ID}.pdb',
          name: 'SWISS-MODEL: {id}',
          format: 'pdb',
          binary: false,
        },
        afdb: {
          label: 'AlphaFold DB',
          description: 'Loads the predicted model if available',
          id: {
            label: 'ID(s)',
            description:
              'One or more comma/space separated IDs. Each ID can be either UniProt accession (e.g. Q14676, Q14676-2) or AlphaFoldDB model entity ID (e.g. AF-Q14676-F1, AF-Q14676-2-F1, AF-0000000066074510). Version suffixes (e.g. -v1) will be ignored and the newest model version will be downloaded.',
            example: 'Q8W3K0',
          },
          servers: {
            afdb: {
              label: 'AlphaFold DB',
              choice: {
                arg: 'encoding',
                label: 'Encoding',
                default: 'bcif',
                files: {
                  cif: {
                    label: 'cif',
                    url: 'https://www.alphafold.ebi.ac.uk/api/prediction/{id}',
                    index: 'cifUrl',
                    binary: false,
                    name: 'AlphaFold DB: {id}',
                  },
                  bcif: {
                    label: 'bcif',
                    url: 'https://www.alphafold.ebi.ac.uk/api/prediction/{id}',
                    index: 'bcifUrl',
                    binary: true,
                    name: 'AlphaFold DB: {id}',
                  },
                },
              },
            },
          },
          // a version suffix (`-v6`) is not part of the id, though the database's pages show it
          idOf: (id) => id.replace(/-v\d+$/i, '').toUpperCase(),
          format: 'mmcif',
          binary: false,
        },
        'model-archive': {
          label: 'Model Archive',
          id: {
            label: 'Accession Code(s)',
            description: 'One or more comma/space separated ACs.',
            example: 'ma-bak-cepc-0003',
          },
          // without `www.`: that host does not answer a browser's cross-origin request
          url: 'https://modelarchive.org/doi/10.5452/{id_lower}.cif',
          name: 'Model Archive: {id}',
          format: 'mmcif',
          binary: false,
        },
        pubchem: {
          label: 'PubChem',
          description: 'Loads 3D conformer from PubChem.',
          id: { label: 'PubChem ID', description: 'One or more comma/space separated IDs.', example: '2244,2245' },
          url: 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/CID/{id}/record/SDF/?record_type=3d',
          name: 'PubChem: {id}',
          format: 'mol',
          binary: false,
        },
      },
      minIdLength: 4,
    },
    files: { mvsMultiple: 'merge' },
    mvs: { extensions: true },
    trajectory: { mode: 'loop', secondsPerPass: 5, direction: 'forward', timing: 'fixed', targetFps: 30, maxFps: 30 },
  };
}
