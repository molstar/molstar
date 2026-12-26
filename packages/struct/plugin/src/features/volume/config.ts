/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The volumes' configuration (plugin › Volumes): `config.data.volume.*` (what a load does) and `config.volume.*` (the
// histogram, streaming). Every number a load or a stream uses is here.

import { shortPdbId } from '@molstar/core/util/pdb-id';
import type { EntrySourceConfig } from '../../load/config.js';

/** An iso level: absolute, or relative to the map's sigma. */
export interface IsoLevel {
  readonly value: number;
  readonly unit: 'sigma' | 'absolute';
}

export interface VolumeConfig {
  data: {
    volume: {
      /** 1.5 σ: readable on most maps. */
      isoLevel: IsoLevel;
      /** 512 MB: a larger file is refused whole (`mode: 'whole'` reads it anyway), never loaded whole silently (EC-352). */
      maxBytes: number;
      /**
       * The maps `data.load-volume` reads by `{ source, id }`, v5's sources by v5's ids, in its order (plugin › Loading ›
       * Entries): templates by server and choice (`type`), `{detail}` the density server's detail; then EMDB's files.
       */
      sources: Readonly<Record<string, EntrySourceConfig>>;
    };
  };
  volume: {
    /** 64: the bins of a map's histogram in `plugin.models.volumes`. */
    histogramBins: number;
    streaming: {
      /** The density server: a URL, or `null` for none (streaming refused). */
      server: string | null;
      /** 5 Å (0 to 50): the box around the selection or the camera's target. */
      radius: number;
      /** 3 (0 to the server's levels): the detail asked of the server. */
      detail: number;
      /** The channels' default levels in σ (X-ray: 2Fo-Fc 1.5 σ, Fo-Fc ±3 σ); EM: the entry's recommended level. */
      levels: Readonly<Record<string, number | 'recommended'>>;
    };
  };
}

/** The plugin's earlier ids of v5's density servers, still accepted (`data.load-volume`'s `source`). */
export const VolumeSourceAliases: Readonly<Record<string, string>> = { xray: 'pdb-xray-ds', 'emd-ds': 'pdb-emd-ds' };

/** A source id as the config names it: an alias resolved. */
export const volumeSourceId = (id: string) => VolumeSourceAliases[id] ?? id;

export function VolumeConfigDefaults(): VolumeConfig {
  return {
    data: {
      volume: {
        isoLevel: { value: 1.5, unit: 'sigma' },
        maxBytes: 512_000_000,
        sources: {
          // v5's `DownloadDensity` sources, then the EMDB's map files
          'pdb-xray': {
            label: 'PDB X-ray maps',
            id: { label: 'Id', example: '1tqn' },
            idOf: shortPdbId,
            servers: {
              pdbe: {
                label: 'PDBe',
                choice: {
                  arg: 'type',
                  label: 'Type',
                  default: '2fofc',
                  files: {
                    '2fofc': {
                      label: '2Fo-Fc',
                      url: 'https://www.ebi.ac.uk/pdbe/coordinates/files/{id_lower}.ccp4',
                      name: 'PDBe X-ray map: {id}',
                    },
                    fofc: {
                      label: 'Fo-Fc',
                      url: 'https://www.ebi.ac.uk/pdbe/coordinates/files/{id_lower}_diff.ccp4',
                      name: 'PDBe X-ray map: {id}',
                    },
                  },
                },
              },
            },
            format: 'ccp4',
            binary: true,
          },
          'pdb-emd-ds': {
            label: 'PDB EMD Density Server',
            id: { label: 'Id', example: 'emd-8004' },
            servers: {
              pdbe: {
                label: 'PDBe',
                file: {
                  url: 'https://www.ebi.ac.uk/pdbe/densities/emd/{id_lower}/cell?detail={detail}',
                  name: 'PDBe EMD Density Server: {id}',
                },
              },
              rcsb: {
                label: 'RCSB PDB',
                file: {
                  url: 'https://maps.rcsb.org/em/{id_lower}/cell?detail={detail}',
                  name: 'RCSB PDB EMD Density Server: {id}',
                },
              },
            },
            format: 'dscif',
            binary: true,
          },
          'pdb-xray-ds': {
            label: 'PDB X-ray Density Server',
            id: { label: 'Id', example: '1tqn' },
            idOf: shortPdbId,
            servers: {
              pdbe: {
                label: 'PDBe',
                file: {
                  url: 'https://www.ebi.ac.uk/pdbe/densities/x-ray/{id_lower}/cell?detail={detail}',
                  name: 'PDBe X-ray Density Server: {id}',
                },
              },
              rcsb: {
                label: 'RCSB PDB',
                file: {
                  url: 'https://maps.rcsb.org/x-ray/{id_lower}/cell?detail={detail}',
                  name: 'RCSB PDB X-ray Density Server: {id}',
                },
              },
            },
            format: 'dscif',
            binary: true,
          },
          emdb: {
            label: 'EMDB map file',
            id: { label: 'Id', example: '8004' },
            url: {
              pdbe: 'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-{id}/map/emd_{id}.map.gz',
              rcsb: 'https://files.rcsb.org/pub/emdb/structures/EMD-{id}/map/emd_{id}.map.gz',
            },
            format: 'ccp4',
            binary: true,
          },
        },
      },
    },
    volume: {
      histogramBins: 64,
      streaming: {
        server: 'https://www.ebi.ac.uk/pdbe/densities',
        radius: 5,
        detail: 3,
        levels: { '2fo-fc': 1.5, 'fo-fc(+ve)': 3, 'fo-fc(-ve)': -3, em: 'recommended' },
      },
    },
  };
}
