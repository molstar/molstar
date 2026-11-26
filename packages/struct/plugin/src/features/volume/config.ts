/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The volumes' configuration (plugin › Volumes): `config.data.volume.*` (what a load does) and `config.volume.*` (the
// histogram, streaming). Every number a load or a stream uses is here.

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
      /** The maps `data.load-volume` reads by `{ source, id }`: a URL template each (`{id}`, `{ID}`, `{id_lower}`). */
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

export function VolumeConfigDefaults(): VolumeConfig {
  return {
    data: {
      volume: {
        isoLevel: { value: 1.5, unit: 'sigma' },
        maxBytes: 512_000_000,
        sources: {
          xray: {
            label: 'X-ray density (2Fo-Fc and Fo-Fc)',
            url: { pdbe: 'https://www.ebi.ac.uk/pdbe/densities/x-ray/{id_lower}/cell?detail=3' },
            format: 'dscif',
            binary: true,
          },
          emdb: {
            label: 'EMDB',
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
