/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene mock's fake data: representation types and their params, color themes (built in and an extension's) as
// providers (commands.md, Parameter UI everywhere), and the scenes the stories open. Params are the engine's
// `ParamDefinition`s, so the one form draws them.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { SceneNode } from '../../support/fake-plugin.js';
import { mesoscaleScene, oneStructureScene, sameNamesScene } from '../../support/fake-plugin.js';

// --- Representation types (the strip) ---

export const reprTypes = [
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'molecular-surface', label: 'Surface', icon: 'surface' },
] as const;

const quality = PD.Select('auto', [
  ['auto', 'Auto'],
  ['high', 'High'],
  ['medium', 'Medium'],
  ['low', 'Low'],
]);

/** The deepest group of the cartoon's params: the third level, which opens as a page (EC-251). */
export const cartoonProfile = {
  thickness: PD.Numeric(0.2, { min: 0.05, max: 1, step: 0.01 }),
  width: PD.Numeric(0.5, { min: 0.1, max: 2, step: 0.01 }),
  bumpFrequency: PD.Numeric(0, { min: 0, max: 8, step: 1 }),
};
/** Where it lives in the cartoon's values. */
export const cartoonProfilePath = ['detail', 'helix', 'profile'] as const;

const cartoonParams = {
  quality,
  sizeFactor: PD.Numeric(0.2, { min: 0, max: 1, step: 0.01 }),
  aspectRatio: PD.Numeric(5, { min: 1, max: 10, step: 0.1 }),
  tubularHelices: PD.Boolean(false),
  visuals: PD.Group(
    {
      polymerTrace: PD.Boolean(true),
      polymerGap: PD.Boolean(true),
      nucleotideBlock: PD.Boolean(true),
      nucleotideRing: PD.Boolean(true),
      polymerDirection: PD.Boolean(false),
    },
    { label: 'Visuals' },
  ),
  detail: PD.Group(
    {
      linearSegments: PD.Numeric(8, { min: 1, max: 48, step: 1 }),
      radialSegments: PD.Numeric(16, { min: 2, max: 56, step: 2 }),
      helix: PD.Group(
        {
          arrowFactor: PD.Numeric(1.5, { min: 0, max: 3, step: 0.1 }),
          profile: PD.Group(cartoonProfile, { label: 'Profile' }),
        },
        { label: 'Helix' },
      ),
    },
    { label: 'Detail' },
  ),
};

export const typeParams: Record<string, PD.Params> = {
  cartoon: cartoonParams,
  'ball-and-stick': {
    quality,
    sizeFactor: PD.Numeric(0.15, { min: 0, max: 1, step: 0.01 }),
    sizeAspectRatio: PD.Numeric(2 / 3, { min: 0.1, max: 3, step: 0.01 }),
    multipleBonds: PD.Select('symmetric', [
      ['off', 'Off'],
      ['symmetric', 'Symmetric'],
      ['offset', 'Offset'],
    ]),
    aromaticBonds: PD.Boolean(true),
    ignoreHydrogens: PD.Boolean(false),
  },
  spacefill: {
    quality,
    sizeFactor: PD.Numeric(1, { min: 0.1, max: 3, step: 0.01 }),
    ignoreHydrogens: PD.Boolean(false),
  },
  'molecular-surface': {
    quality,
    probeRadius: PD.Numeric(1.4, { min: 0, max: 4, step: 0.1 }),
    resolution: PD.Numeric(0.5, { min: 0.1, max: 2, step: 0.1 }),
    smoothness: PD.Numeric(1, { min: 0, max: 3, step: 0.1 }),
    ignoreHydrogens: PD.Boolean(true),
  },
};

/** The params the inspector shows in the fold: the type's, without opacity (a quick setting). */
export const opacityParams = { opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }) };

/** A copy of `params` without the param at `path` (a group's child), for the part drawn as a page. */
export function without(params: PD.Params, path: readonly string[]): PD.Params {
  const [head, ...rest] = path;
  if (!rest.length) {
    const { [head]: _dropped, ...others } = params;
    return others;
  }
  const group = params[head] as PD.Group<any>;
  return { ...params, [head]: { ...group, params: without(group.params, rest) } } as PD.Params;
}

/** How many leaf params are at their defaults, and how many there are. */
export function atDefault(params: PD.Params, values: any, defaults: any = PD.getDefaultValues(params)) {
  let same = 0;
  let total = 0;
  for (const key of Object.keys(params)) {
    const p = params[key];
    if (p.isHidden || p.type === 'value') continue;
    if (p.type === 'group') {
      const inner = atDefault((p as PD.Group<any>).params, values?.[key] ?? {}, defaults?.[key] ?? {});
      same += inner.same;
      total += inner.total;
    } else {
      total++;
      if (values?.[key] === undefined || PD.isParamEqual(p, values[key], defaults[key])) same++;
    }
  }
  return { same, total };
}

// --- Color themes: providers (a quick view, an editor, or neither) ---

export interface ThemeProvider {
  id: string;
  label: string;
  /** Painted on its tile (data colors). */
  swatch: readonly string[];
  /** From an extension: its name. */
  ext?: string;
  params: PD.Params;
  /** The params its quick view shows (the first two or three). */
  quick: readonly string[];
  /** A quick view of its own (a plot) and an editor of its own (the plot, dragged), by name. */
  own?: 'pae';
}

export const themes: ThemeProvider[] = [
  {
    id: 'chain-id',
    label: 'Chain ID',
    swatch: ['#4f9d5d', '#d1613b', '#3b76d1', '#c9a227', '#8a55c4'],
    params: {
      palette: PD.Select('many', [
        ['many', 'Many'],
        ['okabe-ito', 'Okabe-Ito'],
        ['tableau', 'Tableau'],
      ]),
      asymmetricUnit: PD.Select('label', [
        ['label', 'Label'],
        ['auth', 'Author'],
      ]),
    },
    quick: ['palette'],
  },
  {
    id: 'element-symbol',
    label: 'Element',
    swatch: ['#909090', '#3050f8', '#ff0d0d', '#ffff30', '#ff8000'],
    params: {
      carbonColor: PD.Select('chain-id', [
        ['chain-id', 'Chain ID'],
        ['uniform', 'Uniform'],
      ]),
      saturation: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }),
    },
    quick: ['carbonColor'],
  },
  {
    id: 'secondary-structure',
    label: 'Secondary structure',
    swatch: ['#e0338a', '#f3d02b', '#d8d8d8'],
    params: { saturation: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }) },
    quick: [],
  },
  {
    id: 'residue-name',
    label: 'Residue name',
    swatch: ['#ff7f50', '#6495ed', '#9acd32', '#da70d6'],
    params: { saturation: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }) },
    quick: [],
  },
  {
    id: 'uniform',
    label: 'Uniform',
    swatch: ['#9aa3ad'],
    params: { value: PD.Color(0x9aa3ad as any) },
    quick: ['value'],
  },
  {
    id: 'ext:pae',
    label: 'PAE',
    ext: 'Model Archive',
    swatch: ['#0053d6', '#65cbf3', '#ffdb13', '#ff7d45'],
    params: {
      cutoff: PD.Numeric(5, { min: 1, max: 30, step: 0.5 }, { description: 'Å' } as never),
      invert: PD.Boolean(false),
      palette: PD.Select('af', [
        ['af', 'AlphaFold'],
        ['grey', 'Grey'],
      ]),
    },
    quick: ['cutoff'],
    own: 'pae',
  },
  {
    id: 'ext:plddt-confidence',
    label: 'Confidence',
    ext: 'Model Archive',
    swatch: ['#ff7d45', '#ffdb13', '#65cbf3', '#0053d6'],
    params: {
      palette: PD.Select('af', [
        ['af', 'AlphaFold'],
        ['grey', 'Grey'],
      ]),
      showLowConfidence: PD.Boolean(true),
    },
    quick: [],
  },
];

export const themeOf = (id: string) => themes.find((t) => t.id === id);

// --- Scenes ---

const n = (x: Partial<SceneNode> & Pick<SceneNode, 'id' | 'kind' | 'label'>): SceneNode => ({
  tags: [],
  visible: true,
  state: 'ok',
  ...x,
});

/** 1CBS with its three entities (made on first expand) and a component the person made. */
export function oneStructure(): SceneNode[] {
  const base = oneStructureScene();
  return [
    ...base,
    n({
      id: 's1-e1',
      kind: 'component',
      parent: 's1-entities',
      label: 'Cellular retinoic acid-binding protein 2',
      facts: '1 chain',
    }),
    n({ id: 's1-e2', kind: 'component', parent: 's1-entities', label: 'Retinoic acid', facts: '1 ligand' }),
    n({ id: 's1-e3', kind: 'component', parent: 's1-entities', label: 'Water', facts: '151 waters' }),
    n({
      id: 's1-mine',
      kind: 'component',
      parent: 's1-components',
      label: 'Helix 1 (A 10-21)',
      target: { select: { address: 'A:10-21' } },
      facts: '12 residues',
    }),
    n({
      id: 's1-mine-cartoon',
      kind: 'representation',
      parent: 's1-mine',
      label: 'Cartoon',
      facts: 'Cartoon · Uniform',
      repr: { type: 'cartoon', theme: 'uniform', params: { opacity: 0.8, sizeFactor: 0.3 } },
    }),
  ];
}

/** The same names: two structures called 1CBS (the suffix is the view's), and a long name. */
export function sameNames(): SceneNode[] {
  return sameNamesScene().map((x) => (x.id === 's2' ? { ...x, label: '1CBS' } : x));
}

export function mesoscale(): SceneNode[] {
  return mesoscaleScene();
}

/** The structure colored by an extension's theme, its confidence row ready and its PAE fetch in flight. */
export function extensionScene(paeLoaded = false): SceneNode[] {
  return oneStructureScene()
    .map((x) =>
      x.id === 's1-polymer-cartoon'
        ? {
            ...x,
            facts: 'Cartoon · PAE',
            repr: {
              type: 'cartoon',
              theme: 'ext:pae',
              params: { opacity: 1, theme: { cutoff: 5, invert: false, palette: 'af' } },
            },
          }
        : x.id === 's1'
          ? { ...x, label: 'AF-P29373-F1', facts: '1,205 atoms · 1 chain · AlphaFold DB' }
          : x,
    )
    .concat([
      n({ id: 'x-conf', kind: 'ext:confidence', parent: 's1-other', label: 'Confidence', facts: 'pLDDT · 91.2 mean' }),
      n({
        id: 'x-pae',
        kind: 'ext:pae',
        parent: 's1-other',
        label: 'PAE',
        facts: paeLoaded ? 'AlphaFold DB · 36 × 36' : 'Fetching from AlphaFold DB',
        state: paeLoaded ? 'ok' : 'pending',
      }),
    ]);
}
