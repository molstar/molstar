/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patterns' fake data: a scene (a structure, its components and representations, a lazy group, a long list past
// Show all), themes and types for the inspector's strips, a density's values for the level plot. Nothing here is the
// viewer's model; it is just enough to fill the patterns.

import type { Histogram, ValueStats } from '@molstar/ui/components/histogram/histogram';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type { SwatchOption } from '@molstar/ui/components/swatches/swatches';

/** A node of the fake scene. */
export interface PatternNode {
  readonly id: string;
  readonly parent?: string;
  readonly label: string;
  /** Muted facts on the label's line (styles §8.5). */
  readonly facts?: string;
  readonly icon: IconName;
  /** Has an eye (a thing shown on the canvas); a group of things has none. */
  readonly eye?: boolean;
  /** Has its own look: a mark that is not a button (styles §8.5: states always show). */
  readonly ownLook?: boolean;
  /** Its children load when it is first opened (a Loading row meanwhile). */
  readonly lazy?: boolean;
  /** A representation: its type (the inspector's strip). */
  readonly type?: string;
}

const ionNames = ['ZN', 'MG', 'CA', 'NA', 'CL', 'K', 'MN', 'FE', 'CU', 'NI', 'CO', 'CD', 'HG', 'SO4'];

/** One structure: its components, their representations, a lazy Entities group and 14 ions past Show all. */
export function structureNodes(prefix = 's1', label = '1CBS'): PatternNode[] {
  const p = (x: string) => `${prefix}-${x}`;
  return [
    { id: prefix, label, facts: '3,624 atoms · 2 chains · Assembly 1', icon: 'structure', eye: true },
    { id: p('components'), parent: prefix, label: 'Components', icon: 'folder-open' },
    {
      id: p('polymer'),
      parent: p('components'),
      label: 'Polymer',
      facts: 'chain A · 137 residues',
      icon: 'box',
      eye: true,
    },
    {
      id: p('polymer-cartoon'),
      parent: p('polymer'),
      label: 'Cartoon',
      facts: 'Chain ID',
      icon: 'cartoon',
      eye: true,
      type: 'cartoon',
    },
    { id: p('ligand'), parent: p('components'), label: 'Ligand', facts: 'REA 200 | A', icon: 'ligand', eye: true },
    {
      id: p('ligand-bs'),
      parent: p('ligand'),
      label: 'Ball & stick',
      facts: 'Element symbol',
      icon: 'ball-and-stick',
      eye: true,
      ownLook: true,
      type: 'ball-and-stick',
    },
    { id: p('water'), parent: p('components'), label: 'Water', facts: '102 molecules', icon: 'circle', eye: true },
    { id: p('ions'), parent: p('components'), label: 'Ions', facts: `${ionNames.length} ions`, icon: 'pick-atom' },
    ...ionNames.map((n, i) => ({
      id: p(`ion-${i}`),
      parent: p('ions'),
      label: n,
      facts: `${n} ${300 + i} | A`,
      icon: 'pick-atom' as IconName,
      eye: true,
    })),
    { id: p('entities'), parent: prefix, label: 'Entities', facts: 'from the file', icon: 'layers', lazy: true },
    {
      id: p('long'),
      parent: prefix,
      label: 'Cellular retinoic acid-binding protein type II, apo form at 1.8 Å',
      facts: 'a component with a long name',
      icon: 'box',
      eye: true,
    },
  ];
}

/** What a lazy node holds once loaded. */
export function lazyChildren(parent: string): PatternNode[] {
  return [
    {
      id: `${parent}-1`,
      parent,
      label: 'Cellular retinoic acid-binding protein',
      facts: 'polymer · 1 chain',
      icon: 'box',
    },
    { id: `${parent}-2`, parent, label: 'Retinoic acid', facts: 'non-polymer', icon: 'ligand' },
    { id: `${parent}-3`, parent, label: 'Water', facts: 'water', icon: 'circle' },
  ];
}

/** A long scene: several structures, enough rows to scroll. */
export function longScene(): PatternNode[] {
  return ['1CBS', '4HHB', '1TQN', '7BV2', '3J3Q', '6VXX'].flatMap((name, i) => structureNodes(`s${i + 1}`, name));
}

/** The common types (`Segmented` `lg`'s icons; the Type select lists every type). */
export const ReprTypes: readonly { value: string; label: string; icon: IconName }[] = [
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'surface', label: 'Molecular surface', icon: 'surface' },
  { value: 'putty', label: 'Putty', icon: 'trajectory' },
];

/** Every type, for the full form's select (more than the strip has shortcuts for). */
export const AllTypes: [string, string][] = [
  ...ReprTypes.map((t): [string, string] => [t.value, t.label]),
  ['gaussian-surface', 'Gaussian surface'],
  ['backbone', 'Backbone'],
  ['line', 'Line'],
];

/** The common themes' data colors (kept in every theme), as `Swatches` options. */
export const Themes: readonly SwatchOption<string>[] = [
  { value: 'chain-id', label: 'Chain ID', colors: ['#1b9e77', '#d95f02', '#7570b3', '#e7298a'] },
  { value: 'element-symbol', label: 'Element symbol', colors: ['#909090', '#3050f8', '#ff0d0d', '#ffff30'] },
  { value: 'secondary-structure', label: 'Secondary structure', colors: ['#ff0080', '#ffc800', '#f0f0f0'] },
  { value: 'hydrophobicity', label: 'Hydrophobicity', colors: ['#2166ac', '#f7f7f7', '#b2182b'] },
  { value: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

/** Every theme, for the full form's select. */
export const AllThemes: [string, string][] = [
  ...Themes.map((t): [string, string] => [t.value, t.label]),
  ['residue-name', 'Residue name'],
  ['b-factor', 'B-factor'],
  ['occupancy', 'Occupancy'],
];

/** A density's values: their statistics and a histogram (a skewed bell, as an electron density's). */
export function density(): { stats: ValueStats; histogram: Histogram } {
  const min = -1.2;
  const max = 3.4;
  const bins = 96;
  const counts = new Float64Array(bins);
  for (let i = 0; i < bins; i++) {
    const x = min + ((i + 0.5) / bins) * (max - min);
    const core = Math.exp(-((x - 0.05) ** 2) / (2 * 0.32 ** 2));
    const tail = 0.12 * Math.exp(-((x - 0.9) ** 2) / (2 * 0.7 ** 2));
    counts[i] = Math.round(4000 * (core + tail));
  }
  return { stats: { min, max, mean: 0.12, sigma: 0.42 }, histogram: { min, max, counts } };
}

/** A list of snapshots (the reorderable list). */
export const Snapshots: readonly { id: string; title: string; key: string; description: string }[] = [
  { id: 'a', title: 'Overview', key: 'overview', description: 'The whole assembly, colored by chain' },
  { id: 'b', title: 'Binding site', key: 'site', description: 'Retinoic acid in its pocket, residues within 5 Å' },
  { id: 'c', title: 'Surface', key: 'surface', description: 'Molecular surface by hydrophobicity' },
  { id: 'd', title: 'Waters', key: 'waters', description: 'Ordered waters around the ligand' },
];

/** The chains of a checklist, with their data colors. */
export const Chains: readonly { id: string; label: string; facts: string; color: string }[] = [
  { id: 'A', label: 'Cellular retinoic acid-binding protein', facts: 'chain A · 137 residues', color: '#1b9e77' },
  { id: 'B', label: 'Cellular retinoic acid-binding protein', facts: 'chain B · 137 residues', color: '#d95f02' },
  { id: 'C', label: 'Retinoic acid', facts: 'chain C · 1 residue', color: '#7570b3' },
];
