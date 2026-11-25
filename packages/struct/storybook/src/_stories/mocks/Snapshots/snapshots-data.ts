/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots mock's fake data: a story of eight steps over 1CBS (retinoic acid in CRABP2), the parts the fake canvas
// draws and the refs a description's links name, a story with every unsafe and unknown link, and the camera views.

import { type SceneNode, oneStructureScene } from '../../support/fake-plugin.js';

/** What a step shows on the fake canvas: the whole of the mock's "scene". */
export interface Look {
  color: 'chain' | 'secondary-structure' | 'uniform';
  surface: boolean;
  ligand: boolean;
  zoom: 'all' | 'pocket' | 'ligand' | 'helix';
}

export interface Snapshot {
  /** The row's identity (never shown); the key is what `#key` links name. */
  id: string;
  key: string;
  title: string;
  /** Markdown (the engine's dialect, markdown.md). */
  description: string;
  /** Seconds the step shows while the list plays; none: the list's (`config.snapshots.playDelayMs`). */
  showFor?: number;
  /** The step moves the camera over this many seconds (frames of patches in the product): it autoplays and scrubs. */
  transition?: number;
  /** The picture is optional: a step without one shows no thumbnail. */
  picture?: boolean;
  look: Look;
}

export const defaultShowFor = 1.5;

/** The parts of the fake structure, by the ref a link names (`mvs-ref:` tags in the product) and its scene node. */
export const refs: Readonly<Record<string, { node: string; part: Part }>> = {
  lig: { node: 's1-ligand', part: 'lig' },
  pocket: { node: 's1-pocket', part: 'pocket' },
  helix: { node: 's1-helix', part: 'helix' },
  chainA: { node: 's1-chain-a', part: 'chainA' },
  chainB: { node: 's1-chain-b', part: 'chainB' },
};

export type Part = 'lig' | 'pocket' | 'helix' | 'chainA' | 'chainB';

/** The scene the links resolve in: 1CBS with the components the story names. */
export function storyScene(): SceneNode[] {
  const extra = (id: string, label: string): SceneNode => ({
    id,
    kind: 'component',
    parent: 's1-components',
    label,
    tags: [],
    visible: true,
    state: 'ok',
  });
  return [
    ...oneStructureScene(),
    extra('s1-pocket', 'Pocket'),
    extra('s1-helix', 'Helix 1'),
    extra('s1-chain-a', 'Chain A'),
    extra('s1-chain-b', 'Chain B'),
  ];
}

// --- The camera's views over the fake picture (a 200 × 140 box) ---

export interface View {
  cx: number;
  cy: number;
  scale: number;
}

export const views: Readonly<Record<Look['zoom'], View>> = {
  all: { cx: 100, cy: 70, scale: 1 },
  pocket: { cx: 96, cy: 70, scale: 2.4 },
  ligand: { cx: 98, cy: 72, scale: 4.2 },
  helix: { cx: 49, cy: 38, scale: 2.6 },
};

/** Where each part is, for the focus (a part's center and how far it reaches). */
export const partBox: Readonly<Record<Part, { cx: number; cy: number; r: number }>> = {
  lig: { cx: 98, cy: 72, r: 10 },
  pocket: { cx: 96, cy: 70, r: 24 },
  helix: { cx: 49, cy: 38, r: 28 },
  chainA: { cx: 100, cy: 70, r: 80 },
  chainB: { cx: 73, cy: 40, r: 56 },
};

export const look = (zoom: Look['zoom'], rest: Partial<Look> = {}): Look => ({
  color: 'chain',
  surface: false,
  ligand: true,
  zoom,
  ...rest,
});

// --- The story: eight steps ---

export const eightSnapshots = (): Snapshot[] => [
  {
    id: 'sn1',
    key: 'overview',
    title: 'Overview',
    look: look('all'),
    description: `# Overview

Human **CRABP2** (1CBS) carries all-trans retinoic acid. Chain A is ![](!color-swatch=#4e79a7) blue, chain B ![](!color-swatch=#f28e2b) orange.

[Start the tour](!next-snapshot=1), or [play it all](!play-snapshots).`,
  },
  {
    id: 'sn2',
    key: 'binding-site',
    title: 'The binding site',
    look: look('pocket'),
    showFor: 3,
    description: `# The binding site

The acid sits in a pocket. Hover [the ligand](!highlight-refs=lig) or [the pocket residues](!highlight-refs=pocket); click to [focus the pocket](!focus-refs=pocket).

Back to [the overview](#overview), or on to [the ligand](#ligand).`,
  },
  {
    id: 'sn3',
    picture: false,
    key: 'ligand',
    title: 'The ligand',
    look: look('ligand'),
    transition: 2.4,
    description: `# The ligand

The camera moves in over 2.4 s: [replay the move](!play-transition).

[Everything within 5 Å of REA](!query=resn%20REA&lang=pymol&action=highlight,focus&focus-radius=5) lights on hover and is focused on click.

[Listen to the narration](!play-audio=narration.mp3), then [pause it](!pause-audio) or [stop it](!stop-audio).`,
  },
  {
    id: 'sn4',
    key: 'pocket-surface',
    title: 'The pocket surface',
    look: look('pocket', { surface: true, color: 'uniform' }),
    description: `# The pocket surface

The surface closes over the acid. Colors run along ![](!color-palette-name=turbo&color-palette-width=160&color-palette-height=10) hydrophobic to polar.

A palette of your own: ![](!color-palette-colors=%23e15759,%23f28e2b,%2359a14f,%234e79a7&color-palette-width=160&color-palette-height=10).

[Center the camera](!center-camera).`,
  },
  {
    id: 'sn5',
    picture: false,
    key: 'helix-turn-helix',
    title: 'The helix-turn-helix',
    look: look('helix', { color: 'secondary-structure' }),
    description: `# The helix-turn-helix

[The lid](!highlight-refs=helix) closes the pocket. The cofactor, [the heme](!highlight-refs=cofactor), is not in this scene.

![The fold, from the archive](archive/fold.png)

A picture from another site, ![a remote chart](https://example.org/chart.png), is refused.`,
  },
  {
    id: 'sn6',
    key: 'mutation',
    title: 'A mutation',
    look: look('pocket', { color: 'secondary-structure' }),
    description: `# A mutation

| Residue | Change | Effect |
|:--|:-:|--:|
| **ARG 132** | R132A | −1.2 kcal/mol |
| TYR 134 | Y134F | none |

[Show residues 12 to 40 in chain A](!cmd=focus.set&target=A:12-40). To select them: \`select resi 12-40\`.`,
  },
  {
    id: 'sn7',
    picture: false,
    key: 'compare-apo',
    title: 'Compared with apo',
    look: look('all', { ligand: false }),
    showFor: 4,
    description: `# Compared with apo

Without the ligand the lid opens. See [the PDB entry](https://www.rcsb.org/structure/1CBS) or go [back to the site](#binding-site).`,
  },
  {
    id: 'sn8',
    key: 'summary',
    title: 'Summary',
    look: look('all', { surface: true, color: 'uniform' }),
    description: `# Summary

Retinoic acid binds a closed pocket under a helix-turn-helix lid.

[Play the story again](!play-snapshots) or [stop](!stop-animation).`,
  },
];

/** Three steps whose descriptions use every link the viewer refuses to run or cannot read (EC-284, EC-285, EC-362 to EC-366). */
export const unsafeSnapshots = (): Snapshot[] => [
  {
    id: 'u1',
    key: 'safe',
    title: 'Links that run',
    look: look('all'),
    description: `# Links that run

These run as the \`link\` origin: [focus the ligand](!focus-refs=lig), [the lid](!highlight-refs=helix), [chain A](!cmd=focus.set&target=A), and [the next step](#unsafe).`,
  },
  {
    id: 'u2',
    key: 'unsafe',
    title: 'Links that do not',
    look: look('pocket'),
    description: `# Links that do not

- [Remove everything](!cmd=scene.remove&node=s1) is a removal: shown as text.
- [Open another file](!cmd=data.load&url=https%3A%2F%2Fexample.org%2Fx.cif) loads: shown as text.
- [Show the PAE](!show-pae=1) is an engine extension with no row in the link table: shown as text with its key.
- [The cofactor](!highlight-refs=cofactor) names nothing in this scene: inert, muted.
- [A command nobody knows](!cmd=struct.frobnicate) is a stranger: shown as text.

An inline renderer no extension gives, ![a sparkline of the energy](!sparkline=1,4,2,8), shows its alt text. A page script, <script>alert(1)</script>, is text. A voice from [another site](!play-audio=https%3A%2F%2Fexample.org%2Fvoice.mp3) is refused.

Then [an unknown key](#nowhere).`,
  },
  {
    id: 'u3',
    key: 'after',
    title: 'After',
    look: look('all'),
    description: '# After\n\nBack to [the start](#safe).',
  },
];
