/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The template `story`: a page around `<mvs-story>`, for a MolViewSpec document of one's own or the sample here.

import type { TemplateOptions } from './index.js';
import { DataLine, type MolstarSize, StoryScripts } from './places.js';
import { escaped, type Source, sourceSpans } from './words.js';

export interface StoryPage {
  readonly title: string;
  readonly lead?: string;
  /** The address of the document, or of a session with steps, from the page. */
  readonly scene: string;
  readonly sources?: readonly Source[];
}

const Html = (version: string, { title, lead, scene, sources = [] }: StoryPage, size?: MolstarSize) => `<!DOCTYPE html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <title>${escaped(title)}</title>
    <link rel="icon" type="image/svg+xml" href="icon.svg" />
    <link rel="stylesheet" href="style.css" />
    ${
      size
        ? `<!-- The story and the files it reads, then what shows it, <mvs-story>: no network is needed -->
    ${DataLine}
    <script defer src="${StoryScripts[size]}"></script>`
        : `<!-- <mvs-story>, for a page opened from a server as it is written; molstar-app pack puts it in the package -->
    <script type="module" src="https://cdn.jsdelivr.net/npm/@molstar/mvs-stories@${version}/build/mvs-story.js"></script>`
    }
  </head>
  <body>
    <header>
      <h1>${escaped(title)}</h1>${lead ? `\n      <p>${escaped(lead)}</p>` : '\n      <!-- <p>What the story is about, in a sentence: beside the title, or under it.</p> -->'}
    </header>
    <mvs-story src="${escaped(scene)}"><p>The story is loading. If nothing comes, save this page to your computer and open it in a browser.</p></mvs-story>
    <footer>${sourceSpans(sources)}
      <span>Drawn with <a href="https://molstar.org">Mol*</a></span>
    </footer>
  </body>
</html>
`;

const Style = `/* The look: change the colors and the font here first. The story takes its ink and its font from the page. */
:root {
  color-scheme: light dark;
  --ground: light-dark(#f3f5f8, #10151c);
  --ink: light-dark(#18222f, #e8edf3);
  --dim: light-dark(#566375, #9caabb);
  --line: light-dark(#d6dde6, #2a3440);
  --accent: light-dark(#0b6e99, #6cc5ea);
  font: 17px/1.5 "Avenir Next", "Segoe UI", Roboto, system-ui, sans-serif;
}
* {
  box-sizing: border-box;
}
body {
  margin: 0;
  min-height: 100vh;
  min-height: 100dvh;
  display: flex;
  flex-direction: column;
  background: var(--ground);
  color: var(--ink);
}
header {
  padding: 28px 32px 20px;
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  gap: 4px 28px;
}
h1 {
  margin: 0;
  font-size: 32px;
  font-weight: 700;
  line-height: 1.15;
  letter-spacing: -0.02em;
  text-wrap: balance;
}
header p {
  margin: 0;
  max-width: 72ch;
  color: var(--dim);
  text-wrap: pretty;
}
mvs-story {
  --mvs-story-accent: var(--accent);
  /* (what is in the tag stands until the story does, and where that cannot be opened: in the middle) */
  display: grid;
  place-content: center;
  text-align: center;
  flex: 1;
  min-height: 540px;
  border-block: 1px solid var(--line);
}
footer {
  padding: 14px 32px 18px;
  display: flex;
  flex-wrap: wrap;
  gap: 2px 24px;
  color: var(--dim);
  font-size: 14px;
}
a {
  color: inherit;
}
a:focus-visible {
  outline: 2px solid var(--accent);
  outline-offset: 3px;
}

/* A phone: the scene over its text, so it wants more height */
@media (max-width: 760px) {
  header {
    padding: 20px 20px 16px;
  }
  h1 {
    font-size: 27px;
  }
  mvs-story {
    flex: none;
    height: 640px;
  }
  footer {
    padding: 14px 20px 24px;
  }
}
`;

const Icon = `<!-- The page's icon in a browser's tab: swap it for your own. -->
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32">
  <rect width="32" height="32" rx="7" fill="#101c27"/>
  <path d="M7 22 16 11l9 11" fill="none" stroke="#9db4c6" stroke-width="2.5"/>
  <circle cx="7" cy="22" r="4" fill="#9db4c6"/>
  <circle cx="25" cy="22" r="4" fill="#9db4c6"/>
  <circle cx="16" cy="11" r="5" fill="#ff8a4c"/>
</svg>
`;

/* The sample: why biotin does not come off streptavidin, in four steps. */

interface Node {
  readonly kind: string;
  readonly params?: object;
  readonly ref?: string;
  readonly children?: readonly Node[];
}
const node = (kind: string, params: object, children: readonly Node[] = [], ref?: string): Node => ({
  kind,
  params,
  ...(ref ? { ref } : {}),
  ...(children.length ? { children } : {}),
});

const Ground = '#101c27';
const Protein = '#9db4c6';
const Neighbor = '#d9b88f';
const Biotin = '#ff8a4c';
const Residues = '#58b4dc';

const drawn = (type: string, color: string, more: object = {}, elements = false) =>
  node('representation', { type, ...more }, [
    node('color', { color }),
    ...(elements
      ? [
          node('color', { selector: { type_symbol: 'O' }, color: '#d8342b' }),
          node('color', { selector: { type_symbol: 'N' }, color: '#3a56c5' }),
          node('color', { selector: { type_symbol: 'S' }, color: '#d9a400' }),
        ]
      : []),
  ]);
const residue = (n: number, more: object = {}) => ({ auth_asym_id: 'A', auth_seq_id: n, ...more });
const lights = (words: string, ref: string) => `[${words}](!highlight-refs=${ref})`;

function scene(structure: object, children: readonly Node[]): Node {
  const entry = node('download', { url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/1stp.bcif' }, [
    node('parse', { format: 'bcif' }, [node('structure', structure, children)]),
  ]);
  // (one ground in a light page and in a dark one: a story that names none is on white in both)
  return { kind: 'root', children: [entry, node('canvas', { background_color: Ground })] };
}
const tetramer = { type: 'assembly', assembly_id: '1' };
const step = (key: string, title: string, description: string, root: Node) => ({
  metadata: {
    key,
    title,
    description,
    description_format: 'markdown',
    linger_duration_ms: 6000,
    transition_duration_ms: 1000,
  },
  root,
});

/** [residue, its atom, the atom of the biotin]: 3 Å or less in the structure, but for the sulfur's 3.4. */
const Bonds: readonly (readonly [number, string, string])[] = [
  [23, 'ND2', 'O3'],
  [27, 'OG', 'O3'],
  [43, 'OH', 'O3'],
  [45, 'OG', 'N2'],
  [49, 'N', 'O12'],
  [88, 'OG', 'O11'],
  [90, 'OG1', 'S1'],
  [128, 'OD2', 'N1'],
];

const biotin = (type: string, ref = 'biotin', selector: object | string = 'ligand', more: readonly Node[] = []) =>
  node('component', { selector }, [drawn(type, Biotin, {}, true), ...more], ref);

const Sample = {
  kind: 'multiple',
  metadata: {
    version: '1',
    timestamp: '2026-12-30T00:00:00Z',
    title: 'Streptavidin and biotin',
  },
  snapshots: [
    step(
      'four',
      'Four hands',
      `Streptavidin is a protein of a soil bacterium. Four copies of it stand together, and each one holds a ${lights('biotin', 'biotin')}, a vitamin.\n\nThe hold is among the strongest in nature with no chemical bond in it. Laboratories use it as a glue: what carries a biotin is caught and stays caught.`,
      scene(tetramer, [
        node('component', { selector: 'polymer' }, [drawn('cartoon', Protein), node('focus', { radius_factor: 0.95 })]),
        biotin('spacefill'),
      ]),
    ),
    step(
      'barrel',
      'A barrel with one end open',
      `One copy by itself. Its chain goes up and down eight times and closes into a ${lights('barrel', 'barrel')}. The ${lights('biotin', 'biotin')} sits deep in the open end.`,
      scene({ type: 'model' }, [
        node(
          'component',
          { selector: 'polymer' },
          [drawn('cartoon', Protein), node('focus', { direction: [0.5, -0.8, 0.3] })],
          'barrel',
        ),
        biotin('spacefill'),
      ]),
    ),
    step(
      'bonds',
      'Held from every side',
      `Eight residues reach the ${lights('biotin', 'biotin')} by hydrogen bonds, drawn as dashes. Three of them, ${lights('Asn 23', 'r23')}, ${lights('Ser 27', 'r27')} and ${lights('Tyr 43', 'r43')}, meet at one oxygen.\n\nAny one of these bonds is weak. All of them have to let go at once.`,
      scene({ type: 'model' }, [
        node('component', { selector: 'polymer' }, [
          node('representation', { type: 'cartoon' }, [
            node('color', { color: Protein }),
            node('opacity', { opacity: 0.3 }),
          ]),
        ]),
        ...Bonds.map(([n]) =>
          node('component', { selector: residue(n) }, [drawn('ball_and_stick', Residues, {}, true)], `r${n}`),
        ),
        biotin('ball_and_stick', 'biotin', 'ligand', [
          node('focus', { direction: [0.5, -0.8, 0.3], radius_extent: 5 }),
        ]),
        node(
          'primitives',
          { color: '#f2f5f8' },
          Bonds.map(([n, atom, of]) =>
            node('primitive', {
              kind: 'tube',
              start: { ...residue(n), auth_atom_id: atom },
              end: { auth_asym_id: 'A', auth_seq_id: 300, auth_atom_id: of },
              radius: 0.06,
              dash_length: 0.2,
            }),
          ),
        ),
      ]),
    ),
    step(
      'neighbor',
      'A wall from next door',
      `Tryptophans close the pocket around the vitamin. Three are of the same copy: ${lights('Trp 79, 92 and 108', 'own')}.\n\nThe fourth, ${lights('Trp 120', 'other')}, is of the copy beside it. That is one reason for four hands: with this residue changed, streptavidin holds biotin less tightly.`,
      scene(tetramer, [
        node('component', { selector: { auth_asym_id: 'A', instance_id: 'ASM-1' } }, [
          node('representation', { type: 'cartoon' }, [
            node('color', { color: Protein }),
            node('opacity', { opacity: 0.4 }),
          ]),
        ]),
        node('component', { selector: { auth_asym_id: 'A', instance_id: 'ASM-3' } }, [
          node('representation', { type: 'cartoon' }, [
            node('color', { color: Neighbor }),
            node('opacity', { opacity: 0.6 }),
          ]),
        ]),
        node(
          'component',
          { selector: [79, 92, 108].map((n) => residue(n, { instance_id: 'ASM-1' })) },
          [drawn('ball_and_stick', Residues)],
          'own',
        ),
        node(
          'component',
          { selector: residue(120, { instance_id: 'ASM-3' }) },
          [drawn('ball_and_stick', '#b5651d'), node('label', { text: 'Trp 120, next door' })],
          'other',
        ),
        biotin('spacefill', 'biotin', { label_comp_id: 'BTN', instance_id: 'ASM-1' }, [
          node('focus', { direction: [0.5, -0.8, 0.3], radius_extent: 7 }),
        ]),
      ]),
    ),
  ],
};

const SamplePage: StoryPage = {
  title: 'The grip that does not let go',
  lead: 'How a protein holds a vitamin so tightly that laboratories use the two as a glue.',
  scene: 'story.mvsj',
  sources: [
    ['Structure', 'PDB 1STP', 'https://www.rcsb.org/structure/1STP'],
    ['The hold', 'Weber et al. 1989', 'https://doi.org/10.1126/science.2911722'],
    ['Its strength', 'Green 1990', 'https://doi.org/10.1016/0076-6879(90)84259-J'],
    ['Trp 120', 'Chilkoti et al. 1995', 'https://doi.org/10.1073/pnas.92.5.1754'],
  ],
};

/** The page of `story`, or of the sample with its document. */
export const storyTemplate = ({ version, story, packed }: TemplateOptions): Record<string, string> => ({
  'index.html': Html(version, story ?? SamplePage, packed),
  'style.css': Style,
  'icon.svg': Icon,
  ...(story ? {} : { 'story.mvsj': `${JSON.stringify(Sample, undefined, 1)}\n` }),
});
