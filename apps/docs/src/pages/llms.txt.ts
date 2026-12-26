/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { APIRoute } from 'astro';
import { moduleVersion, textPages } from '../text-pages';
import { urlOf } from '../pages';

// What there is, for an agent that starts from the site (`llms.txt`): the version to write before anything else, then
// each page with a line on it, the ones most needed first. A page goes in by itself, by its `description`.

/** The pages of v6 in the order they are needed; the others come under "More", by the folder they are in. */
const Needed = [
  'v6/start/in-a-page',
  'v6/start/installation',
  'v6/viewers/embedding-struct',
  'v6/library/pymol-selections',
  'v6/library/molviewspec',
  'v6/viewers/seq',
  'v6/library/plugin-composition',
];
/** One line for the languages a selection is written in. */
const Languages = { PyMOL: 'pymol', VMD: 'vmd', ChimeraX: 'chimerax' };
const languageId = (name: string) => `v6/library/${name}-selections`;

export const GET: APIRoute = async ({ site }) => {
  const pages = await textPages();
  const version = moduleVersion();
  const at = (id: string) => {
    if (!pages.some((d) => d.id === id)) throw new Error(`llms.txt: no page ${id}`);
    return new URL(urlOf(id).replace(/\/$/, '.md'), site).href;
  };
  const languages = Object.entries(Languages).map(([label, name]) => `[${label}](${at(languageId(name))})`);
  const line = ({ id, data }: (typeof pages)[number]) =>
    id === languageId('pymol')
      ? `- Selections in the words of ${languages.join(', ')}: what is read, and what to write instead of what is not.`
      : `- [${data.title}](${at(id)})${data.description ? `: ${data.description}` : ''}`;
  const lines = (list: typeof pages) => list.map(line).join('\n');
  const of = (folder: string) =>
    pages.filter((d) => d.id.split('/')[0] === folder).sort((a, b) => a.id.localeCompare(b.id));
  const v6 = of('v6');
  const isAside = (id: string) => id.startsWith('v6/contributing/');
  const isSaid = (id: string) => Needed.includes(id) || Object.values(Languages).some((n) => id === languageId(n));
  const inPackage = (file: string) => `https://cdn.jsdelivr.net/npm/molstar@${version}/${file}`;
  const text = `# Mol*

> Mol* shows proteins, nucleic acids, ligands and volumes in a web page, from the PDB, AlphaFold DB or a file, and knows
> what is in them: assemblies, bonds, secondary structure, chain and residue names. It is the viewer of RCSB PDB and PDBe.

There are two versions, and their code does not mix. **Before writing any**, read which one npm has:
[which version to write](${at('v6/start/installation')}). Until 6 is there, write \`molstar@5\`, with the pages of v5 below.

## Mol* 6

${lines(Needed.map((id) => v6.find((d) => d.id === id)!))}

Beside the module, in the package, each at its version (${version} here; write the one you load):

- [README.md](${inPackage('README.md')}): the first page, and what to use for what.
- [molstar-view.d.ts](${inPackage('build/view/molstar-view.d.ts')}): the types, to check a page with.
- [molstar-view.md](${inPackage('build/view/molstar-view.md')}): the reference: each part, option, look and command.

### More

${lines(v6.filter((d) => !isAside(d.id) && !isSaid(d.id)))}

## Mol* 5

${lines(of('v5'))}

## Optional

${lines(v6.filter((d) => isAside(d.id)))}
`;
  return new Response(text, { headers: { 'Content-Type': 'text/plain; charset=utf-8' } });
};
