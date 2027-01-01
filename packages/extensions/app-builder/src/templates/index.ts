/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Readable source to go on from: what `molstar-app new` writes, and what a scene alone is packed in.

import { appTemplate } from './app.js';
import { type ScenePage, sceneTemplate } from './scene.js';
import { type StoryPage, storyTemplate } from './story.js';

import { DataFolder } from './places.js';

export { DataFolder, MolstarScripts, type MolstarSize, sizeForCode, sizeForScene, StoryScripts } from './places.js';
import type { MolstarSize } from './places.js';
export type { ScenePage } from './scene.js';
export type { StoryPage } from './story.js';
export type { Source } from './words.js';

/** `app`: a list of places beside a picture; `story`: a page around `<mvs-story>`. */
export type TemplateName = 'app' | 'story';

export interface TemplateOptions {
  /** Of Mol*'s packages, for the page as it is before it is packed. */
  readonly version: string;
  /** The page of a story of one's own, its document put beside it by the caller; none: a sample. */
  readonly story?: StoryPage;
  /**
   * With its files beside it (`DataFolder`, that one of `MolstarScripts` or `StoryScripts`) by plain scripts, so it opens
   * from a disk.
   */
  readonly packed?: MolstarSize;
}

/** The page of a scene saved from the viewer that has no steps, the session put beside it by the caller. */
export const sceneFiles = (
  page: ScenePage,
  { version, packed }: Pick<TemplateOptions, 'version' | 'packed'>,
): Record<string, string> => sceneTemplate(version, page, packed);

/** The files of a template, by name. */
export const templateFiles = (name: TemplateName, options: TemplateOptions): Record<string, string> =>
  name === 'app' ? appTemplate(options) : storyTemplate(options);

export interface NoteOptions {
  /** How the package was made, for the same again: ` --layout modules`. */
  readonly options?: string;
  /** The files packed for it, by the address each is read from. */
  readonly data: readonly string[];
}

/** The name of `noteText` in a package. */
export const NoteFile = 'HOW-TO-CHANGE.md';

/** For whoever goes on from a package, a person or their agent: where its source is and how it is made again. */
export const noteText = ({ options = '', data }: NoteOptions): string => `# How to change this page

\`index.html\` is the page. It was packed by \`molstar-app\` from \`source/\`, which is the app as it was written: read and
change that, not the packed files.

\`\`\`sh
npx @molstar/app-cli pack source -o ../changed${options}   # a new folder, beside this one
npx @molstar/app-cli check ../changed          # opens it with no network: what is drawn, what is missing
\`\`\`

- Packing reads the data again, so it needs the network once. The page does not.
- How to use Mol\\* in it: https://www.npmjs.com/package/molstar (its parts, and what to use for what).
- This is a version to go on from. What is easily missed: a way back to the whole picture, a phone's width, dark mode,
  and where each fact is from.
${data.length ? `\nThe data in it:\n\n${data.map((d) => `- ${d}`).join('\n')}\n` : ''}`;

/** For whoever goes on from an export of the viewer: there the page's files are its source. */
export const exportNote = ({
  hasSteps,
  molstar,
  data,
}: {
  readonly hasSteps: boolean;
  /** Which of Mol*'s files is in it. */
  readonly molstar: MolstarSize;
  readonly data: readonly string[];
}) => `# How to change this page

Exported from the Mol\\* viewer. It opens by a double click, with no network and nothing to build: change a file, reload.

- \`index.html\` has the words, \`style.css\` the look${hasSteps ? '' : ', `app.js` the buttons and how they work'}.
- \`${DataFolder}/files.js\` is the scene as it was saved, with the files it reads. Nobody edits that: ${
  hasSteps
    ? 'a step is changed in the viewer, and\n  the page exported again.'
    : '`app.js` changes the\n  picture by commands, and what was made by hand is made again in the viewer.'
}
${
  hasSteps
    ? '- The story is `<mvs-story>`: https://www.npmjs.com/package/@molstar/mvs-stories'
    : `- The commands: \`await view.describe({ can: true })\` in the browser's console lists them. How to use Mol\\*:
  https://www.npmjs.com/package/molstar`
}
${
  molstar === 'light'
    ? `- Mol\\* is its light file, without the sequence viewer, particles and WebGPU. For one of these:
  \`npx @molstar/app-cli runtime ${hasSteps ? 'mvs-story --story' : 'molstar'} --full\`, and its name in \`index.html\`.\n`
    : ''
}- As it is, it is a first version. Its only words are the title: write what there is to see, and where each fact is
  from.

\`\`\`sh
npx @molstar/app-cli check .                             # opens it with no network: what is drawn, what is missing
npx @molstar/app-cli inline index.html -o ../page.html   # all of it in one file
\`\`\`

To put it on the web, copy the folder to any static host: GitHub Pages (https://docs.github.com/pages) stays, Netlify Drop
(https://app.netlify.com/drop) is quickest. Which for what: https://molstar.org/docs/v6/start/on-the-web/. Everybody can
read what is in it.

The data in it:

${data.map((d) => `- ${d}`).join('\n')}
`;
