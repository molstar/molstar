/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Readable source to go on from: what `molstar-app new` writes, and what a scene alone is packed in.

import { appTemplate } from './app.js';
import { type ScenePage, sceneTemplate } from './scene.js';
import { type StoryPage, storyTemplate } from './story.js';

export { DataFolder, MolstarScript, StoryScript } from './places.js';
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
  /** With its files beside it (`MolstarScript`, `StoryScript`, `DataFolder`) by plain scripts, so it opens from a disk. */
  readonly isPacked?: boolean;
}

/** The page of a scene saved from the viewer that has no steps, the session put beside it by the caller. */
export const sceneFiles = (
  page: ScenePage,
  { version, isPacked }: Pick<TemplateOptions, 'version' | 'isPacked'>,
): Record<string, string> => sceneTemplate(version, page, isPacked);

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
