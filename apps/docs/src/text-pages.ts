/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type CollectionEntry, getCollection } from 'astro:content';
import fs from 'node:fs';
import path from 'node:path';
import { pageText, readmeFile } from './page-text';

// (the build runs in this package's folder: an example is in its `node_modules`, `molstar` in the workspace)
const read = (file: string) => fs.readFileSync(path.resolve('node_modules', file), 'utf8');

/** The readme of a package a page quotes, by its name (`Readmes`). */
export const readmeOf = (name: string) => fs.readFileSync(path.resolve('../..', readmeFile(name)), 'utf8');

/** The version of `molstar` this repository makes. */
export const moduleVersion = (): string =>
  JSON.parse(fs.readFileSync(path.resolve('../../distributions/molstar/package.json'), 'utf8')).version;

/** The pages there are as Markdown: all but the list of versions, which is only links. */
export const textPages = async () => (await getCollection('docs')).filter((d) => d.id !== 'versions');

export const textOf = (d: CollectionEntry<'docs'>) => `# ${d.data.title}\n\n${pageText(d.body ?? '', read, readmeOf)}`;
