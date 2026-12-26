/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How our words tell a page to get what it lacks (plugin › Reporting › Codes): the import of the package that exports
// it. A page may have come by these packages another way, a file from an address, where that import finds nothing:
// whoever made the file says how it is had there.

/** The line that gets `names` (a comma between) of a package's entry. */
export type ImportWords = (names: string, from: string) => string;

const Import: ImportWords = (names, from) => `import { ${names} } from '${from}'`;
let current = Import;
let types: string | undefined;

export const importWords: ImportWords = (names, from) => current(names, from);

/** The address of everything there is, as types, where the page has it from one; none: its package manager has them. */
export const typesAddress = (): string | undefined => types;

/**
 * For whoever bundles these packages into a file of another name, `typesAt` that file's types; of the whole page. None:
 * the packages' own again.
 */
export function setImportWords(words?: ImportWords, typesAt?: string): void {
  current = words ?? Import;
  types = typesAt;
}
