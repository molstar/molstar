/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/app-builder-extension`: files in, a package out. Pure: the same in Node (the command `molstar-app`) and in a
// page (the viewer's export). It knows nothing of where a file came from.

export { mediaType } from './media-types.js';
export {
  dataUrl,
  eachOfSet,
  FileAttributes,
  filePath,
  type InlinedPage,
  inlinePage,
  inlineScript,
  tagsOf,
  type Tag,
  withValue,
} from './page.js';
export { type DataFile, dataTable, type DataLayout, type DataTable, readTable } from './table.js';
export { zipFiles } from './zip.js';
export {
  DataFolder,
  exportNote,
  MolstarScripts,
  type MolstarSize,
  NoteFile,
  type NoteOptions,
  noteText,
  sceneFiles,
  type ScenePage,
  type Source,
  type StoryPage,
  sizeForCode,
  sizeForScene,
  StoryScripts,
  templateFiles,
  type TemplateName,
  type TemplateOptions,
} from './templates/index.js';
