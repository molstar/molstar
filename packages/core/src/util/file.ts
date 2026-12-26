/**
 * Copyright (c) 2025-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { toBase64 } from './base64.js';

const FileTypes: { readonly [extension: string]: string } = {
  jpg: 'image/jpeg',
  jpeg: 'image/jpeg',
  png: 'image/png',
  gif: 'image/gif',
  webp: 'image/webp',
  svg: 'image/svg+xml',
  mp3: 'audio/mpeg',
  wav: 'audio/wav',
  ogg: 'audio/ogg',
};

/** The media type of a picture or a sound by its file name; undefined for any other. */
export function fileType(name: string): string | undefined {
  const extension = /\.([^.]+)$/.exec(name)?.[1].toLowerCase();
  return extension && Object.hasOwn(FileTypes, extension) ? FileTypes[extension] : undefined;
}

export async function fileToDataUri(file: File): Promise<string> {
  const type = fileType(file.name) ?? 'application/octet-stream';
  return `data:${type};base64,${toBase64(new Uint8Array(await file.arrayBuffer()))}`;
}
