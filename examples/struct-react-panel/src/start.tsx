/** @jsxImportSource react */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StrictMode } from 'react';
import { createRoot } from 'react-dom/client';
import { StructureWithPanel } from './panel.js';
import { embed } from './plain.js';

const File = '../../../data/examples/1cbs_full.bcif';

/** The panel in plain DOM. */
export const startPlain = async (file = File) => [
  await embed(document.getElementById('view')!, document.getElementById('panel')!, file),
];

/** The same in React. */
export const startReact = async (file = File) => {
  const root = createRoot(document.getElementById('react')!);
  root.render(
    <StrictMode>
      <StructureWithPanel file={file} />
    </StrictMode>,
  );
  return [{ dispose: () => root.unmount() }];
};
