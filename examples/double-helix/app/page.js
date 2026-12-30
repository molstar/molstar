/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page: a still of the helix, and the live one once a reader asks for it.

import './article.js';

const still = document.getElementById('still');

// #region still
still.onclick = async () => {
  still.ariaBusy = 'true';
  const { shown } = await import('./ready-made.js');
  await shown;
  still.remove();
};
// #endregion
