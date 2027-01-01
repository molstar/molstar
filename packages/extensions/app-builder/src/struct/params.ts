/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What `export.app` takes: with the stub, so it is said before the part loads.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const AppExportParams = () => ({
  format: PD.Select<'zip' | 'html'>(
    'zip',
    [
      ['zip', 'Zip, to change or to host'],
      ['html', 'One HTML file'],
    ],
    {
      label: 'Format',
      description: 'A zip has the page, its script and its data as files; one HTML file is easy to send',
    },
  ),
  title: PD.Text('', { label: 'Title', description: 'The heading of the page', placeholder: 'From the scene' }),
});
