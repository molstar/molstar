/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The README's first example, as it stands there: `readme.test.ts` reads both and runs this one.

import { Button } from '@molstar/ui/components/button/button';
import { openMenu } from '@molstar/ui/components/context-menu/open-menu';
import { mountUi } from '@molstar/ui/elements/mount';
import { state } from '@molstar/ui/state';

const picked = state('nothing yet');

mountUi(document.getElementById('app')!, () => (
  <div style="padding: 24px;">
    <Button
      aria-haspopup="menu"
      title="What to do with the sample"
      onClick={(e) =>
        openMenu({ below: e.currentTarget as Element }, [
          { id: 'open', label: 'Open', run: () => picked.set('Open') },
          { id: 'remove', label: 'Remove', danger: true, separated: true, run: () => picked.set('Remove') },
        ])
      }
    >
      Sample
    </Button>
    <p>Picked: {picked}</p>
  </div>
));
