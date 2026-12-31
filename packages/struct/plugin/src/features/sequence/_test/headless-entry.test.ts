/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Seq*'s headless entry as the plugin imports it (plugin › Sequence, Viewer): in Node, no DOM, the one subpath the
// plugin reads from `@molstar/seq-viewer`; what it exports is the headless set, never a view.

import * as Headless from '@molstar/seq-viewer/headless';
import { describe, expect, it } from 'vitest';

describe('@molstar/seq-viewer/headless', () => {
  it('exports the headless set and no view; a viewer made with no target loads a spec in Node', async () => {
    expect(typeof (globalThis as { document?: unknown }).document).toBe('undefined');
    expect(Object.keys(Headless).sort()).toEqual([
      'AddressingProvider',
      'BuiltInRenderRegistry',
      'DefaultSyncLimits',
      'EditingProvider',
      'GroupsProvider',
      'HoverProvider',
      'LettersRegistry',
      'MotionPart',
      'NavigateProvider',
      'SelectProvider',
      'SeqCoreConfig',
      'SeqPatchOptions',
      'SeqRuntime',
      'SeqViewer',
      'archiveReader',
      'checkSeqSpec',
      'createSeqSpec',
      'createSeqViewer',
      'isEmptyLocation',
      'linkHost',
      'linkStructure',
      'location',
      'locationsEqual',
      'plainCell',
      'readArchive',
      'residueClassOf',
      'shownNumberAt',
      'structureFacts',
      'viewerItem',
    ]);
    const v = Headless.createSeqViewer({
      registry: [{ kind: 'format-runtime', runtime: Headless.SeqRuntime }, ...Headless.BuiltInRenderRegistry],
      behaviors: [{ provider: Headless.HoverProvider }],
    });
    const b = Headless.createSeqSpec({ title: 'one' });
    const s = b.data.sequence('s', { alphabet: 'protein', letters: 'MEEP' });
    b.views.view('main', (view) => view.section('s', { of: s }));
    await v.load(b.build());
    expect(v.spec.loaded.value).toBe(true);
    expect(v.spec.model.value).toBeDefined();
    v.retire();
  });
});
