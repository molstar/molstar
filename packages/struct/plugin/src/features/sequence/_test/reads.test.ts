/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A SeqViewSpec's reads (plugin › Sequence, Loading): a JSON spec's sources read as its file's (`file`, the hosts its
// open allowed), never as the person who dropped it; an archive's stay in the archive; where a document reads is part
// of the `sequences` checkpoint, so an undo and a failed load bring the previous one back.

import { printJson } from '@molstar/core/repr/codecs/json';
import type { Node } from '@molstar/core/repr/tree';
import { zip } from '@molstar/core/util/zip/zip';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { createSeqSpec } from '@molstar/seqx-viewer/headless';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { StructPluginConfigPatch } from '../../../config.js';
import type { StructPlugin } from '../../../plugin.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { Sequence } from '../index.js';
import type { SequenceRuntime } from '../runtime.js';

/** The person may read `files.test`; a file may only when `fileToo`. */
const hosts = (fileToo: boolean): StructPluginConfigPatch => {
  const all = testSecurityDefaults({ hosts: ['files.test'] });
  return { security: { test: fileToo ? all : { ...all, file: testSecurityDefaults().file } } };
};

let p: StructPlugin | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make(config?: StructPluginConfigPatch) {
  p = await testStructPlugin({ features: [Selection, Focus, Hover, Sequence], ...(config ? { config } : {}) });
  return p;
}

/** A spec whose one sequence's letters are a source's, at `uri`, shown. */
function sourced(uri: string): Node {
  const b = createSeqSpec({ title: 'sourced' });
  const src = b.data.source('s', { format: 'seq', uri });
  const x = b.data.sequence('x', { alphabet: 'protein', source: src });
  b.views.view('main', (v) => v.section('x', { of: x }, (s) => s.track('l').layer('l', { type: 'letters' })));
  return b.build();
}

const enc = new TextEncoder();
const svsj = (root: Node) => ({ name: 'dropped.svsj', bytes: enc.encode(printJson(root)) });
async function seqx(root: Node, files: Record<string, Uint8Array> = {}) {
  const index = { archive: 'seqx', version: 1, spec: 'spec.json', files: Object.keys(files) };
  const bytes = await zip(SyncRuntimeContext, {
    'index.json': enc.encode(JSON.stringify(index)),
    'spec.json': enc.encode(printJson(root)),
    ...files,
  } as Record<string, Uint8Array<ArrayBuffer>>);
  return { name: 'p.seqx', bytes: new Uint8Array(bytes) };
}

const refused = (q: StructPlugin, host: string) =>
  q.issues.value.some((i) => i.code === 'struct.security.location-refused' && (i.source ?? '').includes(host));
const runtimeOf = (q: StructPlugin) => (q.models.sequence as unknown as { runtime: SequenceRuntime }).runtime;

describe('a SeqViewSpec’s reads', () => {
  it('a dropped `.svsj` reads as its file: a private address is refused, so is a host only the person may read', async () => {
    const q = await make(hosts(false));
    const r = await q.commands.run('data.load-files', { files: [svsj(sourced('http://192.168.1.1/x.seq'))] });
    expect(r.ok).toBe(true);
    await q.settle();
    expect(refused(q, '192.168.1.1')).toBe(true);
    const s = await q.commands.run('data.load-files', { files: [svsj(sourced('https://files.test/x.seq'))] });
    expect(s.ok).toBe(true);
    await q.settle();
    // the person dropped it, but the read is the file's, and the file's grant lacks files.test
    expect(refused(q, 'files.test')).toBe(true);
    expect(runtimeOf(q).document.scope.origin).toBe('file');
  });

  it('a host the file is allowed is read (judged, not refused)', async () => {
    const q = await make(hosts(true));
    await q.commands.run('data.load-files', { files: [svsj(sourced('https://files.test/x.seq'))] });
    await q.settle();
    expect(refused(q, 'files.test')).toBe(false);
  });

  it('a `.seqx` naming a location that is no entry reads nothing outside the archive', async () => {
    const q = await make(hosts(false));
    const r = await q.commands.run('data.load-files', { files: [await seqx(sourced('http://192.168.1.1/x.seq'))] });
    expect(r.ok).toBe(true);
    await q.settle();
    // no read reached the policy (it would refuse the private address): the archive's reader failed it alone
    expect(q.issues.value.some((i) => i.code === 'struct.security.location-refused')).toBe(false);
    expect(runtimeOf(q).document.archive).toBeDefined();
  });
});

describe('where a document reads is in the checkpoint', () => {
  it('an undo brings back the archive the spec before read', async () => {
    const q = await make();
    await q.commands.run('data.load-files', {
      files: [await seqx(sourced('x.seq'), { 'x.seq': enc.encode('>x\nMEEP\n') })],
    });
    const archive = runtimeOf(q).document.archive;
    expect(archive).toBeDefined();
    await q.commands.run('data.load-files', { files: [svsj(sourced('https://files.test/y.seq'))] });
    expect(runtimeOf(q).document.archive).toBeUndefined();
    const undone = await q.commands.run('history.undo', {});
    expect(undone.ok, undone.message).toBe(true);
    expect(runtimeOf(q).document.archive).toBe(archive);
  });

  it('a load failing after it set its reads restores the previous archive', async () => {
    const q = await make();
    await q.commands.run('data.load-files', {
      files: [await seqx(sourced('x.seq'), { 'x.seq': enc.encode('>x\nMEEP\n') })],
    });
    const runtime = runtimeOf(q);
    const archive = runtime.document.archive;
    const load = vi.spyOn(runtime.viewer, 'load').mockRejectedValueOnce(new Error('broke while loading'));
    const r = await q.commands.run('data.load-files', { files: [svsj(sourced('https://files.test/y.seq'))] });
    expect(r.ok).toBe(false);
    expect(load).toHaveBeenCalledTimes(1);
    expect(runtime.document.archive).toBe(archive);
  });
});
