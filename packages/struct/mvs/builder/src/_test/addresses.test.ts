/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { documentAddresses, soundsOf, textAddresses } from '../addresses.js';
import { MVSData, type Snapshot } from '../mvs-data.js';

const snapshot = (description: string, o: { key?: string; format?: 'plaintext'; custom?: object } = {}) => {
  const builder = MVSData.createBuilder();
  const { root } = builder.getState();
  return {
    root: { ...root, ...(o.custom ? { custom: o.custom } : {}) },
    metadata: { description, ...(o.key ? { key: o.key } : {}), ...(o.format ? { description_format: o.format } : {}) },
  } as Snapshot;
};
const story = (...snapshots: Snapshot[]) => MVSData.createMultistate(snapshots);
const of = (text: string) => documentAddresses(story(snapshot(text))).map(({ address, by }) => `${by} ${address}`);

it('what a text or a command names, for a scene that is no document', () => {
  expect(textAddresses('![a](https://a.org/a.png) [play](!play-audio=https://a.org/b.mp3) `![c](c.png)`')).toEqual([
    { address: 'https://a.org/a.png', by: 'picture' },
    { address: 'https://a.org/b.mp3', by: 'sound' },
  ]);
  expect(soundsOf(new Map([['play-audio', 'a.mp3']])).filter(Boolean)).toEqual(['a.mp3']);
});

describe('documentAddresses', () => {
  it('the nodes of a scene, each address once', () => {
    const builder = MVSData.createBuilder();
    for (const url of ['https://a.org/1.cif', './2.cif', 'https://a.org/1.cif'])
      builder
        .download({ url })
        .parse({ format: 'mmcif' })
        .modelStructure()
        .componentFromUri({ uri: 'x.json', format: 'json', schema: 'all_atomic' });
    builder.canvas({
      background_color: 'white',
      custom: { molstar_postprocessing: { background: { params: { source: { name: 'url', params: 'sky.png' } } } } },
    });
    expect(documentAddresses(builder.getState())).toEqual(
      ['https://a.org/1.cif', 'x.json', './2.cif', 'sky.png'].map((address) => ({ address, by: 'node' })),
    );
  });

  it('the pictures and sounds of its texts, not its links, its code or its commands', () => {
    expect(of('![A [b](x.png) ![](https://a.org/p_(1).png) [![c](d.svg)](https://a.org)')).toEqual([
      'picture x.png',
      'picture https://a.org/p_(1).png',
      'picture d.svg',
    ]);
    expect(
      of('[page](https://a.org/x.png) `![no](code.png)` ![swatch](!color=red) [go](#two) ![a] (b.png) ![](data:x)'),
    ).toEqual([]);
    expect(of('[Play](!play-audio=https%3A%2F%2Fa.org%2F1.mp3) [[Or]](!highlight-refs=a&toggle-audio=2.mp3)')).toEqual([
      'sound https://a.org/1.mp3',
      'sound 2.mp3',
    ]);
    expect(
      of(`[whole](!${encodeURIComponent('play-audio=3.mp3')}) [c](!cmd=audio.play&src=4.mp3) [d](!cmd=x&src=5)`),
    ).toEqual(['sound 3.mp3', 'sound 4.mp3']);
    expect(documentAddresses(story(snapshot('![a](b.png)', { format: 'plaintext' })))).toEqual([]);
  });

  it('the commands that a snapshot runs as it loads; the step that names each first', () => {
    const custom = { molstar_on_load_markdown_commands: { 'play-audio': 'a.mp3' } };
    expect(documentAddresses(story(snapshot('![](p.png)'), snapshot('![](p.png)', { key: 'two', custom })))).toEqual([
      { address: 'p.png', by: 'picture', step: 1 },
      { address: 'a.mp3', by: 'sound', step: 'two' },
    ]);
  });

  it('a text made to be slow is read in one pass', () => {
    for (const part of ['![', '](', '](((((', '`', '![a](']) expect(of(part.repeat(50_000))).toEqual([]);
  });
});
