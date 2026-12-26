/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Crn, mvsj } from '../../../_test/cued-assets.js';
import { Blue, type DocumentPlugin, documentPlugin, Green, part, Red, structure } from './document-kit.js';

// What a person changed of a picture and what the document says of it next (`@molstar/mvs` › load.md §7, Params).

let d: DocumentPlugin;
afterEach(() => d?.p.dispose());
const opacity = (o: number) => ({ kind: 'opacity', params: { opacity: o } });
const doc = (color = 'red', type = 'ball_and_stick', more: object[] = [], params: object = {}) =>
  mvsj(structure(Crn, [part(1, color, type, more, params)]));
const seen = () => {
  const { type, colorTheme } = d.look();
  return [type.params.sizeFactor, type.params.alpha, colorTheme.params.value];
};

describe('a picture a person changed', () => {
  it('its size and opacity stay when the document says another color', async () => {
    d = await documentPlugin();
    await d.say(doc());
    await d.set('type.params.sizeFactor', 0.77);
    await d.set('type.params.alpha', 0.4);
    await d.say(doc('blue'));
    expect(seen()).toEqual([0.77, 0.4, Blue]);
    // and what the document says of them is written
    await d.say(doc('blue', 'ball_and_stick', [opacity(0.6)]));
    expect(seen()).toEqual([0.77, 0.6, Blue]);
    await d.run('history.undo');
    expect(seen()).toEqual([0.77, 0.4, Blue]);
  });

  it('its color stays when the document says another size or opacity', async () => {
    d = await documentPlugin();
    await d.say(doc());
    await d.set('colorTheme.params.value', Green);
    await d.say(doc('red', 'ball_and_stick', [opacity(0.5)]));
    expect(seen().slice(1)).toEqual([0.5, Green]);
    await d.say(doc('red'));
    expect(seen().slice(1)).toEqual([1, Green]);
  });

  it('another type is written whole, the color still the person’s', async () => {
    d = await documentPlugin();
    // (with a `ref`: without, another type is another picture)
    const named = (type: string) => {
      const c = part(1, 'red', type);
      Object.assign(c.children[0], { ref: 'look' });
      return mvsj(structure(Crn, [c]));
    };
    await d.say(named('ball_and_stick'));
    await d.set('type.params.alpha', 0.4);
    await d.set('colorTheme.params.value', Green);
    await d.say(named('spacefill'));
    expect(d.look().type.name).toBe('spacefill');
    expect(seen().slice(1)).toEqual([1, Green]);
  });

  it('it stays with an update in parts, and is made once', async () => {
    d = await documentPlugin();
    await d.say(mvsj(structure(Crn, [part(1), part(2)])));
    await d.set('type.params.alpha', 0.4);
    const { ref } = d.cells('structure-representation-3d')[0].transform;
    let made = 0;
    const sub = d.data.events.object.updated.subscribe((e) => {
      if (e.ref === ref) made++;
    });
    // one part goes and another comes
    await d.say(mvsj(structure(Crn, [part(1, 'blue'), part(3)])));
    sub.unsubscribe();
    expect([made, d.look().type.params.alpha, d.colors()]).toEqual([1, 0.4, [Blue, Red]]);
  });
});

describe('a volume’s surface', () => {
  const Blob = 'https://files.test/volume-blob.ccp4';
  const surface = (level: number, color: string) =>
    mvsj({
      kind: 'download',
      params: { url: Blob },
      children: [
        {
          kind: 'parse',
          params: { format: 'map' },
          children: [
            {
              kind: 'volume',
              params: {},
              children: [
                {
                  kind: 'volume_representation',
                  params: { type: 'isosurface', relative_isovalue: level },
                  children: [{ kind: 'color', params: { color } }],
                },
              ],
            },
          ],
        },
      ],
    });
  it('keeps a person’s level until the document says another', async () => {
    d = await documentPlugin();
    const cell = () => d.cells('volume-representation-3d')[0].transform;
    const now = () => {
      const { type, colorTheme } = cell().params as ReturnType<DocumentPlugin['look']>;
      return [(type.params.isoValue as { relativeValue: number }).relativeValue, colorTheme.params.value];
    };
    await d.say(surface(1, 'red'));
    const params = { kind: 'relative', relativeValue: 2.5 };
    await d.run('state.update', { ref: cell().ref, path: 'type.params.isoValue', params });
    await d.say(surface(1, 'blue'));
    expect(now()).toEqual([2.5, Blue]);
    await d.say(surface(1.5, 'blue'));
    expect(now()).toEqual([1.5, Blue]);
  });
});
