/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { FormGroup, Row } from '@molstar/ui/components/field/row';
import { Slider } from '@molstar/ui/components/field/slider';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Album, Papers } from './album.js';

// A part of the page's own, composed of the library's: written with its JSX (the first line), shown by `UiPart`.

/** The fields of the photos picked: one that differs among them says so, and a change is for all. */
export function Fields({ album }: { album: Album }) {
  const of = <K extends 'light' | 'paper'>(key: K) => ({
    value: derive(album.chosen, (c) => c[0]?.[key]),
    several: derive(album.chosen, (c) => c.some((p) => p[key] !== c[0][key])),
  });
  const one = derive(album.chosen, (c) => (c.length === 1 ? c[0] : undefined));
  const none = derive(album.chosen, (c) => !c.length);
  return (
    <FormGroup>
      <Row head="Title">
        <TextInput
          size="sm"
          value={derive(one, (p) => p?.title ?? '')}
          placeholder={derive(one, (p) => (p ? p.id : 'Pick one photo'))}
          onInput={(title) => album.change({ title })}
          gesture={album.gesture('Title')}
          disabled={derive(one, (p) => !p)}
          aria-label="Title"
        />
      </Row>
      <Row head="Light">
        <Slider
          {...of('light')}
          onChange={(light) => album.change({ light })}
          gesture={album.gesture('Light')}
          min={50}
          max={150}
          unit="%"
          disabled={none}
          aria-label="Light"
        />
      </Row>
      <ChoiceRow
        {...of('paper')}
        label="Paper"
        options={Papers}
        onChange={(paper) => album.step('Set the paper', { paper })}
        disabled={none}
      />
    </FormGroup>
  );
}
