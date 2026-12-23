/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { Crop } from '@molstar/ui/components/crop/crop';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { FormGroup, Row } from '@molstar/ui/components/field/row';
import { Slider } from '@molstar/ui/components/field/slider';
import { type Album, Papers, type Photo } from './album.js';

// Parts of the page's own, composed of the library's: written with its JSX (the first line), shown by `UiPart`.

const Size = { width: 960, height: 640 };

/** The photo, made up from its name: two ridges under a sun. */
function picture(photo: Photo | undefined): string {
  const n = [...(photo?.id ?? '')].reduce((sum, c) => (sum * 31 + c.charCodeAt(0)) % 997, 7);
  const ridge = (y: number, by: number) => `M0 ${y} Q240 ${y - by} 480 ${y} T960 ${y - by / 2} V640 H0Z`;
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="960" height="640"><path fill="hsl(${n % 360} 45% 78%)" d="M0 0H960V640H0Z"/><circle cx="${120 + (n % 700)}" cy="150" r="50" fill="#fbe08a"/><path fill="#6a8d73" d="${ridge(400, n % 200)}"/><path fill="#39554a" d="${ridge(500, 160 - (n % 140))}"/></svg>`;
  return `data:image/svg+xml,${encodeURIComponent(svg)}`;
}

/** The last photo picked, with its crop. */
export function Cropped({ album }: { album: Album }) {
  const shown = derive(album.chosen, (c) => c.at(-1));
  return (
    <Crop
      value={derive(shown, (p) => p?.crop)}
      onChange={(crop) => album.change({ crop })}
      gesture={album.gesture('Crop')}
      size={Size}
      minSide={40}
      ready={derive(shown, (p) => !!p)}
    >
      <img
        alt={derive(shown, (p) => p?.id ?? 'No photo')}
        src={derive(shown, picture)}
        style={derive(shown, (p) => `display: block; width: 100%; filter: brightness(${p?.light ?? 100}%)`)}
      />
    </Crop>
  );
}

/** The fields of the photos picked: one that differs among them says so, and a change is for all. */
export function Fields({ album }: { album: Album }) {
  const of = <K extends 'light' | 'paper'>(key: K) => ({
    value: derive(album.chosen, (c) => c[0]?.[key]),
    several: derive(album.chosen, (c) => c.some((p) => p[key] !== c[0][key])),
  });
  const none = derive(album.chosen, (c) => !c.length);
  return (
    <FormGroup>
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
