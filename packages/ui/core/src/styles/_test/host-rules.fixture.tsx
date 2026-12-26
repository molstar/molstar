/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `host-rules.browser.ts` builds and loads in Chromium: controls of the UI's in a page, beside the page's own.

import { State } from '@molstar/core/reactive';
import { ColorButton } from '../../components/swatches/color-button.js';
import { Slider } from '../../components/field/slider.js';
import { Switch } from '../../components/switch/switch.js';
import { Select } from '../../components/select/select.js';
import { FormGroup, Row } from '../../components/field/row.js';
import { mountUi } from '../../elements/mount.js';

const level = new State(1.5);
const none = () => {};
const root = document.body.appendChild(document.createElement('div'));
// (its place and size are the page's)
root.style.cssText = 'width: 300px; margin: 0; padding: 0';
mountUi(root, () => (
  <div id="ui">
    <Slider
      value={level}
      onChange={(v) => v !== undefined && level.set(v)}
      min={0}
      max={5}
      step={0.1}
      aria-label="Level"
    />
    <ColorButton label="Color" value={new State(0x336699)} onChange={none} />
    <Switch on={new State(true)} onChange={none} aria-label="Shown" />
    <Select aria-label="Style" options={[['a', 'Cartoon']]} value="a" onChange={none} />
    <FormGroup>
      <Row head="Opacity">
        <Slider value={level} onChange={none} min={0} max={5} step={0.1} aria-label="Opacity" />
      </Row>
    </FormGroup>
    <button id="own" type="button">
      The page’s
    </button>
    <div id="own-card" class="mine">
      <ColorButton class="mine" label="One class" value={new State(0x336699)} onChange={none} />
      <ColorButton class="mine" label="In its place" value={new State(0x336699)} onChange={none} />
    </div>
  </div>
));

const fixture = {
  /** What each of the UI's elements is drawn as: all of its computed style but its own variables. */
  drawn: () =>
    [...document.querySelectorAll('#ui :is(button, input, svg, label, div, span):not(#own, #own-card)')].map((el) => {
      const style = getComputedStyle(el);
      return [...style].filter((p) => !p.startsWith('--')).map((p) => `${p}:${style.getPropertyValue(p)}`);
    }),
  style: (selector: string, property: string) =>
    getComputedStyle(document.querySelector(selector)!).getPropertyValue(property),
};
export type HostRulesPage = typeof fixture;
(window as unknown as { hostRules: HostRulesPage }).hostRules = fixture;
