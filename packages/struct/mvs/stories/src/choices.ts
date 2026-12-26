/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the page decides for its readers, each in this one place: to have it the other way, change it here.

export interface Choices {
  /**
   * The scene behind a story that names no background: `white`, what its author saw (MolViewSpec's default), in the dark
   * theme too; or the `page`'s own color.
   */
  readonly background: 'white' | 'page';
  /** The pictures a text names: `shown` as the read policy allows, or a `link` each, nothing asked for. */
  readonly pictures: 'shown' | 'link';
  /** The steps go round: Next at the last is the first. Off: they end there. */
  readonly wrap: boolean;
}

export const DefaultChoices: Choices = {
  background: 'white',
  pictures: 'shown',
  wrap: false,
};
