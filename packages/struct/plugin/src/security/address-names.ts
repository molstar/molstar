/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names of the addresses of one plugin (`_spec/loading.md`, An address in words).

import { hashString } from '@molstar/core/data/util';
import { locationName } from '@molstar/core/util/location-name';

/** A parameter's name that says it is a key: `token`, `X-Amz-Signature`, `access_key`, `sig`. */
export const KeyName =
  /token|signature|secret|passw|credential|session|jwt|key$|(?:^|[-_.])(?:sig|auth|authorization|pwd|pass|sid)$/i;

/** One a signed address has beside its key: another at each signing. */
const Signing = /^x-(?:amz|goog)-|^(?:expires|se|st)$/i;

/** What an address asks for: signed again, it is the same file. */
const fileOf = (address: string) =>
  address
    .replace(/#.*$/, '')
    .replace(/\/\/[^/?]*@/, '//')
    .replace(/([?&])([\w.-]+)=[^&]*/g, (all, at, name) => (KeyName.test(name) || Signing.test(name) ? at : all));

/** How many names are remembered: the oldest goes. */
const MaxNames = 1000;

/** An address's name, one of its own: where another of the plugin's has the same, numbered (`get?… (2)`). */
export class AddressNames {
  /** The files of a name, by hash: no address is held for its name. */
  readonly #files = new Map<string, number[]>();

  of(address: string): string {
    const name = locationName(address);
    if (/^\s*(?:data|blob):/i.test(address)) return name;
    let files = this.#files.get(name);
    if (!files) {
      this.#files.set(name, (files = []));
      if (this.#files.size > MaxNames) this.#files.delete(this.#files.keys().next().value!);
    }
    const file = hashString(fileOf(address));
    let at = files.indexOf(file);
    if (at < 0) at = files.push(file) - 1;
    return at ? `${name} (${at + 1})` : name;
  }
}
