/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The four atoms JSON has no word for (_spec/README.md "Values"): a symbol (a name, not text), a quantity (a number and
// its unit as written), an address (a parsed address carried as a value) and bytes (an opaque payload). Each is a
// frozen object of a private class, so a walker tells one from a record by one `instanceof` (`isAtomObject`), a record
// can never forge one, and no `$` key enters the tree in memory. Trees cross a realm only through a codec:
// `structuredClone` and `postMessage` drop the classes (and interning is per realm).

import type { AddressPattern } from './address.js';

declare const SymBrand: unique symbol;
declare const QuantityBrand: unique symbol;
declare const AddressBrand: unique symbol;
declare const BytesBrand: unique symbol;

/** A name, not text: interned, so `sym('a') === sym('a')`; never equal to the string `'a'`. */
export interface Sym {
  readonly name: string;
  readonly [SymBrand]: true;
}

/** A number and its unit as written (`7.1uM`): `7.1uM` and `0.0071mM` are two quantities, converting is an edit. */
export interface Quantity {
  readonly value: number;
  readonly unit: string;
  readonly [QuantityBrand]: true;
}

/** A parsed address carried as a value: `text` its canonical printing, equal when their texts are. */
export interface AddressAtom {
  readonly text: string;
  readonly pattern: AddressPattern;
  readonly [AddressBrand]: true;
}

/** A byte string, apart from a `uint8` column (a value a row): the tree owns `data` as it owns a column. */
export interface Bytes {
  readonly data: Uint8Array;
  readonly [BytesBrand]: true;
}

/**
 * The brand every copy of this module puts on its atom objects (a registered symbol, the same in every copy and realm):
 * an object carrying it that is not of this copy's classes is refused by the walkers (node.ts), never read as a record.
 * A `structuredClone` drops it with the class (no symbol key, no prototype survives): a cloned tree is plain records.
 */
export const AtomBrand: unique symbol = Symbol.for('molstar.repr.atom') as never;

/** The four classes' base: what every generic walker checks before it reads an object as a record. */
abstract class AtomObject {
  declare readonly [AtomBrand]: true;
}
Object.defineProperty(AtomObject.prototype, AtomBrand, { value: true });

class SymClass extends AtomObject {
  constructor(readonly name: string) {
    super();
    Object.freeze(this);
  }
}

class QuantityClass extends AtomObject {
  constructor(
    readonly value: number,
    readonly unit: string,
  ) {
    super();
    Object.freeze(this);
  }
}

class AddressClass extends AtomObject {
  constructor(
    readonly text: string,
    readonly pattern: AddressPattern,
  ) {
    super();
    Object.freeze(this);
  }

  /** Its canonical text: a ref printed by `String` or a template literal reads as the address (a safety net). */
  toString(): string {
    return this.text;
  }
}

class BytesClass extends AtomObject {
  constructor(readonly data: Uint8Array) {
    super();
    Object.freeze(this);
  }
}

/**
 * A unit as written: a letter, or `/` then a letter (a rate, `/h`), then letters, digits and `^ * . / -` (`um3`, `uM`,
 * `eV`, `kT/nm2`, `Å`, `/s`). What it means is the units hook's (schema `UnitsHook`), never the core's.
 */
export const UnitPattern = /^\/?\p{L}[\p{L}\p{N}^*./-]*$/u;

/** The characters a unit holds after its first letter, letters and digits aside: `^ * . / -`. */
const UnitTail = new Uint8Array(128);
for (const c of '^*./-') UnitTail[c.charCodeAt(0)] = 1;
const Slash = 47;

/** `UnitPattern`, by char codes while the unit is ASCII. */
export function isUnitWord(unit: string): boolean {
  const n = unit.length;
  // a leading `/` (a rate) leaves the first letter at 1
  const first = unit.charCodeAt(0) === Slash ? 1 : 0;
  if (n === first) return false;
  for (let i = first; i < n; i++) {
    const c = unit.charCodeAt(i);
    if (c > 0x7e) return UnitPattern.test(unit);
    const ok =
      (c >= 65 && c <= 90) || (c >= 97 && c <= 122) || (i > first && ((c >= 48 && c <= 57) || UnitTail[c] === 1));
    if (!ok) return false;
  }
  return true;
}

/**
 * Interned symbols, one live object a name in this realm, held weakly: a name no tree holds any more leaves the table
 * when its symbol is collected, so reading untrusted names does not grow it for ever.
 */
const Symbols = new Map<string, WeakRef<SymClass>>();
const Collected = new FinalizationRegistry<string>((name) => {
  // a symbol made again under the name since is live: only a dead entry leaves
  if (!Symbols.get(name)?.deref()) Symbols.delete(name);
});

/** The symbol of a name: interned, so equality is identity. */
export function sym(name: string): Sym {
  if (typeof name !== 'string') throw new Error('A symbol is named by a string');
  let s = Symbols.get(name)?.deref();
  if (!s) {
    s = new SymClass(name);
    Symbols.set(name, new WeakRef(s));
    Collected.register(s, name);
  }
  return s as unknown as Sym;
}

/** How many names the symbol table holds (live or not yet collected): for tests of what interns. */
export function internedSymbolCount(): number {
  return Symbols.size;
}

/** A quantity: a float64 and a unit as written (`UnitPattern`); a unit that is not one is a programmer error. */
export function quantity(value: number, unit: string): Quantity {
  if (typeof value !== 'number') throw new Error('A quantity holds a number');
  if (typeof unit !== 'string' || !isUnitWord(unit)) throw new Error('A quantity unit is not a unit word');
  return new QuantityClass(value, unit) as unknown as Quantity;
}

/** Bytes owning `data` (never copied; the tree does not change it). */
export function bytes(data: Uint8Array): Bytes {
  if (!(data instanceof Uint8Array)) throw new Error('Bytes hold a Uint8Array');
  return new BytesClass(data) as unknown as Bytes;
}

let addressMinted = false;

/**
 * The address atom's constructor, handed out once, to address.ts at its load: it alone makes address atoms, from a
 * checked pattern and its canonical text, so none can be forged with a text and a pattern that disagree.
 */
export function addressAtomMint(): (text: string, pattern: AddressPattern) => AddressAtom {
  if (addressMinted) throw new Error('The address atom constructor is address.ts’s');
  addressMinted = true;
  return (text, pattern) => new AddressClass(text, pattern) as unknown as AddressAtom;
}

export const isSym = (v: unknown): v is Sym => v instanceof SymClass;
export const isQuantity = (v: unknown): v is Quantity => v instanceof QuantityClass;
export const isAddressAtom = (v: unknown): v is AddressAtom => v instanceof AddressClass;
export const isBytes = (v: unknown): v is Bytes => v instanceof BytesClass;

/** Whether a value is one of the four atom objects: the first check of every generic object walker. */
export const isAtomObject = (v: unknown): v is Sym | Quantity | AddressAtom | Bytes => v instanceof AtomObject;
