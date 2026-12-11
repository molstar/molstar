## Bond providers

- `@molstar/bond-orders-extension`: bond-order perception from 3D coordinates (Sayle 2001, Labute 2005, Zhang 2012) as
  a bond provider, `'bond-order-perception'` with modes `auto` (orders the file does not state, outside canonical
  residues) and `forceCompute` (every bond); `BondOrders` is its registry entry. `examples/bond-providers` offers
  it beside the other providers
- `@molstar/model`: `computeResidueRings(unit, start, end, bonds?)`, the rings of one residue as `computeRings` gives
  them, for a bond provider that needs a few residues' rings, not the whole unit's
- `@molstar/bond-orders-extension`: improve bond-order perception. On the CCD benchmark (connectivity from the CCD, H
  stripped), passes went from 47,726 to 49,192 of 50,810 on ideal coordinates.
  - linear (sp) atoms: fix context where sp is bonded to sp2 (e.g. cumulenes).
  - aromatic rings: kekulization follows Huckel atoms typings; better handling of fused candidate rings; fix distorted angle for S or Se in aromatic rings was considered as sp3.
  - functional groups: added patterns for the S=O of a sulfur with three substituents (sulfoxides,
  sulfinic acids); skip assigning double bonds for guanidinium on a candidate aromatic ring (leave optimization with the kekulization pass)
  - benchmark: remove "known" categories for better aggregates measures
