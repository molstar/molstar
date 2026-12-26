# Bond orders

`@molstar/bond-orders-extension`: double, triple and aromatic bonds perceived from the 3D coordinates where the file
does not state them, as a bond provider (`packages/model/_spec/unit.md`, the bond provider).

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

```ts
import { BondOrders } from '@molstar/bond-orders-extension';

// the entry in an engine part's registry, e.g. an extension of the default Struct* plugin
const BondOrdersPart: StructExtension = { id: 'bond-orders', title: 'Bond orders', engine: { registry: [BondOrders] } };
const spec = DefaultStructPluginSpec();
const withBondOrders = { ...spec, extensions: [...(spec.extensions ?? []), BondOrdersPart] };
```

A structure then offers "Bond order perception" in its `bonds` param (Struct\*: the `structure.set-bonds` command), with
two modes:

- `auto` (default): the single bonds whose order the file does not give, in residues other than the canonical ones (a
  file with a bond table, such as SDF or MOL2, is left as it is);
- `forceCompute`: every covalent bond of every residue, stated orders included.

A running viewer: [`examples/bond-providers`](../../../examples/bond-providers/README.md), beside other providers.
Design and decisions: [\_spec](_spec/README.md); open items: [TODO](TODO.md).
