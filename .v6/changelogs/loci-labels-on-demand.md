## Plugin: highlight labels on demand

- `LociLabelManager` labels highlights only for a consumer. While `behaviors.labels.highlight` has an observer, each
  highlight is labelled and sent as before; with none, its value is one reused object whose non-enumerable `labels` are
  the current highlights' labels, made when read. A provider's throw at such a read is reported as an unhandled rxjs
  error. Hover moves without a label consumer no longer run the label providers (Struct\*'s hover with a focus:
  6,152 → 940 B a move).
