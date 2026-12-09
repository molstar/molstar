# Range validators: a range reader says which revision of the asset it reads

## Intent

A range reader (`openRanges`, `AssetRangeReader`) reads an asset by page and refuses with `AssetRangeError` when its
size or validator changes between its own pages; the validator itself stays inside. A consumer that pins what it read
(an index read once, a cache keyed by the asset) and re-opens the asset later can compare only the size, so a file
replaced by one of the same size reads as the same. Once built, a reader gives the validators of the revision it reads,
and a consumer compares them across opens (R19).

## Precedents

- HTTP's validators (RFC 9110, section 8.8): a strong `ETag` names the bytes, a weak one (`W/`) names an equivalent
  representation, `Last-Modified` a time to the second; taken as they stand, each exposed as the server sent it.
- The reader's own comparison between pages (the assets spec's Range reads): taken, unchanged; a change during one reader's life stays a
  refusal, never a second validator.

## Decision

### V1 The reader's validators

- **`AssetRangeReader.validators`**: `{ readonly etag?: string; readonly lastModified?: string }`, read once at open
  from the first response and constant for the reader's life (a change between pages is refused, as now), each field
  the header's text as sent (`etag` keeps a weak `W/` prefix, so the consumer sees what the server claims); a field the
  source does not give, or a cross-origin server does not expose, is absent. Why the text as sent: comparison across
  opens is the consumer's, and only the server's own spelling compares exactly.
- **Files**: a `File` gives `lastModified` (its `lastModified` milliseconds as an HTTP date); a `Blob` with no name
  gives none; a Node `file://` URL gives its `stat` modification time as an HTTP date; no `etag` for a file. Why an HTTP
  date: one spelling for one field whatever the source.
- **A server that ignores `Range`** (a 200): the validators of that response. **A manager without `openRange`** (the
  whole-asset fallback): none, since `resolve` keeps no headers; the consumer then compares the size alone, as before.
- **Same-asset readers share a store**: they give the same validators (the store's, read at its first page).

## Rejected alternatives

- **An `expect` option refusing at open when the validators differ**: a second place the comparison's rule lives
  (strong only? weak too? `Last-Modified` when an `ETag` is absent?); the consumer's rule differs by use. Rejected: the
  reader gives the facts, the consumer decides.
- **One `validator` (the compared one, a strong `ETag` else `Last-Modified`)**: loses a weak tag the consumer may
  accept and a `Last-Modified` beside a strong tag. Rejected.
- **`If-Range` / `If-Match` on later pages**: not CORS-safelisted (a preflight a page), and RFC 9110 forbids `If-Range`
  with a weak validator (the assets spec's Range reads). Rejected, as there.

## Consequences

- `util/assets-range.ts`: the field on `AssetRangeReader`; `util/internal/range-pages.ts`: the store keeps both
  headers of the first response (it reads them already) and a file's time; the whole-asset fallback gives `{}`.
- A custom manager's `openRange` implementing the interface gains a field: a type change for implementers (core
  `util`, unreleased v6 API: no break entry unless the authors say).
- Tests: a fake fetch giving each header, both, neither, a weak tag, a 200, a cross-origin response hiding them;
  `File`, `Blob`, Node `file://`; two readers of one key; the conformance suite's range reads check the field.
- The spec: `util/_spec/assets.md`, Range reads, one bullet.

## Self-check

- Claim: a consumer that stores `validators` and the size at one open, and compares them at the next, detects a
  replaced asset whenever the source gives a validator.
- Negated: a file replaced by one of the same size and time to the second reads as the same; a server exposing no
  validator is compared by size alone. Both are the source's limits, stated in the spec.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| V1 the reader's validators | util-assets › 10. Range reads | VALIDATORS |
