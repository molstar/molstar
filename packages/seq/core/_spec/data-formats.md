# @molstar/seq-core: data formats

Part of the specification indexed in [README.md](README.md).

This file continues "Data", which begins in [data.md](data.md).

### BED family

`runtimes/bed.ts` (`@molstar/seq-core/runtimes/bed`, opt in: `BedRuntime`, `bedRuntime(over)`, `BedOptions`,
`DefaultBedOptions`, `BedpeSource`, `PairsAnswer`, `BedIssues`, `BedFormats`): a format runtime of `bed`, `bedgraph`,
`bedpe` and `chrom-sizes` over the internals above; `bed-parse.ts` (the one line parser), `bed-pairs.ts` (BEDPE's
index), `bed-read.ts` (what whole and region reads share), and two chunks loaded on first use: `bed-indexed.ts` (by
region, the first indexed source) and `bed-bedpe.ts` (the first BEDPE). Why lazy: a host reading BED files whole loads
neither io's tabix nor the pairs index.

- **Conventions fixed** (EC-195): base 0, ends exclusive; a source's `base` or `ends` is not read, said once
  (`seq.source.bed.transform`, info). `track`, `browser` and `#` lines are read past; a line without a tab is split on
  spaces (said once, `.whitespace`). Bytes to text by magic (plain, gzip, BGZF), U+FFFD said once (`.encoding`).
- **Whole or by region**: `bed` and `bedgraph` with an `index` (a `.tbi` or `.csi` the source names, never `<uri>.tbi`:
  EC-186) read by region through `openIndexedLines` at the levels its index's bytes allow (Genome runtimes' internals,
  Levels): above level 1 a BED's tile is a `density` of its items (BED12's blocks one item, by its extent), a bedGraph's
  `bins` (`binsIn`: the tile's intervals painted into segments, a later over an earlier, each added to its bins whole:
  `binValues` over the values without a value a position), the tile's items when asked (`items`); a tile's `readCost` is
  its `regionBytes` from the position before its start (the read's). Without one they are read whole within `limits`.
  One parser either way, so a region read equals the whole read clipped at every level (the property tests). Read whole,
  a BED's items are served at level 1 and at the level whose one tile holds its longest system (`wholeLevel`, the inline
  rule), so a navigator reads a chromosome's bands in one tile. A region's line issues are not said (no place in an
  answer); the whole read says them. io meets a line where it overlaps, so a region is asked of io from the position
  before its start: an item of no length at the region's start (which the parser keeps, at its start) is read by region
  as whole.
- **BED** (BED3 to BED12): the first data line's column count is the file's `N` (by region: `IndexedLines.head`).
  Columns past the third by BED's names: the fourth, BED's name, is the items' `label` (what a ranges layer labels by,
  so a spec maps nothing) and their identity; `score` float32, `strand` the role (and a field `strand`, int8, so a
  layer's data filter and a theme read it: `(item :strand -1)`), `thick_start`, `thick_end` int32, `item_rgb`, then
  `col<k>` categories past twelve. A source's `fields` names a column by its 0-based number or BED name
  (`{ stain: '4' }`, EC-190), `name` and `strand` the roles, `types` its type; a column a mapping reads is not read
  under BED's name, and **BED's names stop at the first mapped column** (a `bed N+M` file): the unmapped columns past it
  are `col<k>`, so narrowPeak's (`bed 6+4`) columns 8 and 9 are never `item_rgb` and `block_count`; a mapping naming no
  column, a position or one past the first line's is refused (`seq.source.bed.field`, error). **BED12's blocks are
  pieces** (a row a block, the item's extent in `itemStart`, `itemEnd`), by UCSC's rule: counts equal to `block_count`,
  each a position long at least, the first from the item's start, the last to its end, sorted and apart, else the line
  left out. A line's blocks past the rows left are refused from its `block_count` before its lists are split (a 16 MiB
  line of `0,` blocks makes no row). **Identity** (EC-196): `id` is `name@start-end` (the name BED's fourth column,
  empty when absent or `.`), `#2`, `#3` on a later identical key in read order (identical lines meet the same regions,
  so the suffix is stable by region). A line whose positions are not whole numbers to 2^31 − 1, or whose end is before
  its start, is left out (`.line`, warning); a cell its field cannot hold is missing (`.cells`, info); every cause one
  issue with its count and first ten places (EC-86).
- **bedGraph**: `chrom start end value` as `values` a position from the region's start to the last position an interval
  there covers (NaN between, a later interval over an earlier); coarse levels the store's summaries.
- **BEDPE** (EC-206, EC-208): read whole (an `index` said, `.index`, and not read), its rows (each end's system as
  uint8, uint16 or int32 by the systems' count, positions int32, strands int8, name, fields) **indexed by both ends**:
  two `Int32Array` orders, each by system (a counting sort) then start (float64 keys `start × 2^21 + row`, sorted
  natively; a comparison sort past 2^21 rows). `pairs(system, start, end)` gives every row with an end meeting the
  region once (a row found from its second end is skipped when its first end met it too), in file order, as a
  `PairsList` (`id` the name, `.` none; `row`; a mapped field named `type`, a category, its `type`: the pairs' kind a
  layer's filter and colour read, as a held table's `type` column). Coverage: the systems, each serving **`pairs`**
  (RR's shape: a region's read gives the same list, the items at any level when asked), at levels of factor 16 up to the
  one whose tile holds the longest end's system (`wholeLevel`); a coarser level is the **pairs level** made per tile
  from the held rows (`binPairs` of the pairs with an end's first position in the tile: each bin pair meeting the tile
  whole, so a reader deduping bins by key reads the whole file's bins). Why the runtime's levels and not the store's
  summaries: a BEDPE names no lengths, and the summaries' pairs pyramid needs them; a host adapter is not needed. Held
  bytes (`summaryBytes`, counted by the store: the source is not wrapped, having levels) against `maxPairsBytes`, which
  is region-reads' `summaries.maxBytes` (`SummariesMaxBytes`, 16 MiB: 600,000 six-column rows; the bound the pairs
  summaries share, the store's setting once RG lands it, the runtime's option until then), checked from the line count
  before a row is parsed and exactly after; past it `seq.source.too_large`, hinting pairix or a levelled pairs format.
- **chrom.sizes** (EC-188): `name length` lines, a coverage of systems and lengths, no shapes; a length past 2^31 − 1
  refused by name (`seq.source.too_large`), a name again left out (the names seen a set: one pass, a million lines under
  1.5 s).
- **Bounds**: a whole read's bytes after inflating (`limits.maxBytes`) and lines (`limits.maxRows`) before the lines are
  spanned; a BED's pieces (BED12's blocks counted each) and a region's lines and rows within `limits.maxRows`; a
  bedGraph answer's positions too; io's tabix bounds by region (`BedOptions.tabix`).
- **Configuration**:

  | Item            | Default              | Why the default; the alternatives                                             |
  | --------------- | -------------------- | ----------------------------------------------------------------------------- |
  | `maxPairsBytes` | 16 MiB               | region-reads' `summaries.maxBytes` (`SummariesMaxBytes`): a BEDPE's held rows |
  | `maxLevel`      | 4,096                | the coarsest level listed by region (4 Mb tiles); 1, 16, 256                  |
  | `tileBins`      | 1,024                | the store's `tileBins`: a level's tile is `level × tileBins` positions        |
  | `tabix`         | `DefaultTabixLimits` | io's bounds of a read by region (`maxRegionBytes`, `maxLineBytes`, …); any    |

- **Tests**: the source suite on generated files (plain, gzip, BGZF; whole and by region, with and without range reads)
  and on the recorded real slice (UCSC hg38 `cytoBandIdeo.txt.gz`, examples' `fixtures/genomes/`); a region read equal
  to the whole read clipped over generated files and random regions; fuzzed and truncated files (whole and by region)
  without a throw; BED12 pieces, `fields` by number, identities, chrom.sizes, BEDPE from either end once and its byte
  bound; at every level (`bed-levels.test.ts`) items tiles, densities and a bedGraph's bins equal to the whole read
  clipped, a tile's read cost the index's, `maxLevel`; BEDPE's `pairs` through the source suite at every level, its
  tiles' bin pairs deduped equal to the items binned whole; its synthetic twin is `delayedRuntime(BedRuntime)`.
- **Performance**: 600,000 BEDPE rows indexed by both ends under 300 ms (heavy, `itWithin`; about 100 ms measured),
  12,000 in the quick lane; a chrom.sizes of 1,000,000 lines under 1.5 s (heavy), 20,000 quick. Size: its own row under
  30 kB (20.0 kB minified), its lazy chunks (io's BGZF reader on a gzip file's magic, by region with io's tabix, and
  BEDPE: 27.2 kB together) loaded on first use; in no viewer bundle.

### GFF3 and GTF

`runtimes/gff.ts` (`@molstar/seq-core/runtimes/gff`, opt in: `GffRuntime`, `gffRuntime(over)`, `GffOptions`,
`DefaultGffOptions`, `GffFeatures`, `GffFormats`, `assembleTranscripts`, `Assembly`, `GffItem`, `AssembleOptions`,
`DefaultTranscriptTypes`, `PieceTypes`, `parseGff`, `GffRow`, `GffFormat`, `GffIssues`, `GtfIssues`): `gff3` and `gtf`
read whole, or by region with a tabix `index`; `gff-parse.ts` (the one line parser), `gff-assemble.ts` (the hierarchy),
`gff-read.ts` (the label rule, the name index, the items a `features` mode serves and their fields; items by sequence
and their answers `internal/items.ts`), and `gff-indexed.ts` loaded when the first indexed source opens (io's tabix in
it). `gff3` stays the records preset's (flat) unless a host composes this runtime with `withAdapter` (one adapter a
format). Why opt in: the default viewer is at its size bound.

- **Conventions fixed** (EC-195): base 1, ends inclusive, converted at the edge; `base` or `ends` not read, said once
  (`seq.source.gff.transform`). Bytes to text by magic (plain, gzip, BGZF) within `limits.maxBytes`; `#` lines read
  past; `##sequence-region` a system's length (EC-188); everything after `##FASTA` ignored, its characters counted
  (`.fasta`, info). An `index` with no `uri` (inline text) is said (`.index`) and the text read whole.
- **Lines**: nine tab-separated columns, else left out (`.line`, warning, with its number; GTF's `seq.source.gtf.line`),
  as are positions not whole numbers from 1 to 2^31 − 1 and an end before its start. GFF3's attributes `key=value;`,
  percent-decoded (the multi-valued `Parent`, `Alias`, `Dbxref`, `Ontology_term` split on `,` before decoding: `%2C` is
  part of a value; walked, never split whole, as are a line's tabs, counted before it is split); GTF's `key "value";`
  (unquoted numbers too, a `;` inside quotes kept, a key repeated joined by `,`: GENCODE's `tag`). At most 256
  attributes a row (`MaxAttributes`), the rest dropped (`.attributes`). Identity and parents by the format: GFF3's `ID`,
  `Parent`; GTF's `gene_id` (a gene line's id, a transcript line's parent), `transcript_id` (a transcript line's id, the
  other lines' parent).
- **The hierarchy** (`assembleTranscripts(rows, { transcriptTypes })`, pure, tested alone; EC-227): rows sharing an `ID`
  are one feature. A feature is a **transcript** when its type is one of `transcriptTypes` (`DefaultTranscriptTypes`:
  the SO types Ensembl, GENCODE, NCBI and Prokka write; any `*_transcript` too), a row a **piece** when its type is one
  of `PieceTypes` (`exon`, `CDS`, the UTRs, GTF's codons), a **gene** when a transcript names it as parent. A piece
  whose parent is of another type (a prokaryote's gene → CDS) makes the parent a transcript, counted by type (`.type`,
  info: add it to `transcriptTypes`). A piece naming several parents is a piece of each. A gene of a transcript is never
  made a transcript by a piece naming it directly (the mRNA keeps its gene; the piece is a feature of its own). A
  `Parent` cycle or a chain deeper than 16 (`MaxDepth`, found by an explicit stack: a chain of any length never
  overflows the call stack) leaves those rows items of their own (`.parent`, warning), as does a parent no line has in
  GFF3; in GTF a transcript or gene with no line is made from its rows (its extent their hull: exact read whole; with an
  `index`, `seq.source.gtf.extent` warns that by region it would be partial). A child outside its parent's extent is
  said (`.extent`). A transcript's pieces are its exons, else its CDS and UTRs merged; `thick_start`, `thick_end` the
  hull of its CDS and codons (GTF writes the stop codon after the CDS); `cds_phase` its first CDS's phase in its
  direction; its extent its own line's. A gene's item merges its transcripts' pieces and thick parts. Every other
  feature an item by `ID` (its rows its pieces), else the line alone (`type:start-end`, `#2` on a repeat).
- **`features`** (a source param): `transcripts` (absent: the transcripts and the other features), `genes` (one model a
  gene: a gene's item and the transcripts without a gene, no other feature) or `rows` (the file's lines, rows sharing an
  `ID` one item). A `region`, `chromosome` or `supercontig` feature from a sequence's first position to its length
  describes the sequence (its length when no directive says it), never an item (`.region`, info): Ensembl writes one a
  chromosome.
- **Tables**: `ranges` lists at level 1 and at the level whose one tile holds the longest system (`wholeLevel`). Each
  row a piece with its item's `id`, `strand` (and a field `strand`), `itemStart`, `itemEnd`, and fields `label` (`Name`,
  GTF's `transcript_name` or `gene_name`, else the id), `type`, `gene`, `gene_name`, `canonical` (`MANE Select` for the
  tag `MANE_Select`, else `Canonical` for `Ensembl_canonical`; null otherwise and for a gene: the data says it, nothing
  is guessed), `thick_start`, `thick_end` (float64, NaN none), `cds_phase` (int8, −1 none), then the attributes as
  categories in order of first use, at most 256 names (`ID` and `Parent` not fields); `rows` has `source`, `score`
  (float32) and `phase` (int8) instead of the gene's. A region meeting an item with no piece in it (inside an intron)
  gives one **span row** (`start = end` at the region's clipped start of the item, with its extent: EC-229). Pieces and
  items are found by a region from an index by start of the short ones (a binary search, then what is near) and a list
  of the long ones (past 64 times the median span, at least 4,096), so one chromosome-long feature never makes every
  read scan the sequence.
- **By region** (a bgzipped, sorted file with a tabix `index`, never `<uri>.tbi`: EC-186): the header's directives at
  open (`##sequence-region` lengths), the levels its index's bytes allow (Genome runtimes' internals, Levels), a tile's
  `readCost` its `regionBytes`. **A tile's lines are assembled alone, by type**, as the whole file's are: a transcript's
  line spans its children, so every tile meeting a transcript holds its line and its gene's, and a tile inside an intron
  gives its span row (EC-229). What an item is besides its pieces (its CDS hull, its first CDS's phase, a gene's merged
  transcripts, a prokaryote's gene made a transcript by its CDS) needs every child, so a tile is assembled from **the
  hull of the lines meeting it** (a second read when they reach past the tile, a line describing its sequence not
  counted), then cut to the tile (`rowsIn`): every tiling equals the whole read clipped (EC-227). The coverage's fields
  are the fixed ones; a tile's attributes are those of its items, in order of first use there. Above level 1 a `density`
  of the tile's items, each by its extent (its introns too). No name index by region (`findNames` is a whole read's).
  Partial by region, as the whole read says of GTF 2.2: an item made only from rows sharing an `ID` (no line spans it),
  whose extent is the hull of the rows a tile read; the hull read costs more than `readCost` says where an item reaches
  far past its tile (a gene of 2 Mb read for a 1 kb tile).
- **Names** (EC-228): a map from each lowercased value of GFF3's `Name`, `ID`, `Alias` or GTF's `gene_name`, `gene_id`,
  `transcript_name`, `transcript_id` to its items (genes, transcripts and features, whatever `features` serves), built
  once at open; `findNames` gives the exact names, then by prefix from the sorted names, each item once a field; a hit's
  `id` is the item's only when `features` serves it (else its range addresses it); `Coverage.names` the fields. GTF's
  `gene_name` and `gene_id` are a gene's names, not its transcripts' (GTF writes them on every line); a hit's label by
  the items' label rule.
- **Bounds**: bytes after inflating (`limits.maxBytes`), data lines (`limits.maxRows`, counted as they are read,
  `seq.source.too_large`), attributes a row and attribute names (256), the chain's depth (16), a region's rows.
- **Configuration**:

  | Item              | Default                  | Why the default; the alternatives                                      |
  | ----------------- | ------------------------ | ---------------------------------------------------------------------- |
  | `transcriptTypes` | `DefaultTranscriptTypes` | a line's role by its type, so a tile reads as the whole file; any list |
  | `features`        | `transcripts`            | a source param: a gene model (EC-227); `genes`, `rows`                 |
  | `maxLevel`        | 4,096                    | the coarsest level listed by region (4 Mb tiles); 1, 16, 256           |
  | `tileBins`        | 1,024                    | the store's `tileBins`: a level's tile is `level × tileBins` positions |
  | `tabix`           | `DefaultTabixLimits`     | io's bounds of a read by region (`maxRegionBytes`, …); any             |

- **Tests**: the source suite on generated GFF3 and GTF (plain, gzip, BGZF; every `features`) and on the recorded real
  slices (TP53's region of Ensembl GRCh38 release 116's GFF3 and GENCODE v50's GTF, examples' `fixtures/genomes/`);
  `assembleTranscripts` alone (three levels, a shared exon, CDS only, GTF with and without transcript lines, a cycle, a
  chain past 16, a prokaryote's gene, a type outside the list, attributes past 256); span rows; lengths; the name index;
  fuzzed and truncated files without a throw. By region (`gff-region.test.ts`): the source suite at every level, every
  tiling of generated GFF3 and GTF equal to the whole read clipped at every level and in every `features` mode (EC-227),
  a tile inside an intron with the transcript's span row, thick part and phase (EC-229). Its synthetic twin is
  `delayedRuntime(GffRuntime)`.
- **Performance**: 100,000 GFF3 lines assembled under 500 ms (heavy, `itWithin`), 10,000 in the quick lane;
  `features: rows` of 40,000 lines of one `ID` under 500 ms, 2,000 region reads beside a chromosome-long feature under
  200 ms, 50 lines of a million tabs refused under 200 ms (heavy). Size: its own row under 30 kB (23.8 kB minified), its
  lazy chunks (io's BGZF reader on a gzip file's magic, by region with io's tabix, 24.3 kB together) loaded on first
  use; in no viewer bundle.

### VCF

`runtimes/vcf.ts` (`@molstar/seq-core/runtimes/vcf`, opt in: `VcfRuntime`, `vcfRuntime(over)`, `VcfOptions`,
`DefaultVcfOptions`, `VcfFormats`, `readVcfHeader`, `VcfHeader`, `VcfHeaderLimits`, `DefaultVcfHeaderLimits`,
`VcfHeaderResult`, `VcfDeclaration`, `VcfContig`, `VcfType`, `VcfIssues`, `MissingInt`, `VcfCategories` (the `category`
field's values, a palette's), `VcfSource`: an opened source with its `header`, what a host shows of the file): **sites
and genotypes**, `vcf` read whole or by region at the levels its index's bytes allow over the internals above;
`vcf-header.ts` (the header), `vcf-parse.ts` (the one line parser and rows), `vcf-answer.ts` (a region's answer),
`vcf-samples.ts` (the samples held and the matrix's channels, at open), `vcf-read.ts` (what whole and region reads
share), and two chunks loaded on first use: `vcf-indexed.ts` (the first indexed source; io's tabix in it) and
`vcf-genotypes.ts` (the matrix's reader, the first matrix request).

- **Conventions fixed** (EC-195): base 1 (`POS − 1`), an extent by the index's rule; a source's `base` or `ends` is not
  read, said once (`seq.source.vcf.transform`, info). Bytes to text by magic (plain, gzip, BGZF) within
  `limits.maxBytes`.
- **Header** (`readVcfHeader(text, limits)`, pure, a host may call it on a file's head): `##fileformat`, `##contig`
  (names and lengths: a system's length, EC-188; one past 2^31 − 1 refused by name, `seq.source.too_large`, the others
  read), `##INFO` and `##FORMAT` (`ID`, `Number`, `Type`, `Description`; quoted values unescaped; the first of an `ID`
  kept; one without `ID` or with a `Type` VCF has not counted, `.header`, info), the sample names of the `#CHROM` line.
  A header without `#CHROM`, past `maxHeaderBytes`, or with more than `maxSamples` names (counted from its tabs before
  they are split) is `malformed`. Read whole: the `#` lines at the top; by region: io's header lines.
- **A row an ALT allele** (EC-196), every allele of a line with **the line's extent by the index's rule** (htslib's
  `tbx_parse1`, io's `readRegion`): `POS − 1` to `INFO/END` when INFO starts with `END=` or holds `;END=` with a number
  past `POS − 1` (whatever the alleles: an SNV's too), else `POS − 1 + len(REF)`; the anchor base kept. A long deletion
  is one item across the SNVs it covers (EC-222, sites). **`id`** `pos:ref>alt` (POS as written), an allele past 32
  characters `<length>:<FNV-1a hex>` (core's `hashFnv32a` over its bytes), `@<end>` after it when `END=` sets the extent
  past REF's (two records differing only in `END` are two items, neither id depending on whether a region reads the
  other), `#2`, `#3` … on a later identical key in file order (a duplicated record: one `POS` and one extent, so read
  together and the suffix stable by region). ALT `.`, `*`, `<NON_REF>` and `<*>` are no item (`.allele`, info). A record
  with more ALT alleles than `maxAlleles` is left out (`.alleles`, warning), counted from its commas before it is split.
- **Fields**: `label` and `name` the VCF `ID` (`.` none; `label` is what a ranges layer labels by), `ref`, `alt`, `qual`
  (float32, `.` NaN; a decimal float as VCF writes one, `Inf` and `NaN` too: never `` as 0 or `0x10` as 16, as every
  `Float` cell), `filter` (category), `category` (`SNV`, `MNV`, `insertion`, `deletion`, `indel`, `structural` for
  `<…>`, `breakend` for `]`, `[` and single breakends): the fixed fields, `VcfFixedFieldNames` in the protocol (a
  describer tells INFO from them without the reader); then **INFO keys typed by the header**: `Integer` int32 and
  `Float` float32 when one value an allele (`Number=1`, or `A` split by allele), `Flag` a category (`true`), every other
  a category (`Number=R` the reference's and the allele's values, `r,a`; other numbers their text). A missing int32 is
  `MissingInt` (−2^31, BCF's missing integer: int32 has no NaN). The keys the source's `fields` (a field's name to its
  INFO key, EC-190) or `types` name first, then the header's order, at most `maxInfoFields`, the rest said once with
  their count (`.info`); a key `fields` or `types` names that the header does not declare read as text; a key in a line
  the header does not declare said once (`.info`, the keys its places); a key named as a fixed field said once and not
  read (`.cell`); a cell its type cannot hold missing (`.cell`).
- **Lines**: eight tab-separated columns at least (the samples' bytes never decoded), a `POS` a whole number to 2^31 −
  1, a `REF`, an end to 2^31 − 1, else left out (`.line`, warning, with its line number). **A line costs its own
  length**: its tab searches stay in it, an INFO field's `=` is looked for in that field, a `Number=A` or `R` value is
  split once a line (a file of lines without tabs, or a line of a hundred thousand flags, is read in linear time). A row
  starting past its contig's length is left out, one running past it clipped, both counted in one issue (`.range`,
  EC-51). UTF-8, U+FFFD said once (`.encoding`).
- **Whole or by region**: with an `index` (the source names it, never `<uri>.tbi`: EC-186) read by region through
  `openIndexedLines` at **the levels its index's bytes allow** (Genome runtimes' internals, Levels): above level 1 a
  request is answered as a `density` of its tile's alleles, each counted once in every bin its extent touches (counted,
  never estimated), or as the tile's items when it asks them (`items`); `readCost` is the tile's `regionBytes`, so the
  store's `maxBytesPerLayer` bounds a view (ClinVar at the fit, about 138 MB over its 4 Mb tiles, is "zoom in", nothing
  read). Without an index read whole within `limits` and served at level 1 and at the level whose one tile holds its
  longest system (`wholeLevel`, a list at both). One parser either way, so a region read equals the whole read clipped
  at every level (the property test). The systems are the header's contigs, then those the file (or the index) names; a
  contig with no line serves empty answers. A region's line issues are not said (no place in an answer); the whole read
  says them. Rows are answered in order of start, then of the file; found by `intervalIndex`. **A source is one file**
  (with its index): a set published a file a chromosome (1000 Genomes, gnomAD) is a source a file, each naming the
  systems it holds. Why: a `uri` template by system waits for a view that asks for it.
- **The matrix** (EC-220 to EC-222): a source whose file has samples serves a `matrix` on each system beside its
  `ranges`: items the ALT alleles of the region (the sites' rows, their ids) × states the samples held
  (`ShapeInfo.states`: the header's order, narrowed by the source's `samples`; names the file lacks, or `samples` on a
  file without any, said once: `.samples`, info). `codes` the allele's **genotype class** in `GT`, whatever the ploidy
  (and `calls`, `callTexts` the call each cell was written as, `0|1`, `1/2`, `1`, `./.`, up to 255 distinct of 16 bytes,
  for the card: a class counts one allele's copies, the call says what the sample has): `0` no copy, `1` some but not
  every copy (`0/1`, `1/2` for either allele), `2` every copy (`1/1`, a haploid `1`), `3` partly called (a `.` beside
  called alleles), `255` uncalled (`.`, `./.`, no `GT`, a column the line lacks). Why classes and not a count: a haploid
  `1` and a heterozygote's `1` are different genotypes a theme must not paint alike. `value` float32 by
  `RegionRequest.field`: `GT` the allele's copies among the called (NaN uncalled), or a numeric FORMAT key of `Number=1`
  or `A` (the allele's), the coverage's `fields`; NaN missing. A long deletion is one item across the SNVs it covers
  (EC-222). **Genotypes are read only for a `matrix` request**, only for the samples held, from the lines' bytes the
  read already holds (each row keeps its line's span and its allele's number), each line once. Above level 1 (not as
  items) a `summary` counted from the tile's items, each in every bin its extent touches (as a density): codes as each
  bin's majority class (0 to 3, ties to the lower) and its share of the called (0 to 255; 255 and 0 where none is
  called), values as `mean`, `min`, `max`, `count` (NaN not counted). A matrix's bytes (its items' cells and a summary's
  counts) are counted before it is allocated, within `maxMatrixBytes` (region-reads' `maxTileBytes`), else `too-large`.
- **Bounds**: a whole read's bytes (`limits.maxBytes`) and lines (`limits.maxRows`) before the lines are spanned; its
  alleles (`limits.maxRows`); a region's lines and alleles within `limits.maxRows`; one line `maxLineBytes`; io's tabix
  bounds by region (`VcfOptions.tabix`; its `maxLineBytes` and `maxHeaderBytes` the runtime's own); a matrix within
  `maxMatrixBytes`.
- **Configuration** (`vcfRuntime(over)`; `VcfRuntime` is `vcfRuntime()`):

  | Item             | Default              | Why the default; the alternatives                                                                 |
  | ---------------- | -------------------- | ------------------------------------------------------------------------------------------------- |
  | `maxLineBytes`   | 16 MiB               | a line of 100,000 samples at about 160 bytes each (`GT:AD:DP:GQ:PL` of a multi-allelic site); any |
  | `maxHeaderBytes` | 16 MiB               | gnomAD's header is a few hundred kB; any                                                          |
  | `maxInfoFields`  | 256                  | bounded columns (gnomAD v4 declares about 900): the source's `fields`, `types` first; any         |
  | `maxSamples`     | 100,000              | a biobank's `#CHROM` line within `maxLineBytes`; any                                              |
  | `maxAlleles`     | 256                  | bounded rows a record; past it the record is left out (said); any                                 |
  | `maxLevel`       | 4,096                | the coarsest level listed by region (4 Mb tiles: a chromosome in a few dozen); 1, 16, 256         |
  | `tileBins`       | 1,024                | the store's `tileBins`: a level's tile is `level × tileBins` positions; the store's when changed  |
  | `maxMatrixBytes` | 16 MiB               | region-reads' `maxTileBytes`: a matrix answer's cells and counts; any                             |
  | `tabix`          | `DefaultTabixLimits` | io's other bounds of a read by region (`maxRegionBytes`, `maxInflatedBytes`, …); any              |

- **Tests**: the source suite on generated files (plain, gzip, BGZF; whole and by region, with and without range reads)
  and on the recorded real slice (TP53's region of NCBI ClinVar's GRCh38 `clinvar_20240107.vcf.gz`, examples'
  `fixtures/genomes/`); a region read equal to the whole read clipped over generated files and random regions, and a
  tiling deduped by id equal to the whole read; each line's extent equal to io's; ids of duplicates and long SVs,
  categories, multi-allelic lines, INFO's types and `Number`s; the header; fuzzed and truncated files (whole and by
  region) without a throw; each bound. Levels (`vcf-levels.test.ts`): listed from a dense and a sparse generated index
  as io's `regionBytes` allows them; a tile's read cost the index's; items tiles and densities at every level equal to
  the whole read clipped; the source suite at every level, ranges and the matrix; the matrix against a reference reading
  of the text (classes, `GT`, `DS`, `GQ`), `samples`, `maxMatrixBytes`, a long deletion (EC-222) and the summaries. The
  recorded ClinVar index at the fit: past `maxBytesPerLayer`, refused, nothing read (EC-171). Its synthetic twin is
  `delayedRuntime(VcfRuntime)`.
- **Performance**: a region of 10,000 records decoded under 100 ms, sites (heavy, `itWithin`; about 30 ms measured), and
  with 100 samples' genotypes (the matrix's codes) under 200 ms (heavy), 1,000 of each in the quick lane; ClinVar's
  levels at open about 80 ms (every tile of each level from its index); 40,000 lines without tabs under 500 ms and a
  line of 100,000 flags under 200 ms (heavy), the bytes and characters their searches scan counted in the quick lane.
  Size: its own row under 30 kB (22.3 kB minified), its lazy chunks (io's BGZF reader on a gzip file's magic, by region
  with io's tabix, and the matrix's reader: 25.9 kB together) loaded on first use; in no viewer bundle.

### GenBank

`runtimes/genbank.ts` (`@molstar/seq-core/runtimes/genbank`, opt in: `GenbankRuntime`, `genbankRuntime(over)`,
`GenbankOptions`, `DefaultGenbankOptions`, `GenbankFormats`, `GenbankSource` (an opened source with its `records`: name,
accession, DEFINITION, organism, DBLINK's links, molecule, length, topology, features; what a host shows of the file),
`GenbankRecordInfo`, `GenbankItem`, `parseGenbank`, `GenbankRecord`, `GenbankFeature`, `GenbankFile`, `GenbankLimits`,
`parseLocation`, `Location`, `MaxDepth`, `GenbankIssues`): `genbank` read whole; `genbank-parse.ts` (the records),
`genbank-location.ts` (the location grammar), the items and their answers `internal/items.ts` (shared with GFF).

- **Conventions fixed** (EC-195): base 1, ends inclusive, converted at the edge; `base` or `ends` not read, said once
  (`.transform`). Bytes to text by magic (plain, gzip, BGZF) within `limits.maxBytes`.
- **Records**: `LOCUS` … `//`, each a system: LOCUS's name (a repeated name's record not read, `.record`), its
  `ACCESSION.VERSION` (VERSION's, else ACCESSION's first) an alias where it names no other record, `circular` a cyclic
  system, the molecule its alphabet (`aa` protein, a type with `RNA` rna, else dna), its length ORIGIN's letters'
  (digits and whitespace dropped, case kept as read) and LOCUS's without an ORIGIN (ranges only); letters that disagree
  with LOCUS: the letters win (`.length`, warning). DEFINITION (its continuation lines) and SOURCE's ORGANISM are the
  record's (`GenbankSource.records`: the protocol's `SystemInfo` has no description). **DBLINK** is the record's too
  (`GenbankRecord.dblink`, `GenbankRecordInfo.dblink`: a database's name to its values, `Assembly: GCF_000027325.1`
  naming the genome assembly a chromosome's reference is): a line `Name: a, b` its values split at commas, a line with
  no `Name:` more values of the last name; a first line with no name, a line past `maxQualifierBytes` or a name past
  `maxQualifiers` names is left out (`.header`). REFERENCE, COMMENT, KEYWORDS and every other header field skipped, one
  issue with its count (`.header`, info). Lines before the first `LOCUS` and between records are read past. A record of
  a CONTIG, WGS, WGS_SCAFLD, TSA or TLS assembly of other records is not read (`.record`, warning).
- **Refused, the file** (`seq.source.malformed`): no `LOCUS` line; no complete record; a protein record's letters
  outside the language's protein letters (`[A-Za-z*-]`). The last record cut short (no `//` at the end of the file) is
  left out and said (`.record`), the records before it kept. A line from the first column ends a feature table, so a
  quote never closed never takes the rest of the file.
- **Features as ranges**: a feature a line indented less than 21 columns (its key, then its location), its qualifiers
  `/name=value` or `/name` (the value `true`), a quoted value over lines joined by a space, `""` a quote; a line inside
  quotes is its text whatever it starts with, but a line at the key's indent (under 21) with a key and a location's
  start: the quote was left open, closed there with the text it has (`.feature`, warning, the qualifier's line), the
  line a feature of its own (never swallowed up to the next qualifier's quote); a quote open at the table's end is
  closed so too. Each feature an item: `category` its key, `label` `/label`, else `/gene`, else `/locus_tag`, else the
  key; every other qualifier a category field by its name in order of first use, at most 256 names (`.names`; a
  qualifier named as a fixed field is that field's), a name repeated in a feature joined by `; ` (its values each its
  name in the index); **a `/translation`** is no qualifier and no field (a protein's letters are no category; a genome's
  would be a column of hundreds of kB): the parse keeps its letters on the feature (`GenbankFeature.translation`,
  whitespace dropped, not counted against `maxQualifiers`), for a host reading the records; one past
  `maxQualifierBytes`, one not of the protein letters (`[A-Za-z*-]`) or a second one on a feature is left out, its
  feature kept (`.translation`, warning); `partial_start`, `partial_end` (int8, 1 for a `<` or `>` anywhere in the
  location); `strand` from `complement` (all pieces −1, none 1, mixed 0; a protein's 0). **Identity** (EC-196):
  `<key>@<first>-<last>`, the hull from 1, ends inclusive (an origin join's last past the length, as GFF3 writes it),
  `#2`, `#3` on a repeat in file order. Pieces, their item's extent on every row and span rows as GFF3's
  (`internal/items.ts`).
- **Locations** (`parseLocation(text, length, circular, maxPieces)`, whitespace dropped, one pass, never a throw):
  `a..b`, a single base `a`, `a.b` read as its hull (`.approximate`, info), `<` and `>` partial ends, `complement(…)`,
  `join(…)`, `order(…)` nested as INSDC writes them (`complement(join(…))`, `join(complement(…),…)`), at most 16
  operators deep (`MaxDepth`; a 17th refused) and `maxLocationPieces` pieces, its text at most 64 characters a piece
  before it is held. Pieces sorted, overlapping or touching ones one. **A join over a circular record's origin**
  (`join(2600..2686,1..120)`, either strand's form): read in the numbering's direction, the pieces after a step back a
  lap on, so the item is one piece `[2599, 2806)` past the length, which the row reader wraps (the cyclic system's wrap,
  Records); more than one lap, or an end past 2^31 − 1, is refused. On a linear record the same text is two pieces where
  they are. Only a `join` wraps: INSDC's `order(…)` says nothing of its pieces' order, so its pieces are where they are
  on a circular record too (`order(50..60,10..20)` two pieces). **Refused per feature, never the file** (`.location`,
  warning, its reason and line): a remote reference (`J00194.1:100..202`), a site `a^b`, a position past the record's
  length (EC-51: never clipped into a wrong place), an end before its start, nested too deep, too many pieces, malformed
  text (`gap(…)` too).
- **Tables**: `letters` (level 1 only) and `ranges` lists at level 1 and at the level whose one tile holds the longest
  record (`wholeLevel`; a coarse tile is its ranges alone).
- **Names** (EC-228): `findNames` over `/label`, `/gene`, `/locus_tag` (a hit the item's `id` and extent) and the
  records' LOCUS names and accessions (`locus`, `accession`: the whole sequence, no `id`), a map built once at open,
  exact names first, then by prefix; `Coverage.names` those five fields.
- **Bounds**: bytes (`limits.maxBytes`), features (`limits.maxRows`), records (`maxRecords`), a record's letters (2^31 −
  1): the file refused (`seq.source.too_large`); a feature's qualifiers (`maxQualifiers`), a qualifier's text
  (`maxQualifierBytes`, a repeated name's together, a DEFINITION's too: it stops growing there), a location's pieces
  (`maxLocationPieces`) and nesting (16): the feature left out, said. Each counted before what it bounds is held; every
  search stays in its line (counted in the quick lane).
- **Configuration** (`genbankRuntime(over)`; `GenbankRuntime` is `genbankRuntime()`):

  | Item                | Default | Why the default; the alternatives                                       |
  | ------------------- | ------- | ----------------------------------------------------------------------- |
  | `maxRecords`        | 1,000   | a file of a genome's chromosomes and plasmids, a batch of clones; any   |
  | `maxQualifiers`     | 256     | GFF's attributes a row; NCBI writes a few tens at most; any             |
  | `maxQualifierBytes` | 64 KiB  | the longest `/note`, `/product` or `/translation` (titin's 34,350); any |
  | `maxLocationPieces` | 10,000  | a gene of thousands of exons (titin's 363); any                         |

- **Tests**: the location grammar (every form, nesting, partial ends, the origin join on both strands, each refusal);
  records (letters, alphabets, aliases, several records, a repeated name, no ORIGIN, a CONTIG); features (ids, labels,
  qualifiers, strand, pieces); the name index; the examples' generated plasmid record
  (`fixtures/plasmid/ pUC19c-rotated.gb`); fuzzed and truncated files without a throw (EC-40, EC-92); each bound; the
  searches counted; the real record L09137.2 as NCBI GenBank serves it (`fixtures/plasmid/L09137.2.gb`: one cyclic
  record SYNPUC19CV, its accession an alias, its letters the recorded FASTA's, its one `source` feature, found by name).
  The generated record holds the GFF3's sites as `protein_bind` and wraps its qualifiers at spaces (read back
  unchanged). Its synthetic twin is `delayedRuntime(GenbankRuntime)`.
- **Performance**: 10,000 features opened under 100 ms (heavy, `itWithin`), 1,000 in the quick lane; 50 lines of a
  million spaces in a quote never closed under 200 ms (heavy). Size: its own row under 30 kB (22.4 kB minified, io's
  BGZF reader loaded on a gzip file's magic); in no viewer bundle.

### mmCIF

`runtimes/mmcif.ts` (`@molstar/seq-core/runtimes/mmcif`, opt in: `MmcifRuntime`, `mmcifRuntime`, `openMmcif`,
`MmcifIssues`): a format runtime (`mmcif`) of a structure's nodes and its units' values.

- **One converter**: the file is read whole (gzipped or not, by its magic; `DecompressionStream`, bounded by
  `limits.maxBytes` before and after inflating), parsed by `@molstar/io`'s text CIF parser (an allowlisted entry; the
  lint's restricted imports), its categories read by field name into a `StructureDescription`
  (`runtimes/mmcif-description.ts`), and that into nodes by `structureNodes` (Seq io), never a converter of its own. Why
  no mmCIF schema: its size; the description names the few fields read. Why the parser and the reading by dynamic
  import: a viewer that lists the runtime and opens no mmCIF source pays its own code only. BinaryCIF is not read (its
  decoder's size).
- **What is read**: entities (`entity`, `entity_poly`'s type and `pdbx_seq_one_letter_code_can`); components a position
  (`entity_poly_seq`, `pdbx_entity_branch_list` by `num`, `pdbx_entity_nonpoly`; a water one `HOH` a water of its
  longest unit); identifiers (a non-polymer's `ccd`, a branch's `wurcs` and `linucs` from
  `pdbx_entity_branch_descriptor`, `prd` from `pdbx_molecule`); units (`struct_asym`, or the assembly asked from
  `pdbx_struct_assembly_gen`, each chain under each operator, named as Mol\*'s instance ids: `ASM-1`, `ASM-X0-5`);
  residues a unit from `atom_site`'s first model (a polymer's by `label_seq_id`, a branch's by `auth_seq_id` through
  `pdbx_branch_scheme`'s `pdb_seq_num`, a water's in order), so `observed` is what was modeled and the `auth` numbering
  `auth_seq_id` and `pdbx_PDB_ins_code`; links from `struct_conn` (`covale`: `covalent`, or `glycosidic` with a
  glycosylation role; `disulf`, `metalc`) within one copy, and each branch's `pdbx_entity_branch_link` its molecule's
  `links` (`entityLinks`, once an entity, not once a unit); compounds of the entities read from `chem_comp`, a parent
  from `mon_nstd_parent_comp_id` else `pdbx_struct_mod_residue`; a molecule's atoms from its first unit (natural order
  of `label_asym_id`).
- **Left out, said once** (`seq.io.mmcif.*`): an atom name's second `label_alt_id` (the first read; the others dropped:
  a position is one atom), a `struct_conn` row with an end on a symmetry mate or on no unit read (a water when waters
  are not read). A polymer's backbone `covale` (a modified residue to its neighbor) is the chain, not a link, and a
  branch's own `struct_conn` rows are its list's; neither is said. An assembly the file lacks refuses the source
  (`seq.io.mmcif.assembly`); bytes past the bound are `seq.source.unreadable`, text that does not parse
  `seq.source.malformed`. Hydrogens are `structureNodes`' to refuse (EC-64).
- **Values by `field`**: per residue, over its heavy atoms read: `b_factor` (`B_iso_or_equiv`'s mean), `occupancy` (the
  mean), and `plddt` from ModelCIF's `ma_qa_metric_local` when a metric of type `pLDDT` is there; the default field the
  first of `plddt`, `b_factor`. Level 1 only; a unit, level or field it lacks is `not-served`.
- **Configuration**: `mmcifRuntime(options)` (`MmcifRuntime` is `mmcifRuntime()`); a source's own `assembly` param wins
  over the runtime's:

  | Item       | Default             | Why the default; the alternatives                                                           |
  | ---------- | ------------------- | ------------------------------------------------------------------------------------------- |
  | `assembly` | the deposited model | what the entry is; an assembly id of `pdbx_struct_assembly_gen`                             |
  | `water`    | `false`             | waters say nothing on an axis; `true`                                                       |
  | `name`     | `description`       | the entity's own words (`pdbx_description`); `composition` for a branch (`NAG2 BMA`)        |
  | `limits`   | `structureNodes`'   | the description's bounds (Seq io); an assembly's units are made up to `maxUnits`, then said |

- **Tests**: the conformance suite on PDB entries recorded by hand (`examples/scripts/record-structures.ts`, CC0: 1EHZ
  quick, 1FIN, 4HHB and 3SGJ medium), each against the counts recorded from its file and counted again from its
  categories by the parser alone, and valid by the language; a small hand-written file for what no entry has (a polymer
  without canonical letters, an altloc, a hydrogen, two operators, waters, pLDDT, the answers and refusals).
- **Size**: its own row (the runtime and Seq io's converter, 19 kB) under 30 kB; the chunk on first open (the parser and
  the reading of categories) apart, with every import it brings past the default viewer's: 90 kB, half of it
  `@molstar/core`'s linear algebra, which `data/db`'s `Column` (the parser's fields) imports for its tensor schema.

### Archives

`data/archive.ts` (`readArchive`, `writeArchive`, `archiveReader`): a spec with its data files and an index as one zip,
over the assets port, with `@molstar/core/util/zip` (never a private zip). Not a port of its own: functions over
`AssetReader`.

- **Layout**: `index.json` (`{ archive: 'seqx', version: 1, spec, files }`), the spec's entry (`spec.json`, the JSON
  codec's text written with `SeqLanguage`: refs and declared columns plain; the reader normalizes it, so they come back
  typed) and the files the index lists, by the path the spec's sources name them under. An entry the index does not list
  is never inflated. Why: the index is what the writer meant, so a reader never trusts the archive's own listing for
  what is data.
- **Written**: each `uri` and `index` of a `source` is read through the given reader (its policy decides what may be
  read), once a location, and saved under its own path when that is a path under the root, else `data/<n>-<name>`; the
  written spec names the entries. `keep(uri)` leaves a location its host's runtime serves (`generated:`) as written and
  unread. A file that cannot be read, or a bound, stops the write with issues and no bytes: an archive that lacks a file
  its spec names is not the view saved. Why: a partial archive opens to a broken view with no sign of it. Stored, not
  deflated: `.msgpack`, `.gz`, `.bgz`, `.zip`, `.bw`, `.bigwig`, images.
- **Read**: never throws on bytes (`seq.archive.*` issues: `unreadable`, `bounds`, `name`, `index`, `spec`, `data`); a
  spec the reader opens is as written, not yet checked against the language (`checkSeqSpec` is the viewer's). The reader
  serves the files by name (`archiveReader`; `./` dropped; a location not an entry is `ArchiveEntryMissing`, so an
  archive's spec reads nothing of the network or the disk). Why: the archive is the only place its view reads from.
- **Bounds** (EC-91, core's `ArchiveLimits`, `@molstar/core/data/archive`, `util/_spec/assets.md` §12; a host raises
  them for a trusted archive): the archive's size, entries, names, declared sizes and ratios are core's, read from the
  central directory before anything is inflated, so a bomb is refused by its declared sizes; this format adds the spec
  within `SpecBounds.maxBytes` and its checks. Why: the declared sizes are what allocates.
- **Configuration** (core's `ArchiveLimits`, passed to `readArchive` and `writeArchive`; `DefaultArchiveLimits`; the
  host's, never the archive's):

  | Key             | Default | Whose                                       | Bounds                                         |
  | --------------- | ------- | ------------------------------------------- | ---------------------------------------------- |
  | `maxEntries`    | 1,000   | the host's (EC-91)                          | entries, directories included                  |
  | `maxBytes`      | 256 MB  | the host's                                  | the archive's bytes, and the entries' together |
  | `maxEntryBytes` | 64 MB   | `OpenLimits.maxBytes` (a file parsed whole) | one entry's expanded size                      |
  | `maxRatio`      | 200     | the host's                                  | expanded over compressed, over `ratioFloor`    |
  | `ratioFloor`    | 64 KB   | the host's                                  | an entry this small is not held to the ratio   |
  | `maxNameLength` | 256     | the host's                                  | an entry's name, characters                    |

  The spec's bounds are the host's `SpecBounds` (`specBounds`, `DefaultSpecBounds`). The writer keeps to the same
  bounds, storing an entry that would pass the ratio compressed (a megabyte of `N`) as it is, and refuses the write for
  any other bound with the reader's issue: what is written opens. Why: a saved view that cannot be opened is lost.

- **Names**: two central entries of one name are refused (the end record's count is not the listing's); a path under the
  root only: no empty name, control character, backslash, drive, absolute path, empty, `.` or `..` segment; two entries
  that differ in case or normalization only are refused as one name (a reader on a case-folding disk would write one
  over the other). A trailing `/` is a directory.
- **Known limits**: a runtime that reads files its source does not name (a profile in a `value`) is not saved by the
  writer; two central entries of one name keep the last (core's `unzip` returns a map).
