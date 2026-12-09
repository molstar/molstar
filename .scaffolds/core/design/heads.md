# Heads: a kind's namespace is a dotted name, and a closed list of operator words are kinds of data forms

## Intent

A node's kind is the word every spelling opens it with, every reader checks and every language types. Two kinds of
words a language writes are refused today:

- **A hierarchical namespace.** A language whose extensions are named by paths (an organisation, then a project, then
  a module) names its kinds `a.b:c`. `KindPattern` takes one word before the `:`, so the readers refuse such a kind and
  the printers throw. A language's id may already be dotted (`IdPattern` takes `.`), so a kind in the language's own
  namespace can be unwritable.
- **An operator as a value's head.** A language whose values include expressions (a predicate held in a param, a
  computed value, an edge, a repetition) writes `(> (value x) 60)`, `(* 2 r)`, `(-> a b)`, `(? x)`. `repr` reads the six
  comparisons as heads inside an address only, and nothing else: an expression held as a value is refused in the tree,
  and arithmetic is refused inside an address too.

Once built, any language names its kinds in a dotted namespace, and holds expressions with operator heads as data
forms, in the tree as inside an address, in every spelling, with no language needed to read or print them (R12, R13).

## Precedents

- Java packages, XML namespace URIs, Clojure's namespaced symbols (`a.b/c`): taken, a dotted path before one
  separator, compared whole; not taken, a hierarchy `repr` reads (an import, a parent namespace's rights): whole-name
  comparison is all the tree needs.
- Lisps' symbols `+`, `-`, `*`, `/`, `->`: taken, an operator is a symbol at a form's head, read with no table; not
  taken, an open set of punctuation symbols: a closed list keeps every reader's lexical rules fixed.
- `repr`'s own address forms (`(> (prop b-factor) 60)`): taken, operator heads are data forms read with no language;
  extended from the six comparisons to the closed list, and from addresses to the tree.

## Decision

### H1 A dotted namespace

```ts
// @molstar/core/repr/tree
export const KindPattern: RegExp;   // ^(ns:)?word$, ns = word('.'word)*, word = [a-z][a-z0-9_-]*
export function kindNamespace(kind: string): string | undefined;  // `a.b` of `a.b:c`
```

- **The grammar**: `kind = [namespace ":"] word`, `namespace = word ("." word)*`, `word = [a-z][a-z0-9_-]*`. One `:`;
  the local name stays one word (no `.`). Why: the namespace is where a kind comes from, the word what it is; a dot in
  the word would make `a.b:c.d` read two ways.
- **Namespaces compare whole.** A kind is the language's own when its namespace is absent or equals the language's id
  (as today); any other namespace is foreign (an extension's), `a.b` and `a.b.c` alike. Why: a hierarchy's meaning (who
  may extend whom) is the language's; the tree needs only "mine or not".
- **Everywhere a kind's word is read**: node kinds in every codec, address forms' heads, remark types, a language's
  kind names, a param key's namespace (`foreignKey`), `extensionParam` values. One pattern, so no reader takes what
  another refuses.
- **Keys stay ids.** A namespaced param key is written quoted in the S-expression (`:"a.b:key"`), as a one-word one
  is; the bare keyword spelling is not widened. Why: the keyword reader's rules are the atoms', and a quoted key reads
  in every spelling today.

### H2 Operator kinds

```ts
// @molstar/core/repr/tree
export const OperatorKinds: ReadonlySet<string>;  // the closed list below
export function isOperatorKind(kind: string): boolean;
```

- **The closed list**: comparisons `=`, `!=`, `<`, `<=`, `>`, `>=`; arithmetic `+`, `-`, `*`, `/`; an arrow `->`; a
  mark `?`. What each means is the language's that reads it (a grammar reads `*`, `+`, `?` as repetition, a query as
  arithmetic and an optional value; a dataflow `->` as an edge, a logic as implication). Why closed: every reader and
  printer knows the list with no language, so a text reads alike with and without its language; a word, open-ended,
  is a kind already. A symbol joins only by a design.
- **A node whose kind is an operator is a data form**: no id, no children; positional values (`args`) and params as
  any data form's. Every reader reads the positional values after an operator head with no language (as an address's
  forms are read), every printer prints it as a declared data form's. An operator node with an id or children is
  `repr.tree.node.shape` in every reader, and `assertPrintable` throws. Why: an operator heads an expression, a value;
  an addressable node has a name and a place, which an expression never needs.
- **Where it sits**: wherever a data form may (a param, a list item, a record field, another form's args, a slot,
  custom data), in the tree and inside an address, nested to `MaxDepth`.
- **A language declares the operators it reads** as kinds with a `data` spec (`checkLanguage`: an operator kind
  without `data`, or with `ids` other than forbidden, is `repr.schema.language.name`); with a language, an undeclared
  operator is `repr.schema.kind.unknown`, as an undeclared word is. An operator has no namespace.
- **Hash and identity**: a kind is hashed as its text, so a tree with no dotted namespace and no operator node keeps
  its hash (the pinned test stands); no hash version.

## Rejected alternatives

- **An open set of punctuation heads** (any run of `+-*/<>=!?&|^%~`): every reader's word rule would depend on it, and
  a third language's `|>` would be read by a reader that never agreed to it. Rejected: the list is closed and grows by
  a design.
- **Operators spelled as words** (`add`, `lt`): no core change, but every expression in every document pays for it,
  and an address's comparisons already read as operators. Rejected.
- **A namespace hierarchy in `repr`** (a kind of `a.b.c` the language `a.b`'s): one language's policy. Rejected:
  compared whole.
- **Operators on addressable nodes**: an expression with an id would be patched by address and reached by refs; no
  case asks, and it would make an operator's place meaning. Rejected.

## Consequences

- `tree/node.ts` (`KindPattern`, `kindNamespace`, `assertPrintable`), `tree/address.ts` (`OperatorKinds`, the form
  head), every codec's kind check, the S-expression reader (operator heads as data forms) and printer,
  `schema/check.ts` (operator kinds need `data`), `schema/checker.ts` (`foreignKey`, extension kinds), the patch
  work's node check: each reads the one pattern and the one set.
- The codec conformance suite gains a dotted-namespace kind, a dotted extension param key, and operator nodes (each
  operator, nested, in a param, a list, args, custom data, a slot); the address suite gains every operator inside a
  form and a dotted head; the patch suite a `set` of a param holding an operator form and its inverse.
- Composers reading `KindPattern` (Struct\*'s plugin's kind lists) take the wider pattern with no change; a search
  finds every site.
- Lexical: `-1`, `-0.5` stay numbers, `/` and `/a` addresses where an atom is read; at a form's head the token is the
  kind. The S-expression reader already reads `+ - * / -> ?` as words.

## Tensions

- **Closed list against a third language's operator** (`%`, `^`, `|>`): settled, the list grows by a design; a word
  kind (`mod`) serves meanwhile.
- **Whole-name namespaces against a language's hierarchy**: settled, the hierarchy is the language's; `repr` says
  "mine or foreign" only.

## Self-check

- Claim: every reader takes a dotted namespace and an operator data form with no language, and no stored hash moves.
- Negated: a reader needing the language to read an operator form; a hash moving for a tree with neither. The
  negated world would explain codecs disagreeing on a text with no language, which the conformance suite would show;
  the suite runs every case through every codec, and the pinned hash test stands.
- Built: both, with conformance cases; carried: the list's growth (by design only).

## In the specs

| Decision | Where | Lane |
|---|---|---|
| H1 the dotted namespace, compared whole | repr › The tree | HEADS |
| H1 keys stay ids, namespaced keys quoted | repr-codecs › Atoms' spelling | HEADS |
| H2 the closed operator list, data forms only, read with no language | repr › The tree | HEADS |
| H2 operator heads inside an address | repr › Addresses | HEADS |
| H2 a language declares its operators | repr-schema › Schema | HEADS |
