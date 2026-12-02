# Fixes: <work id>'s small findings

<!-- The template for the fix phase's queue, `execution/<work-id>/fixes.md`: small findings that need no design collect
     here for the plan's fix points, where a <fix lane> takes the open items. A finding that needs a design is a drift
     note instead. A finding that matches one already fixed is not a new line: it is the class's item (its rule in the
     design or `_spec`, a sweep test over every case, a strong lane). -->

## Open

<!-- One item a finding: a bold title; what is seen, where (the view or example), the kind (bug, look), who found it
     with their words and the date; the likely cause if read; what done looks like, with its test. An item stays here
     until it is fixed; at the close an item still open gains a bold note saying where it went ("**Carried to the next
     plan**", "**Placed in <the TODO>**"). -->

- **<title>** (<who>, <date>, <where>: "<words>"). <What is seen; a flake, its failing seed.> <Done when: the test.>

## Fixed

<!-- A fixed item moves here, its text kept, with its lane and commit: "**Fixed** (<lane>, `<commit>`)". -->
