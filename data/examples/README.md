`volume-blob.ccp4`: a 9 x 9 x 9 Gaussian blob (CCP4), made as the volume tests' `ccp4Map` makes it.

`2ocj.bcif` (p53 core domain, four chains) and `2xwr.bcif` (its DNA-binding domain, P04637 89–293): PDBe's BinaryCIF
with the SIFTS categories (wwPDB CC0 1.0, SIFTS via PDBe), recorded 2026-10-12 from
`https://www.ebi.ac.uk/pdbe/entry-files/download/<id>.bcif`; `AF-P04637-F1-model_v6.bcif`: AlphaFold DB's P04637 model
(pLDDT in the B-factors and `ma_qa_metric_local`, CC BY 4.0) from `https://alphafold.ebi.ac.uk/files/`; with `1tup.bcif`
the pipeline benchmarks' sources (`tests/src/pipeline`). `ins1.cif`: synthetic, written by hand (no source, no license):
one chain H of nine residues numbered 50, 51, 52, 52A, 52B, 53, 54, 55, 55A, a CA atom per observed residue; a CIF
parser case.

`2dn1.bcif` and `2dn2.bcif` (hemoglobin with oxygen and without): PDBe's BinaryCIF as above, recorded 2026-12-30; the
entries of `examples/hemoglobin-exhibit`, packed into the Storybook's guide. `1hew.bcif` (lysozyme with three sugars)
and `1stp.bcif` (streptavidin with biotin), as above: the entries of `molstar-app new`'s two templates, packed there
too. `1hew.bcif` and `2dn1.bcif` are also questions of `examples/struct-practical`, with `1tup.bcif`.

`2hyy.bcif` (the kinase ABL with imatinib) and `3ik3.bcif` (its mutant T315I, of the mouse, with ponatinib): PDBe's
BinaryCIF as above, recorded 2026-12-31; the entries of `examples/imatinib-talk`, packed into the Storybook's guide.

`p53-targets.tsv`: twelve human genes, p53's and eleven it switches on, with their places in GRCh38 (Ensembl REST,
release 116, recorded 2026-12-31) a few words each of our own, and the entry that has its protein (PDB, one of AlphaFold
DB; `chains`: the author's); `grch38.chrom.sizes`: the lengths of chromosomes 1 to 22 and X of GRCh38.p14 (equal to
Ensembl's). The data of `examples/p53-genome` and `examples/struct-own-build`.

`antibody/`: the entries of `examples/antibody-formats` (1FVC, 1N8Z, 7KBP, 6ZQK, 7PKL, 8FFJ; wwPDB CC0 1.0), recorded
2026-12-31 from RCSB's ModelServer, `https://models.rcsb.org/v1/<id>/full?encoding=bcif&copy_all_categories=false`;
`formats.json`: the sequences and the residues modelled, from those files, with each format's domains, drawing and words
of our own; the loops as IMGT bounds them (equal to SAbDab's). Computed for it from those files: `buried`, the surface
of each residue that HER2 covers in 1N8Z (Å², Shrake and Rupley, a probe of 1.4 Å), and each format's `site`, how far
each Cα lies from the Fab's once the heavy domains are superposed (Å).

`3cwh-xul-glu181.cif`: the atom_site rows of GLU A 181 and XUL 401 of PDB 3CWH (wwPDB CC0 1.0), recorded 2026-12-28 from
`https://files.rcsb.org/download/3CWH.cif`: a neutron structure, the protein's hydrogens on carbon typed H and its
exchangeable ones D, the ligand's all D (5 H, 10 D); the deuterium cases of the chemistry, interaction and selection
tests.
