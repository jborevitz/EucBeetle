# Status

Last updated 24 December 2026.

## Done

- **Photo key:** 74 *Paropsisterna* species, 24 with larvae, on the [website](https://jborevitz.github.io/EucBeetle/). There is also a PDF for the field.
- **Why it matters:** two new sections, "Old species, or young spots?" (before the life history) and "One tree, many genomes" (after it).
- **Primer design tool:** in [`tools/epic-primers`](tools/epic-primers/). It designs primers, checks them against any genome, and rebuilds the sets from test-run read counts.
- **48-gene plate:** 45 single-exon nuclear genes in six sets, plus COI, CAD and EF1α in their own tubes. See the [primer table](docs/primers/eucbeetle_48_loci_primers.csv) and [plate layout](docs/primers/eucbeetle_96_well_order_plate.csv).
- **Lab workflow infographic:** the Gemini version, redrawn with its garbled labels fixed and updated to 48 genes. It is on the website and in [`docs/infographics`](docs/infographics/) with the other two.
- **Podcast:** Ground Truth episode 15, "Old species, young species", in [regenpodcast](https://github.com/jborevitz/regenpodcast).

## How far the primers have been tested

Computer checks only. **No PCR has been run, and no primer has been checked against its *Paropsisterna* target sequence.**

| Check | Result |
|---|---|
| Beetle BUSCO genes | 3,720 |
| Single gene in Colorado potato beetle | 3,306 |
| Single copy in all six design genomes | 2,396 |
| New genes predicted to work in *Phratora* (not used in the design) | 34 of 45 |
| New genes predicted to work in *Galerucella* (not used, different subfamily) | 19 of 45 |

## Next

1. Sequence one *Paropsisterna* adult to draft-genome level, then rerun the design with it as the reference.
2. Order a few conserved pairs first, plus COI, CAD and EF1α. Test them one at a time on known adults.
3. Test the sets of 7 and 8 on one plate, then run `repool` on the read counts.
4. Agree one extraction method and set of controls for leaf, insect and soil.
5. Plan the student and citizen science collections: permits, tubes, labels, and the result card.

## Decisions made

- **One long exon, not introns.** Intron lengths varied too much between species.
- **Two product sizes:** about 1 kb (three sets of 8) and about 600 bp (three sets of 7).
- **Small sets.** Sets of 8 did better than sets of 12 in a simulated test.
- **COI, CAD and EF1α run alone.** COI has many copies per cell, CAD is about 2 kb, and all three need different PCR conditions.
- **A mix of conserved and variable genes,** in roughly equal thirds.
- **BUSCO `coleoptera_odb12.2`** as the starting gene list, then copy number checked in each genome.
- **Public pages say "the sequencing lab"** instead of naming a person.

## Open questions

- Which *Paropsisterna* species are old, and which are young or one variable species?
- Which species and specimen should the reference genome come from?
- Most new primers are mixtures of up to 32 sequences. Will they work together in one tube?
- Is a HotSHOT extract good enough for 1 to 2 kb products, and for microbes?
- Which bead ratio suits each set? The website suggests 0.6× for 1 kb and 0.8× for 600 bp as starting points. These are untested.
- *Gonioctena* has several COI-like copies in its genome assembly. Does *Paropsisterna*? They could confuse the barcode.
- Do beetles and eucalypts split together, and what lives in the beetle gut?

## Needs a person to check

- Beetle descriptions were drafted by AI from photos and have not been checked by a taxonomist.
- Check the published primers (COI, CAD, EF1α) against their source papers before ordering.
- The episode 15 audio was made with synthetic voices and has not been listened to. Check the pronunciation of names.
