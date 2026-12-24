# EPIC primer designer

Designs primers for single-copy nuclear genes, sorts them into multiplex sets, and rebuilds the sets after a test run. Targets can cross introns (EPIC: exon-primed, intron-crossing) or, with `--exon-only`, sit inside one long exon.

Needs Python 3.10+ with `numpy` and `primer3-py`, plus [miniprot](https://github.com/lh3/miniprot).

## 1. Design

```
python epic_primers.py design \
  --proteins busco_proteins.faa \
  --genome Paropsisterna=my_draft.fna.gz \
  --genome Gonioctena=Gonioctena_genomic.fna.gz \
  --genome Leptinotarsa=Leptinotarsa_genomic.fna.gz \
  --out design1
```

- `--proteins`: proteins of one annotated leaf beetle, one per gene, ideally already limited to BUSCO genes.
- `--genome`: repeat for each genome, closest relative first. Product size is set on the first genome.
- `--loci 48 --pool-size 8 12`: how many loci, and which set sizes to make.

- `--exon-only`: keep both primers in one exon, so product size stays the same between species.
- `--exclude table.csv`: skip loci already used in another table.

Outputs: `primers_*.csv`, `order_plate_*.csv` (with Oxford Nanopore PCR barcoding tails) and `pool_summary_*.csv`.

### How the EucBeetle set was made

Two runs on six leaf beetle genomes, *Gonioctena* first, using 3,306 Colorado potato beetle proteins that match one gene each in the BUSCO `coleoptera_odb12.2` set:

```
design ... --exon-only --size 1000 --min-size 900 --max-size 1150 --loci 24 --pool-size 8
design ... --exon-only --size 600 --min-size 520 --max-size 680 --loci 21 --pool-size 7 --exclude long/primers_3x8.csv
```

| Genome | NCBI accession | Use |
|---|---|---|
| *Gonioctena quinquepunctata* | GCA_018342105.1 | design |
| *Leptinotarsa decemlineata* | GCF_025532065.1 | design, proteins |
| *Phaedon cochleariae* | GCA_918026855.4 | design |
| *Gastrophysa viridula* | GCA_965641405.1 | design |
| *Chrysolina americana* | GCA_958502065.1 | design |
| *Plagiodera versicolora* | GCA_963584125.1 | design |
| *Phratora vitellinae* | GCA_977071015.1 | check only: 34 of 45 loci |
| *Galerucella nymphaeae* | GCA_963978555.1 | check only: 19 of 45 loci |

COI, CAD and EF1α use published primers and are run in their own tubes. No PCR has been run yet.

## 2. Check against another genome

```
python epic_primers.py check --primers design1/primers_6x8.csv --genome new_genome.fna.gz --out check.csv
```

Reports predicted products. A site counts only if the last 11 bases match exactly and at most 3 others differ, which is stricter than real PCR.

## 3. Rebuild the sets after a test run

```
python epic_primers.py repool --design design1 --primers design1/primers_6x8.csv --results reads.csv --out round2
```

`reads.csv` has three columns: `sample,locus,reads`. Loci are called:

- **keep**: at least 30 reads in 80% of beetles. Stays in its set.
- **weak**: fewer beetles, or under a fifth of its fair share of reads. May move, with a suggested concentration change.
- **replace**: works in under 30% of beetles. Swapped for a spare locus.

These cut-offs are working choices, not published standards. Change them with the options shown by `--help`.

## Test

`python simulate_test.py sim` makes simulated genomes with known answers. They are not beetle data.
