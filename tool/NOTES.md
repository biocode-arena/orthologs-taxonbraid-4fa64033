# TaxonBraid 0.1.0

## Algorithm

### Homology search

TaxonBraid indexes protein sequences through an 11-symbol reduced amino acid alphabet. Spaced patterns collect five to eight positions from a ten-residue window. Small inputs use denser sampling and more short patterns. Large inputs use a residue-dependent hash sampling rate, cap each key's postings, and thin frequent keys across proteins. The index uses sorted hash buckets with a prefix directory. Identical, sufficiently complex sequences share one search representative and retain explicit identity edges.

For each query, seed hits vote along up to two approximate alignment diagonals per target. Candidate rankings use the number and span of supporting hits. The larger search mode reserves candidates from the query genome and from different target genome bins so that the strongest local matches cannot take every slot. For sufficiently large inputs, a conditional second search uses representatives of very similar proteins to look for missing links. Proteins with less cross-genome support receive priority in this pass. These representatives control search effort. The graph still contains the original proteins.

Candidate pairs receive an ungapped score and, where needed, an affine-gap local alignment in a seed-centered band. Alternative seed diagonals and a conditional wider alignment on small inputs can recover alignments with larger indels. The substitution scores use BLOSUM62, with a penalty of one for unknown residues. A gap costs 11 to open and one per additional residue. Short and weak alignments face a length-dependent raw-score floor. The normalized score divides the raw score by 85% of the geometric mean of the two self scores plus 15% of the larger self score. This reduces the preference for long proteins and discounts partial matches with large length differences.

### Partitioning

Each directional score is compared with that protein's best observed score into the target genome. High reciprocal preferences across genomes and strong within-genome relationships supply the initial graph. Medians of near-reciprocal anchor scores estimate affinity for observed genome pairs. Closely related genomes form regions for evaluating duplicated copies. A sparse maximum spanning tree can provide a broader root partition when the best link across its final cut is substantially weaker than the typical anchor. With less separation, only the close-genome regions are used.

The tool assembles components from strong links first. It checks repeated genome membership across regions, competing paralog scores and whether a proposed link agrees with the score decay already observed within two established components. Up to four later passes aggregate support between components. They can attach a locally duplicated lineage to a broader group through corroborating matches to outside genomes. Weak joins between two components of at least four proteins with no shared genomes require links from multiple proteins on each side. Short fragment attachments use the shorter protein's self score and evidence from the same candidate group.

### Scaling

Discovery uses bounded posting lists and bounded candidate lists. Larger searches propose at most 17 alignments per protein in the first pass and 12 per query representative in the additional pass. Reciprocal proposals are aligned once. Only the retained homology edges and observed genome-pair summaries feed partitioning. Large genome panels use sparse genome sets for groups. There is no all-pairs protein alignment matrix or dense genome-pair matrix.

Index construction, candidate retrieval, alignments and hit ranking run on the CPU within the supplied thread budget. The build selects vector instructions supported by the build CPU, with a scalar alignment path for platforms without the required SIMD instructions or for scores too large for 16-bit lanes.

## Workflow

`build.sh` compiles `main.cpp`, `search.cpp` and `graph.cpp` with `common.hpp` into the local executable. `run.sh <proteomes.tar> <out.tsv> <threads>` reads one protein FASTA per genome from the uncompressed tar. `main.cpp` parses records directly from the archive. `search.cpp` builds the index and emits scored edges. `graph.cpp` ranks the hits and partitions the graph. `main.cpp` then writes a headerless TSV in input order, with one group ID and one protein ID per row. Group labels are assigned in first-occurrence order, including singleton labels. `TAXONBRAID_STATS=1` prints optional timing details to standard error.

## References

- Henikoff and Henikoff (1992), *Amino acid substitution matrices from protein blocks*. [BLOSUM62 paper](https://doi.org/10.1073/pnas.89.22.10915)
- Smith and Waterman (1981), *Identification of common molecular subsequences*. [Local alignment paper](https://doi.org/10.1016/0022-2836(81)90087-5)
- Gotoh (1982), *An improved algorithm for matching biological sequences*. [Affine-gap recurrence paper](https://doi.org/10.1016/0022-2836(82)90398-9)
- Emms and Kelly (2019), *OrthoFinder: phylogenetic orthology inference for comparative genomics*. [Root-level orthogroup definition and context](https://doi.org/10.1186/s13059-019-1832-y)

## Development results

The supplied mini archive contains 626 proteins across six genomes and 100 scored reference families. Timings below include archive reading, the search index, inference and TSV writing. Compilation and scoring were outside the timed interval.

| Version and threads | Weighted pair F1 | Precision | Recall | Exact families | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| First runnable baseline, 8 | 0.895266 | 1.000000 | 0.810391 | 67 | 0.21 s | 23,992 KiB |
| Sensitive search and component evidence, 8 | 1.000000 | 1.000000 | 1.000000 | 100 | 0.45 s | 29,772 KiB |
| Final source-only rebuild, 8 | 1.000000 | 1.000000 | 1.000000 | 100 | 0.08–0.09 s | 27,740–30,012 KiB |
| Final source-only rebuild, 1 | 1.000000 | 1.000000 | 1.000000 | 100 | 0.46 s | 20,676 KiB |

The four final runs produced byte-identical TSV files. A scalar build and an AddressSanitizer/UndefinedBehaviorSanitizer build produced the same partition. Scalar and SIMD alignment scores agreed on 11,268 comparisons using mini sequences and varied bands.

Six loss stress checks used only mini proteins and kept all six genome files. The check retained a protein when the big-endian eight-byte BLAKE2b hash of its ID followed by a replicate byte, modulo 100, was below the retention percentage. The mini truth was restricted to the retained IDs for scoring.

| Retention | Weighted pair F1 for replicates 0, 1 and 2 |
| --- | --- |
| 70% | 0.985075, 0.997701, 0.993925 |
| 50% | 0.977958, 0.990476, 0.992857 |

A diagnostic build forced the sparser primary search, the representative bridge pass and the sparse genome-set path on the same full mini archive. It scored 0.991252 F1 and recovered 96 exact reference families. That check exercised the alternate paths on mini-sized data.

### Commands

The following commands were run from `work/`. The first two timed invocations were on the corresponding earlier source revisions.

```sh
orthologs/build.sh
/usr/bin/time -f 'wall=%e s peak_rss=%M KiB' orthologs/run.sh ../dev/mini/proteomes.tar mini-baseline.tsv 8
TAXONBRAID_DEV_EDGES=mini-edges-tracks.tsv /usr/bin/time -f 'wall=%e s peak_rss=%M KiB' orthologs/run.sh ../dev/mini/proteomes.tar mini-tracks.tsv 8

mkdir -p 'fresh TaxonBraid'
cp orthologs/build.sh orthologs/run.sh orthologs/tool.json orthologs/NOTES.md orthologs/common.hpp orthologs/main.cpp orthologs/search.cpp orthologs/graph.cpp 'fresh TaxonBraid/'
'fresh TaxonBraid/build.sh'

for repeat in 1 2 3; do
  /usr/bin/time -f "eight threads, run ${repeat}: wall=%e s peak_rss=%M KiB" 'fresh TaxonBraid/run.sh' ../dev/mini/proteomes.tar "mini-final-${repeat}.tsv" 8
done
/usr/bin/time -f 'one thread: wall=%e s peak_rss=%M KiB' 'fresh TaxonBraid/run.sh' ../dev/mini/proteomes.tar mini-final-one.tsv 1
cmp mini-final-1.tsv mini-final-2.tsv
cmp mini-final-1.tsv mini-final-3.tsv
cmp mini-final-1.tsv mini-final-one.tsv
cp mini-final-1.tsv mini-final.tsv
python - <<'PY'
import runpy
from pathlib import Path

score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("mini-final.tsv"), dev, None))
PY
python stress_loss.py
```

The stress and alignment checks used temporary drivers in `work/`. To check the SIMD and scalar paths I ran the following commands.

```sh
g++ -std=c++17 -O3 -march=x86-64 -pthread -Wall -Wextra -Wpedantic -Wshadow orthologs/main.cpp orthologs/search.cpp orthologs/graph.cpp -o taxonbraid-scalar
./taxonbraid-scalar ../dev/mini/proteomes.tar mini-scalar.tsv 4
cmp mini-final.tsv mini-scalar.tsv
g++ -std=c++17 -O3 -march=native -pthread check_vector.cpp orthologs/graph.cpp -o check_vector
./check_vector
g++ -std=c++17 -O1 -g -march=native -pthread -fsanitize=address,undefined -fno-omit-frame-pointer orthologs/main.cpp orthologs/search.cpp orthologs/graph.cpp -o taxonbraid-sanitized
./taxonbraid-sanitized ../dev/mini/proteomes.tar mini-sanitized.tsv 4
cmp mini-final.tsv mini-sanitized.tsv
```

The alternate-path check used temporary copies of `search.cpp` and `graph.cpp` with the mode-selection gates changed. Its build and run commands were as follows.

```sh
g++ -std=c++17 -O3 -march=native -pthread -Iorthologs orthologs/main.cpp search_bridge_check.cpp graph_sparse_check.cpp -o bridge_check
TAXONBRAID_STATS=1 ./bridge_check ../dev/mini/proteomes.tar mini-forced-bridge.tsv 4
```

## Limits

Sparse seeds and banded alignments can miss very remote homologs, very short sequences and proteins with major domain rearrangements. Identical protein sequences may still represent different ancestral loci. The inferred genome affinities and root cut are heuristic and can be ambiguous when duplication, differential loss, gene conversion or uneven evolutionary rates erase the relevant signal. Aggressive candidate limits on larger inputs trade search sensitivity for bounded work.

Accuracy, runtime and peak memory on full proteomes and hundreds of genomes were not measured because only the six-genome mini archive was supplied. Comparisons against established tools were not measured because the benchmark runs those tools separately. GPU performance was not measured because this is a CPU implementation and the development session supplied no GPU.
