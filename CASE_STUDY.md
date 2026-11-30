# Case study: one SARS-CoV-2 sample, and what the tool could and could not say

Date: 2026-11-28. Sample: SRR12447392 (Illumina paired-end, SARS-CoV-2, Washington DC, collected 2020-03-24), reference MN908947.3. Seven more runs from the same public study were used for comparison (see below). Everything here was produced with the scripts in this repository.

## Question

How much intra-host diversity does this sample carry, and are there minor haplotypes (variants that sit together on the same genome)?

## What the pipeline did

minimap2 → samtools → `ivar trim` with the ARTIC v3 primers → `ivar variants` (down to 1%) → site-level analysis (minor-allele frequency at depth ≥ 100). `--skip-cliquesnv` leaves out haplotype reconstruction.

## Results

**1. CliqueSNV could not run on this machine.** It stopped with `java.lang.OutOfMemoryError: Java heap space` on a 5 GB computer, with `-tf 0.01` and also with `-tf 0.05 -t 20 -cm fast`. It exits normally anyway and writes a placeholder haplotype with frequency 1.0; the error appears only in its JSON file. The earlier version of this tool read that placeholder as a real one-haplotype result. The pipeline now reads the JSON and refuses it. No haplotypes were reconstructed from real reads, so the haplotype-level views (FASTA mode, variation graph) have not been used on real data.

**2. Site-level diversity is low.** 17 variable sites at ≥ 2% (π ≈ 2.9 × 10⁻⁵) and 9 fixed differences from the reference. Of the 17, 10 are G>T or C>A changes (see 4); without them: 7 sites, π ≈ 1.5 × 10⁻⁵.

**3. Two clusters of minor variants appear linked.** Using the read pairs themselves (`linkage_check.py`, after primer trimming):

| | Sites | Fragments with the alt alleles | Behaviour |
|---|---|---|---|
| Cluster 1 | 5743 G>C, 5744 T>C (orf1ab E1826D, Y1827H) | 7 of 524 (1.3%) | always together; both strands; mates agree |
| Cluster 2 | 26042 C>T, 26044 C>G, 26046 A>G (ORF3a T217I, Q218E as a pair) | 8 of 311 (2.6%) | always together; both strands; two fragment start positions |

These are consistent with minor haplotypes. They are not proven: each rests on 7–8 fragments.

A read-level check (`read_check.py`, on the alignment before primer trimming) found no sign of mis-mapped reads for the ORF3a cluster: its 16 alt reads carry as few mismatches elsewhere in the read as 713 reference reads over the same sites (0.38 vs 0.47 per read) and have the same mapping quality (60.0 vs 58.5). The orf1ab cluster is within the thresholds (0.50 vs 0.45 mismatches per read; mapping quality 55.6 vs 59.1), but 2 of its 7 alt fragments also carry two adjacent changes at 5765–5766, which may be a larger linked variant or an artifact; this was not followed up. The check cannot exclude PCR or library artifacts, and the alt reads have not been compared with a sequence database (BLAST).

Annotated as one haplotype (`annotate_haplotype.py`): ORF3a T217I with Q218E, and orf1ab E1826D with Y1827H.

**4. A sequencing artifact dominates the low-frequency variants across samples.** Eight Illumina samples from the same study:

| Sample | Variable sites ≥ 2% | G>T or C>A | Left without them |
|---|---|---|---|
| SRR12447411 | 153 | 99% | 1 |
| SRR12447389 | 27 | 85% | 4 |
| SRR12447392 | 17 | 59% | 7 |
| SRR12447388 | 12 | 91% | 1 |
| SRR12447406 | 10 | 67% | 3 |
| SRR12447508 | 10 | 50% | 5 |
| SRR12447404, SRR12447451 | 2 each | 0% | 2 |

G>T and C>A are the usual signature of oxidative damage during library preparation, although real mutations of these types exist, so the tool reports every number both ways and removes nothing. All 44 stop-gained minor variants in the eight samples are of this class. SRR12447411 looks ten times more diverse than the rest only because of it.

**5. Six samples share one lineage; two do not.** `fixed_differences.py` lists the fixed differences (alternative allele ≥ 50%) of the eight samples: 33 distinct changes. Five are carried by exactly six samples: 241 (noncoding), 3037 (orf1ab F924F, synonymous), 14408 (orf1ab P4715L), 23403 (S D614G) and 25563 (ORF3a Q57H). SRR12447389 and SRR12447411 carry none of them and differ from every other sample by 12–18 changes (from each other by 13). Within the six, the closest pair (SRR12447404, SRR12447508) differs by one change. Another 25 changes occur in one sample only and one (orf1ab T265I) in four. A sample is recorded as lacking a change when iVar lists no such variant, which can also mean the position was covered poorly. So the eight samples are not one lineage, and differences in diversity between them are not evidence of biology.

**6. A variation graph from variant calls works on real data.** For SRR12447392 (`build_variant_graph.py`, no haplotype reconstruction): 26 variable positions (9 fixed differences, 17 minor alleles), 78 nodes, 104 edges, plus the `reference` and `consensus` paths and four read-supported paths. Each alternative allele carries its gene and amino-acid change, and each linked path its joint change. In the ORF3a window the path with all three alternative alleles (8 fragments, against 361 for the reference allele) reads T217I with Q218E; the 26046 A>G change is synonymous on its own and changes Q218E only through its codon neighbour. The orf1ab path (5743, 5744; 7 alternative fragments against 517 reference) reads E1826D with Y1827H. Node frequencies are per-site allele frequencies; a complete path through many bubbles has no frequency, because the combination of distant alleles is not observed.

**7. A second dataset: 20 runs from one chronically infected patient.** To test the tool on a time series, I used the 20 Illumina MiSeq paired-end runs (2 × 250 bp, ARTIC amplicons) of the patient in Kemp et al., *Nature* 2021 (BioProject PRJNA682013), through the same pipeline (primers trimmed, CliqueSNV skipped). `track_variants.py` follows every variant across the samples; 47 single-base variants and 4 insertions/deletions change by at least 30 percentage points. Variants named in the paper are present at the same nucleotide positions with the expected annotations: T2343C (NSP2 I513T), G13936T, C27509T (ORF7a T39I), A23063T (spike N501Y, 32% in one sample; the paper gives 33%), the deletion at 21764 (spike ΔH69/ΔV70), G23948C (spike D796H), spike Y200H, T240I, W64G and P330S.

*The sample dates could not be used.* Ordered by the collection dates in the archive, the lineages do not follow the order the paper describes (a sample dated day 49 is 73% of the lineage the paper reports at day 93), and the dominant lineage swaps between samples one day apart (D796H goes from about 100% on day 54 to 3% on day 55). The archive's sample records carry no day numbers, and for 16 of the 20 runs the library name contains the sample ID of a different run in the set. Read 1 and read 2 of every run agree on the allele frequencies at three diagnostic positions, so the reads of a run are not a mixture of samples. The paper reports samples from different sites (nose and throat swabs, endotracheal aspirates, stool) and signs of compartmentalized replication, so the swaps could be real biology; the tables cannot show which sample came from which site. I therefore did not read any of this as a trajectory.

*What does not depend on the dates:* `variant_groups.py` groups variants whose frequencies rise and fall together across the 20 samples. Six groups of two or more variants result. G1 (19 variants, including W64G, P330S and a nine-base deletion) is at 73–95% in three samples. G2 (D796H, the ΔH69/ΔV70 deletion, K1720N and a noncoding change at 29825) reaches 100%. G4 (I513T with G13936T) is at 88–99% in three samples. Y200H with T240I (G6) is at or below G4 in every sample, and F1710L with E22D (G5) is at or below G2 in nearly every sample (within a few points where it is not): sub-lineages nested inside lineages. G2 contains two G>T variants flagged as artifact-prone, at up to 100% and moving with an unflagged missense change; they are real, which is why the flag stays a warning and never a filter. A first version of the grouping missed D796H because positions with too few reads (87 and 26 reads in two samples) were counted as absent; they are now left out for that variant.

**8. A third dataset with replicate libraries: nine daily swabs from one person, each sequenced twice.** To get a trustworthy time order and an empirical error model, I used the household cohort of Bendall, Lauring and colleagues (BioProject PRJNA1159790), individual 103001: nine specimens from 2022-01-06 to 2022-01-14 (dates from the authors' metadata), each prepared and sequenced twice (libraries A and B, ARTIC V5.3.2 amplicons), 18 runs through the same pipeline. `replicate_check.py` asks, for every single-base variant called in one library (frequency >= 1%, depth >= 50), whether the other library also lists it:

| frequency of the call | calls | found in the other library |
|---|---|---|
| 1-2% | 10 | 5 (50%; 95% interval 24-76%) |
| 2-5% | 20 | 15 (75%; 53-89%) |
| 5-10% | 1 | 1 |
| 10-20% | 7 | 7 (100%; 65-100%) |
| 20-50% | 19 | 19 (100%; 83-100%) |
| 50-100% | 1053 | 1053 (100%) |

In this dataset, calls above about 10% reproduce in every case and calls below 5% reproduce in half to three quarters of cases; low-frequency insertions/deletions (73%) and other substitutions (69%) are in the same range, and the four G>T/C>A calls reproduce 2 of 4 (too few to say anything). Reproduction is evidence of a real variant, not proof: damage before library preparation reproduces in both libraries, and the two libraries share one RNA extract and one primer set.

*What the time series shows.* After merging the libraries (variants found in both), `track_variants.py` lists four variants whose frequency changes by 79-83 points over the nine days: 12784 C>T (orf1ab N4173N), 21595 C>T (S V11V), 25936 C>T (ORF3a H182Y) and 28816 A>G (N Q181Q). They have the same profile: about 85% on day 0, 72% and 88% on days 1 and 2, 40-60% on days 3-5, 11-17% on day 6, 50% on day 7 and 94-95% on day 8. They are one haplotype whose share of the swab changes from day to day; both libraries agree on every day. The data cannot say whether this is within-host change, different parts of the airway being sampled, or a mixture of two infections.

*Two bugs found by this dataset, both in the tool.* (1) A variant at 100% in every sample (11537 A>G, orf1ab I3758V; G on essentially every read in all 18 runs) first appeared as switching on and off. Cause: the replicate merge kept only variants with depth >= 200 in both libraries, several runs have fewer reads at that position (72-194), and a variant missing from the table counted as 0%. Rerunning with a minimum depth of 50 removed the problem; `replicate_check.py` uses one depth for the statistics and the merge, which is a limitation (a separate merge depth would be cleaner). (2) `track_variants.py` still treated a variant listed at too low depth as 0%, although `variant_groups.py` already treated it as unknown. It now draws such days as a grey cross, breaks the line there and leaves them out of the range. Both were found only because the raw alignments could be inspected at the position. 11537 is a fixed difference from the reference, not a trajectory.

## What was not done

- No haplotypes from real reads. The graph is built from variant calls and read pairs, so it shows only the groups of nearby sites that single read pairs span.
- The graph was built for one sample only; the lineage comparison and the variant groups are the steps done across samples.
- The time series could not be used as a time series: the archive dates do not match the paper's timeline and the sample sites are unknown. Groups come from correlation across 20 samples, not from reads, and two lineages whose frequencies move together would be merged. In the Kemp analysis a variant that is not listed counts as absent, which includes positions with poor coverage and no listed variant.
- The two clusters have not been checked against a sequence database, and the extra changes at 5765–5766 on two orf1ab alt fragments have not been investigated.
- The error model comes from one person's nine specimens (two libraries each); it holds for this kit and depth range and has not been checked on other data. For the Kemp samples the artifact reading still rests on the substitution spectrum alone. Variants near iVar's 1% calling threshold are partly noise.
- One study, one platform, three weeks of human samples from two places: the set tests the tool and cannot show a biological pattern.
- Per-gene counts are counts of variants, not rates per available site, and not dN/dS.
- iVar frequencies count reads; the linkage check counts fragments. They differ slightly.

## What this suggests for the tool

Graphs for every sample and a way to compare them, with the time series inside the graph (one graph per person, one path per day); and the same analysis on samples whose metadata can answer a biological question (a time series from one patient, or samples from different tissues or treatments), because this study's eight samples, two places and a few weeks cannot.
