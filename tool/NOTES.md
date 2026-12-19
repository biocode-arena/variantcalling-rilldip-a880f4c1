# RillDip 0.1.0

## Algorithm

RillDip calls small diploid DNA variants from a coordinate-sorted BAM. It uses the first FASTA contig, finds that name in the BAM dictionary and checks every read group's platform. PL is case-insensitive. ILLUMINA selects short reads, PACBIO selects HiFi, and ONT selects Oxford Nanopore. If all groups omit PL, including if there are no groups, it selects Illumina. It rejects mixed, unsupported or partially declared platforms.

### Evidence and partitioning

The caller uses the BAI linear index to seek to overlapping tiles and the FAI to decode the corresponding reference intervals. Each worker processes a 65,536-base core for Illumina or a 131,072-base core for long reads, with 1,024 or 16,384 bases of context per side, respectively. The caller skips secondary, supplementary, unmapped, duplicate and QC-failed alignments and reads with mapping quality below 10. It walks CIGAR operations to collect depth, high-quality mismatches, clipped ends and left-aligned gap sequences. Substitution seeds use minimum base qualities of 15, 8 and 7 for Illumina, HiFi and ONT respectively.

### Short reads

A gap seed extends across the reference positions at which the same length change can be placed. Neighboring seeds are clustered into windows. Opposing clusters of clipped ends can also start a window. The caller maps window boundaries into each read using its alignment. It collects the intervening sequence only when both ends are supported. When an end is uncertain it searches for a matching flank, extending a short anchor until it is unique in the local reference. Reads that end inside a repeat provide no direct length vote.

Each pair of overlapping mates with a retained matching read name contributes at most one vote. Tied disagreements are dropped. Weights depend on mapping quality, mismatch burden, flank matches, clipping, base quality and proximity to read ends. The caller pools a singleton sequence with a unique similar haplotype of equal length in longer gap windows. It can recognize copies of an uninterrupted tandem motif. It ranks sequences by weighted support, breaking ties lexicographically. The second allele usually needs about 15–16 percent of the top two alleles' combined weight. Depth, distinct evidence, strand balance, length difference and homopolymer context modify the decision. It permits two different nonreference alleles.

### Long reads

The long-read path indexes aligned segments and finds common heterozygous substitutions. At a candidate it selects a nearby marker that splits many covering reads into two groups. Other markers contribute votes when their overlapping labels are consistent after orientation. Labels are local and unused when there is insufficient linkage. Support thresholds depend on agreement with those groups, strand representation, mapping quality and base quality. ONT generally requires stronger evidence for an unlinked minor allele.

For a simple homopolymer, the caller estimates distributions of observed length conditional on reference length and strand-oriented base. It partitions each tile into four interleaved sets of 256-base blocks, excluding the candidate's set from its calibration. It pools neighboring lengths, excludes strongly variable sites and uses error frequencies in short runs to stabilize sparse distributions. A penalized log likelihood compares pairs of plausible lengths, mixing the two likelihoods equally for unassigned reads and favoring the assigned group for tagged reads. For other gaps, it ranks observed lengths and uses quality-weighted base votes within each selected length. These counts come entirely from the input during the run.

### Reporting

The caller trims the selected pair together, left-shifts gaps, splits equal-length substitutions and writes one unphased diploid genotype per record. Tiles retain calls by final start coordinate. Calls are sorted within a tile, then emitted in tile order independently of worker scheduling. There is no random sampling. The VCF uses PASS, missing QUAL and GT followed by DP (usable observations). If no variants survive it emits a single reference genotype with a dot ALT.

## Workflow

From the tool directory, run `./build.sh` followed by `./run.sh reads.bam ref.fa out.vcf 8`. The last argument is the CPU thread budget. Only the output path is written by a prebuilt invocation. The paths to the data can be relative to the invocation directory.

| Stage | Implementation and files |
| --- | --- |
| Build and launch | `build.sh` compiles `main.cpp` with the supplied G++ in C++17 mode and links the prefix's zlib runtime for raw DEFLATE I/O. It writes `rill` in the build copy. `run.sh` builds if necessary and forwards the four arguments. `tool.json` lists separate CPU DNA profiles. |
| Input | `bam.hpp` maps the BAM and uncompressed FASTA, reads the adjacent .bai and .fai, decodes BGZF blocks and reads the BAM header. |
| Processing | `main.cpp` schedules tiles, unpacks sequences and qualities into tile-local memory and scans alignments. `local.hpp` implements short-read windows and shared VCF allele construction. `long.hpp` processes long-read segments, group labels, lengths and consensus bases. `runs.hpp` estimates repeat errors and compares length pairs. |
| Output | `main.cpp` gathers the calls and writes plain single-sample VCF 4.2 to the requested path. |

## References

No research publications or external caller implementations were consulted. The task contract and development scoring interface came from `../TASK.md` and `../score.py`. The supplied scorer uses hap.py and vcfeval. They were used only through the scorer for development evaluation.

## Development results

### Final build on mini

All measurements used `../dev/mini/`. The inputs were `reads.bam` with `reads.bam.bai` and `ref.fa` with `ref.fa.fai`. The BAM contained 261,762 records with ILLUMINA declared, covering about 1 Mb of chr20. Only local evaluation and error analysis used `truth.vcf.gz` and `confident.bed`. The caller has no truth or region-file input. These are in-sample results. This region informed the algorithm and parameter choices.

The fresh build took 5.52 s wall time and 327,104 KiB peak RSS. It produced a VCF with 1,739 data records. The supplied scorer validated the output and returned **mean F1 1.000000** within the confident regions. Query and truth counts differ because equivalent haplotypes can be represented using different records.

| Type | Truth TP / total | Query TP | Query FP | Genotype FP | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SNP | 1,354 / 1,354 | 1,358 | 0 | 0 | 1.0 | 1.0 | 1.0 |
| Indel | 234 / 234 | 244 | 0 | 0 | 1.0 | 1.0 | 1.0 |

Each timing spans process launch through completion of `run.sh`, including input, computation and writing the VCF. Build and scoring time are excluded. The input had been accessed previously, and filesystem caches were left in place. All 14 outputs were byte-identical. The memory column is the high-water mark for completed child processes through that group of trials.

| CPU threads | Trials | Median wall s | Range s | Peak RSS KiB |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 7 | 0.213464 | 0.212198–0.214865 | 27,724 |
| 8 | 7 | 0.048318 | 0.047720–0.050557 | 94,772 |

Run from `work/` with a fresh `verify` path. The comparison to `ubs.vcf` uses the instrumented run described below.

```bash
cp -a variantcaller verify
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 verify/build.sh)
(ulimit -v 4194304; timeout 120 python - <<'PY'
import subprocess, statistics, time, resource, pathlib
outputs = []
for threads in (1, 8):
    times = []
    for i in range(7):
        path = pathlib.Path('mini-%d.vcf' % threads)
        start = time.perf_counter()
        subprocess.run(['verify/run.sh', '../dev/mini/reads.bam',
                        '../dev/mini/ref.fa', str(path), str(threads)],
                       check=True)
        times.append(time.perf_counter() - start)
        outputs.append(path.read_bytes())
    print(threads, times, statistics.median(times),
          resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
assert len(set(outputs)) == 1
PY
)
cmp ubs.vcf mini-8.vcf
wc -l mini-8.vcf
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","mini-8.vcf","../dev/mini",0))')
```

### Development history

The initial single-worker smoke test used the small supplied BAM. The caller processes one tile per worker. A 4 GiB virtual memory cap for the tool left headroom relative to the 64 GiB session. Inference was below 100 MiB peak RSS in the timed runs shown here. I used a separate 32 GiB virtual memory limit for scoring and ran scores sequentially. The first score without the Java options below failed when the JVM tried to reserve a 475,168,768 KiB heap. Setting the JVM heap limit to 6 GiB allowed the same scorer to run. A direct comparison by VCF position was useful for finding examples but counted equivalent representations as differences. The F1 numbers all come from the supplied haplotype-aware scorer.

| Revision or experiment | Input | SNP F1 | Indel F1 | Mean | Wall s |
| --- | --- | ---: | ---: | ---: | ---: |
| Initial anchor-depth calls | Full | .997060 | .831893 | .914476 | .06 |
| Spanning read sequences, diagnostic logging, 1 thread | Full | .998527 | .991628 | .995078 | .38 |
| Unique anchors and strand checks | Full | 1 | 1 | 1 | .07 |
| Tile memory pool and native compilation | Full | 1 | 1 | 1 | .05 |
| Before fragment handling | First half | .988862 | .939683 | .964272 | .04 |
| Fragment handling, initial | Full | .998529 | 1 | .999265 | .04 |
| Fragment handling, revised | Full | 1 | 1 | 1 | .04 |
| Fragment handling, revised | First half | .994466 | .963941 | .979204 | .04 |
| Fragment handling, revised | Second half | .994838 | .970021 | .982430 | .03 |
| Revised low-depth thresholds | Full | 1 | 1 | 1 | .04 |
| Revised low-depth thresholds | First half | .994838 | .968222 | .981530 | .03 |
| Revised low-depth thresholds | Second half | .996676 | .991379 | .994028 | .04 |

These single timings used eight threads except as indicated. The single-thread smoke run of the initial implementation took .25 s and matched its eight-thread output. All 39 initial indel FP were genotype errors. Counting only the reads spanning both flanks recovered many homozygous and multiallelic repeats. Restricting ambiguous anchors, separating clipping peaks from existing gap windows and checking strand bias resolved the remaining scored errors. Pooling allocations and decoding two BAM bases together with native CPU optimization reduced runtime. The pooled run's VCF matched the preceding scored file byte for byte. Timing differences of a few milliseconds can reflect run-to-run variation.

For the lower-depth checks I split the original reads by whether the first byte of the hexadecimal read name was below 56 (digits 0 through 7). This keeps mates together. The test copies still read the whole BAM. The two subsets share the same reference and truth. Both informed development. Two apparent votes sometimes came from one overlapping fragment. Collapsing these mates and relaxing minor-allele thresholds improved the first subset, but introduced four SNP FP on full mini. Additional checks on weak or one-sided support restored the full score. I then adjusted flank requirements, pooled similar repeat strings and made the support checks sensitive to length difference and run context. These changes improved both subsets.

### Development commands

The following commands document the respective historical revisions. The final source contains the selected algorithm only. Test-only edits, including subset selection and alternative routing, were applied to disposable copies. Earlier trace output was used to inspect discordant alleles. All paths below are relative to `work/`. The first scoring attempt used the baseline command with `_JAVA_OPTIONS` unset.

```bash
mkdir -p test
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa smoke.vcf 1)
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. python -c 'from pathlib import Path; import score; score.validate_vcf(Path("smoke.vcf"),score.read_contig(Path("../dev/mini/ref.fa"),"chr20"),"chr20")'
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa baseline.vcf 8)
cmp smoke.vcf baseline.vcf
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","baseline.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && (ulimit -v 4194304; sed -i 's/-O3/-O3 -DTRACE/' test/build.sh && timeout 60 test/build.sh) && (ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa span.vcf 1) 2>span.log && tail -1 span.log
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","span.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa local.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","local.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i '/int flag=word(record+12)/i\            if (record[32]>=56) continue;' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh) && (ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa half.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","half.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa pool.vcf 8)
cmp local.vcf pool.vcf
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa fragment.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","fragment.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i '/int flag=word(record+12)/i\            if (record[32]>=56) continue;' test/main.cpp && (ulimit -v 4194304; sed -i 's/-O3/-O3 -DTRACE/' test/build.sh && timeout 60 test/build.sh) && (ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa fraghalf.vcf 1) 2>fraghalf.log
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","fraghalf.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa paired.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","paired.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i '/int flag=word(record+12)/i\            if (record[32]>=56) continue;' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh) && (ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa pairhalf.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","pairhalf.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i '/int flag=word(record+12)/i\            if (record[32]<56) continue;' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh) && (ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa resthalf.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","resthalf.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa relaxed.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","relaxed.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i '/int flag=word(record+12)/i\            if ((record[32]>=56) != (getenv("SECOND")!=nullptr)) continue;' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa left.vcf 8)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' env SECOND=1 timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa right.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","left.vcf","../dev/mini",0))')
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","right.vcf","../dev/mini",0))')
```

### Internal routine checks

To exercise the long-read implementation I routed **the same mini Illumina reads** to that C++ routine in disposable copies, once with its ordinary quality rules and once with its stricter rules. These are code-path checks and sensitivity measurements on Illumina only. No platform tags or data were altered. Neither long-read technology was measured. The experiment cannot characterize the error distributions, linkage or throughput on long molecules.

| Test output on mini | SNP F1 | Indel F1 | Mean | Wall s |
| --- | ---: | ---: | ---: | ---: |
| common | .994872 | .993664 | .994268 | .05 |
| strict | .997422 | .952126 | .974774 | .06 |
| strict2 | .997422 | .943677 | .970549 | .06 |
| strict3 | .998159 | .989452 | .993806 | .06 |
| common3 | .996697 | 1.000000 | .998349 | .06 |

The first pass included candidate sites in calibrating their own length-error distributions. I used disjoint background blocks to address this, which alone hurt the strict result. I then used observed error in frequent short runs to inform the prior for rare longer runs and adjusted strand and length evidence thresholds. There was also an intermediate common2 output check, with no haplotype score measured for that file. Commands on the corresponding revisions were as follows.

```sh
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa common.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","common.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && sed -i 's/ont(t.tech==ONT)/ont(true)/g' test/long.hpp test/runs.hpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa strict.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","strict.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && sed -i 's/ont(t.tech==ONT)/ont(true)/g' test/long.hpp test/runs.hpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa strict2.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","strict2.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa common2.vcf 8)
diff common.vcf common2.vcf
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && sed -i 's/ont(t.tech==ONT)/ont(true)/g' test/long.hpp test/runs.hpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa strict3.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","strict3.vcf","../dev/mini",0))')
cp -p variantcaller/* test/ && sed -i 's/if(tech==ILLUMINA) Local(\*this).shortReads();/if(false) Local(*this).shortReads();/' test/main.cpp && (ulimit -v 4194304; timeout 60 test/build.sh)
(ulimit -v 4194304; /usr/bin/time -f '%e wall %U user %S sys %M KiB' timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa common3.vcf 8)
(ulimit -v 33554432; _JAVA_OPTIONS="-Xms512m -Xmx6g -XX:ActiveProcessorCount=8" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.. timeout 300 python -c 'import score; print(score.score_run("../dev/mini","common3.vcf","../dev/mini",0))')
```

### Instrumentation

I ran the following checks with undefined-behavior diagnostics and standard-library assertions on the same mini reads. All three runs completed without a diagnostic. Their record streams agreed with the corresponding optimized runs. The header description of DP changed during cleanup. These checks exercise only behavior reachable with the supplied inputs.

```bash
cp -p variantcaller/* test/
sed -i 's/-O3/-O1 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined,float-divide-by-zero -fno-sanitize-recover=all/' test/build.sh
sed -i 's/if(tech==ILLUMINA) Local/if(!getenv("ROUTINE")) Local/' test/main.cpp
sed -i 's/ont(t.tech==ONT)/ont(getenv("STRICT")!=nullptr)/g' test/long.hpp test/runs.hpp
(ulimit -v 4194304; timeout 90 test/build.sh)
(ulimit -v 4194304; timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa ubs.vcf 8)
(ulimit -v 4194304; ROUTINE=1 timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa ubc.vcf 8)
(ulimit -v 4194304; ROUTINE=1 STRICT=1 timeout 60 test/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa ubt.vcf 8)
cmp <(grep -v '^##' relaxed.vcf) <(grep -v '^##' ubs.vcf)
cmp <(grep -v '^##' common3.vcf) <(grep -v '^##' ubc.vcf)
cmp <(grep -v '^##' strict3.vcf) <(grep -v '^##' ubt.vcf)
```

## Limits

- One diploid sample, one platform and the first indexed FASTA sequence are supported. The implementation assumes valid coordinate-sorted BGZF BAM, ordinary BAM CIGARs, BAI indexing, a plain FASTA with standard line wrapping and a little-endian build host. There is no mixed-library, haploid, somatic, structural-variant or GPU mode.
- Direct gap seeds are limited to 150 bases. Short-read windows wider than 220 bases and long-read gap windows over 240 bases are skipped. Local reconstruction requires spanning reads. Long repeats, ambiguous mapping, nearby complex changes, incomplete read support and systematic sequencing errors can cause incorrect calls. The program relies on aligned reads and does not perform whole-region assembly. Confidence scores are uncalibrated, so QUAL is left missing.
- HiFi and ONT accuracy, speed and memory were not measured because the only supplied reads were Illumina. Real long-molecule linkage, high-error chemistry and behavior on other read-group headers therefore remain unverified. The diagnostic routing experiments above do not estimate performance for either technology.
- Accuracy on independent data, full chromosomes, unusual depth, other devices and cold-cache throughput were not measured. No other development set or hardware was supplied, and I did not flush system caches. Memory and compute grow with local read depth, read length, alignment complexity and worker count. No comparison with competing callers was run locally.
