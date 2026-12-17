#!/usr/bin/env python3

"""
Build an echtvar archive of Illumina's precomputed SpliceAI 1.3 scores (GRCh38, masked).

Illumina publishes the scores of the original SpliceAI as two VCFs, which are in the
references bucket: every substitution, and every insertion of one base and deletion of
one to four bases, within the genes of GENCODE v24's canonical transcripts. echtvar
annotates a VCF with such values from an archive, matching position, REF and ALT
exactly, and this script builds one archive of both files, `spliceai1`.

Without an option the script prints what a run does and submits nothing:

    python3 spliceai1_echtvar.py

A run goes through the analysis-runner, from a pushed commit of the repository that
holds this script, as the archives of AlphaGenome's scores were built:

    analysis-runner --dataset common --access-level test \\
        --output-dir references/spliceai/echtvar \\
        --description "SpliceAI 1.3 echtvar archive" \\
        python3 reference_generating_scripts/spliceai1_echtvar.py --launch

With --access-level test the archive goes to gs://cpg-common-test/<output-dir>/spliceai1/.

A run converts each chromosome in a job of its own, and a last job encodes the archive
from the 24 BCFs. A job that fails stops no other job. Each chromosome's files are kept in
the dataset's temporary bucket, in a folder named after the commit of the launch, and a
marker is written there once all of them have arrived. A launch starts no job for a
chromosome whose marker and files it finds. So a run that failed is launched again from
the same commit, with the same command, once its batch has ended, and converts only the
chromosomes that are missing. The bucket deletes a file eight days after it was written.
`--run` names the folder otherwise. A later commit that leaves the conversion as it was
is launched with `--run <the earlier commit>` and finds the chromosomes of that launch.

What a record of the files is, and what the archive keeps of it:

- A record is `CHROM POS . REF ALT . . SpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|
  DP_AG|DP_AL|DP_DG|DP_DL`: four delta scores of two decimals and, for each, the place
  of the splice site in bases from POS. Chromosomes are named without `chr`.
- An allele within two or three overlapping genes has one record for each gene, one
  after the other. The archive holds one set of values for an allele: of each of the
  four kinds the highest score with its distance, and of two equal scores the one with
  the greater distance, which is the rule of the tables' SpliceAI 2.0 columns. The
  symbols of the records are kept together, sorted and joined by `&`.
- A record whose REF is not the reference's sequence is counted and left out. No
  allele of a normalised VCF can match it.
- A record with an N in REF or ALT is counted and left out. The files hold no record
  for some stretches of bases, among them assembly gaps within genes, and write N for
  a base of such a stretch: in a deletion that runs into it, and in the
  substitutions, insertions and deletions at its last base. Where the reference has
  a base there, REF is not the reference's sequence. Where it has an N as well, the
  allele lies in a gap, and echtvar would store its N as T.
- The files hold an insertion or a deletion at every place where it can be written.
  Only the left-aligned record is kept, because echtvar is asked for left-aligned
  alleles. The records of the same change at another place, which can score it
  differently, are counted and left out. `bcftools norm` then has to find every
  sampled allele of the result left-aligned and on the reference.
- Records on other sequences than chr1 to chr22, chrX and chrY are not read. The files
  hold some on 18 alt and random contigs that their headers do not declare.

The steps `header`, `convert`, `config`, `written`, `check` and `receipt` run inside
the jobs, in the case annotation pipeline's tools image, which has Python, bcftools
and echtvar and no cloud SDK. They use the standard library alone.
"""

from __future__ import annotations

import argparse
import dataclasses
import datetime
import heapq
import json
import math
import pathlib
import re
import shlex
import subprocess
import sys
from collections.abc import Iterator, Mapping, Sequence
from typing import Any, TextIO

# The analysis-runner's driver image holds cpg_utils and the tools image does not, nor
# does a laptop that prints the plan. Only `--launch` needs it.
try:
    import cpg_utils
    import cpg_utils.config
    import cpg_utils.hail_batch
except ImportError:
    cpg_utils = None

ARCHIVE = 'spliceai1'
SOURCE_FOLDER = 'gs://cpg-common-main/references/ourdna_browser/v0/spliceai-resources/v1-3'
SOURCES = {
    'snv': 'spliceai_scores.masked.snv.hg38.vcf.gz',
    'indel': 'spliceai_scores.masked.indel.hg38.vcf.gz',
}
# The reference that the families' VCFs are normalised against.
REFERENCE = 'gs://cpg-common-main/references/hg38/v0/Homo_sapiens_assembly38.fasta'
# The case annotation pipeline's tools image at its release v0.7.0, by digest, and the
# commit of that release. It holds bcftools 1.21 and echtvar 0.2.4.
TOOLS_IMAGE = (
    'australia-southeast1-docker.pkg.dev/cpg-common/images-dev/case-annotation-tools'
    '@sha256:cc03cde15c203ff6668f9191208ccb9b9190676aeb10054d7cc335dc36dc42d3'
)
TOOLS_COMMIT = 'd04908eb457db57985f975e3bf1d9ed3587104ae'
OUTPUT_DIR = 'references/spliceai/echtvar'
# Where the converted chromosomes of a run are kept, in the dataset's temporary bucket.
KEPT_FOLDER = 'spliceai1_echtvar/converted'
# The sentence under which Illumina offers the scores. The case annotation pipeline reads
# the archive only if the description of every field that it reads ends with this sentence.
NOTICE = (
    'These annotations are free for academic and not-for-profit use; other use requires a '
    'commercial license from Illumina, Inc.'
)
TERMS = f"Illumina's precomputed SpliceAI scores. {NOTICE}"

CHROMOSOMES = (*(str(n) for n in range(1, 23)), 'X', 'Y')
# The four kinds of score, by the abbreviation the files use, in the files' order.
KINDS = {'AG': 'acceptor_gain', 'AL': 'acceptor_loss', 'DG': 'donor_gain', 'DL': 'donor_loss'}
# The files give a splice site within 50 bases of the allele.
MAX_DISTANCE = 50
# Of each chromosome, the first allele written and every further one in this many are
# read back from the archive.
SAMPLE_EVERY = 5000

# What the sizes and times of the plan rest on. The bytes are the objects' sizes and
# the records the counts of the two tabix indexes for chr1 to chr22, chrX and chrY,
# both read on 4 December 2026.
SOURCE_BYTES = {'snv': 28_603_380_090, 'indel': 68_811_283_171}
SOURCE_RECORDS = {'snv': 3_433_242_748, 'indel': 9_155_487_348}
LARGEST_CHROMOSOME_RECORDS = {'snv': 304_598_953, 'indel': 812_295_052}  # chr1
REFERENCE_BYTES = 3_249_912_778
# Measured on the first million records of each file (chr1:69,091-1,463,797), which
# gave 1,670,983 alleles: 983,002 and 695,381 before the 7,400 whose REF is not the
# reference; a BCF of 10.6 bytes an allele and an archive of 4.05. The sizes below are
# rounded up from that. All of chr21 gave 94,931,113 alleles of 125,402,167 records,
# in a BCF of 9.9 bytes an allele.
KEPT_SHARE = {'snv': 0.98, 'indel': 0.69}
BCF_BYTES_PER_ALLELE = 12.0
ARCHIVE_BYTES_PER_ALLELE = 5.0
# Converting all of chr21 took 10.3 minutes on a laptop (Apple M4 Max), with the files
# read from the bucket: 204,000 records a second. Python used one core for all of that
# time and the three bcftools 0.3 of a core together, so a convert job has 2 cores.
# Python held 163 MB for the 47 million bases of chr21.
CONVERT_CPU = 2
# The first run on Hail Batch converted sixteen chromosomes at a time on 16 cores and
# had read about 5.68 billion records after about nine hours. That is 11,000 records a
# second for each chromosome, on 16 cores where sixteen conversions use 20. A convert
# job that has the cores it uses is estimated from that at 14,000 records a second. No
# such job has run on Hail Batch.
CONVERT_RECORDS_PER_SECOND = 14_000
# echtvar encoded 540,000 alleles a second in the tools image under emulation on the
# same laptop, which is slower than the image runs on a cloud VM.
ENCODE_ALLELES_PER_SECOND = 540_000
# sha256sum is assumed to read 100 MB a second. It was not measured.
DIGEST_BYTES_PER_SECOND = 100e6
GIB = 2**30
SPARE_GIB = 20

_ENTRY = re.compile(
    r'SpliceAI=([ACGTN]+)\|([^\s|;=,&]+)'
    r'\|(-?[01]\.[0-9]{2})\|(-?[01]\.[0-9]{2})\|(-?[01]\.[0-9]{2})\|(-?[01]\.[0-9]{2})'
    r'\|(-?[0-9]{1,2})\|(-?[0-9]{1,2})\|(-?[0-9]{1,2})\|(-?[0-9]{1,2})'
)
# What bcftools 1.21, the tools image's, reports at the end of `norm`.
_NORM_LINE = re.compile(r'Lines\s+total/split/joined/realigned/removed/skipped:\s*(\d+)/(\d+)/(\d+)/(\d+)/(\d+)/(\d+)')
_COUNTS = (
    'records',
    'with_n',
    'ref_not_the_reference',
    'shifted',
    'alleles',
    'second_entries',
    'with_differing_scores',
)


def fields() -> list[dict[str, Any]]:
    """The encode configuration: each INFO field of the converted VCF and its name in the archive.

    echtvar stores a float as a whole number of 1/multiplier, cut down and not rounded, in 32-bit arithmetic. With a
    multiplier of 100 it returned 0.52 for 0.53. With 1000, every score from 0.00 to 1.00 comes back as itself once
    rounded to two decimals. The missing values are the ones with which echtvar writes `.` for an allele that the
    archive lacks.
    """
    note = f"of Illumina's precomputed SpliceAI 1.3 scores (masked, GENCODE v24, GRCh38). {NOTICE}"
    float_missing, int_missing = 0x7F800001, -(2**31)
    configured: list[dict[str, Any]] = [
        {
            'field': 'DS_MAX',
            'alias': f'{ARCHIVE}_max',
            'multiplier': 1000,
            'missing_value': float_missing,
            'description': f'The highest of the four delta scores {note}',
        }
    ]
    for short, kind in KINDS.items():
        configured.append(
            {
                'field': f'DS_{short}',
                'alias': f'{ARCHIVE}_{kind}',
                'multiplier': 1000,
                'missing_value': float_missing,
                'description': f'DS_{short}, the highest over the genes of the allele, {note}',
            }
        )
        configured.append(
            {
                'field': f'DP_{short}',
                'alias': f'{ARCHIVE}_{kind}_distance',
                'zigzag': True,
                'missing_value': int_missing,
                'description': f'DP_{short} of the entry that DS_{short} is of, {note}',
            }
        )
    configured.append(
        {
            'field': 'SYMBOLS',
            'alias': f'{ARCHIVE}_symbols',
            'missing_string': '.',
            'description': f"The gene symbols of the allele's entries, joined by &, {note}",
        }
    )
    return configured


def _index(reference: pathlib.Path) -> dict[str, tuple[int, int, int, int]]:
    """Each sequence of a FASTA with its length, offset, bases a line and bytes a line, from the `.fai` beside it."""
    entries = {}
    for line in pathlib.Path(f'{reference}.fai').read_text('utf-8').splitlines():
        name, length, offset, bases, width = line.split('\t')[:5]
        entries[name] = (int(length), int(offset), int(bases), int(width))
    return entries


def header_lines(reference: pathlib.Path) -> list[str]:
    """The header of the converted VCF, with the contigs chr1 to chr22, chrX and chrY of the reference.

    Raises:
        ValueError: if the reference's index lacks one of them.
    """
    index = _index(reference)
    if missing := [f'chr{c}' for c in CHROMOSOMES if f'chr{c}' not in index]:
        raise ValueError(f'{reference}.fai: no {", ".join(missing)}')
    lines = ['##fileformat=VCFv4.2', "##source=Illumina's precomputed SpliceAI 1.3 scores, masked, GRCh38"]
    lines += [f'##contig=<ID=chr{c},length={index[f"chr{c}"][0]}>' for c in CHROMOSOMES]
    for field in fields():
        name = field['field']
        kind = 'String' if name == 'SYMBOLS' else 'Integer' if name.startswith('DP_') else 'Float'
        lines.append(f'##INFO=<ID={name},Number=1,Type={kind},Description="{field["description"]}">')
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    return lines


def chromosome_sequence(reference: pathlib.Path, name: str) -> bytes:
    """One sequence of a FASTA in capitals, read through the `.fai` beside it.

    Raises:
        ValueError: if the index lacks the sequence, or the bytes read are not as many bases as it counts.
    """
    index = _index(reference)
    if name not in index:
        raise ValueError(f'{reference}.fai: no {name}')
    length, offset, bases, width = index[name]
    with reference.open('rb') as fasta:
        fasta.seek(offset)
        raw = fasta.read(length + (length - 1) // bases * (width - bases))
    sequence = raw.replace(b'\n', b'').replace(b'\r', b'').upper()
    if len(sequence) != length or b'>' in sequence:
        raise ValueError(f'{reference}: read {len(sequence)} bases of {name}, and its index counts {length}')
    return sequence


def _shape(kind: str, ref: str, alt: str) -> str | None:
    """Why the alleles are not what a file of this kind holds, or None if they are.

    The SNV file holds substitutions of one base. The indel file holds insertions of one base and deletions of one
    to four, each written with the base before it.
    """
    if kind == 'snv':
        return None if len(ref) == 1 and len(alt) == 1 and ref != alt else 'not a substitution of one base'
    if ref[0] != alt[0]:
        return 'REF and ALT do not start with the same base'
    if (len(ref), len(alt)) == (1, 2) or (len(alt) == 1 and 2 <= len(ref) <= 5):
        return None
    return 'not an insertion of one base or a deletion of one to four'


def alleles(
    kind: str, chromosome: str, lines: Iterator[str], sequence: bytes, counts: dict[str, int]
) -> Iterator[tuple[int, str]]:
    """The alleles of one chromosome of one file, each as its position and the record of the converted VCF.

    `lines` are the file's records of the chromosome, in the file's order, and `sequence` the chromosome's bases.
    The records of one allele are read together, wherever they stand among the records of their position, and give
    one record: of each kind the highest score with its distance, of two equal scores the one with the greater
    distance, and the highest score of all. `-0.00`, which the indel file writes for some scores, is 0.00.

    A record with an N in REF or ALT is left out, and so is a record whose REF is not the reference's sequence. So
    is an insertion or a deletion whose alleles end with the same base: it is not left-aligned, and the file holds
    the left-aligned record of the same change.
    `counts` is filled with what was read, left out and written.

    Raises:
        ValueError: if a record is not what the files' headers describe, or the positions are not in order.
    """
    counts.update(dict.fromkeys(_COUNTS, 0))
    held: dict[tuple[str, str], list[tuple[str, list[tuple[float, int]]]]] = {}
    position = 0

    def flush() -> Iterator[tuple[int, str]]:
        for (ref, alt), entries in held.items():
            counts['alleles'] += 1
            counts['second_entries'] += len(entries) - 1
            if len({tuple(score for score, _ in pairs) for _, pairs in entries}) > 1:
                counts['with_differing_scores'] += 1
            best = [max(pairs[i] for _, pairs in entries) for i in range(len(KINDS))]
            values = [f'DS_MAX={max(score for score, _ in best):.2f}']
            for short, (score, distance) in zip(KINDS, best, strict=True):
                values += [f'DS_{short}={score:.2f}', f'DP_{short}={distance}']
            values.append('SYMBOLS=' + '&'.join(sorted({symbol for symbol, _ in entries})))
            yield position, f'chr{chromosome}\t{position}\t.\t{ref}\t{alt}\t.\t.\t{";".join(values)}\n'
        held.clear()

    for line in lines:
        counts['records'] += 1
        cells = line.rstrip('\n').split('\t')
        where = f'record {counts["records"]} of {kind} on {chromosome}'
        if len(cells) != 8 or cells[0] != chromosome or not cells[1].isdigit():
            raise ValueError(f'{where}: not a record of the chromosome with eight columns: {line!r}')
        _, pos, _, ref, alt, _, _, info = cells
        if int(pos) < position:
            raise ValueError(f'{where}: position {pos} comes after {position}')
        if int(pos) > position:
            yield from flush()
            position = int(pos)
        entry = _ENTRY.fullmatch(info)
        if entry is None:
            raise ValueError(f'{where}: INFO is not one SpliceAI entry of two-decimal scores: {info!r}')
        if entry.group(1) != alt:
            raise ValueError(f'{where}: the entry is of the allele {entry.group(1)}, and ALT is {alt}')
        if problem := _shape(kind, ref, alt):
            raise ValueError(f'{where}: {ref}>{alt} is {problem}')
        scores = [float(entry.group(i)) for i in range(3, 7)]
        distances = [int(entry.group(i)) for i in range(7, 11)]
        if any(score < 0 or score > 1 for score in scores) or any(abs(d) > MAX_DISTANCE for d in distances):
            raise ValueError(f'{where}: a score outside 0 to 1 or a distance beyond {MAX_DISTANCE}: {info!r}')
        if 'N' in ref or 'N' in alt:
            counts['with_n'] += 1
            continue
        if sequence[position - 1 : position - 1 + len(ref)] != ref.encode():
            counts['ref_not_the_reference'] += 1
            continue
        if kind == 'indel' and ref[-1] == alt[-1]:
            counts['shifted'] += 1
            continue
        # abs() turns the -0.0 of `-0.00` into 0.0, which would otherwise print with its sign.
        pairs = [(abs(score), distance) for score, distance in zip(scores, distances, strict=True)]
        held.setdefault((ref, alt), []).append((entry.group(2), pairs))
    yield from flush()


def index_counts(vcf: str) -> dict[str, int]:
    """The records of each sequence of an indexed VCF, as its index counts them."""
    listed = subprocess.run(['bcftools', 'index', '-s', vcf], check=True, capture_output=True, text=True).stdout
    return {cells[0]: int(cells[2]) for cells in (line.split('\t') for line in listed.splitlines())}


def convert(
    chromosome: str, sources: Mapping[str, str], reference: pathlib.Path, out: TextIO, sample: TextIO
) -> dict[str, Any]:
    """Writes one chromosome's alleles of both files, in the order of their positions; returns the counts.

    `bcftools view` reads each file's records of the chromosome through the file's index. The first allele and
    every further one in SAMPLE_EVERY also go to `sample`, for the check of the archive.

    Raises:
        ValueError: as `alleles` does, and if a file's records of the chromosome are not as many as its index counts.
        subprocess.CalledProcessError: if bcftools fails to read a file.
    """
    sequence = chromosome_sequence(reference, f'chr{chromosome}')
    counts: dict[str, dict[str, int]] = {kind: {} for kind in sources}
    readers = {
        kind: subprocess.Popen(
            ['bcftools', 'view', '--no-version', '-H', '-r', chromosome, vcf], stdout=subprocess.PIPE, text=True
        )
        for kind, vcf in sources.items()
    }
    streams = []
    for kind, reader in readers.items():
        if reader.stdout is None:
            raise ValueError(f'{kind}: bcftools has no output to read')
        streams.append(alleles(kind, chromosome, iter(reader.stdout), sequence, counts[kind]))
    written = 0
    for _, record in heapq.merge(*streams, key=lambda allele: allele[0]):
        out.write(record)
        if written % SAMPLE_EVERY == 0:
            sample.write(record)
        written += 1
    for kind, vcf in sources.items():
        if status := readers[kind].wait():
            raise subprocess.CalledProcessError(status, readers[kind].args)
        expected = index_counts(vcf).get(chromosome, 0)
        if counts[kind]['records'] != expected:
            raise ValueError(
                f'{kind} on {chromosome}: read {counts[kind]["records"]} records, and the index counts {expected}'
            )
    return {'chromosome': f'chr{chromosome}', **counts, 'written': written}


def _table(path: pathlib.Path) -> Iterator[list[str]]:
    with path.open(encoding='utf-8') as lines:
        for line in lines:
            yield line.rstrip('\n').split('\t')


def check(written: pathlib.Path, returned: pathlib.Path, norm_log: str) -> str:
    """Compares sampled alleles of the converted VCFs with what the archive returned, and reads bcftools' verdict.

    Both files have the columns chromosome, position, REF and ALT and then the fields in the configuration's order,
    as `bcftools query` writes them. `norm_log` is what `bcftools norm --check-ref e` reported of the same alleles.

    Raises:
        ValueError: if the alleles differ, the archive returned no value or another value for a field, or bcftools
            had to move an allele, which then was not left-aligned.
    """
    names = [field['field'] for field in fields()]
    problems: list[str] = []
    compared = 0
    held = _table(returned)
    for row in _table(written):
        answer = next(held, None)
        if answer is None or answer[:4] != row[:4] or len(row) != 4 + len(names) or len(answer) != len(row):
            raise ValueError(f'row {compared + 1}: the archive was asked for {row[:4]} and answered {answer}')
        for name, value, back in zip(names, row[4:], answer[4:], strict=True):
            if back == '.':
                problems.append(f'{"-".join(row[:4])}: no {name}, which is {value}')
            elif name.startswith('DS_'):
                # A score comes back cut down by up to a thousandth, and rounds to what was written.
                if f'{float(back):.2f}' != f'{float(value):.2f}':
                    problems.append(f'{"-".join(row[:4])}: {name} is {back}, and was written as {value}')
            elif back != value:
                problems.append(f'{"-".join(row[:4])}: {name} is {back}, and was written as {value}')
        compared += 1
        if len(problems) >= 5:
            break
    if problems:
        raise ValueError(f'the archive does not return the converted records: {"; ".join(problems)}')
    if next(held, None) is not None:
        raise ValueError(f'the archive answered for more alleles than the {compared} it was asked for')
    if not compared:
        raise ValueError('no allele was sampled')
    found = _NORM_LINE.search(norm_log)
    if found is None:
        raise ValueError(f'bcftools norm did not end with the line counts of bcftools 1.21: {norm_log!r}')
    total, *changed = (int(n) for n in found.groups())
    if total != compared or any(changed):
        raise ValueError(
            f'bcftools norm read {total} of the {compared} sampled alleles and split, joined, realigned, removed or '
            f'skipped {changed} of them'
        )
    return (
        f'the archive returns the {compared} alleles of {ARCHIVE} that were compared, '
        'and bcftools norm finds each of them left-aligned and on the reference'
    )


def read_counts(path: pathlib.Path) -> dict[str, Any]:
    """One chromosome's counts, as its convert step wrote them.

    Raises:
        ValueError: if the file lacks a count that this script writes, as the file of another commit's script can.
    """
    counts = json.loads(path.read_text())
    lacking = [name for name in ('chromosome', 'written') if name not in counts]
    lacking += [f'{kind}.{name}' for kind in SOURCES for name in _COUNTS if name not in counts.get(kind, {})]
    if lacking:
        raise ValueError(f'{path}: no {", ".join(lacking)}')
    return counts


def written(bcfs: Sequence[str], counts: Sequence[pathlib.Path]) -> int:
    """The alleles of all chromosomes together, once every chromosome's files are found to belong together.

    The encode job starts with this step, because a chromosome's files may come from an earlier launch. Files
    that do not belong together then stop the job in its first seconds, and not after the hours of encoding.

    Raises:
        ValueError: if the counts are not those of chr1 to chr22, chrX and chrY in that order, a file lacks a
            count, or a BCF does not hold, by its index, as many records as its counts say were written.
        subprocess.CalledProcessError: if bcftools cannot read the index beside a BCF.
    """
    total = 0
    chromosomes = []
    for bcf, path in zip(bcfs, counts, strict=True):
        one = read_counts(path)
        chromosomes.append(one['chromosome'])
        held = int(subprocess.run(['bcftools', 'index', '-n', bcf], check=True, capture_output=True, text=True).stdout)
        if held != one['written']:
            raise ValueError(f'{bcf} holds {held} records, and {path} says that {one["written"]} were written')
        total += held
    if chromosomes != [f'chr{c}' for c in CHROMOSOMES]:
        raise ValueError(f'the counts are those of {", ".join(chromosomes)}, and not of every chromosome in order')
    return total


def receipt(
    archive: pathlib.Path,
    sha256: str,
    counts: Sequence[Mapping[str, Any]],
    sources: Mapping[str, Mapping[str, Any]],
    check_line: str,
    run: Mapping[str, Any],
) -> dict[str, Any]:
    """What is published beside the archive: where it came from, what was kept and left out, and the tools."""
    versions = {
        tool: subprocess.run(command, check=True, capture_output=True, text=True).stdout.splitlines()[0]
        for tool, command in {'echtvar': ['echtvar', '--version'], 'bcftools': ['bcftools', '--version']}.items()
    }
    return {
        'archive': ARCHIVE,
        'file': {'name': archive.name, 'bytes': archive.stat().st_size, 'sha256': sha256},
        'written': datetime.datetime.now(datetime.UTC).isoformat(timespec='seconds'),
        'sources': dict(sources),
        'alleles': sum(one['written'] for one in counts),
        'records': {kind: {name: sum(one[kind][name] for one in counts) for name in _COUNTS} for kind in SOURCES},
        'chromosomes': list(counts),
        'tools': {'versions': versions, **run.get('tools', {})},
        'script': run.get('script', {}),
        'check': check_line,
        'terms': TERMS,
    }


@dataclasses.dataclass(frozen=True)
class Job:
    """One job of the run: what it asks of Hail Batch, its commands, and how long it is expected to take."""

    name: str
    cpu: int
    storage_gib: int
    timeout_hours: int
    command: str
    expected_hours: float


@dataclasses.dataclass(frozen=True)
class Paths:
    """Where the jobs find the script and their inputs: Hail Batch's paths in a run, names in the plan."""

    script: str
    vcfs: Mapping[str, str]
    reference: str
    run: str


@dataclasses.dataclass(frozen=True)
class Converted:
    """One chromosome's files, where its convert job writes them or where the encode job reads them."""

    bcf: str
    index: str
    counts: str
    sample: str


# What follows `chr<N>.` in the names of a chromosome's files in the folder of its run. The index has to lie
# beside the BCF under this name for bcftools to find it.
CONVERTED = {'bcf': 'bcf', 'index': 'bcf.csi', 'counts': 'counts.json', 'sample': 'sample.txt'}
# The marker of a chromosome whose files are all in the folder, and the file of the sources' sizes and digests.
MARKER = 'complete'
SOURCE_RECORDS_NAME = 'sources.tsv'
PUBLISHED = (
    f'{ARCHIVE}.zip',
    f'{ARCHIVE}.zip.sha256',
    f'{ARCHIVE}.config.json',
    f'{ARCHIVE}.check.txt',
    'receipt.json',
    'TERMS.txt',
)


def _kept_alleles(records: Mapping[str, int]) -> float:
    return sum(records[kind] * KEPT_SHARE[kind] for kind in SOURCES)


def _convert_hours(records: Mapping[str, int]) -> float:
    return sum(records.values()) / CONVERT_RECORDS_PER_SECOND / 3600


def convert_job(paths: Paths, chromosome: str, out: Converted) -> Job:
    """The job that converts one chromosome to a BCF with its index, its counts and its sample of alleles.

    The job fails as soon as a step of the conversion does, and Hail Batch copies a job's files only if its
    commands succeeded. Every job is sized for chr1, the largest chromosome, and may run for four days: chr1 is
    expected to take one, at a rate that no job of this size has shown yet.
    """
    q = shlex.quote
    sources = ' '.join(f'--{kind} {q(vcf)}' for kind, vcf in paths.vcfs.items())
    name = f'chr{chromosome}'
    command = f"""
set -euo pipefail
mkdir -p "$BATCH_TMPDIR/work"
cd "$BATCH_TMPDIR/work"
python3 {q(paths.script)} header --reference {q(paths.reference)} > header.vcf
python3 {q(paths.script)} convert --chromosome {chromosome} {sources} --reference {q(paths.reference)} \\
        --counts {name}.counts.json --sample {name}.sample.txt \\
    | cat header.vcf - \\
    | bcftools view --no-version -Ob --write-index -o {name}.bcf
mv {name}.bcf {q(out.bcf)}
mv {name}.bcf.csi {q(out.index)}
mv {name}.counts.json {q(out.counts)}
mv {name}.sample.txt {q(out.sample)}
"""
    storage = SPARE_GIB + math.ceil(
        (
            sum(SOURCE_BYTES.values())
            + REFERENCE_BYTES
            + _kept_alleles(LARGEST_CHROMOSOME_RECORDS) * BCF_BYTES_PER_ALLELE
        )
        / GIB
    )
    return Job(f'Convert {name}', CONVERT_CPU, storage, 96, command, _convert_hours(LARGEST_CHROMOSOME_RECORDS))


def sources_job(paths: Paths, out: str) -> Job:
    """The job that writes the size and SHA-256 of each of the two files, for the receipt."""
    q = shlex.quote
    digests = '\n'.join(
        f"""printf '%s\\t%s\\t%s\\n' {kind} "$(stat -c %s {q(vcf)})" "$(sha256sum < {q(vcf)} | cut -d' ' -f1)" """
        f'>> {q(out)}'
        for kind, vcf in paths.vcfs.items()
    )
    command = f"""
set -euo pipefail
{digests}
"""
    storage = SPARE_GIB + math.ceil(sum(SOURCE_BYTES.values()) / GIB)
    hours = sum(SOURCE_BYTES.values()) / DIGEST_BYTES_PER_SECOND / 3600
    return Job('Digest the SpliceAI 1.3 files', 1, storage, 12, command, hours)


def encode_job(
    paths: Paths, converted: Mapping[str, Converted], source_records: str, published: Mapping[str, str]
) -> Job:
    """The job that encodes the archive from the BCFs, reads the sample back and hands on what is published."""
    q = shlex.quote
    bcfs = ' '.join(q(converted[c].bcf) for c in CHROMOSOMES)
    counts = ' '.join(q(converted[c].counts) for c in CHROMOSOMES)
    samples = ' '.join(q(converted[c].sample) for c in CHROMOSOMES)
    as_written = '\\t'.join(f'%INFO/{field["field"]}' for field in fields())
    as_returned = '\\t'.join(f'%INFO/{field["alias"]}' for field in fields())
    out = published
    command = f"""
set -euo pipefail
mkdir -p "$BATCH_TMPDIR/work"
cd "$BATCH_TMPDIR/work"
python3 {q(paths.script)} config > {ARCHIVE}.config.json
# Every chromosome's files are looked at before the hours of encoding.
written=$(python3 {q(paths.script)} written --bcfs {bcfs} --counts {counts})
if ! echtvar encode {ARCHIVE}.zip {ARCHIVE}.config.json {bcfs} 2> encode.log; then
    cat encode.log >&2
    exit 1
fi
cat encode.log >&2
# echtvar ends with the number of records that it encoded.
if ! grep -q -F "wrote $written total variants" encode.log; then
    echo "error: echtvar did not encode the $written alleles that were converted" >&2
    exit 1
fi
digest=$(sha256sum < {ARCHIVE}.zip | cut -d' ' -f1)
printf '%s  %s\\n' "$digest" {ARCHIVE}.zip > {ARCHIVE}.zip.sha256
# The sampled alleles, without their values, get the archive's values, and bcftools norm reads them too.
python3 {q(paths.script)} header --reference {q(paths.reference)} | cat - {samples} \\
    | bcftools view --no-version -Ob -o sample.bcf
bcftools annotate --no-version -x INFO -Ob -o sample.alleles.bcf sample.bcf
echtvar anno -e {ARCHIVE}.zip sample.alleles.bcf sample.annotated.bcf
bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t{as_written}\\n' sample.bcf > sample.written.tsv
bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t{as_returned}\\n' sample.annotated.bcf > sample.returned.tsv
bcftools norm --no-version -f {q(paths.reference)} --check-ref e -Ou sample.alleles.bcf 2> sample.norm.log > /dev/null
python3 {q(paths.script)} check --written sample.written.tsv --returned sample.returned.tsv \\
    --norm-log sample.norm.log > {ARCHIVE}.check.txt
cat {ARCHIVE}.check.txt
python3 {q(paths.script)} receipt --archive {ARCHIVE}.zip --sha256 "$digest" --check {ARCHIVE}.check.txt \\
    --source-records {q(source_records)} --run {q(paths.run)} --counts {counts} > receipt.json
printf '%s\\n' {q(TERMS)} > TERMS.txt
cp {ARCHIVE}.zip.sha256 {q(out[f'{ARCHIVE}.zip.sha256'])}
cp {ARCHIVE}.config.json {q(out[f'{ARCHIVE}.config.json'])}
cp {ARCHIVE}.check.txt {q(out[f'{ARCHIVE}.check.txt'])}
cp receipt.json {q(out['receipt.json'])}
cp TERMS.txt {q(out['TERMS.txt'])}
mv {ARCHIVE}.zip {q(out[f'{ARCHIVE}.zip'])}
"""
    kept = _kept_alleles(SOURCE_RECORDS)
    hours = kept / ENCODE_ALLELES_PER_SECOND / 3600
    storage = SPARE_GIB + math.ceil(
        (REFERENCE_BYTES + kept * (BCF_BYTES_PER_ALLELE + 2 * ARCHIVE_BYTES_PER_ALLELE)) / GIB
    )
    return Job('Encode and check SpliceAI 1.3', 4, storage, 48, command, hours)


def marker_command(made: Mapping[str, str], out: str) -> str:
    """The command of the job that marks a chromosome whose convert job has succeeded, with what converted it."""
    return f"printf '%s\\n' {shlex.quote(json.dumps(made))} > {shlex.quote(out)}\n"


def print_plan(reference: str, tools_image: str) -> None:
    """Prints what `--launch` would submit, with names in place of Hail Batch's paths. Submits and reads nothing."""
    paths = Paths(
        script='spliceai1_echtvar.py',
        vcfs={kind: f'<inputs>/{name}' for kind, name in SOURCES.items()},
        reference='<inputs>/' + reference.rsplit('/', 1)[1],
        run='<inputs>/run.json',
    )
    converted = {
        c: Converted(**{file: f'<kept>/chr{c}.{suffix}' for file, suffix in CONVERTED.items()}) for c in CHROMOSOMES
    }
    largest = CHROMOSOMES[0]
    converting = convert_job(paths, largest, converted[largest])
    digesting = sources_job(paths, f'<kept>/{SOURCE_RECORDS_NAME}')
    encoding = encode_job(
        paths, converted, f'<kept>/{SOURCE_RECORDS_NAME}', {name: f'<published>/{name}' for name in PUBLISHED}
    )
    kept = _kept_alleles(SOURCE_RECORDS)
    records = sum(SOURCE_RECORDS.values())
    print('DRY: nothing is submitted, read or written. With --launch, inside the analysis-runner, these jobs run.\n')
    print('Inputs, which Hail Batch copies to the disk of each job that names them:')
    for kind, name in SOURCES.items():
        print(f'  {SOURCE_FOLDER}/{name} (+ .tbi)  {SOURCE_BYTES[kind]:,} bytes, {SOURCE_RECORDS[kind]:,} records')
    print(f'  {reference} (+ .fai)  {REFERENCE_BYTES:,} bytes')
    print(f'\nOutput, with --dataset common --access-level test --output-dir {OUTPUT_DIR}:')
    for name in PUBLISHED:
        print(f'  gs://cpg-common-test/{OUTPUT_DIR}/{ARCHIVE}/{name}')
    print(
        f'\nKept for a later launch, as <kept>/ below: gs://cpg-common-test-tmp/{KEPT_FOLDER}/<run>/, where <run> '
        'is the commit of the launch unless --run names it:'
    )
    print(f'  chr<N>.{", chr<N>.".join(CONVERTED.values())} and, after them, chr<N>.{MARKER}')
    print(f'  {SOURCE_RECORDS_NAME}')
    print(
        'A launch starts no convert job for a chromosome whose five files are there, and no digest job if '
        f'{SOURCE_RECORDS_NAME} is.'
    )
    print(f'\nTools image: {tools_image}')
    print(
        f'\nSizes, estimated from the first million records of each file: {kept / 1e9:.1f} billion alleles kept of '
        f'{records / 1e9:.2f} billion records, BCFs of up to {kept * BCF_BYTES_PER_ALLELE / GIB:.0f} GiB and an '
        f'archive of up to {kept * ARCHIVE_BYTES_PER_ALLELE / GIB:.0f} GiB.'
    )
    print(
        'Times. Measured: all of chr21, 125 million records, converts in 10.3 minutes on a laptop, where Python '
        'uses one core and bcftools a third of one. The first run on Hail Batch, which converted sixteen '
        'chromosomes at a time on 16 cores, had read about 5.68 billion records after about nine hours. Estimated '
        f'from the two: a convert job reads {CONVERT_RECORDS_PER_SECOND:,} records a second. No convert job of this '
        'size and no encode job has run on Hail Batch.'
    )

    def show(job: Job, title: str, expected: str) -> None:
        print(
            f'\n=== Job: {title}\n    machine: {job.cpu} {"core" if job.cpu == 1 else "cores"}, memory "standard" (3.75 GiB a core), '
            f'{job.storage_gib} GiB of storage, a standard VM (not spot), stopped after {job.timeout_hours} hours\n'
            f'    expected: {expected}'
        )
        print(job.command)

    convert_hours = _convert_hours(SOURCE_RECORDS)
    show(
        converting,
        f'{converting.name}, and one such job for each of the other {len(CHROMOSOMES) - 1} chromosomes',
        f'about {converting.expected_hours:.1f} hours for chr{largest}, the largest, and {convert_hours:.0f} hours '
        f'for the {len(CHROMOSOMES)} jobs together, which run side by side',
    )
    print(
        f'=== Job: Mark chr<N> converted, one after each convert job that has succeeded\n'
        f'    machine: a quarter of a core, a standard VM (not spot)\n\n'
        + marker_command(
            {'commit': '<commit of the launch>', 'tools_image': tools_image, 'reference': reference},
            f'<kept>/chr<N>.{MARKER}',
        )
    )
    show(digesting, digesting.name, f'about {digesting.expected_hours:.1f} hours, beside the convert jobs')
    show(
        encoding,
        f'{encoding.name}, after every convert job',
        f'about {encoding.expected_hours:.1f} hours, at a rate measured under emulation on a laptop',
    )
    wall = converting.expected_hours + encoding.expected_hours
    core_hours = (
        converting.cpu * convert_hours + digesting.cpu * digesting.expected_hours + encoding.cpu * encoding.expected_hours
    )
    disk_hours = (
        converting.storage_gib * convert_hours
        + digesting.storage_gib * digesting.expected_hours
        + encoding.storage_gib * encoding.expected_hours
    )
    print(
        f'Time: about {wall:.0f} hours from the launch to the archive, if every job starts at once: chr{largest} '
        'and then the encoding. Hail Batch also copies the inputs to each job, which is not in these numbers and '
        'was not measured.'
    )
    print(
        f'Cost: about {core_hours:.0f} core-hours and {disk_hours:,.0f} GiB-hours of disk on standard VMs, both '
        "estimates. Hail Batch bills them at the deployment's rates, which this script does not know: read the "
        "batch's cost in Hail Batch's interface."
    )
    print(
        '\nTo launch, from a pushed commit of the repository that holds the script. This is a billed run, which a '
        'maintainer approves. The same command, from the same commit, launches a run again that has failed:\n\n'
        '    analysis-runner --dataset common --access-level test \\\n'
        f'        --output-dir {OUTPUT_DIR} \\\n'
        '        --description "SpliceAI 1.3 echtvar archive" \\\n'
        '        python3 reference_generating_scripts/spliceai1_echtvar.py --launch'
    )


def launch(reference: str, tools_image: str, run_name: str | None) -> None:
    """Submits the jobs to Hail Batch: a convert job for each chromosome that the run's folder lacks, and the rest.

    A chromosome's files reach the folder when its convert job has succeeded, and a job that depends on it then
    writes the marker. Hail Batch counts a job as succeeded once all of its files are copied, so a marker says
    that the chromosome's files were all there and are those of one job. The marker is the youngest of them, and
    the bucket deletes by age, so a chromosome counts as converted only if its four files are there as well. The
    encode job reads every chromosome from the folder, whichever launch converted it, and waits for the markers
    of this one.

    Every job runs on a standard VM. A convert job could run on a spot VM, because Hail Batch starts a reclaimed
    job again from its beginning and keeps no file of the lost attempt. It does not, because the job of chr1 runs
    for most of a day, and every reclaim would cost the hours that it had run.

    Raises:
        RuntimeError: outside the analysis-runner's driver image, which holds cpg_utils.
        ValueError: if the image is not named by its digest, the archive's folder already holds a file, or the
            run's folder holds a chromosome that was converted with another image or reference.
    """
    if cpg_utils is None:
        raise RuntimeError('--launch runs inside the analysis-runner, whose driver image holds cpg_utils')
    if not re.fullmatch(r'[^\s@]+@sha256:[0-9a-f]{64}', tools_image):
        raise ValueError(f'--tools-image {tools_image} is not an image by its digest, <image>@sha256:<digest>')
    folder = cpg_utils.config.output_path(ARCHIVE)
    if cpg_utils.to_path(folder).exists():
        raise ValueError(f'{folder} already holds files. A run publishes into an empty folder only')
    here = pathlib.Path(__file__).resolve()
    guid = cpg_utils.config.config_retrieve(['workflow', 'ar-guid'])
    run_tmp = cpg_utils.config.dataset_path(f'spliceai1_echtvar/{guid}', category='tmp')
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=here.parent, text=True).strip()
    kept = cpg_utils.config.dataset_path(f'{KEPT_FOLDER}/{run_name or commit}', category='tmp')
    run = {
        'tools': {'image': tools_image, 'pipeline_commit': TOOLS_COMMIT},
        'script': {
            'script': here.name,
            'commit': commit,
            'analysis_runner': guid,
            'access_level': cpg_utils.config.config_retrieve(['workflow', 'access_level']),
            'reference': reference,
        },
    }
    for name, text in {here.name: here.read_text('utf-8'), 'run.json': json.dumps(run, indent=2)}.items():
        with cpg_utils.to_path(f'{run_tmp}/{name}').open('w') as handle:
            handle.write(text)

    batch = cpg_utils.hail_batch.get_batch(name='SpliceAI 1.3 echtvar archive')
    vcfs = {
        kind: batch.read_input_group(
            **{'vcf.gz': f'{SOURCE_FOLDER}/{name}', 'vcf.gz.tbi': f'{SOURCE_FOLDER}/{name}.tbi'}
        )['vcf.gz']
        for kind, name in SOURCES.items()
    }
    fasta = batch.read_input_group(**{'fasta': reference, 'fasta.fai': f'{reference}.fai'})['fasta']
    paths = Paths(
        script=str(batch.read_input(f'{run_tmp}/{here.name}')),
        vcfs={kind: str(vcf) for kind, vcf in vcfs.items()},
        reference=str(fasta),
        run=str(batch.read_input(f'{run_tmp}/run.json')),
    )

    def submit(job: Any, planned: Job) -> None:
        job.image(tools_image)
        job.cpu(planned.cpu)
        job.memory('standard')
        job.storage(f'{planned.storage_gib}Gi')
        job.timeout(planned.timeout_hours * 3600)
        job.spot(False)
        job.command(planned.command)

    made = {'commit': commit, 'tools_image': tools_image, 'reference': reference}
    awaited = []
    converted = {}
    for c in CHROMOSOMES:
        stem = f'{kept}/chr{c}'
        if all(cpg_utils.to_path(f'{stem}.{suffix}').exists() for suffix in (MARKER, *CONVERTED.values())):
            found = json.loads(cpg_utils.to_path(f'{stem}.{MARKER}').read_text())
            if any(found[key] != made[key] for key in ('tools_image', 'reference')):
                raise ValueError(
                    f'{stem}.* were converted with {found}, and this launch has {made}. A launch finds the '
                    'chromosomes of an earlier one again only with the same image and reference'
                )
            print(f'chr{c}: no job, {stem}.* were converted by the launch at commit {found["commit"]}')
        else:
            converting = batch.new_bash_job(f'Convert chr{c}', attributes={'tool': 'bcftools'})
            converting.declare_resource_group(out={suffix: '{root}.' + suffix for suffix in CONVERTED.values()})
            out = Converted(**{file: str(converting.out[suffix]) for file, suffix in CONVERTED.items()})
            submit(converting, convert_job(paths, c, out))
            batch.write_output(converting.out, stem)
            marking = batch.new_bash_job(f'Mark chr{c} converted')
            marking.image(tools_image)
            marking.cpu(0.25)
            marking.spot(False)
            marking.depends_on(converting)
            marking.command(marker_command(made, str(marking.marker)))
            batch.write_output(marking.marker, f'{stem}.{MARKER}')
            awaited.append(marking)
        files = batch.read_input_group(**{suffix: f'{stem}.{suffix}' for suffix in CONVERTED.values()})
        converted[c] = Converted(**{file: str(files[suffix]) for file, suffix in CONVERTED.items()})
    source_records = f'{kept}/{SOURCE_RECORDS_NAME}'
    if cpg_utils.to_path(source_records).exists():
        print(f'no digest job, {source_records} is there')
    else:
        digesting = batch.new_bash_job('Digest the SpliceAI 1.3 files', attributes={'tool': 'sha256sum'})
        submit(digesting, sources_job(paths, str(digesting.sources)))
        batch.write_output(digesting.sources, source_records)
        awaited.append(digesting)
    encoding = batch.new_bash_job('Encode and check SpliceAI 1.3', attributes={'tool': 'echtvar'})
    encoding.depends_on(*awaited)
    published = {name: re.sub(r'\W', '_', name) for name in PUBLISHED}
    submit(
        encoding,
        encode_job(
            paths,
            converted,
            str(batch.read_input(source_records)),
            {name: str(encoding[resource]) for name, resource in published.items()},
        ),
    )
    for name, resource in published.items():
        batch.write_output(encoding[resource], cpg_utils.config.output_path(f'{ARCHIVE}/{name}'))
    batch.run(wait=False)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or '').split('\n\n')[0].strip())
    parser.add_argument('--launch', action='store_true', help='submit the jobs; without it the plan is printed')
    parser.add_argument('--reference', default=REFERENCE, help="the reference that the families' VCFs are called against")
    parser.add_argument('--tools-image', default=TOOLS_IMAGE, help='the tools image, as <image>@sha256:<digest>')
    parser.add_argument(
        '--run',
        help="the name of the folder that keeps the run's converted chromosomes; the commit of the launch if not given",
    )
    steps = parser.add_subparsers(dest='step', metavar='step', help='a step of a job; see the module text')

    step = steps.add_parser('header')
    step.add_argument('--reference', type=pathlib.Path, required=True)
    step = steps.add_parser('convert')
    step.add_argument('--chromosome', required=True, choices=CHROMOSOMES)
    for kind in SOURCES:
        step.add_argument(f'--{kind}', required=True, help=f'the {kind} file, with its index beside it')
    step.add_argument('--reference', type=pathlib.Path, required=True)
    step.add_argument('--counts', type=pathlib.Path, required=True)
    step.add_argument('--sample', type=pathlib.Path, required=True)
    steps.add_parser('config')
    step = steps.add_parser('written')
    step.add_argument('--bcfs', nargs='+', required=True, help='the BCF of each chromosome, with its index beside it')
    step.add_argument('--counts', type=pathlib.Path, nargs='+', required=True)
    step = steps.add_parser('check')
    step.add_argument('--written', type=pathlib.Path, required=True)
    step.add_argument('--returned', type=pathlib.Path, required=True)
    step.add_argument('--norm-log', type=pathlib.Path, required=True)
    step = steps.add_parser('receipt')
    step.add_argument('--archive', type=pathlib.Path, required=True)
    step.add_argument('--sha256', required=True)
    step.add_argument('--check', type=pathlib.Path, required=True)
    step.add_argument('--source-records', type=pathlib.Path, required=True)
    step.add_argument('--run', type=pathlib.Path, required=True)
    step.add_argument('--counts', type=pathlib.Path, nargs='+', required=True)
    args = parser.parse_args(argv)

    if args.step == 'header':
        print('\n'.join(header_lines(args.reference)))
    elif args.step == 'convert':
        sources = {kind: getattr(args, kind) for kind in SOURCES}
        with args.sample.open('w', encoding='utf-8') as sample:
            counts = convert(args.chromosome, sources, args.reference, sys.stdout, sample)
        sys.stdout.flush()
        args.counts.write_text(json.dumps(counts) + '\n')
    elif args.step == 'config':
        print(json.dumps(fields(), indent=2))
    elif args.step == 'written':
        print(written(args.bcfs, args.counts))
    elif args.step == 'check':
        print(check(args.written, args.returned, args.norm_log.read_text()))
    elif args.step == 'receipt':
        described = {
            kind: {'url': f'{SOURCE_FOLDER}/{SOURCES[kind]}', 'bytes': int(size), 'sha256': digest}
            for kind, size, digest in _table(args.source_records)
        }
        document = receipt(
            args.archive,
            args.sha256,
            [read_counts(path) for path in args.counts],
            described,
            args.check.read_text().strip(),
            json.loads(args.run.read_text()),
        )
        print(json.dumps(document, indent=2))
    elif args.launch:
        launch(args.reference, args.tools_image, args.run)
    else:
        print_plan(args.reference, args.tools_image)


if __name__ == '__main__':
    main()
