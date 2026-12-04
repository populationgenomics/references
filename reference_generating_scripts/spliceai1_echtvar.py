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
LARGEST_CHROMOSOME_RECORDS = 304_598_953 + 812_295_052  # chr1
REFERENCE_BYTES = 3_249_912_778
# Measured on the first million records of each file (chr1:69,091-1,463,797), which
# gave 1,670,983 alleles: 983,002 and 695,381 before the 7,400 whose REF is not the
# reference; a BCF of 10.6 bytes an allele and an archive of 4.05. The sizes below are
# rounded up from that. Whole chromosomes were not measured.
KEPT_SHARE = {'snv': 0.98, 'indel': 0.69}
BCF_BYTES_PER_ALLELE = 12.0
ARCHIVE_BYTES_PER_ALLELE = 5.0
# One chromosome's conversion read 182,000 records a second on a laptop (Apple M4 Max).
# A core of a cloud VM is assumed, not measured, to do half of that.
CONVERT_RECORDS_PER_SECOND = 90_000
# echtvar encoded 540,000 alleles a second in the tools image under emulation on the
# same laptop, which is slower than the image runs on a cloud VM.
ENCODE_ALLELES_PER_SECOND = 540_000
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
    """Where the jobs find their inputs and write their outputs: Hail Batch's paths in a run, names in the plan."""

    script: str
    vcfs: Mapping[str, str]
    reference: str
    bcfs: Mapping[str, str]
    counts: Mapping[str, str]
    samples: Mapping[str, str]
    source_records: str
    run: str
    published: Mapping[str, str]


PUBLISHED = (
    f'{ARCHIVE}.zip',
    f'{ARCHIVE}.zip.sha256',
    f'{ARCHIVE}.config.json',
    f'{ARCHIVE}.check.txt',
    'receipt.json',
    'TERMS.txt',
)


def _kept_alleles() -> float:
    return sum(SOURCE_RECORDS[kind] * KEPT_SHARE[kind] for kind in SOURCES)


def convert_job(paths: Paths, cpu: int) -> Job:
    """The job that converts every chromosome to a BCF, as many at a time as it has cores."""
    q = shlex.quote
    sources = ' '.join(f'--{kind} {q(vcf)}' for kind, vcf in paths.vcfs.items())
    digests = '\n'.join(
        f"""printf '%s\\t%s\\t%s\\n' {kind} "$(stat -c %s {q(vcf)})" "$(sha256sum < {q(vcf)} | cut -d' ' -f1)" """
        f'>> {q(paths.source_records)}'
        for kind, vcf in paths.vcfs.items()
    )
    copies = '\n'.join(
        f'mv chr{c}.bcf {q(paths.bcfs[c])}\n'
        f'mv chr{c}.counts.json {q(paths.counts[c])}\n'
        f'mv chr{c}.sample.txt {q(paths.samples[c])}'
        for c in CHROMOSOMES
    )
    command = f"""
set -euo pipefail
mkdir -p "$BATCH_TMPDIR/work"
cd "$BATCH_TMPDIR/work"
python3 {q(paths.script)} header --reference {q(paths.reference)} > header.vcf
one_chromosome() {{
    set -euo pipefail
    python3 {q(paths.script)} convert --chromosome "$1" {sources} --reference {q(paths.reference)} \\
            --counts "chr$1.counts.json" --sample "chr$1.sample.txt" \\
        | cat header.vcf - \\
        | bcftools view --no-version -Ob -o "chr$1.bcf"
}}
export -f one_chromosome
printf '%s\\n' {' '.join(CHROMOSOMES)} | xargs -P {cpu} -I CHROMOSOME bash -c 'one_chromosome CHROMOSOME'
# The size and SHA-256 of each file as this job read it, for the receipt.
{digests}
{copies}
"""
    records = sum(SOURCE_RECORDS.values())
    # A chromosome is one stream, so the job takes at least as long as chr1 does.
    hours = max(records / cpu, LARGEST_CHROMOSOME_RECORDS) / CONVERT_RECORDS_PER_SECOND / 3600
    storage = SPARE_GIB + math.ceil(
        (sum(SOURCE_BYTES.values()) + REFERENCE_BYTES + _kept_alleles() * BCF_BYTES_PER_ALLELE) / GIB
    )
    return Job('Convert SpliceAI 1.3', cpu, storage, 48, command, hours)


def encode_job(paths: Paths) -> Job:
    """The job that encodes the archive from the BCFs, reads the sample back and hands on what is published."""
    q = shlex.quote
    bcfs = ' '.join(q(paths.bcfs[c]) for c in CHROMOSOMES)
    counts = ' '.join(q(paths.counts[c]) for c in CHROMOSOMES)
    samples = ' '.join(q(paths.samples[c]) for c in CHROMOSOMES)
    as_written = '\\t'.join(f'%INFO/{field["field"]}' for field in fields())
    as_returned = '\\t'.join(f'%INFO/{field["alias"]}' for field in fields())
    out = paths.published
    command = f"""
set -euo pipefail
mkdir -p "$BATCH_TMPDIR/work"
cd "$BATCH_TMPDIR/work"
python3 {q(paths.script)} config > {ARCHIVE}.config.json
written=$(python3 {q(paths.script)} written {counts})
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
    --source-records {q(paths.source_records)} --run {q(paths.run)} --counts {counts} > receipt.json
printf '%s\\n' {q(TERMS)} > TERMS.txt
cp {ARCHIVE}.zip.sha256 {q(out[f'{ARCHIVE}.zip.sha256'])}
cp {ARCHIVE}.config.json {q(out[f'{ARCHIVE}.config.json'])}
cp {ARCHIVE}.check.txt {q(out[f'{ARCHIVE}.check.txt'])}
cp receipt.json {q(out['receipt.json'])}
cp TERMS.txt {q(out['TERMS.txt'])}
mv {ARCHIVE}.zip {q(out[f'{ARCHIVE}.zip'])}
"""
    kept = _kept_alleles()
    hours = kept / ENCODE_ALLELES_PER_SECOND / 3600
    storage = SPARE_GIB + math.ceil(
        (REFERENCE_BYTES + kept * (BCF_BYTES_PER_ALLELE + 2 * ARCHIVE_BYTES_PER_ALLELE)) / GIB
    )
    return Job('Encode and check SpliceAI 1.3', 4, storage, 48, command, hours)


def print_plan(reference: str, tools_image: str, cpu: int) -> None:
    """Prints what `--launch` would submit, with names in place of Hail Batch's paths. Submits and reads nothing."""
    paths = Paths(
        script='spliceai1_echtvar.py',
        vcfs={kind: f'<inputs>/{name}' for kind, name in SOURCES.items()},
        reference='<inputs>/' + reference.rsplit('/', 1)[1],
        bcfs={c: f'<convert>/chr{c}.bcf' for c in CHROMOSOMES},
        counts={c: f'<convert>/chr{c}.counts.json' for c in CHROMOSOMES},
        samples={c: f'<convert>/chr{c}.sample.txt' for c in CHROMOSOMES},
        source_records='<convert>/sources.tsv',
        run='<inputs>/run.json',
        published={name: f'<published>/{name}' for name in PUBLISHED},
    )
    jobs = [convert_job(paths, cpu), encode_job(paths)]
    kept = _kept_alleles()
    print('DRY: nothing is submitted, read or written. With --launch, inside the analysis-runner, these jobs run.\n')
    print('Inputs, which Hail Batch copies to the disk of a job that names them:')
    for kind, name in SOURCES.items():
        print(f'  {SOURCE_FOLDER}/{name} (+ .tbi)  {SOURCE_BYTES[kind]:,} bytes, {SOURCE_RECORDS[kind]:,} records')
    print(f'  {reference} (+ .fai)  {REFERENCE_BYTES:,} bytes')
    print(f'\nOutput, with --dataset common --access-level test --output-dir {OUTPUT_DIR}:')
    for name in PUBLISHED:
        print(f'  gs://cpg-common-test/{OUTPUT_DIR}/{ARCHIVE}/{name}')
    print(f'\nTools image: {tools_image}')
    print(
        f'\nEstimates, from the first million records of each file: {kept / 1e9:.1f} billion alleles kept of '
        f'{sum(SOURCE_RECORDS.values()) / 1e9:.2f} billion records, BCFs of up to '
        f'{kept * BCF_BYTES_PER_ALLELE / GIB:.0f} GiB and an archive of up to '
        f'{kept * ARCHIVE_BYTES_PER_ALLELE / GIB:.0f} GiB. No job has run on Hail Batch, and the times rest on rates '
        'measured on a laptop.'
    )
    for job in jobs:
        print(
            f'\n=== Job: {job.name}\n    machine: {job.cpu} cores, memory "standard" (3.75 GiB a core), '
            f'{job.storage_gib} GiB of storage, a standard VM (not spot), stopped after {job.timeout_hours} hours\n'
            f'    expected: about {job.expected_hours:.1f} hours'
        )
        print(job.command)
    core_hours = sum(job.cpu * job.expected_hours for job in jobs)
    disk_hours = sum(job.storage_gib * job.expected_hours for job in jobs)
    print(
        f'Cost: about {core_hours:.0f} core-hours and {disk_hours:,.0f} GiB-hours of disk on standard VMs, both '
        "estimates. Hail Batch bills them at the deployment's rates, which this script does not know: read the "
        "batch's cost in Hail Batch's interface."
    )
    print(
        '\nTo launch, from a pushed commit of the repository that holds the script. This is a billed run, which a '
        'maintainer approves:\n\n'
        '    analysis-runner --dataset common --access-level test \\\n'
        f'        --output-dir {OUTPUT_DIR} \\\n'
        '        --description "SpliceAI 1.3 echtvar archive" \\\n'
        '        python3 reference_generating_scripts/spliceai1_echtvar.py --launch'
    )


def launch(reference: str, tools_image: str, cpu: int) -> None:
    """Submits the two jobs to Hail Batch. Runs inside the analysis-runner.

    Both jobs run on standard VMs: each holds the whole of its work, which a reclaimed spot VM would lose.

    Raises:
        RuntimeError: outside the analysis-runner's driver image, which holds cpg_utils.
        ValueError: if the image is not named by its digest, or the archive's folder already holds a file.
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
    run = {
        'tools': {'image': tools_image, 'pipeline_commit': TOOLS_COMMIT},
        'script': {
            'script': here.name,
            'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=here.parent, text=True).strip(),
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
    converting = batch.new_bash_job('Convert SpliceAI 1.3', attributes={'tool': 'bcftools'})
    encoding = batch.new_bash_job('Encode and check SpliceAI 1.3', attributes={'tool': 'echtvar'})
    published = {name: re.sub(r'\W', '_', name) for name in PUBLISHED}
    paths = Paths(
        script=str(batch.read_input(f'{run_tmp}/{here.name}')),
        vcfs={kind: str(vcf) for kind, vcf in vcfs.items()},
        reference=str(fasta),
        bcfs={c: str(converting[f'bcf_chr{c}']) for c in CHROMOSOMES},
        counts={c: str(converting[f'counts_chr{c}']) for c in CHROMOSOMES},
        samples={c: str(converting[f'sample_chr{c}']) for c in CHROMOSOMES},
        source_records=str(converting['sources']),
        run=str(batch.read_input(f'{run_tmp}/run.json')),
        published={name: str(encoding[resource]) for name, resource in published.items()},
    )
    for job, planned in ((converting, convert_job(paths, cpu)), (encoding, encode_job(paths))):
        job.image(tools_image)
        job.cpu(planned.cpu)
        job.memory('standard')
        job.storage(f'{planned.storage_gib}Gi')
        job.timeout(planned.timeout_hours * 3600)
        job.spot(False)
        job.command(planned.command)
    for name, resource in published.items():
        batch.write_output(encoding[resource], cpg_utils.config.output_path(f'{ARCHIVE}/{name}'))
    batch.run(wait=False)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or '').split('\n\n')[0].strip())
    parser.add_argument('--launch', action='store_true', help='submit the jobs; without it the plan is printed')
    parser.add_argument('--reference', default=REFERENCE, help="the reference that the families' VCFs are called against")
    parser.add_argument('--tools-image', default=TOOLS_IMAGE, help='the tools image, as <image>@sha256:<digest>')
    parser.add_argument('--cpu', type=int, default=16, help='cores of the conversion, a chromosome on each')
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
    step.add_argument('counts', type=pathlib.Path, nargs='+')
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
        print(sum(json.loads(path.read_text())['written'] for path in args.counts))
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
            [json.loads(path.read_text()) for path in args.counts],
            described,
            args.check.read_text().strip(),
            json.loads(args.run.read_text()),
        )
        print(json.dumps(document, indent=2))
    elif args.launch:
        launch(args.reference, args.tools_image, args.cpu)
    else:
        print_plan(args.reference, args.tools_image, args.cpu)


if __name__ == '__main__':
    main()
