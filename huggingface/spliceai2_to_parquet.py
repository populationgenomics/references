#!/usr/bin/env python3

r"""
Converts Illumina's precomputed SpliceAI2 scores (release 2.0, GRCh38) to Parquet.

The scores are one table per chromosome, snv/chrN.tsv.gz and indel/chrN.tsv.gz (there is
no indel table for chrY), and a table of the scored genes, protein_coding_genes.tsv. The
47 score tables are 348 GB of BGZF text with 84 columns and no index. This script writes
the rows and columns that a look-up of one variant needs, as Parquet files in position
order, so that DuckDB or pyarrow reads one row group to answer a position. For each
variant and strand the files keep the three strongest sites of each effect, as the tables
have them: the delta score, the scores of the site with the reference and with the
alternate allele, and the distance to the site.

Output, in <bucket of the common dataset>/references/spliceai2/parquet/2.0_GRCh38/v3/:

    snv/chrN.parquet     one file per SNV table
    indel/chrN.parquet   one file per indel table
    genes.parquet        the scored gene intervals, with HGNC's symbol and ID for each gene
    manifest.json        the rows, size and MD5 of each file, and the identity of each input

Rows and columns:

- An SNV row is kept if spliceai2_summary_score is 0.05 or more, which is Illumina's
  cutoff for its own filtered set. Inside a gene interval, on the strand of that gene, an
  SNV without a row has every delta score below 0.05.
- Every indel row is kept. An indel without a row is not in Illumina's set.
- The columns are chrom, pos, ref, alt and strand, then the 48 site columns of the
  tables, with their names and in their order: for each of donor_gain, donor_loss,
  acceptor_gain and acceptor_loss the columns <effect>_delta_score_0, _1 and _2, then
  <effect>_ref_score_0 to _2, <effect>_alt_score_0 to _2 and <effect>_dist_0 to _2. Rank
  0 is the strongest site of the effect. The four values of a site are null if its delta
  score is below 0.05. The delta scores of an effect do not increase with the rank, so
  after a null rank the higher ranks are null too. The summary score is not stored,
  because it is the highest of the four delta scores of rank 0. The junction columns
  (jxn_gain, jxn_loss) are not kept.
- Rows keep the order of the tables, which is by position. A row group holds about 20,000
  rows and is compressed with zstd. The files have no bloom filters, because a reader
  finds the row group from the range of pos, and a filter on ref, alt or strand would
  make it fetch one bloom filter per row group of the file.
- genes.parquet has gene_id, chrom, gene_start, gene_end and strand from Illumina's table,
  and symbol and hgnc_id from the HGNC table in the references bucket (hgnc_labels). The
  join is on the Ensembl gene ID that HGNC records for a gene. Both columns are null for
  a gene that the HGNC table does not have.

A job stops, and writes no file, if its input is not what the script expects: the header
does not have exactly the 84 columns, a row is on another chromosome, a position is not a
whole number of 1 or more or is lower than the position before it, the summary score is
not the highest of the four delta scores of rank 0, a score is not from 0 to 1, an effect
lacks a delta score or its delta scores increase with the rank, a distance is not a whole
number, a score of 0.05 or more has no distance or site score, or two kept rows are the
same variant on the same strand. A job also compares the size and the
checksum of the bytes it read with those of the object in the bucket.

Run through analysis-runner, the script starts one Hail Batch job per table:

    analysis-runner --dataset common --access-level full \
        --description 'SpliceAI2 scores to Parquet' -o spliceai2_parquet \
        python3 huggingface/spliceai2_to_parquet.py [--chromosomes chr21 chrY]

With --access-level test the output goes to the test bucket of the dataset. -o is required
by analysis-runner and not used.

A job reads its table from the bucket as a stream, at the generation that the batch
recorded when it was submitted. It decompresses the stream into chunks of 256 MiB on its
disk, and DuckDB checks each chunk and writes the kept rows. The job then uploads the
Parquet file itself, in one piece and only as a new object. Cloud Storage reports an MD5
only for an object that was uploaded in one piece, and manifest.json lists that MD5. The
metadata of each Parquet object (made-from) hold the identity of its inputs.

A file that exists is never replaced, and its table is skipped, so a second run continues
where the first one stopped. The submission stops if a file that exists was made from
other inputs than the ones in the bucket now. The last job waits for all others, downloads
the 48 Parquet files, checks them in the same way, and writes manifest.json. A folder
without manifest.json is not a complete table. The manifest job is left out, with a
warning, while --chromosomes leaves a file without a job.

Increase RECIPE if the script writes other content from the same inputs. The output
folder has the recipe number in its name, so a new recipe writes to a new folder.

The three job commands also take local paths, to convert a file without the cloud (needs
duckdb==2.0.0):

    python3 huggingface/spliceai2_to_parquet.py scores --kind snv --chromosome chr21 \
        --input snv/chr21.tsv.gz --table table --sources sources.json
    python3 huggingface/spliceai2_to_parquet.py genes --genes protein_coding_genes.tsv \
        --hgnc hgnc.tsv --table table --sources sources.json
    python3 huggingface/spliceai2_to_parquet.py manifest --table table \
        --sources sources.json --hgnc-release 2025-07-28

sources.json holds the identity of each of the 48 files of the release and of the HGNC
table. A command compares the bytes it reads with it, and the manifest repeats it:

    {"sources": {"snv/chr1.tsv.gz": {"url": "gs://...", "generation": 1700000000000000,
                                     "digest": "<hex>", "digest_algorithm": "crc32c",
                                     "size": 29550584522}, ...},
     "hgnc": {"url": ..., "generation": ..., "digest": ..., "digest_algorithm": ..., "size": ...}}

generation is null for a file that is not an object in a bucket, and digest_algorithm is
md5 or crc32c.
"""

from __future__ import annotations

import argparse
import base64
import contextlib
import csv
import hashlib
import itertools
import json
import logging
import os
import pathlib
import re
import shlex
import sys
import tempfile
import uuid
import zlib
from collections.abc import Iterator, Mapping, Sequence
from typing import BinaryIO

SPLICEAI2_GRCH38 = 'gs://cpg-common-main/references/spliceAI2/precomputed_scores_v2.0/GRCh38'
# The key of the HGNC table in the references config.
HGNC_REFERENCE = 'hgnc_labels'
# Installed in every job.
PIP_PACKAGES = 'duckdb==2.0.0'

# Increase it if the script writes other content from the same inputs. The manifest has it.
RECIPE = 3
RELEASE = '2.0'
ASSEMBLY = 'GRCh38'
GENE_SET = 'GENCODE v48'
SCORE_CUTOFF = 0.05
ROW_GROUP_ROWS = 20_000
# The options of every Parquet file that DuckDB writes here.
PARQUET_OPTIONS = 'FORMAT parquet, COMPRESSION zstd, WRITE_BLOOM_FILTER false'
# About how much of a table's text is on the job's disk at one time.
CHUNK_BYTES = 256 * 1024 * 1024
MANIFEST_FILE_NAME = 'manifest.json'
GENES_FILE_NAME = 'genes.parquet'
GENES_SOURCE = 'protein_coding_genes.tsv'
# The output folder, below the bucket of the dataset.
OUTPUT_FOLDER = f'references/spliceai2/parquet/{RELEASE}_{ASSEMBLY}/v{RECIPE}'

_AUTOSOMES = tuple(f'chr{number}' for number in range(1, 23))
# Each kind of score table: the manifest's name for its files, and the chromosomes that have a table.
KINDS = {
    'snv': ('snvs', (*_AUTOSOMES, 'chrX', 'chrY')),
    'indel': ('indels', (*_AUTOSOMES, 'chrX')),
}
VARIANT_COLUMNS = ('chrom', 'pos', 'ref', 'alt', 'strand')
STRANDS = ('+', '-')
EFFECTS = ('donor_gain', 'donor_loss', 'acceptor_gain', 'acceptor_loss')
# The fields of a site in the order of Illumina's columns, each with its DuckDB type in the Parquet files.
EFFECT_FIELDS = {'delta_score': 'DOUBLE', 'ref_score': 'DOUBLE', 'alt_score': 'DOUBLE', 'dist': 'INTEGER'}
# Illumina keeps the three strongest sites of each effect, rank 0 the strongest.
RANKS = (0, 1, 2)
# The columns of the score files: Illumina's names for the kept columns, in the order of its tables.
SCORE_COLUMNS = (
    *VARIANT_COLUMNS,
    *(f'{effect}_{field}_{rank}' for effect in EFFECTS for field in EFFECT_FIELDS for rank in RANKS),
)
GENE_COLUMNS = {
    'gene_id': 'VARCHAR',
    'chrom': 'VARCHAR',
    'gene_start': 'INTEGER',
    'gene_end': 'INTEGER',
    'strand': 'VARCHAR',
    'symbol': 'VARCHAR',
    'hgnc_id': 'VARCHAR',
}
_GENES_SOURCE_COLUMNS = ('gene_id', 'chrom', 'gene_start', 'gene_end', 'strand')
# The columns read from the HGNC table: the HGNC ID, the symbol and the Ensembl gene ID that HGNC records.
# The table holds approved genes only (references.py, hgnc_labels).
_HGNC_COLUMNS = ('HGNC ID', 'Approved symbol', 'Ensembl gene ID')
_HGNC_ID = re.compile(r'HGNC:[1-9][0-9]*')
_SOURCE_OBJECT_FIELDS = ('url', 'generation', 'digest', 'digest_algorithm', 'size')
# The checksums that the identity of an input can have, each with the form of its hexadecimal digest.
_DIGESTS = {'md5': re.compile('[0-9a-f]{32}'), 'crc32c': re.compile('[0-9a-f]{8}')}
# The metadata key of an uploaded Parquet file that holds the identities of the inputs it was made from.
_MADE_FROM = 'made-from'

# The 84 columns of a score table: the kept ones, the columns of two junction effects, and the summary.
_SUMMARY = 'spliceai2_summary_score'
_SOURCE_COLUMNS = frozenset(
    {
        *SCORE_COLUMNS,
        *(
            f'{effect}_{field}_{rank}'
            for effect in ('jxn_gain', 'jxn_loss')
            for field in ('delta_score', 'ref_score', 'alt_score', 'donor_dist', 'acceptor_dist')
            for rank in RANKS
        ),
        _SUMMARY,
    }
)
# The source columns that are parsed as numbers. Every other column is read as text, a position and a distance
# too, so that one that is not a whole number is refused and not rounded.
_SOURCE_TYPES = {
    _SUMMARY: 'DOUBLE',
    **{
        f'{effect}_{field}_{rank}': 'DOUBLE'
        for effect in EFFECTS
        for field in EFFECT_FIELDS
        for rank in RANKS
        if field != 'dist'
    },
}
_GZIP = 31
_READ_BYTES = 1024 * 1024
_BLOCK_BYTES = 8 * 1024 * 1024
# More than any row is long: the longest allele in the release is about a thousand bases.
_LONGEST_LINE_BYTES = 1024 * 1024
_JOB_MEMORY_LIMIT = '1GB'


class TransformError(Exception):
    """An input is not what the script reads, or the output is not in a state to write to."""


def score_file_name(kind: str, chromosome: str) -> str:
    """
    The name of a score table's Parquet file in the output folder: snv/chr1.parquet.

    Raises:
        TransformError: if the release has no table of `kind` for `chromosome`
    """
    if kind not in KINDS or chromosome not in KINDS[kind][1]:
        raise TransformError(f'release {RELEASE} has no {kind} file for {chromosome}')
    return f'{kind}/{chromosome}.parquet'


def source_names() -> tuple[str, ...]:
    """The names of the 48 files of the release in its GRCh38 folder."""
    return (
        *(f'{kind}/{chromosome}.tsv.gz' for kind, (_, chromosomes) in KINDS.items() for chromosome in chromosomes),
        GENES_SOURCE,
    )


def table_file_names() -> tuple[str, ...]:
    """The names of the 48 Parquet files in the output folder."""
    return (
        *(score_file_name(kind, chromosome) for kind, (_, chromosomes) in KINDS.items() for chromosome in chromosomes),
        GENES_FILE_NAME,
    )


def _sql_string(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def _engine(scratch: pathlib.Path):
    """A DuckDB connection for one job. DuckDB is installed in the jobs, not in the driver that submits them."""
    import duckdb

    engine = duckdb.connect()
    # One thread: `lag` and the Parquet writer take the rows in the order a file has them.
    engine.execute(
        f'SET threads = 1; SET memory_limit = {_sql_string(_JOB_MEMORY_LIMIT)}; '
        f'SET temp_directory = {_sql_string(str(scratch))}'
    )
    return engine


class _Read:
    """What was read of an input: how many bytes, and their checksum of the kind that its identity has."""

    def __init__(self, identity: Mapping[str, object]) -> None:
        self.size = 0
        self._identity = identity
        if identity['digest_algorithm'] == 'crc32c':
            # Cloud Storage reports only a CRC32C for an object that was uploaded in parts, as the score
            # tables were. google-crc32c is installed with google-cloud-storage.
            import google_crc32c

            self._checksum = google_crc32c.Checksum()
        else:
            self._checksum = hashlib.md5()

    def update(self, data: bytes) -> None:
        self.size += len(data)
        self._checksum.update(data)

    def require(self, what: str) -> None:
        """
        Raises unless the bytes read are the ones that the identity of the input describes.

        Raises:
            TransformError: if the size or the checksum differs
        """
        stated = self._identity
        if self.size != stated['size']:
            raise TransformError(f'{what}: read {self.size:,} bytes where its identity states {stated["size"]:,}')
        digest = self._checksum.digest().hex()
        if digest != stated['digest']:
            raise TransformError(
                f'{what}: the bytes read have the {str(stated["digest_algorithm"]).upper()} {digest} where its '
                f'identity states {stated["digest"]}'
            )


def _decompressed(stream: BinaryIO, read: _Read) -> Iterator[bytes]:
    """
    The text of a score table, block by block, from its compressed bytes. `read` counts the bytes.

    A BGZF file is a run of gzip members, which is why one decompressor is not enough, and it ends with an
    empty member. A file cut between two members lacks that one.

    Raises:
        TransformError: if the bytes are not gzip, stop inside a gzip member, or do not end with an empty one
    """
    member = zlib.decompressobj(wbits=_GZIP)
    inside_member = False
    held = 0
    ended_empty = False
    try:
        while data := stream.read(_READ_BYTES):
            read.update(data)
            # A block is bounded however well the bytes compress; a member that has more to give is asked again.
            while True:
                text = member.decompress(data, _BLOCK_BYTES)
                held += len(text)
                if text:
                    yield text
                if member.eof:
                    data = member.unused_data
                    ended_empty = held == 0
                    member = zlib.decompressobj(wbits=_GZIP)
                    inside_member = False
                    held = 0
                    if not data:
                        break
                else:
                    inside_member = True
                    data = member.unconsumed_tail
                    if not data and len(text) < _BLOCK_BYTES:
                        break
    except zlib.error as error:
        raise TransformError(f'not gzip, or damaged: {error}') from error
    if inside_member:
        raise TransformError('the file stops inside a gzip member')
    if not ended_empty:
        raise TransformError('the file does not end with the empty block that ends a BGZF file')


def _header(blocks: Iterator[bytes]) -> tuple[str, bytes]:
    """
    The header line of a score table, and the text after it that was read with it.

    Raises:
        TransformError: if the text ends before its first line does
    """
    head = b''
    for block in blocks:
        head += block
        line, newline, rest = head.partition(b'\n')
        if newline:
            return line.decode(), rest
    raise TransformError('the file holds no header line')


def _chunks(first: bytes, blocks: Iterator[bytes], scratch: pathlib.Path, chunk_bytes: int) -> Iterator[pathlib.Path]:
    """
    Writes the rows of a score table into `scratch` a chunk at a time. Yields each chunk's file, then deletes it.

    A chunk is whole lines, about `chunk_bytes` of them, so the text on disk at any time is one chunk however
    long the table is. A table without rows gives one empty chunk.
    """
    path = scratch / 'rows.tsv'
    held = 0
    out = path.open('wb')
    try:
        for block in itertools.chain([first], blocks):
            rest = block
            cut = block.rfind(b'\n') + 1 if held + len(block) >= chunk_bytes else 0
            if cut:
                out.write(block[:cut])
                out.close()
                yield path
                out = path.open('wb')
                held = 0
                rest = block[cut:]
            out.write(rest)
            held += len(rest)
        out.close()
        yield path
    finally:
        out.close()
        path.unlink(missing_ok=True)


def _source_columns(header: str) -> list[str]:
    """
    The columns of a score table in the table's order, from its header line.

    Raises:
        TransformError: if the header lacks one of the columns of Illumina's format, has another, or has
            one twice
    """
    columns = header.rstrip('\r').split('\t')
    if set(columns) != _SOURCE_COLUMNS or len(columns) != len(_SOURCE_COLUMNS):
        missing = sorted(_SOURCE_COLUMNS - set(columns))
        unknown = sorted(set(columns) - _SOURCE_COLUMNS)
        raise TransformError(
            f'the header has {len(columns)} columns, not the {len(_SOURCE_COLUMNS)} of the format: '
            f'missing {missing}, unknown {unknown}'
        )
    return columns


def _last_position(chunk: pathlib.Path, columns: Sequence[str]) -> int | None:
    """
    The position of the last row of a chunk that DuckDB has read whole, or None for a chunk without rows.

    Raises:
        TransformError: if the last row has no position, which DuckDB's read of the chunk rules out
    """
    with chunk.open('rb') as handle:
        handle.seek(max(0, chunk.stat().st_size - _LONGEST_LINE_BYTES))
        lines = [line for line in handle.read().splitlines() if line.strip()]
    if not lines:
        return None
    try:
        return int(lines[-1].split(b'\t')[columns.index('pos')])
    except (IndexError, ValueError) as error:
        raise TransformError(f'the last row of a chunk has no position: {lines[-1][:200]!r}') from error


def _conversion(
    kind: str,
    chromosome: str,
    columns: Sequence[str],
    *,
    chunk: pathlib.Path,
    before: int | None,
    part: pathlib.Path,
) -> str:
    """
    The statement that reads a chunk's rows, checks each, and writes the kept ones to `part`.

    `before` is the position of the last row of the chunk before this one.
    """
    cutoff = f'{SCORE_CUTOFF!r}::DOUBLE'
    types = ', '.join(f'{_sql_string(name)}: {_sql_string(_SOURCE_TYPES.get(name, "VARCHAR"))}' for name in columns)
    sites = [(effect, rank) for effect in EFFECTS for rank in RANKS]
    strongest = [f'{effect}_delta_score_0' for effect in EFFECTS]
    strands = ', '.join(_sql_string(strand) for strand in STRANDS)
    incomplete = ' OR '.join(
        f'({effect}_delta_score_{rank} >= {cutoff} AND ('
        + ' OR '.join(f'{effect}_{field}_{rank} IS NULL' for field in EFFECT_FIELDS if field != 'delta_score')
        + '))'
        for effect, rank in sites
    )
    # NaN sorts above every number in DuckDB, so `> 1` is true of it too.
    improbable = ' OR '.join(
        f'{effect}_{field}_{rank} < 0 OR {effect}_{field}_{rank} > 1'
        for effect, rank in sites
        for field in EFFECT_FIELDS
        if field != 'dist'
    )
    # The cut relies on the order: a site below the cutoff is null, and so are the sites of the ranks after it.
    unordered = ' OR '.join(
        [f'{effect}_delta_score_{rank} IS NULL' for effect, rank in sites]
        + [f'{effect}_delta_score_{rank} > {effect}_delta_score_{rank - 1}' for effect, rank in sites if rank]
    )
    checks = (
        (f'chrom IS DISTINCT FROM {_sql_string(chromosome)}', f'a row is not on {chromosome}'),
        (
            "pos IS NULL OR pos < 1 OR NOT regexp_full_match(pos_text, '[0-9]+') OR ref IS NULL OR alt IS NULL "
            f'OR strand IS NULL OR strand NOT IN ({strands})',
            'a row lacks a position or an allele, or its strand is neither + nor -',
        ),
        ('pos < previous_pos', 'a position is lower than the one before it'),
        (
            ' OR '.join(f'{delta} IS NULL' for delta in strongest)
            + f' OR {_SUMMARY} IS DISTINCT FROM greatest({", ".join(strongest)})',
            'the summary score is not the highest of the four strongest delta scores',
        ),
        (improbable, 'a score is not from 0 to 1'),
        (unordered, 'an effect lacks a delta score, or its delta scores increase with the rank'),
        (
            ' OR '.join(
                f"NOT regexp_full_match({effect}_dist_{rank}, '-?[0-9]+(\\.0+)?')" for effect, rank in sites
            ),
            'a distance is not a whole number',
        ),
        (incomplete, 'a score at or above the cutoff lacks its distance or a usage score'),
    )
    row = "concat_ws(' ', chrom, pos_text, left(ref, 20), left(alt, 20), strand)"
    refusals = '\n'.join(
        f'WHEN {condition} THEN error(concat({_sql_string(f"{message}: ")}, {row})) ' for condition, message in checks
    )
    kept = f'{_SUMMARY} >= {cutoff}' if kind == 'snv' else 'true'
    stored = {'dist': 'CAST(CAST({} AS DOUBLE) AS INTEGER)'}
    # A written column has the name of its source column, so the source columns are named with their table.
    variant = ', '.join(f'source.{column}' for column in VARIANT_COLUMNS)
    effects = ', '.join(
        f'CASE WHEN source.{effect}_delta_score_{rank} >= {cutoff} '
        f'THEN {stored.get(field, "{}").format(f"source.{effect}_{field}_{rank}")} END AS {effect}_{field}_{rank}'
        for effect in EFFECTS
        for field in EFFECT_FIELDS
        for rank in RANKS
    )
    previous = 'NULL' if before is None else str(before)
    return (
        f'COPY (SELECT {variant}, {effects} '
        'FROM (SELECT * FROM (SELECT * EXCLUDE (pos), pos AS pos_text, TRY_CAST(pos AS INTEGER) AS pos, '
        f'lag(TRY_CAST(pos AS INTEGER), 1, {previous}) OVER () AS previous_pos '
        f'FROM read_csv({_sql_string(str(chunk))}, '
        f"auto_detect = false, header = false, delim = '\\t', quote = '', escape = '', columns = {{{types}}})) "
        f'WHERE CASE {refusals} ELSE {kept} END) AS source) '
        f'TO {_sql_string(str(part))} ({PARQUET_OPTIONS})'
    )


def _place(built: pathlib.Path, target: pathlib.Path) -> None:
    """
    Puts a finished file under its name, unless the name is taken.

    Raises:
        TransformError: if `target` exists
    """
    try:
        # A link fails where the name is taken, and the file appears under its name whole or not at all.
        os.link(built, target)
    except FileExistsError:
        raise TransformError(f'{target} exists; delete it to write it again') from None


def convert_scores(
    stream: BinaryIO,
    *,
    kind: str,
    chromosome: str,
    table: pathlib.Path,
    identity: Mapping[str, object],
    scratch: pathlib.Path | None = None,
    chunk_bytes: int = CHUNK_BYTES,
) -> pathlib.Path:
    """
    Converts one score table, read from `stream`, into its Parquet file under `table`. Returns the file's path.

    The table's text goes through `scratch` a chunk at a time. DuckDB reads each chunk, checks its rows and
    writes the kept ones to a part, and the parts are joined in their order into the one Parquet file. The
    text goes through chunk files and not through a pipe, because DuckDB 2.0.0 failed to open /dev/stdin in
    about one run in a hundred on macOS.

    Args:
        stream: the bytes of the score table as Illumina publishes it, which is BGZF
        kind: snv or indel
        chromosome: the chromosome of the table, as the release spells it (chr21)
        table: the local folder of the output
        identity: the table's identity as read_identities gives it, which the bytes read are compared with
        scratch: a folder for the chunk, the parts and DuckDB's own temporary files; the system's temporary
            folder if not given
        chunk_bytes: about how much of the table's text is in `scratch` at one time

    Raises:
        TransformError: if the release has no such table, the bytes are not a whole BGZF file or not the ones
            that `identity` describes, the header or a row is not what the script reads, two kept rows are
            the same variant on the same strand, or the Parquet file exists
    """
    import duckdb

    target = table / score_file_name(kind, chromosome)
    if target.exists():
        raise TransformError(f'{target} exists; delete it to write it again')
    target.parent.mkdir(parents=True, exist_ok=True)
    read = _Read(identity)
    blocks = _decompressed(stream, read)
    header, first = _header(blocks)
    columns = _source_columns(header)
    built = target.with_name(f'.{target.name}.{uuid.uuid4().hex}')
    with tempfile.TemporaryDirectory(dir=scratch) as work_name, _engine(pathlib.Path(work_name)) as engine:
        work = pathlib.Path(work_name)
        parts: list[str] = []
        before: int | None = None
        try:
            for chunk in _chunks(first, blocks, work, chunk_bytes):
                part = work / f'part-{len(parts):06d}.parquet'
                engine.execute(_conversion(kind, chromosome, columns, chunk=chunk, before=before, part=part))
                parts.append(str(part))
                last = _last_position(chunk, columns)
                before = before if last is None else last
            listed = ', '.join(_sql_string(part) for part in parts)
            engine.execute(
                f'COPY (SELECT {", ".join(SCORE_COLUMNS)} '
                f'FROM read_parquet([{listed}], filename = true, file_row_number = true) '
                f'ORDER BY filename, file_row_number) '
                f'TO {_sql_string(str(built))} ({PARQUET_OPTIONS}, ROW_GROUP_SIZE {ROW_GROUP_ROWS})'
            )
            read.require(f'{kind}/{chromosome}.tsv.gz')
            ((twice,),) = engine.execute(
                'SELECT count(*) - count(DISTINCT (pos, ref, alt, strand)) '
                f'FROM read_parquet({_sql_string(str(built))})'
            ).fetchall()
            if twice:
                raise TransformError(f'{twice:,} kept rows are a variant on a strand that another row is')
            _place(built, target)
        except duckdb.Error as error:
            raise TransformError(str(error)) from error
        finally:
            built.unlink(missing_ok=True)
    return target


def _hgnc_genes(path: pathlib.Path) -> dict[str, tuple[str, str]]:
    """
    HGNC's approved symbol and ID for each Ensembl gene ID that the HGNC table records for a gene.

    If HGNC records one Ensembl gene for two of its genes, the gene takes the one with the lowest HGNC ID.

    Raises:
        TransformError: if the table lacks a column that is read, a row has more or fewer fields than the
            header, or a row's ID is not an HGNC ID
    """
    genes: dict[str, tuple[int, str, str]] = {}
    with path.open(encoding='utf-8', newline='') as handle:
        # QUOTE_NONE: every line is one row, so a stray quote cannot swallow the rows after it.
        reader = csv.DictReader(handle, delimiter='\t', quoting=csv.QUOTE_NONE)
        if missing := sorted(set(_HGNC_COLUMNS) - set(reader.fieldnames or ())):
            raise TransformError(f'{path}: the HGNC table lacks the columns {missing}')
        for row in reader:
            if None in row or None in row.values():
                raise TransformError(f'{path} line {reader.line_num}: has more or fewer fields than the header')
            hgnc_id, symbol, ensembl = (row[column] for column in _HGNC_COLUMNS)
            if not ensembl:
                continue
            if _HGNC_ID.fullmatch(hgnc_id) is None or not symbol:
                raise TransformError(f'{path} line {reader.line_num}: {hgnc_id!r} with symbol {symbol!r} is not a gene')
            number = int(hgnc_id.removeprefix('HGNC:'))
            if ensembl not in genes or number < genes[ensembl][0]:
                genes[ensembl] = (number, symbol, hgnc_id)
    return {ensembl: (symbol, hgnc_id) for ensembl, (_, symbol, hgnc_id) in genes.items()}


def _gene_rows(path: pathlib.Path, hgnc: Mapping[str, tuple[str, str]]) -> list[dict[str, object]]:
    """
    The rows of genes.parquet: each interval of Illumina's gene table, with HGNC's symbol and ID.

    Raises:
        TransformError: if the table lacks a column or has another, a row is malformed or given twice, the
            table is empty, or the HGNC table has none of its genes
    """
    rows: list[dict[str, object]] = []
    seen: set[tuple[str, ...]] = set()
    with path.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t', quoting=csv.QUOTE_NONE, strict=True)
        if reader.fieldnames is None or sorted(reader.fieldnames) != sorted(_GENES_SOURCE_COLUMNS):
            raise TransformError(
                f'{path}: the header is {reader.fieldnames}, not the columns {list(_GENES_SOURCE_COLUMNS)}'
            )
        for line in reader:
            values = tuple(line[column] for column in _GENES_SOURCE_COLUMNS)
            gene_id, chrom, start, end, strand = values
            well_formed = (
                None not in line
                and all(values)
                and start.isdecimal()
                and end.isdecimal()
                and 1 <= int(start) <= int(end)
                and strand in STRANDS
            )
            if not well_formed:
                raise TransformError(
                    f'{path} line {reader.line_num}: {line} is not a gene, a chromosome, an interval and a strand'
                )
            if values in seen:
                raise TransformError(f'{path} line {reader.line_num}: states the interval {values} a second time')
            seen.add(values)
            symbol, hgnc_id = hgnc.get(gene_id, (None, None))
            rows.append(
                {
                    'gene_id': gene_id,
                    'chrom': chrom,
                    'gene_start': int(start),
                    'gene_end': int(end),
                    'strand': strand,
                    'symbol': symbol,
                    'hgnc_id': hgnc_id,
                }
            )
    if not rows:
        raise TransformError(f'{path}: the table holds no gene')
    if all(row['hgnc_id'] is None for row in rows):
        raise TransformError(f'{path}: HGNC has none of its gene ids as an Ensembl gene id, so the two do not join')
    return rows


def write_genes(genes: pathlib.Path, hgnc: pathlib.Path, *, table: pathlib.Path, sources: pathlib.Path) -> pathlib.Path:
    """
    Writes genes.parquet under `table` from Illumina's gene table and the HGNC table.

    The file has one row for each row of the gene table, in the table's order. A gene that the HGNC table
    does not have keeps a null symbol and a null HGNC ID.

    Raises:
        TransformError: if either input is not what the script reads or not the bytes that `sources` describes,
            or the Parquet file exists
    """
    target = table / GENES_FILE_NAME
    if target.exists():
        raise TransformError(f'{target} exists; delete it to write it again')
    stated, stated_hgnc = read_identities(sources)
    _require_file(genes, stated[GENES_SOURCE])
    _require_file(hgnc, stated_hgnc)
    rows = _gene_rows(genes, _hgnc_genes(hgnc))
    table.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=table) as scratch_name:
        scratch = pathlib.Path(scratch_name)
        records = scratch / 'genes.ndjson'
        with records.open('w', encoding='utf-8') as lines:
            for row in rows:
                lines.write(json.dumps(row))
                lines.write('\n')
        out = scratch / GENES_FILE_NAME
        columns = ', '.join(f'{_sql_string(name)}: {_sql_string(kind)}' for name, kind in GENE_COLUMNS.items())
        with _engine(scratch) as engine:
            engine.execute(
                f'COPY (SELECT * FROM read_json({_sql_string(str(records))}, '
                f"format = 'newline_delimited', columns = {{{columns}}})) "
                f'TO {_sql_string(str(out))} ({PARQUET_OPTIONS})'
            )
            ((written,),) = engine.execute(f'SELECT count(*) FROM read_parquet({_sql_string(str(out))})').fetchall()
        if written != len(rows):
            raise TransformError(f'{out.name} holds {written} rows where the gene table has {len(rows)} intervals')
        _place(out, target)
    return target


def _md5(path: pathlib.Path) -> bytes:
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'md5').digest()


def _table_file(path: pathlib.Path, columns: Sequence[str]) -> dict[str, object]:
    """
    The manifest's entry for one Parquet file: its rows, its size and its MD5.

    Raises:
        TransformError: if the file is missing, is not Parquet, has other columns, or has a column chunk with
            a bloom filter, which its metadata show as a bloom_filter_offset
    """
    import duckdb

    if not path.is_file():
        raise TransformError(f'{path} is missing')
    try:
        with duckdb.connect() as engine:
            relation = engine.execute(f'SELECT * FROM read_parquet({_sql_string(str(path))}) LIMIT 0')
            found = [column[0] for column in relation.description]
            ((rows,),) = engine.execute(f'SELECT count(*) FROM read_parquet({_sql_string(str(path))})').fetchall()
            ((filtered,),) = engine.execute(
                f'SELECT count(*) FROM parquet_metadata({_sql_string(str(path))}) WHERE bloom_filter_offset IS NOT NULL'
            ).fetchall()
    except duckdb.Error as error:
        raise TransformError(f'{path}: not a Parquet file: {error}') from error
    if found != list(columns):
        raise TransformError(f'{path}: has the columns {found}, not {list(columns)}')
    if filtered:
        raise TransformError(f'{path}: {filtered:,} column chunks carry a bloom filter; write it again without')
    return {'rows': rows, 'size': path.stat().st_size, 'md5': _md5(path).hex()}


def _source_object(value: object, what: str) -> dict[str, object]:
    """
    The identity of one input, as the manifest repeats it.

    Raises:
        TransformError: if `value` is not an object with the five fields of an identity, each of its type
            and form
    """
    if (
        isinstance(value, dict)
        and sorted(value) == sorted(_SOURCE_OBJECT_FIELDS)
        and isinstance(value['url'], str)
        and bool(value['url'].strip())
        and value['digest_algorithm'] in _DIGESTS
        and isinstance(value['digest'], str)
        and _DIGESTS[value['digest_algorithm']].fullmatch(value['digest']) is not None
        and (value['generation'] is None or (type(value['generation']) is int and value['generation'] >= 0))
        and type(value['size']) is int
        and value['size'] >= 0
    ):
        return dict(value)
    raise TransformError(
        f'{what} is {value!r}, not an object with {list(_SOURCE_OBJECT_FIELDS)}: a url, a generation that is '
        f'a count or null, a hexadecimal digest of one of {sorted(_DIGESTS)}, and a size'
    )


def read_identities(sources: pathlib.Path) -> tuple[dict[str, dict[str, object]], dict[str, object]]:
    """
    The identity of each of the 48 files of the release by its name, and of the HGNC table, from `sources`.

    Raises:
        TransformError: if the file is not JSON, or does not hold exactly those inputs, each as an identity
    """
    try:
        stated = json.loads(sources.read_bytes())
    except ValueError as error:
        raise TransformError(f'{sources}: not JSON: {error}') from error
    if not isinstance(stated, dict) or sorted(stated) != ['hgnc', 'sources'] or not isinstance(stated['sources'], dict):
        raise TransformError(f'{sources}: not an object with `sources` and `hgnc`')
    if sorted(stated['sources']) != sorted(source_names()):
        missing = sorted(set(source_names()) - set(stated['sources']))
        unknown = sorted(set(stated['sources']) - set(source_names()))
        raise TransformError(f'{sources}: `sources` is missing {missing} and has the unknown {unknown}')
    return (
        {name: _source_object(stated['sources'][name], f'{sources}: {name}') for name in source_names()},
        _source_object(stated['hgnc'], f'{sources}: hgnc'),
    )


def _require_file(path: pathlib.Path, stated: Mapping[str, object]) -> None:
    """Raises unless the file at `path` holds the bytes that the identity `stated` describes."""
    read = _Read(stated)
    with path.open('rb') as handle:
        while data := handle.read(_READ_BYTES):
            read.update(data)
    read.require(str(path))


def write_manifest(table: pathlib.Path, *, sources: pathlib.Path, hgnc_release: str) -> pathlib.Path:
    """
    Writes manifest.json under `table`, once the 48 Parquet files are there. Returns the manifest's path.

    Args:
        table: the local folder of the output
        sources: a JSON file with the identity of each of the 48 files of the release under `sources`, by its
            name in the GRCh38 folder, and of the HGNC table under `hgnc`
        hgnc_release: the release of the HGNC table, which is not in the table itself

    Raises:
        TransformError: if a Parquet file is missing or does not have the right columns, `sources` does not
            hold exactly the inputs, `hgnc_release` is empty, or the manifest exists
    """
    import duckdb

    target = table / MANIFEST_FILE_NAME
    if not hgnc_release.strip():
        raise TransformError("the release of HGNC's set is empty")
    stated, hgnc = read_identities(sources)
    manifest: dict[str, object] = {
        'release': RELEASE,
        'assembly': ASSEMBLY,
        'score_cutoff': SCORE_CUTOFF,
        'gene_set': GENE_SET,
        'recipe': RECIPE,
        'sources': stated,
        'hgnc_release': hgnc_release,
        'hgnc': hgnc,
    }
    for kind, (name, chromosomes) in KINDS.items():
        manifest[name] = {
            chromosome: _table_file(table / score_file_name(kind, chromosome), SCORE_COLUMNS)
            for chromosome in chromosomes
        }
    genes = table / GENES_FILE_NAME
    manifest['genes'] = _table_file(genes, tuple(GENE_COLUMNS))
    with duckdb.connect() as engine:
        ((without,),) = engine.execute(
            f'SELECT count(*) FROM read_parquet({_sql_string(str(genes))}) WHERE hgnc_id IS NULL'
        ).fetchall()
    manifest['genes_without_hgnc'] = without
    with tempfile.TemporaryDirectory(dir=table) as scratch:
        staged = pathlib.Path(scratch) / MANIFEST_FILE_NAME
        staged.write_text(json.dumps(manifest, indent=1, sort_keys=True), 'utf-8')
        _place(staged, target)
    return target


def _is_object(location: str) -> bool:
    return location.startswith('gs://')


def _blob(url: str, generation: int | None = None):
    """The Cloud Storage object at `url`, at `generation` if one is given."""
    from google.cloud import storage

    bucket, _, name = url.removeprefix('gs://').partition('/')
    return storage.Client().bucket(bucket).blob(name, generation=generation)


def _existing_blob(url: str):
    """
    The Cloud Storage object at `url`, with its properties as they are now.

    Raises:
        TransformError: if there is no such object
    """
    from google.api_core import exceptions

    blob = _blob(url)
    try:
        blob.reload()
    except exceptions.NotFound:
        raise TransformError(f'{url} is missing') from None
    return blob


def _identity(blob, url: str) -> dict[str, object]:
    """The identity of an object: its generation, its size, and its MD5, or its CRC32C if it has no MD5."""
    algorithm, digest = ('md5', blob.md5_hash) if blob.md5_hash else ('crc32c', blob.crc32c)
    return {
        'url': url,
        'generation': blob.generation,
        'digest': base64.b64decode(digest).hex(),
        'digest_algorithm': algorithm,
        'size': blob.size,
    }


def _stated_object(url: str, identity: Mapping[str, object]):
    """
    The object at `url`, at the generation in `identity`.

    Raises:
        TransformError: if `identity` is that of another object, or has no generation
    """
    generation = identity['generation']
    if identity['url'] != url or not isinstance(generation, int):
        raise TransformError(f'{url} is not the object of the identity in the sources: {dict(identity)}')
    return _blob(url, generation)


@contextlib.contextmanager
def _opened(location: str | None, identity: Mapping[str, object]) -> Iterator[BinaryIO]:
    """The bytes of an input: standard input if `location` is None, a local file, or an object as a stream."""
    if location is None:
        yield sys.stdin.buffer
    elif _is_object(location):
        with _stated_object(location, identity).open('rb') as stream:
            yield stream
    else:
        with open(location, 'rb') as stream:
            yield stream


def _local_copy(location: str, identity: Mapping[str, object], folder: pathlib.Path) -> pathlib.Path:
    """The path of an input: `location` if it is a local file, else of a download of the object into `folder`."""
    if not _is_object(location):
        return pathlib.Path(location)
    target = folder / pathlib.PurePosixPath(location).name
    _stated_object(location, identity).download_to_filename(str(target))
    return target


def _made_from(file_name: str, stated: Mapping[str, Mapping[str, object]], hgnc: Mapping[str, object]) -> str:
    """The identities of the inputs that a Parquet file of the output is made from, as its metadata hold them."""
    if file_name == GENES_FILE_NAME:
        inputs = [stated[GENES_SOURCE], hgnc]
    else:
        inputs = [stated[f'{file_name.removesuffix(".parquet")}.tsv.gz']]
    return json.dumps(inputs, sort_keys=True)


def _made_object(url: str, made_from: str | None):
    """
    The object of the output at `url` if it exists, else None.

    Raises:
        TransformError: if the object exists and its metadata hold other inputs than `made_from`
    """
    from google.api_core import exceptions

    blob = _blob(url)
    try:
        blob.reload()
    except exceptions.NotFound:
        return None
    if made_from is not None and (blob.metadata or {}).get(_MADE_FROM) != made_from:
        raise TransformError(
            f'{url} exists and was made from other inputs than this run recorded: {blob.metadata}; delete it '
            'to write it again'
        )
    return blob


def _upload(built: pathlib.Path, url: str, made_from: str | None) -> None:
    """
    Uploads a finished file as a new object, in one piece, so that Cloud Storage reports its MD5.

    An object that exists is not replaced. If it was made from the same inputs and holds the same bytes,
    another attempt of the same job wrote it, and nothing is left to do.

    Raises:
        TransformError: if an object from other inputs or with other bytes exists at `url`, or Cloud Storage
            does not report the MD5 of the file for the object
    """
    from google.api_core import exceptions

    blob = _blob(url)
    if made_from is not None:
        blob.metadata = {_MADE_FROM: made_from}
    try:
        blob.upload_from_filename(str(built), if_generation_match=0)
    except exceptions.PreconditionFailed:
        blob = _made_object(url, made_from)
    if blob is None or blob.md5_hash != base64.b64encode(_md5(built)).decode():
        raise TransformError(
            f'{url} does not have the MD5 of the file that was built; if another run wrote it, delete it to '
            'write it again'
        )


def _download_table(
    table: str, folder: pathlib.Path, stated: Mapping[str, Mapping[str, object]], hgnc: Mapping[str, object]
) -> None:
    """
    Downloads the 48 Parquet files of the output at `table` into `folder`, for the manifest.

    Raises:
        TransformError: if a file is missing, was made from other inputs than the batch recorded, or is not
            the bytes of the MD5 that Cloud Storage reports for it
    """
    for name in table_file_names():
        url = f'{table}/{name}'
        blob = _made_object(url, _made_from(name, stated, hgnc))
        if blob is None:
            raise TransformError(f'{url} is missing')
        target = folder / name
        target.parent.mkdir(parents=True, exist_ok=True)
        _blob(url, blob.generation).download_to_filename(str(target))
        if blob.md5_hash != base64.b64encode(_md5(target)).decode():
            raise TransformError(f'{url}: Cloud Storage does not report the MD5 of the bytes that were downloaded')


def _run_scores(args: argparse.Namespace) -> str:
    try:
        name = score_file_name(args.kind, args.chromosome)
        stated, hgnc = read_identities(args.sources)
        identity = stated[f'{args.kind}/{args.chromosome}.tsv.gz']
        made_from = _made_from(name, stated, hgnc)
        if _is_made(args.table, name, made_from):
            return f'nothing, {args.table}/{name} exists'
        with contextlib.ExitStack() as stack:
            table = _working_table(args.table, stack)
            stream = stack.enter_context(_opened(args.input, identity))
            written = convert_scores(
                stream,
                kind=args.kind,
                chromosome=args.chromosome,
                table=table,
                identity=identity,
                scratch=args.scratch,
                chunk_bytes=args.chunk_bytes,
            )
            return _published(written, args.table, name, made_from)
    except TransformError as error:
        raise TransformError(f'{args.kind}/{args.chromosome}: {error}') from error


def _run_genes(args: argparse.Namespace) -> str:
    stated, hgnc = read_identities(args.sources)
    made_from = _made_from(GENES_FILE_NAME, stated, hgnc)
    if _is_made(args.table, GENES_FILE_NAME, made_from):
        return f'nothing, {args.table}/{GENES_FILE_NAME} exists'
    with contextlib.ExitStack() as stack:
        table = _working_table(args.table, stack)
        inputs = pathlib.Path(stack.enter_context(tempfile.TemporaryDirectory()))
        written = write_genes(
            _local_copy(args.genes, stated[GENES_SOURCE], inputs),
            _local_copy(args.hgnc, hgnc, inputs),
            table=table,
            sources=args.sources,
        )
        return _published(written, args.table, GENES_FILE_NAME, made_from)


def _run_manifest(args: argparse.Namespace) -> str:
    stated, hgnc = read_identities(args.sources)
    with contextlib.ExitStack() as stack:
        table = _working_table(args.table, stack)
        if _is_object(args.table):
            _download_table(args.table, table, stated, hgnc)
        written = write_manifest(table, sources=args.sources, hgnc_release=args.hgnc_release)
        return _published(written, args.table, MANIFEST_FILE_NAME, None)


def _is_made(table: str, name: str, made_from: str) -> bool:
    """
    Whether a Parquet file of an output in a bucket exists, so that another attempt of the job wrote it.

    Raises:
        TransformError: if the file exists and was made from other inputs than `made_from`
    """
    return _is_object(table) and _made_object(f'{table}/{name}', made_from) is not None


def _working_table(table: str, stack: contextlib.ExitStack) -> pathlib.Path:
    """The local folder that a command writes to: `table` itself, or a temporary one if `table` is in a bucket."""
    if _is_object(table):
        return pathlib.Path(stack.enter_context(tempfile.TemporaryDirectory()))
    return pathlib.Path(table)


def _published(written: pathlib.Path, table: str, name: str, made_from: str | None) -> str:
    """Uploads a file that a command wrote, if `table` is in a bucket. Returns where the file is."""
    if not _is_object(table):
        return str(written)
    url = f'{table}/{name}'
    _upload(written, url, made_from)
    return url


def write_sources(source: str, hgnc: str, out: pathlib.Path) -> str:
    """
    Writes the identities of the 48 files of the release under `source` and of the HGNC table to `out`.

    Returns:
        the date on which the HGNC table was copied into the bucket, which stands for its release

    Raises:
        TransformError: if an input is missing
    """
    hgnc_blob = _existing_blob(hgnc)
    identities = {
        'sources': {name: _identity(_existing_blob(f'{source}/{name}'), f'{source}/{name}') for name in source_names()},
        'hgnc': _identity(hgnc_blob, hgnc),
    }
    out.write_text(json.dumps(identities, indent=1, sort_keys=True), 'utf-8')
    return hgnc_blob.time_created.date().isoformat()


def run_batch(source: str, chromosomes: Sequence[str]) -> None:
    """
    Starts one Hail Batch job per input whose Parquet file does not exist, and the manifest job after them.

    Each job gets this script and the identities of the inputs inline, and does its own reads and uploads.
    """
    from cpg_utils.config import config_retrieve, reference_path
    from cpg_utils.hail_batch import get_batch

    table = f'{str(config_retrieve(["storage", "common", "default"])).rstrip("/")}/{OUTPUT_FOLDER}'
    if _made_object(f'{table}/{MANIFEST_FILE_NAME}', None) is not None:
        logging.info(f'{table} is complete, nothing to do')
        return
    hgnc = str(reference_path(HGNC_REFERENCE))
    with tempfile.TemporaryDirectory() as folder:
        sources = pathlib.Path(folder) / 'sources.json'
        hgnc_release = write_sources(source, hgnc, sources)
        identities = sources.read_text('utf-8')
        stated, hgnc_identity = read_identities(sources)

    def exists(name: str) -> bool:
        # Stops the submission if the file was made from other inputs than the ones that are there now.
        return _is_made(table, name, _made_from(name, stated, hgnc_identity))

    setup = (
        'set -euo pipefail\n'
        # Temporary files go to the disk that job.storage() asks for.
        'export TMPDIR="$BATCH_TMPDIR"\n'
        f'python3 -m pip install --quiet {PIP_PACKAGES}\n'
        f"cat > spliceai2_to_parquet.py <<'SPLICEAI2_TO_PARQUET_SCRIPT'\n"
        f'{pathlib.Path(__file__).read_text("utf-8")}\nSPLICEAI2_TO_PARQUET_SCRIPT\n'
        f"cat > sources.json <<'SPLICEAI2_TO_PARQUET_SOURCES'\n{identities}\nSPLICEAI2_TO_PARQUET_SOURCES\n"
    )
    common = f'--table {shlex.quote(table)} --sources sources.json'

    batch = get_batch(name='SpliceAI2 scores to Parquet')
    jobs = []
    without_job = []

    def new_job(name: str, command: str, storage: str | None = None):
        job = batch.new_bash_job(f'SpliceAI2 Parquet, {name}')
        job.image(config_retrieve(['workflow', 'driver_image']))
        job.cpu(2)
        if storage:
            job.storage(storage)
        job.command(f'{setup}python3 spliceai2_to_parquet.py {command} {common}')
        jobs.append(job)
        return job

    for kind, (_, with_table) in KINDS.items():
        for chromosome in with_table:
            name = score_file_name(kind, chromosome)
            if exists(name):
                logging.info(f'{name}: exists, skipping')
            elif chromosome not in chromosomes:
                without_job.append(name)
            else:
                # The input is a stream. The disk holds one chunk of text, the parts, DuckDB's sort files
                # and the Parquet file.
                new_job(
                    f'{kind} {chromosome}',
                    f'scores --kind {kind} --chromosome {chromosome} '
                    f'--input {shlex.quote(f"{source}/{kind}/{chromosome}.tsv.gz")}',
                    storage='20Gi',
                )
    if exists(GENES_FILE_NAME):
        logging.info(f'{GENES_FILE_NAME}: exists, skipping')
    else:
        new_job(
            'genes', f'genes --genes {shlex.quote(f"{source}/{GENES_SOURCE}")} --hgnc {shlex.quote(hgnc)}'
        )

    if without_job:
        logging.warning(f'Not writing {MANIFEST_FILE_NAME}: no file and no job for {", ".join(without_job)}')
    else:
        waited_for = list(jobs)
        # The manifest job downloads the 48 Parquet files.
        manifest = new_job('manifest', f'manifest --hgnc-release {hgnc_release}', storage='20Gi')
        if waited_for:
            manifest.depends_on(*waited_for)
    if jobs:
        logging.info(f'{len(jobs)} jobs, writing to {table}')
        batch.run(wait=False)
    else:
        logging.info('Nothing to convert')


def main(argv: Sequence[str] | None = None) -> None:
    logging.basicConfig(level=logging.INFO)
    chromosomes = list(KINDS['snv'][1])
    parser = argparse.ArgumentParser(description=(__doc__ or '').strip().split('\n\n')[0])
    parser.add_argument('--source', default=SPLICEAI2_GRCH38, help='The GRCh38 folder of the release')
    parser.add_argument(
        '--chromosomes',
        nargs='+',
        default=chromosomes,
        choices=chromosomes,
        metavar='CHROM',
        help='Chromosomes whose score tables are converted, default chr1-22, X and Y',
    )
    commands = parser.add_subparsers(dest='command', metavar='{scores,genes,manifest}', help='Job mode')
    scores = commands.add_parser('scores', help='Convert one score table into its Parquet file')
    scores.add_argument('--kind', required=True, choices=sorted(KINDS))
    scores.add_argument('--chromosome', required=True, help='The chromosome of the table, as chr21')
    scores.add_argument('--input', help='The score table, a path or a gs:// URL; standard input if not given')
    scores.add_argument('--scratch', type=pathlib.Path, help='A folder for temporary files')
    scores.add_argument(
        '--chunk-bytes',
        type=int,
        default=CHUNK_BYTES,
        help="About how much of the table's text is on disk at one time (default: 256 MiB)",
    )
    genes = commands.add_parser('genes', help='Write genes.parquet')
    genes.add_argument('--genes', required=True, help="Illumina's protein_coding_genes.tsv, a path or a gs:// URL")
    genes.add_argument('--hgnc', required=True, help='The HGNC table, a path or a gs:// URL')
    manifest = commands.add_parser('manifest', help='Write manifest.json once the 48 Parquet files are there')
    manifest.add_argument('--hgnc-release', required=True, help='The release of the HGNC table, as 2025-07-28')
    for command in (scores, genes, manifest):
        command.add_argument('--table', required=True, help='The output folder, a path or a gs:// URL')
        command.add_argument(
            '--sources', required=True, type=pathlib.Path, help='The JSON file of the identities of the inputs'
        )
    args = parser.parse_args(argv)
    try:
        if args.command is None:
            run_batch(args.source.rstrip('/'), args.chromosomes)
            return
        written = {'scores': _run_scores, 'genes': _run_genes, 'manifest': _run_manifest}[args.command](args)
    except TransformError as error:
        raise SystemExit(f'not written: {error}') from error
    print(f'wrote {written}', file=sys.stderr)


if __name__ == '__main__':
    main()
