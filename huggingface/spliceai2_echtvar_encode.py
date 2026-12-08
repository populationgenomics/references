"""
Encodes Illumina's precomputed SpliceAI2 scores as echtvar archives, one per contig.

The scores are two directories of per-contig tables, <snv_dir>/chrN.tsv.gz and
<indel_dir>/chrN.tsv.gz (there is no indel table for chrY). Each is sorted by position and
has ~85 columns, of which the seven in FIELDS are kept. This script is run through
analysis-runner and starts one Hail Batch job per contig, which streams

    gzip -dc snv, indel  ->  keep 12 columns  ->  sort -m on position
        ->  one VCF record per variant  ->  echtvar encode  ->  <output_dir>/chrN.zip

so nothing but the two localised inputs and the archive is written to the job's disk.

Things the encoding relies on, all checked in the job, which fails rather than guess:

- Strands. A variant inside genes on both strands has one row per strand. echtvar keeps
  both rows of a repeated chrom/pos/ref/alt and annotates with an arbitrary one, so the
  rows are collapsed first: each field takes the value furthest from zero, sign kept.
  The strand column is not encoded.
- Signed values. Every field is encoded with zigzag, which echtvar needs for negatives.
- Precision. The tables hold two decimal places, so the multiplier is 100. echtvar
  truncates value * 100 computed in 32-bit floats, which would store 0.53 as 0.52, so the
  VCF records carry each value nudged 0.003 away from zero (0.53 as 0.533, -0.37 as
  -0.373). Every two-decimal value in [-1, 1] then decodes to exactly itself.
- Missing values. An empty, '.', NA or NaN cell leaves the field out of the record.
  MISSING_VALUE is the one missing_value that echtvar annotates as a VCF missing float
  ('.') instead of a number, both for those cells and for variants not in the archive.
- Row count. The job fails unless echtvar reports as many variants as records were sent.

A final job merges the per-contig archives, in contig order, into one genome-wide
<output_dir>/../spliceai2.zip, plus a spliceai2.zip.sha256. merge_echtvar_archives.py copies
the zip entries as bytes, without inflating them, so the result is the archive a single
encode of every contig would have written, then checks every entry's CRC. The merge covers
every contig with a table, not only --contigs, and runs when a contig was encoded in this
batch, when the merged archive does not exist, or with --force. It is left out, with a
warning, while any contig has neither an archive nor a job encoding it, and with --skip_merge.

    analysis-runner --dataset common \\
        --access-level full \\
        --description 'SpliceAI2 echtvar encode' -o "" \\
        python3 huggingface/spliceai2_echtvar_encode.py [--contigs chr21 chrY] [--skip_merge]
"""

import json
import logging
import shlex
from argparse import ArgumentParser
from os.path import join
from pathlib import Path as PathPath

import hailtop.batch as hb

from cpg_utils import Path, to_path
from cpg_utils.config import config_retrieve
from cpg_utils.hail_batch import get_batch

SPLICEAI2_GRCH38 = 'gs://cpg-common-main/references/spliceAI2/precomputed_scores_v2.0/GRCh38'

# GRCh38 primary contigs in encoding order, with their lengths for the VCF header
CONTIG_LENGTHS = {
    'chr1': 248956422,
    'chr2': 242193529,
    'chr3': 198295559,
    'chr4': 190214555,
    'chr5': 181538259,
    'chr6': 170805979,
    'chr7': 159345973,
    'chr8': 145138636,
    'chr9': 138394717,
    'chr10': 133797422,
    'chr11': 135086622,
    'chr12': 133275309,
    'chr13': 114364328,
    'chr14': 107043718,
    'chr15': 101991189,
    'chr16': 90338345,
    'chr17': 83257441,
    'chr18': 80373285,
    'chr19': 58617616,
    'chr20': 64444167,
    'chr21': 46709983,
    'chr22': 50818468,
    'chrX': 156040895,
    'chrY': 57227415,
}

KEY_COLUMNS = ['chrom', 'pos', 'ref', 'alt', 'strand']

# column in the SpliceAI2 tables -> name of the INFO field, and of the echtvar annotation
FIELDS = {
    'spliceai2_summary_score': 'spliceai2_summary_score',
    'donor_gain_delta_score_0': 'donor_gain',
    'donor_loss_delta_score_0': 'donor_loss',
    'acceptor_gain_delta_score_0': 'acceptor_gain',
    'acceptor_loss_delta_score_0': 'acceptor_loss',
    'jxn_gain_delta_score_0': 'junction_gain',
    'jxn_loss_delta_score_0': 'junction_loss',
}

MULTIPLIER = 100
# 0x7F800001, the bit pattern of a VCF missing float, which echtvar annotates as '.'
MISSING_VALUE = 2139095041

ECHTVAR_CONFIG = [
    {'field': name, 'alias': name, 'multiplier': MULTIPLIER, 'zigzag': True, 'missing_value': MISSING_VALUE}
    for name in FIELDS.values()
]

# the genome-wide archive, written next to the contigs/ directory of per-contig archives
MERGED_NAME = 'spliceai2.zip'

# a default value for the Echtvar Docker image
ECHTVAR_IMAGE = 'australia-southeast1-docker.pkg.dev/cpg-common/images/echtvar:v0.2.4-1'


def vcf_header_lines() -> str:
    """Writes all contigs to a single header."""
    lines = [
        '##fileformat=VCFv4.2',
        '##source=SpliceAI2 precomputed scores v2.0, GRCh38',
    ]
    for chrom, length in CONTIG_LENGTHS.items():
        lines.append(f'##contig=<ID={chrom},length={length}>')

    for column, name in FIELDS.items():
        lines.append(
            f'##INFO=<ID={name},Number=1,Type=Float,Description="SpliceAI2 {column}, '
            'the value furthest from zero where the variant was scored on both strands">',
        )
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    return '\n'.join(lines) + '\n'


def encode_command(chrom: str, tables: dict[str, str], output: str, config_file, collapse_script, select_script, vcf_header) -> str:
    """
    The shell of one contig's job. Takes localised versions of the select and collapse script, config, and the header.

    Args:
        chrom: the contig, a key of CONTIG_LENGTHS
        tables: label ('snv', 'indel') -> path of that table in the job, one or both
        output: path the job writes the echtvar archive to
        config_file: path to localised config file
        collapse_script: path to collapse script
        select_script: path to select script
        vcf_header: path to vcf header
    """
    columns = ','.join(KEY_COLUMNS + list(FIELDS))
    names = ','.join(FIELDS.values())

    script = 'set -euo pipefail\nexport LC_ALL=C\n'

    # Each table is read by a background pipeline into a FIFO, and waited for by pid below
    script += 'pids=""\n'
    for label, path in tables.items():
        script += (
            f'mkfifo {label}.fifo\n'
            f'gzip -dc {path} '
            f'| awk -v chrom={chrom} -v label={label} -v cols={columns} -f {select_script} > {label}.fifo &\n'
            'pids="${pids} $!"\n'
        )
    fifos = ' '.join(f'{label}.fifo' for label in tables)

    # -s: rows at one position stay in table order, all of the first table's then the second's
    script += f"""
if ! {{
    cat {vcf_header}
    sort -m -s -t "$(printf '\\t')" -k2,2n {fifos} \\
        | awk -v chrom={chrom} -v names={names} -v count_file=records.count -f {collapse_script}
}} | echtvar encode {output} {config_file} /dev/stdin 2> encode.log; then
    cat encode.log >&2
    kill ${{pids}} 2> /dev/null || true
    echo "encoding {chrom} failed" >&2
    exit 1
fi
cat encode.log >&2

for pid in ${{pids}}; do
    if ! wait "${{pid}}"; then
        echo "reading a table of {chrom} failed" >&2
        exit 1
    fi
done

records=$(cat records.count)
if [ "${{records}}" -lt 1 ] || ! grep -q -F "wrote ${{records}} total variants" encode.log; then
    echo "echtvar did not encode the ${{records}} records of {chrom}" >&2
    exit 1
fi
"""
    return script


def find_tables(directory: str) -> dict[str, str]:
    """chrom -> path of <directory>/<chrom>.tsv.gz, for the tables that exist."""
    found = {path.name.removesuffix('.tsv.gz'): str(path) for path in to_path(directory).glob('*.tsv.gz')}
    return {chrom: found[chrom] for chrom in CONTIG_LENGTHS if chrom in found}


def transcribe(file_in: Path, file_out: Path, batch: hb.Batch) -> hb.ResourceFile:
    """Write a file's contents to a temp dir, then localise as a ResourceFile."""
    file_out.write_text(file_in.read_text())
    return batch.read_input(file_out)


def merge_command(archives: list, merge_script, output: str, sha256: str) -> str:
    """
    The shell of the merge job: merge the per-contig archives in contig order, then write
    the merged archive's SHA-256 in sha256sum format, under its published name.
    """
    inputs = ' '.join(shlex.quote(str(archive)) for archive in archives)
    return f"""set -euo pipefail
python3 {merge_script} --out {output} {inputs}
digest=$(sha256sum < {output} | cut -d' ' -f1)
printf '%s  %s\\n' "${{digest}}" {MERGED_NAME} > {sha256}
"""


def add_merge_job(
    batch: hb.Batch,
    archives: dict[str, hb.ResourceFile],
    sizes: dict[str, int],
    merge_script: hb.ResourceFile,
    output: Path,
) -> None:
    """
    Adds the job that merges the per-contig archives into one, and writes it and its
    SHA-256 to `output` and `output`.sha256.

    Args:
        batch: the batch
        archives: chrom -> that contig's archive in this batch, in contig order. An
            encode job's output makes the merge wait for that job.
        sizes: chrom -> an upper bound on the bytes of that contig's archive
        merge_script: the localised merge_echtvar_archives.py
        output: where the merged archive is written
    """
    job = batch.new_bash_job('SpliceAI2 echtvar merge', attributes={'tool': 'echtvar'})
    # merge_echtvar_archives.py needs python3, which the echtvar image lacks
    job.image(config_retrieve(['workflow', 'driver_image']))
    job.cpu(2)
    # the localised archives, and the merged copy of them
    job.storage(f'{2 * sum(sizes.values()) // 1024**3 + 15}Gi')
    job.command(merge_command(list(archives.values()), merge_script, str(job.archive), str(job.sha256)))
    batch.write_output(job.archive, output)
    batch.write_output(job.sha256, f'{output}.sha256')


def main(
    snv_dir: str,
    indel_dir: str,
    contigs: list[str],
    force: bool,
    echtvar_image: str,
    skip_merge: bool,
) -> None:
    tables = {'snv': find_tables(snv_dir), 'indel': find_tables(indel_dir)}
    logging.info(f'{len(tables["snv"])} SNV and {len(tables["indel"])} indel tables')

    batch = get_batch(name='SpliceAI2 echtvar encode')

    # localise some files to a tmpdir
    tmp_location = to_path(config_retrieve(['storage', 'common', 'tmp'])) / 'echtvar_tmp'

    # get the location of this checked out script, to find its relative local files
    this_dir = PathPath(__file__).resolve().parent

    # generate resourceFiles of these scripts
    collapse = transcribe(file_in=this_dir / 'collapse.awk', file_out=tmp_location / 'collapse.awk', batch=batch)
    select = transcribe(file_in=this_dir / 'select.awk', file_out=tmp_location / 'select.awk', batch=batch)
    merge_script = transcribe(
        file_in=this_dir / 'merge_echtvar_archives.py',
        file_out=tmp_location / 'merge_echtvar_archives.py',
        batch=batch,
    )

    tmp_config = tmp_location / 'echtvar_config.json'
    with tmp_config.open('w') as handle:
        json.dump(ECHTVAR_CONFIG, handle, indent=2)
    config_local = batch.read_input(tmp_config)

    # and a vcf header
    vcf_header_tmp = tmp_location / 'vcf_header.txt'
    with vcf_header_tmp.open('w') as handle:
        for line in vcf_header_lines():
            handle.write(line)
    localised_header = batch.read_input(vcf_header_tmp)

    # set the output_dir
    echtvar_output = to_path(config_retrieve(['storage', 'common', 'default'])) / 'references' / 'spliceai2' / 'echtvar'
    pieces_output = echtvar_output / 'contigs'

    # chrom -> the archive's encode job output, for the contigs encoded in this batch
    encoded: dict[str, hb.ResourceFile] = {}
    # chrom -> bytes of that contig's tables, which also bound the size of its archive
    table_bytes: dict[str, int] = {}
    for chrom in contigs:
        paths = {label: found[chrom] for label, found in tables.items() if chrom in found}
        if not paths:
            logging.warning(f'{chrom}: no table, skipping')
            continue
        output = pieces_output / f'{chrom}.zip'
        if output.exists() and not force:
            logging.info(f'{chrom}: {output} exists, skipping')
            continue
        logging.info(f'{chrom}: encoding {" + ".join(paths)}')

        job = batch.new_bash_job(f'SpliceAI2 echtvar encode, {chrom}', attributes={'tool': 'echtvar'})
        job.image(echtvar_image)
        job.cpu(4)
        # the localised tables, and room for the archive
        table_bytes[chrom] = sum(to_path(path).stat().st_size for path in paths.values())
        job.storage(f'{table_bytes[chrom] // 1024**3 + 15}Gi')
        localised = {label: shlex.quote(str(batch.read_input(path))) for label, path in paths.items()}
        job.command(encode_command(chrom, localised, str(job.output), config_local, collapse, select, localised_header))
        batch.write_output(job.output, output)
        encoded[chrom] = job.output

    merged = echtvar_output / MERGED_NAME
    merging = not skip_merge and bool(encoded or force or not merged.exists())
    if merging:
        # every contig with a table goes into the merged archive, whichever --contigs were given
        archives: dict[str, hb.ResourceFile] = {}
        sizes: dict[str, int] = {}
        missing = []
        for chrom in CONTIG_LENGTHS:
            if not any(chrom in found for found in tables.values()):
                continue
            if chrom in encoded:
                archives[chrom] = encoded[chrom]
                sizes[chrom] = table_bytes[chrom]
                continue
            piece = pieces_output / f'{chrom}.zip'
            if piece.exists():
                archives[chrom] = batch.read_input(str(piece))
                sizes[chrom] = piece.stat().st_size
            else:
                missing.append(chrom)
        if missing:
            logging.warning(f'Not merging: no archive of {", ".join(missing)}, and no job to encode it')
            merging = False
        else:
            logging.info(f'Merging {len(archives)} contig archives into {merged}')
            add_merge_job(batch, archives, sizes, merge_script, merged)
    elif not skip_merge:
        logging.info(f'{merged} exists and no contig was encoded, not merging')

    if encoded or merging:
        batch.run(wait=False)

    else:
        logging.info('Nothing to encode or merge')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    parser = ArgumentParser(description='Encode the SpliceAI2 precomputed scores with echtvar, one archive per contig')
    parser.add_argument('--snv_dir', default=join(SPLICEAI2_GRCH38, 'snv'), help='Directory of chrN.tsv.gz SNV tables')
    parser.add_argument('--indel_dir', default=join(SPLICEAI2_GRCH38, 'indel'), help='Same, for the indel tables')
    parser.add_argument(
        '--contigs',
        nargs='+',
        default=list(CONTIG_LENGTHS),
        choices=list(CONTIG_LENGTHS),
        metavar='CHROM',
        help='Contigs to encode, default chr1-22, X and Y',
    )
    parser.add_argument('--force', action='store_true', help='Encode contigs whose archive already exists')
    parser.add_argument('--echtvar', default=ECHTVAR_IMAGE, help='Full URI of the Echtvar Docker image')
    parser.add_argument('--skip_merge', action='store_true', help='Do not merge the contig archives into one')
    args = parser.parse_args()
    main(args.snv_dir, args.indel_dir, args.contigs, args.force, args.echtvar, args.skip_merge)
