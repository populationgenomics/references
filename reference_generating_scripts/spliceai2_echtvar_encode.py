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

Merging the per-contig archives into one zip is a separate, later step. The config that
the archives were encoded with is written beside them as echtvar_config.json.

    analysis-runner --dataset common --access-level full --output-dir spliceai2_echtvar \\
        --description 'SpliceAI2 echtvar encode' \\
        python3 reference_generating_scripts/spliceai2_echtvar_encode.py [--contigs chr21 chrY]
"""

import json
import logging
import shlex
from argparse import ArgumentParser
from os.path import join

from cpg_utils import to_path
from cpg_utils.config import ConfigError, image_path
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

# a default value for the Echtvar Docker image
ECHTVAR_IMAGE = 'australia-southeast1-docker.pkg.dev/cpg-common/images/echtvar:v0.2.4-1'

# Keeps the columns named in `cols`, in that order, from one table, and drops its header.
# The columns are found by name, so a table with reordered columns is still read correctly,
# and one without them stops the job.
SELECT_AWK = r"""
function fail(why) {
    printf "select.awk: %s line %d: %s\n", label, NR, why > "/dev/stderr"
    failed = 1
    exit 1
}
BEGIN { FS = OFS = "\t"; n = split(cols, want, ",") }
NR == 1 {
    for (i = 1; i <= NF; i++) at[$i] = i
    for (j = 1; j <= n; j++) {
        if (!(want[j] in at)) fail("the header has no column " want[j])
        idx[j] = at[want[j]]
    }
    next
}
$1 != chrom { fail("a row of " $1 " in the table of " chrom) }
{
    line = $(idx[1])
    for (j = 2; j <= n; j++) line = line OFS $(idx[j])
    print line
}
END { if (!failed && NR < 2) { printf "select.awk: %s has no rows\n", label > "/dev/stderr"; exit 1 } }
"""

# Turns the position-sorted rows of select.awk (chrom pos ref alt strand value...) into VCF
# records, one per ref/alt at each position. Rows of the same variant, one per strand, are
# collapsed: each field takes the value furthest from zero. All the rows of a position are
# held before any is printed, so the rows of a variant need not be adjacent.
# Written for mawk as well as gawk: no interval expressions, no `delete array`.
COLLAPSE_AWK = r"""
function fail(why) {
    printf "collapse.awk: row %d: %s: %s\n", NR, why, $0 > "/dev/stderr"
    failed = 1
    exit 1
}
function flush(    i, j, key, info, v) {
    for (i = 1; i <= n_keys; i++) {
        key = order[i]
        info = ""
        for (j = 1; j <= n_fields; j++) {
            if (!((key, j) in best)) continue
            v = best[key, j]
            # echtvar truncates value * 100: the nudge keeps 0.53 from being stored as 0.52
            if (v > 0) v += 0.003
            else if (v < 0) v -= 0.003
            else v = 0
            info = info (info == "" ? "" : ";") name[j] "=" sprintf("%.3f", v)
        }
        print chrom, pos, ".", key, ".", ".", (info == "" ? "." : info)
        written++
    }
    split("", order)
    split("", seen)
    split("", best)
    n_keys = 0
}
BEGIN { FS = OFS = "\t"; n_fields = split(names, name, ","); pos = 0 }
NF != n_fields + 5 { fail("not " (n_fields + 5) " columns") }
$1 != chrom { fail("not a row of " chrom) }
$2 !~ /^[1-9][0-9]*$/ { fail("not a position") }
$2 + 0 < pos { fail("position below the previous row's " pos) }
$2 + 0 > pos { flush(); pos = $2 + 0 }
$3 !~ /^[ACGT]+$/ || $4 !~ /^[ACGT]+$/ {
    # echtvar would encode any other base as T
    if (skipped++ < 10) printf "collapse.awk: skipping non-ACGT allele: %s\n", $0 > "/dev/stderr"
    next
}
{
    key = $3 OFS $4
    if (!(key in seen)) { seen[key] = 1; order[++n_keys] = key }
    for (j = 1; j <= n_fields; j++) {
        cell = $(j + 5)
        if (cell == "" || cell == "." || cell == "NA" || cell == "nan" || cell == "NaN") continue
        if (cell !~ /^-?[01](\.[0-9][0-9]?)?$/ || cell + 0 > 1 || cell + 0 < -1) {
            fail("column " (j + 5) " is not a two-decimal value in [-1, 1]")
        }
        v = cell + 0
        if (!((key, j) in best)) { best[key, j] = v; continue }
        b = best[key, j]
        if ((v < 0 ? -v : v) > (b < 0 ? -b : b)) best[key, j] = v
    }
}
END {
    if (failed) exit 1
    flush()
    printf "collapse.awk: %d records, %d rows skipped for non-ACGT alleles\n", written, skipped > "/dev/stderr"
    print written + 0 > count_file
}
"""


def vcf_header(chrom: str) -> str:
    lines = [
        '##fileformat=VCFv4.2',
        '##source=SpliceAI2 precomputed scores v2.0, GRCh38',
        f'##contig=<ID={chrom},length={CONTIG_LENGTHS[chrom]}>',
    ]
    for column, name in FIELDS.items():
        lines.append(
            f'##INFO=<ID={name},Number=1,Type=Float,Description="SpliceAI2 {column}, '
            'the value furthest from zero where the variant was scored on both strands">',
        )
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    return '\n'.join(lines) + '\n'


def heredoc(path: str, content: str, marker: str) -> str:
    """Shell that writes `content` to `path` exactly as it is."""
    assert marker not in content
    return f"cat > {path} <<'{marker}'\n{content.strip(chr(10))}\n{marker}\n"


def encode_command(chrom: str, tables: dict[str, str], output: str) -> str:
    """
    The shell of one contig's job.

    Args:
        chrom: the contig, a key of CONTIG_LENGTHS
        tables: label ('snv', 'indel') -> path of that table in the job, one or both
        output: path the job writes the echtvar archive to
    """
    columns = ','.join(KEY_COLUMNS + list(FIELDS))
    names = ','.join(FIELDS.values())

    script = 'set -euo pipefail\nexport LC_ALL=C\n'
    script += heredoc('select.awk', SELECT_AWK, 'SELECT_AWK_EOF')
    script += heredoc('collapse.awk', COLLAPSE_AWK, 'COLLAPSE_AWK_EOF')
    script += heredoc('header.vcf', vcf_header(chrom), 'HEADER_EOF')
    script += heredoc('config.json', json.dumps(ECHTVAR_CONFIG, indent=2), 'CONFIG_EOF')

    # Each table is read by a background pipeline into a FIFO, and waited for by pid below:
    # the exit status of a <(process substitution) would be lost, and a failed read would
    # look like a short table.
    script += 'pids=""\n'
    for label, path in tables.items():
        script += (
            f'mkfifo {label}.fifo\n'
            f'gzip -dc {path} '
            f'| awk -v chrom={chrom} -v label={label} -v cols={columns} -f select.awk > {label}.fifo &\n'
            'pids="${pids} $!"\n'
        )
    fifos = ' '.join(f'{label}.fifo' for label in tables)

    # -s: rows at one position stay in table order, all of the first table's then the second's
    script += f"""
if ! {{
    cat header.vcf
    sort -m -s -t "$(printf '\\t')" -k2,2n {fifos} \\
        | awk -v chrom={chrom} -v names={names} -v count_file=records.count -f collapse.awk
}} | echtvar encode {output} config.json /dev/stdin 2> encode.log; then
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


def main(snv_dir: str, indel_dir: str, output_dir: str, contigs: list[str], force: bool, echtvar_image: str) -> None:
    tables = {'snv': find_tables(snv_dir), 'indel': find_tables(indel_dir)}
    logging.info(f'{len(tables["snv"])} SNV and {len(tables["indel"])} indel tables')

    with to_path(join(output_dir, 'echtvar_config.json')).open('w') as handle:
        json.dump(ECHTVAR_CONFIG, handle, indent=2)

    batch = get_batch(name='SpliceAI2 echtvar encode')
    jobs = 0
    for chrom in contigs:
        paths = {label: found[chrom] for label, found in tables.items() if chrom in found}
        if not paths:
            logging.warning(f'{chrom}: no table, skipping')
            continue
        output = join(output_dir, f'{chrom}.zip')
        if to_path(output).exists() and not force:
            logging.info(f'{chrom}: {output} exists, skipping')
            continue
        logging.info(f'{chrom}: encoding {" + ".join(paths)}')

        job = batch.new_bash_job(f'SpliceAI2 echtvar encode, {chrom}', attributes={'tool': 'echtvar'})
        job.image(echtvar_image)
        job.cpu(4)
        # the localised tables, and room for the archive
        size = sum(to_path(path).stat().st_size for path in paths.values())
        job.storage(f'{size // 1024**3 + 15}Gi')
        localised = {label: shlex.quote(str(batch.read_input(path))) for label, path in paths.items()}
        job.command(encode_command(chrom, localised, str(job.output)))
        batch.write_output(job.output, output)
        jobs += 1

    if jobs:
        batch.run(wait=False)
    else:
        logging.info('Nothing to encode')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    parser = ArgumentParser(description='Encode the SpliceAI2 precomputed scores with echtvar, one archive per contig')
    parser.add_argument('--snv_dir', default=join(SPLICEAI2_GRCH38, 'snv'), help='Directory of chrN.tsv.gz SNV tables')
    parser.add_argument('--indel_dir', default=join(SPLICEAI2_GRCH38, 'indel'), help='Same, for the indel tables')
    parser.add_argument(
        '--output_dir',
        default=join(SPLICEAI2_GRCH38, 'echtvar'),
        help='Directory to write chrN.zip and echtvar_config.json to',
    )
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
    args = parser.parse_args()
    main(args.snv_dir, args.indel_dir, args.output_dir, args.contigs, args.force, args.echtvar)
