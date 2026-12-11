r"""Stage HPRC v2.1 GRCh38 graph files in gs://cpg-common-test, for the hprc_v2_1_grch38 source.

The files come from HPRC's public S3 bucket, in two sets:

- d46: the four giraffe index files of the allele-frequency-filtered (d46) graph, about 53 GB.
- vcf: the graph's VCF, about 6.7 GB, with its index. HPRC made it with vg deconstruct from the clip
  graph, the same graph as in the hprc_v2_1_grch38_deepvariant source. It holds every HPRC haplotype's
  alleles on GRCh38.

CI's curl copy loses its credentials after about an hour, too soon for files this size (PacBio BAMs,
#126), so they are staged here and the source copies them bucket to bucket from test to main, as for the
10x reference (#131, #132). The hprc_v2_1_grch38_deepvariant source needs no staging: CI copies it from
gs://deepvariant.

Order, for a PR that adds files to the source:

1. Push the PR's branch. Then, from that branch, run through analysis-runner as the common dataset at
   test access (test access runs code that isn't on main yet), naming the set (d46 or vcf):

       analysis-runner --dataset common --access-level test --output-dir references \
           --description 'Stage HPRC v2.1 GRCh38 VCF' \
           python3 reference_generating_scripts/stage_hprc_v2_1_grch38.py vcf

   The files land in output_path('hprc/v2.1/hprc-v2.1-mc-grch38'), that is
   gs://cpg-common-test/references/hprc/v2.1/hprc-v2.1-mc-grch38/. The analysis-runner job only reads
   the files' sizes and ETags, then submits a second batch, 'Stage HPRC v2.1 GRCh38 <set>', and exits;
   its log links to it.
2. Wait until every 'check' job in that batch succeeds, each printing '... matches S3'.
3. Only then merge. CI runs on the push to main and copies each listed file that main lacks from the
   test bucket. If a file isn't staged yet, the copy fails, and CI deploys no config for any source
   until another push to main. Files already in main are skipped.
4. Check main has the new files, then delete their staged copies (only those, by full name):

       gcloud storage ls -l gs://cpg-common-main/references/hprc/v2.1/hprc-v2.1-mc-grch38/
       gcloud storage rm gs://cpg-common-test/references/hprc/v2.1/hprc-v2.1-mc-grch38/<file>

Each file is downloaded with the AWS CLI, without an AWS account, as HPRC documents, and checked
against S3's size. Batch saves it to the test bucket, and a last job reads the copy back from there and
recomputes its ETag. HPRC uploaded the large files in 8 MiB parts, so their ETag is the md5 of the
parts' md5s followed by the number of parts. A file uploaded in one part, such as the VCF's index, has
the md5 of the whole file as its ETag.

A file already staged with the S3 size is not downloaded again, but is still checked. So a batch that
stopped part way can be resubmitted as it is. If a check job fails, the copy is wrong: delete that file
(gcloud storage rm with its full gs://cpg-common-test path) and resubmit. Otherwise a file with the
right size is skipped again and fails its check again.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import re
import urllib.parse
import urllib.request
from typing import TYPE_CHECKING, BinaryIO, NamedTuple

import cpg_utils
from cpg_utils import config, hail_batch
from google.cloud import storage

if TYPE_CHECKING:
    from collections.abc import Iterator

    from hailtop.batch import Batch

S3_BASE = (
    'https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/'
    'hprc-v2.1-mc-grch38'
)
FILE_SETS = {
    'd46': (
        'hprc-v2.1-mc-grch38.d46.gbz',
        'hprc-v2.1-mc-grch38.d46.dist',
        'hprc-v2.1-mc-grch38.d46.shortread.withzip.min',
        'hprc-v2.1-mc-grch38.d46.shortread.zipcodes',
    ),
    'vcf': (
        'hprc-v2.1-mc-grch38.vcf.gz',
        'hprc-v2.1-mc-grch38.vcf.gz.tbi',
    ),
}
AWS_CLI_IMAGE_VERSION = '2.36.29-1'
# The part size HPRC uploaded with: every multipart ETag's part count is the file size over 8 MiB,
# rounded up.
PART_SIZE = 8 * 2**20
# Attached disk over the file size, for the download job.
STORAGE_OVERHEAD = 1.15
MULTIPART_ETAG = re.compile(r'([0-9a-f]{32})-([1-9][0-9]*)')
SINGLE_PART_ETAG = re.compile(r'[0-9a-f]{32}')
SINGLE_PART_MAX = 5 * 2**30


class S3Source(NamedTuple):
    name: str
    url: str
    size: int
    etag: str


def parse_etag(etag: str, size: int) -> str:
    """
    The ETag without quotes, after checking its shape: an md5 for a file uploaded in one part, or a
    multipart ETag with 8 MiB parts. A one-part ETag is the file's md5 unless S3 encrypted the file with
    a KMS key; HPRC's files use S3's own encryption (AES256), so theirs is.
    """
    bare = etag.strip('"')
    if SINGLE_PART_ETAG.fullmatch(bare):
        # One S3 upload holds at most 5 GiB, so a larger file's plain ETag can't be its md5.
        if size > SINGLE_PART_MAX:
            raise ValueError(
                f'ETag {etag} has no part count, but {size} bytes is over one upload, so the copy cannot be checked'
            )
        return bare
    match = MULTIPART_ETAG.fullmatch(bare)
    if match is None:
        raise ValueError(f'ETag {etag} is neither an md5 nor a multipart ETag (<md5>-<parts>)')
    parts = int(match[2])
    if parts != math.ceil(size / PART_SIZE):
        raise ValueError(
            f'ETag {etag} has {parts} parts, but {size} bytes in {PART_SIZE}-byte parts makes '
            f'{math.ceil(size / PART_SIZE)}, so the copy cannot be checked'
        )
    return bare


def read_parts(stream: BinaryIO, part_size: int) -> Iterator[bytes]:
    """The stream in parts of part_size bytes, the last one shorter. Reads may return less than asked."""
    part = b''
    while chunk := stream.read(part_size - len(part)):
        part += chunk
        if len(part) == part_size:
            yield part
            part = b''
    if part:
        yield part


def multipart_etag(parts: Iterator[bytes]) -> str:
    """S3's ETag for a file uploaded in these parts: md5 of the parts' md5 digests, then -<number of parts>."""
    digests = [hashlib.md5(part, usedforsecurity=False).digest() for part in parts]
    return f'{hashlib.md5(b"".join(digests), usedforsecurity=False).hexdigest()}-{len(digests)}'


def single_part_etag(parts: Iterator[bytes]) -> str:
    """S3's ETag for a file uploaded in one part: the md5 of the whole file."""
    digest = hashlib.md5(usedforsecurity=False)
    for part in parts:
        digest.update(part)
    return digest.hexdigest()


def etag_of(stream: BinaryIO, expected: str) -> str:
    """The ETag of the stream's contents, computed the same way as the expected (parsed) S3 ETag."""
    parts = read_parts(stream, PART_SIZE)
    return multipart_etag(parts) if '-' in expected else single_part_etag(parts)


def s3_source(name: str) -> S3Source:
    """Size and ETag of an HPRC file, from an S3 HEAD request."""
    url = f'{S3_BASE}/{name}'
    request = urllib.request.Request(url, method='HEAD')  # noqa: S310 (a fixed https URL)
    with urllib.request.urlopen(request) as response:  # noqa: S310
        size = response.headers.get('Content-Length')
        etag = response.headers.get('ETag')
    if size is None or etag is None:
        raise ValueError(f'no Content-Length or ETag for {url}')
    return S3Source(name, url, int(size), parse_etag(etag, int(size)))


def get_blob(client: storage.Client, path: str) -> storage.Blob | None:
    gs_path = cpg_utils.to_path(path)
    return client.bucket(gs_path.bucket).get_blob(gs_path.blob)


def s3_key(url: str) -> str:
    """s3://<bucket>/<key> for a path-style S3 https URL."""
    return f's3://{urllib.parse.urlparse(url).path.lstrip("/")}'


def download_command(source: S3Source, local: str) -> str:
    """Download an HPRC file with the AWS CLI and check its size."""
    return f"""
set -euo pipefail
export AWS_RETRY_MODE=adaptive
export AWS_MAX_ATTEMPTS=10
aws configure set default.s3.max_concurrent_requests 16
aws s3 cp --no-sign-request --region us-west-2 --no-progress {s3_key(source.url)} {local}
size=$(stat -c %s {local})
if [[ "$size" != "{source.size}" ]]; then
    echo "{source.name}: downloaded $size bytes, S3 has {source.size}" >&2
    exit 1
fi
echo "{source.name}: downloaded {source.size} bytes"
"""


def check_s3_copy(destination: str, size: int, etag: str) -> None:
    """Read the copy back from GCS and check its size and recomputed ETag against S3's."""
    blob = get_blob(storage.Client(), destination)
    if blob is None:
        raise ValueError(f'{destination} not found')
    if blob.size != size:
        raise ValueError(f'{destination} has {blob.size} bytes, S3 has {size}: delete it and resubmit')
    with blob.open('rb') as stream:
        copied = etag_of(stream, etag)
    if copied != etag:
        raise ValueError(f'{destination} has ETag {copied}, S3 has {etag}: delete it and resubmit')
    print(f'{destination}: {size} bytes, ETag {etag} matches S3')


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('file_set', choices=sorted(FILE_SETS), help='which set of files to stage')
    return parser.parse_args()


def add_s3_jobs(batch: Batch, client: storage.Client, source: S3Source, destination: str) -> None:
    """Download an HPRC file into the test bucket, unless it is already there, then check the copy."""
    check_job = batch.new_python_job(name=f'check {source.name} against S3')
    copied = get_blob(client, destination)
    if copied is not None and copied.size == source.size:
        print(f'{destination} is already there with the S3 size; checking it only')
    else:
        copy_job = batch.new_bash_job(name=f'download {source.name} ({source.size / 2**30:.1f} GiB)')
        copy_job.image(config.image_path('aws_cli', AWS_CLI_IMAGE_VERSION))
        copy_job.spot(is_spot=False)
        copy_job.cpu(4)
        copy_job.storage(f'{math.ceil(source.size * STORAGE_OVERHEAD / 2**30)}Gi')
        copy_job.command(download_command(source, str(copy_job.ofile)))
        batch.write_output(copy_job.ofile, destination)
        check_job.depends_on(copy_job)
    check_job.call(check_s3_copy, destination, source.size, source.etag)


def main() -> None:
    file_set = parse_args().file_set
    prefix = config.output_path('hprc/v2.1/hprc-v2.1-mc-grch38')
    client = storage.Client()
    sources = [s3_source(name) for name in FILE_SETS[file_set]]

    batch = hail_batch.get_batch(name=f'Stage HPRC v2.1 GRCh38 {file_set}')
    for source in sources:
        add_s3_jobs(batch, client, source, f'{prefix}/{source.name}')
    batch.run(wait=False)


if __name__ == '__main__':
    main()
