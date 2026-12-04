"""
Tests for the ETag checks of stage_hprc_v2_1_grch38_d46.py.

From the repo root:

    uv run --no-project --with pytest --with cpg-utils --with google-cloud-storage --with hail \
        pytest reference_generating_scripts/test_stage_hprc_v2_1_grch38_d46.py
"""

import hashlib
import io
import random

import pytest

import stage_hprc_v2_1_grch38_d46 as m


class TrickleStream(io.BytesIO):
    """A stream whose reads return at most a few bytes, as network reads may."""

    def read(self, size: int | None = -1) -> bytes:
        return super().read(min(size if size is not None and size >= 0 else 7, 7))


def test_read_parts_splits_at_part_size_whatever_the_read_sizes() -> None:
    data = random.Random(1).randbytes(100)  # noqa: S311 (test data, not security)
    for stream in (io.BytesIO(data), TrickleStream(data)):
        parts = list(m.read_parts(stream, 32))
        assert [len(p) for p in parts] == [32, 32, 32, 4]
        assert b''.join(parts) == data


def test_read_parts_of_an_exact_multiple_has_no_empty_last_part() -> None:
    assert [len(p) for p in m.read_parts(io.BytesIO(b'x' * 64), 32)] == [32, 32]


def test_multipart_etag_is_md5_of_part_digests_then_part_count() -> None:
    parts = [b'a' * 10, b'b' * 10, b'c' * 3]
    digests = b''.join(hashlib.md5(p, usedforsecurity=False).digest() for p in parts)
    expected = f'{hashlib.md5(digests, usedforsecurity=False).hexdigest()}-3'
    assert m.multipart_etag(iter(parts)) == expected


def test_parse_multipart_etag_strips_quotes_and_checks_the_part_count() -> None:
    size = 3 * m.PART_SIZE + 1
    assert m.parse_multipart_etag(f'"{"0" * 32}-4"', size) == f'{"0" * 32}-4'
    with pytest.raises(ValueError, match='has 3 parts'):
        m.parse_multipart_etag(f'"{"0" * 32}-3"', size)


def test_parse_multipart_etag_refuses_a_single_part_etag() -> None:
    with pytest.raises(ValueError, match='not a multipart ETag'):
        m.parse_multipart_etag(f'"{"0" * 32}"', 10)


def test_s3_key_from_a_path_style_url() -> None:
    assert m.s3_key(f'{m.S3_BASE}/{m.S3_FILES[0]}') == (
        's3://human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/'
        'hprc-v2.1-mc-grch38.d46.gbz'
    )
