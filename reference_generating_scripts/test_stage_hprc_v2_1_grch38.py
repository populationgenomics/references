"""
Tests for the ETag checks of stage_hprc_v2_1_grch38.py.

From the repo root:

    uv run --no-project --with pytest --with cpg-utils --with google-cloud-storage --with hail \
        pytest reference_generating_scripts/test_stage_hprc_v2_1_grch38.py
"""

import hashlib
import io
import random

import pytest

import stage_hprc_v2_1_grch38 as m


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


def test_parse_etag_strips_quotes_and_checks_the_part_count() -> None:
    size = 3 * m.PART_SIZE + 1
    assert m.parse_etag(f'"{"0" * 32}-4"', size) == f'{"0" * 32}-4'
    with pytest.raises(ValueError, match='has 3 parts'):
        m.parse_etag(f'"{"0" * 32}-3"', size)


def test_parse_etag_accepts_a_single_part_etag() -> None:
    assert m.parse_etag(f'"{"a" * 32}"', 10) == 'a' * 32


@pytest.mark.parametrize('etag', ['"abc"', f'"{"g" * 32}"', f'"{"0" * 32}-0"'])
def test_parse_etag_refuses_anything_else(etag: str) -> None:
    with pytest.raises(ValueError, match='neither an md5 nor a multipart ETag'):
        m.parse_etag(etag, 10)


def test_parse_etag_refuses_a_single_part_etag_over_one_upload() -> None:
    with pytest.raises(ValueError, match='over one upload'):
        m.parse_etag(f'"{"a" * 32}"', m.SINGLE_PART_MAX + 1)


def test_etag_of_a_single_part_file_is_its_md5() -> None:
    data = random.Random(2).randbytes(3 * m.PART_SIZE + 5)  # noqa: S311 (test data, not security)
    expected = hashlib.md5(data, usedforsecurity=False).hexdigest()
    assert m.etag_of(io.BytesIO(data), expected) == expected


def test_etag_of_a_multipart_file_uses_8_mib_parts() -> None:
    data = random.Random(3).randbytes(2 * m.PART_SIZE + 5)  # noqa: S311 (test data, not security)
    expected = m.multipart_etag(iter([data[: m.PART_SIZE], data[m.PART_SIZE : 2 * m.PART_SIZE], data[2 * m.PART_SIZE :]]))
    assert expected.endswith('-3')
    assert m.etag_of(io.BytesIO(data), expected) == expected


def test_s3_key_from_a_path_style_url() -> None:
    assert m.s3_key(f'{m.S3_BASE}/{m.FILE_SETS["d46"][0]}') == (
        's3://human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/'
        'hprc-v2.1-mc-grch38.d46.gbz'
    )
