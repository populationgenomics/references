#!/usr/bin/env python3

"""
Merges per-contig echtvar archives into one archive, as one `echtvar encode` over all the
contigs would have written it. Uses the standard library only, so it runs in any image with
python3:

    python3 merge_echtvar_archives.py --out merged.zip chr1.zip chr2.zip ...

Ported unchanged from alphagenome_echtvar_steps.py (commit d4afd60), where the merged archive
was found byte-identical to that of one encode over the same inputs.

An echtvar archive is a zip. `echtvar encode` (0.2.4) writes a directory entry `echtvar/`,
then `echtvar/config.json`, then for every 1 Mb block of every contig one `<alias>.bin` per
field, `var32.bin` and `too-long-for-var32.enc` under `echtvar/<contig>/<block>/`.
`echtvar anno` opens entries by name. A block belongs to one contig, so an archive encoded
from one contig holds exactly the entries that a whole-genome encode writes for that contig.
`merge` copies the entries of per-contig archives into one archive, as bytes and without
inflating them, and writes a new central directory, in zip64 form where needed. It refuses
inputs whose `config.json` differ, inputs with a string field (whose numbering differs
between encodes), and two inputs holding an entry of the same name. `verify_archive` then
inflates every entry of the result and compares it with its CRC.

The archives are given in contig order, which is the order a single encode writes them in.
"""

import argparse
import re
import struct
import sys
import zipfile
import zlib
from pathlib import Path
from typing import BinaryIO, Sequence

# The fixed parts of a zip's records, from the ZIP application note (APPNOTE.TXT).
LOCAL_HEADER = struct.Struct('<4s5H3I2H')
CENTRAL_HEADER = struct.Struct('<4s6H3I5H2I')
END_RECORD = struct.Struct('<4s4H2IH')
END_RECORD_64 = struct.Struct('<4sQ2H2I4Q')
END_LOCATOR_64 = struct.Struct('<4sIQI')
# A size or an offset from this value up, and a number of entries from 0xFFFF up, is
# written to the zip64 records.
ZIP64_BYTES = 0xFFFFFFFF
ZIP64_ENTRIES = 0xFFFF
ZIP64_EXTRA = 0x0001
ZIP64_VERSION = 45
COPY_STEP = 16 * 2**20

ARCHIVE_ROOT = 'echtvar/'
ARCHIVE_CONFIG = 'echtvar/config.json'
# echtvar numbers the values of a string field in the order that one encode meets
# them, so the numbers of two encodes do not agree.
ARCHIVE_STRINGS = 'echtvar/strings/'
ARCHIVE_ENTRY = re.compile(r'echtvar/[^/]+/[0-9]+/[^/]+\.(?:bin|enc)')


def other_extra(extra: bytes, where: str) -> bytes:
    """
    An entry's extra fields without the zip64 one, whose values `zipfile` has already
    read into the entry.

    Raises:
        ValueError: if the bytes are not whole extra fields
    """
    kept = b''
    at = 0
    while at < len(extra):
        if at + 4 > len(extra):
            raise ValueError(f'{where}: an extra field is cut short')
        kind, size = struct.unpack_from('<2H', extra, at)
        if at + 4 + size > len(extra):
            raise ValueError(f'{where}: an extra field is cut short')
        if kind != ZIP64_EXTRA:
            kept += extra[at : at + 4 + size]
        at += 4 + size
    return kept


def copy_entry(
    archive: BinaryIO, info: zipfile.ZipInfo, out: BinaryIO, where: str
) -> None:
    """
    Copies one entry of a zip, its local header and its data, as the bytes they are.

    Raises:
        ValueError: if the entry's local header is not the one that the zip's
            directory describes, or the zip ends inside the entry
    """
    archive.seek(info.header_offset)
    header = archive.read(LOCAL_HEADER.size)
    if len(header) != LOCAL_HEADER.size or header[:4] != b'PK\x03\x04':
        raise ValueError(f'{where}: no entry starts at byte {info.header_offset}')
    flags = LOCAL_HEADER.unpack(header)[2]
    name_length, extra_length = LOCAL_HEADER.unpack(header)[-2:]
    # With this flag the sizes follow the data, in a record that the copy would
    # leave behind. echtvar writes them into the header.
    if flags & 0x08:
        raise ValueError(f'{where}: the sizes of the entry follow its data')
    name = archive.read(name_length)
    if name != info.filename.encode():
        raise ValueError(
            f'{where}: the entry at byte {info.header_offset} is named {name!r}'
        )
    out.write(header)
    out.write(name)
    left = extra_length + info.compress_size
    while left:
        data = archive.read(min(left, COPY_STEP))
        if not data:
            raise ValueError(f'{where}: the zip ends inside the entry')
        out.write(data)
        left -= len(data)


def central_record(
    info: zipfile.ZipInfo, offset: int, where: str, zip64_from: int = ZIP64_BYTES
) -> bytes:
    """
    The record of one entry in a zip's central directory, for the entry's local
    header at `offset`. The record is the entry's own with the new offset.

    Args:
        info: the entry, as the directory of its own zip describes it
        offset: where the entry's local header starts in the new zip
        where: the entry's place, for a message
        zip64_from: the smallest size or offset that goes into the zip64 field

    Raises:
        ValueError: if the entry has an extra field or a comment, which echtvar does
            not write and this function would not carry over
    """
    if other_extra(info.extra, where) or info.comment:
        raise ValueError(f'{where}: the entry has an extra field or a comment')
    name = info.filename.encode()
    # The zip64 field holds, in this order, the values that the record's 32 bits do
    # not hold. The record holds 0xFFFFFFFF in the place of each.
    values = (info.file_size, info.compress_size, offset)
    large = [value for value in values if value >= zip64_from]
    file_size, compress_size, start = (
        ZIP64_BYTES if value >= zip64_from else value for value in values
    )
    extra = b''
    version = info.extract_version
    if large:
        extra = struct.pack(f'<2H{len(large)}Q', ZIP64_EXTRA, 8 * len(large), *large)
        version = max(version, ZIP64_VERSION)
    year, month, day, hour, minute, second = info.date_time
    return (
        CENTRAL_HEADER.pack(
            b'PK\x01\x02',
            info.create_system << 8 | info.create_version,
            version,
            info.flag_bits,
            info.compress_type,
            hour << 11 | minute << 5 | second // 2,
            (year - 1980) << 9 | month << 5 | day,
            info.CRC,
            compress_size,
            file_size,
            len(name),
            len(extra),
            0,
            0,
            info.internal_attr,
            info.external_attr,
            start,
        )
        + name
        + extra
    )


def end_records(
    entries: int, size: int, start: int, zip64_from: int = ZIP64_BYTES
) -> bytes:
    """
    The records that end a zip whose central directory has `entries` records in
    `size` bytes from byte `start`: the zip64 records where a value needs them, laid
    out as the zip library of echtvar writes them, and the end record.

    Args:
        entries: the number of entries of the zip
        size: the bytes of the central directory
        start: where the central directory starts
        zip64_from: the smallest size or offset that goes into the zip64 records
    """
    records = b''
    if entries >= ZIP64_ENTRIES or max(size, start) >= zip64_from:
        records += END_RECORD_64.pack(
            b'PK\x06\x06', 44, 46, 46, 0, 0, entries, entries, size, start
        )
        records += END_LOCATOR_64.pack(b'PK\x06\x07', 0, start + size, 1)
    counted = min(entries, ZIP64_ENTRIES)
    records += END_RECORD.pack(
        b'PK\x05\x06',
        0,
        0,
        counted,
        counted,
        ZIP64_BYTES if size >= zip64_from else size,
        ZIP64_BYTES if start >= zip64_from else start,
        0,
    )
    return records


def merge(archives: Sequence[Path], out: Path, zip64_from: int = ZIP64_BYTES) -> int:
    """
    Writes one echtvar archive with the entries of several, each of which was
    encoded from other chromosomes with the same configuration.

    The entries keep their order: the directory entry and `config.json` of the first
    archive, then the blocks of each archive in the order given. That is the order
    in which one `echtvar encode` over the same inputs writes them. `echtvar anno`
    opens entries by name, so the order does not matter to it.

    Args:
        archives: the archives, in the order of their chromosomes
        out: the archive to write
        zip64_from: the smallest size or offset that is written in the zip64 form.
            A test gives a small one, to write that form for a small archive.

    Returns:
        the number of entries written

    Raises:
        ValueError: if an archive is not as `echtvar encode` writes one, the
            archives' `config.json` differ, two archives hold an entry of the same
            name, or an archive has a string field
    """
    if not archives:
        raise ValueError('no archive to merge')
    config = None
    written: list[tuple[zipfile.ZipInfo, int]] = []
    names: dict[str, Path] = {}
    with out.open('wb') as merged:
        for path in archives:
            with zipfile.ZipFile(path) as archive, path.open('rb') as raw:
                infos = archive.infolist()
                first = [info.filename for info in infos[:2]]
                if first != [ARCHIVE_ROOT, ARCHIVE_CONFIG]:
                    raise ValueError(
                        f'{path}: its first entries are {first}, and not '
                        f'{ARCHIVE_ROOT} and {ARCHIVE_CONFIG} as echtvar writes them'
                    )
                this_config = archive.read(ARCHIVE_CONFIG)
                if config is None:
                    config = this_config
                elif this_config != config:
                    raise ValueError(
                        f'{path}: its {ARCHIVE_CONFIG} differs from that of '
                        f'{archives[0]}, so the two were not encoded alike'
                    )
                for number, info in enumerate(infos):
                    where = f'{path}, {info.filename}'
                    if number < len(first):
                        # The directory entry and the configuration are written
                        # once, from the first archive.
                        if path != archives[0]:
                            continue
                    elif info.filename.startswith(ARCHIVE_STRINGS):
                        raise ValueError(
                            f'{where}: the archive has a string field, whose '
                            f'numbers differ between two encodes'
                        )
                    elif not ARCHIVE_ENTRY.fullmatch(info.filename):
                        raise ValueError(f'{where}: not an entry that echtvar writes')
                    if info.filename in names:
                        raise ValueError(
                            f'{where}: {names[info.filename]} holds an entry of the '
                            f'same name'
                        )
                    names[info.filename] = path
                    offset = merged.tell()
                    copy_entry(raw, info, merged, where)
                    written.append((info, offset))
        start = merged.tell()
        for info, offset in written:
            merged.write(central_record(info, offset, info.filename, zip64_from))
        size = merged.tell() - start
        merged.write(end_records(len(written), size, start, zip64_from))
    return len(written)


def verify_archive(path: Path, entries: int) -> None:
    """
    Inflates every entry of a merged archive and compares the bytes with the size
    and the checksum that echtvar recorded for the entry when it encoded it.

    Raises:
        ValueError: if the archive does not list `entries` entries, or an entry does
            not inflate to the bytes of its checksum
    """
    with zipfile.ZipFile(path) as archive:
        listed = len(archive.infolist())
        if listed != entries:
            raise ValueError(
                f'{path} lists {listed} entries, and {entries} were written'
            )
        try:
            bad = archive.testzip()
        except zlib.error as error:
            raise ValueError(f'{path}: an entry does not inflate: {error}') from error
    if bad is not None:
        raise ValueError(f'{path}: the entry {bad} does not match its checksum')


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description='Merge per-contig echtvar archives into one'
    )
    parser.add_argument(
        '--out', type=Path, required=True, help='the merged archive to write'
    )
    parser.add_argument(
        'archives', type=Path, nargs='+', help='per-contig archives, in contig order'
    )
    args = parser.parse_args(argv)
    try:
        entries = merge(args.archives, args.out)
        verify_archive(args.out, entries)
    except (ValueError, zipfile.BadZipFile) as error:
        raise SystemExit(f'error: {error}') from error
    print(
        f'{args.out}: {entries} entries of {len(args.archives)} archives, each equal to its checksum',
        file=sys.stderr,
    )


if __name__ == '__main__':
    main()
