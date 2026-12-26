#!/usr/bin/env python3
"""Fast, content-preserving gzip and Matrix Market I/O for the packaging step.

Two helpers used by the MEX extraction and the MuData builder:

* ``read_gzip_bytes(path)`` returns the decompressed bytes of a gzip file (or
  the bytes of a plain file). It uses python-isal when it is installed and the
  standard library otherwise; both return the same bytes.
* ``write_gzip_parallel(path, data)`` writes ``data`` as one gzip member whose
  deflate stream is compressed in fixed-size chunks on a thread pool (zlib
  releases the GIL), like pigz. Chunk boundaries depend only on the data and
  the chunk size, never on the thread count, so the output bytes are
  deterministic for a given level and chunk size. The header carries no file
  name and a zero modification time.

The decompressed content of a file written here is exactly ``data``. Its gzip
bytes differ from a file written by ``gzip.open`` (which stores the file name
and the current time, so those bytes already differ from run to run).
"""
from __future__ import annotations

import gzip
import os
import struct
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

try:  # Optional accelerator; results are identical to the standard library.
    from isal import igzip as _isal_igzip  # type: ignore
except ImportError:  # pragma: no cover - depends on the environment
    _isal_igzip = None

DEFAULT_CHUNK = 1 << 22  # 4 MiB of input per deflate chunk


def default_threads() -> int:
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:  # pragma: no cover - non-Linux
        return max(1, os.cpu_count() or 1)


def read_gzip_bytes(path: Path | str) -> bytes:
    """Return the decompressed content of ``path`` (plain files are returned as is)."""
    path = Path(path)
    data = path.read_bytes()
    if path.suffix != ".gz":
        return data
    if _isal_igzip is not None:
        return _isal_igzip.decompress(data)
    return gzip.decompress(data)


# --------------------------------------------------------------- CRC-32 combine
# Port of zlib's crc32_combine (GF(2) matrix method), so per-chunk CRCs computed
# in parallel can be joined in order without a second pass over the data.

def _gf2_times(matrix: list[int], vector: int) -> int:
    total = 0
    i = 0
    while vector:
        if vector & 1:
            total ^= matrix[i]
        vector >>= 1
        i += 1
    return total


def _gf2_square(matrix: list[int]) -> list[int]:
    return [_gf2_times(matrix, matrix[n]) for n in range(32)]


def crc32_combine(crc1: int, crc2: int, len2: int) -> int:
    """CRC-32 of A+B from crc32(A), crc32(B) and len(B)."""
    if len2 <= 0:
        return crc1
    odd = [0xEDB88320] + [1 << n for n in range(31)]
    even = _gf2_square(odd)
    odd = _gf2_square(even)
    while True:
        even = _gf2_square(odd)
        if len2 & 1:
            crc1 = _gf2_times(even, crc1)
        len2 >>= 1
        if not len2:
            break
        odd = _gf2_square(even)
        if len2 & 1:
            crc1 = _gf2_times(odd, crc1)
        len2 >>= 1
        if not len2:
            break
    return (crc1 ^ crc2) & 0xFFFFFFFF


def _compress_chunk(view: memoryview, level: int, last: bool) -> tuple[bytes, int]:
    compressor = zlib.compressobj(level, zlib.DEFLATED, -15, 8)
    body = compressor.compress(view)
    body += compressor.flush(zlib.Z_FINISH if last else zlib.Z_SYNC_FLUSH)
    return body, zlib.crc32(view)


def gzip_header(level: int) -> bytes:
    # ID1 ID2 CM FLG MTIME(0) XFL OS(255, as Python's gzip module writes).
    xfl = 2 if level == 9 else (4 if level == 1 else 0)
    return b"\x1f\x8b\x08\x00" + struct.pack("<I", 0) + bytes([xfl, 255])


def compress_gzip_parallel(data: bytes | bytearray | memoryview, level: int = 6,
                           threads: int | None = None, chunk: int = DEFAULT_CHUNK) -> list[bytes]:
    """Return the gzip member for ``data`` as a list of byte pieces."""
    if not 0 <= level <= 9:
        raise ValueError("gzip level must be 0..9")
    if chunk < 1 << 16:
        raise ValueError("chunk must be at least 64 KiB")
    view = memoryview(data).cast("B")
    size = len(view)
    starts = list(range(0, size, chunk)) or [0]
    threads = threads or default_threads()
    pieces: list[bytes] = [gzip_header(level)]
    crc = 0
    with ThreadPoolExecutor(max_workers=max(1, min(threads, len(starts)))) as pool:
        futures = [pool.submit(_compress_chunk, view[s:s + chunk], level, i == len(starts) - 1)
                   for i, s in enumerate(starts)]
        for s, future in zip(starts, futures):
            body, chunk_crc = future.result()
            pieces.append(body)
            crc = crc32_combine(crc, chunk_crc, min(chunk, size - s))
    pieces.append(struct.pack("<II", crc, size & 0xFFFFFFFF))
    return pieces


def write_gzip_parallel(path: Path | str, data: bytes | bytearray | memoryview, level: int = 6,
                        threads: int | None = None, chunk: int = DEFAULT_CHUNK) -> None:
    """Write ``data`` to ``path`` as one deterministic gzip member."""
    pieces = compress_gzip_parallel(data, level=level, threads=threads, chunk=chunk)
    with open(path, "wb") as handle:
        for piece in pieces:
            handle.write(piece)
