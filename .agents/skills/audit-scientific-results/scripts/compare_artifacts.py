#!/usr/bin/env python3
"""Compare stored bytes, decoded bytes and exact CSV or JSON values."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import itertools
import json
from pathlib import Path
import sys
import zlib


MISSING = object()


def digest(stream, prefix=b''):
    h = hashlib.sha256(prefix)
    size = len(prefix)
    while block := stream.read(1024 * 1024):
        h.update(block)
        size += len(block)
    return {'size': size, 'sha256': h.hexdigest()}


def decoded(path):
    return gzip.open(path, 'rb') if path.suffix.lower() == '.gz' else path.open('rb')


def fingerprints(path):
    with path.open('rb') as stream:
        raw = digest(stream)
    with decoded(path) as stream:
        data = digest(stream)
    result = {'file': str(path), 'stored': raw, 'decoded': data}
    if path.suffix.lower() == '.gz':
        with path.open('rb') as stream:
            header = stream.read(10)
            if len(header) != 10 or header[:3] != b'\x1f\x8b\x08':
                raise ValueError(f'Invalid gzip header in {path}')
            result['first_gzip_mtime'] = int.from_bytes(header[4:8], 'little')
            result['masked_gzip_sha256'] = digest(stream, header[:4] + bytes(4) + header[8:])['sha256']
    return result


def unique_object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f'Duplicate JSON key {key!r}')
        result[key] = value
    return result


def invalid_constant(text):
    raise ValueError(f'Invalid JSON number {text}')


def read_json(path):
    with decoded(path) as f:
        return json.load(f, object_pairs_hook=unique_object, parse_int=Decimal,
                         parse_float=Decimal, parse_constant=invalid_constant)


def value_record(value):
    if value is MISSING:
        return {'present': False}
    kind = type(value).__name__
    if isinstance(value, dict):
        value = {k: value_record(v) for k, v in value.items()}
    elif isinstance(value, list):
        value = [value_record(v) for v in value]
    return {'present': True, 'type': kind, 'value': value}


def compare_json(a, b, path=''):
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(a.keys() | b.keys()):
            token = key.replace('~', '~0').replace('/', '~1')
            yield from compare_json(a.get(key, MISSING), b.get(key, MISSING), path + '/' + token)
    elif isinstance(a, list) and isinstance(b, list):
        for i, (x, y) in enumerate(itertools.zip_longest(a, b, fillvalue=MISSING)):
            yield from compare_json(x, y, f'{path}/{i}')
    elif type(a) is not type(b) or a != b:
        yield {'path': path, 'reference': value_record(a), 'actual': value_record(b)}


def compare_csv(ref, actual):
    with decoded(ref) as a, decoded(actual) as b:
        with io.TextIOWrapper(a, encoding='utf-8', newline='') as ta, io.TextIOWrapper(b, encoding='utf-8', newline='') as tb:
            rows = itertools.zip_longest(csv.reader(ta, strict=True), csv.reader(tb, strict=True), fillvalue=MISSING)
            for record, (x, y) in enumerate(rows, 1):
                if x is MISSING or y is MISSING:
                    yield {'record': record, 'reference': value_record(x), 'actual': value_record(y)}
                    continue
                for field, (v, w) in enumerate(itertools.zip_longest(x, y, fillvalue=MISSING), 1):
                    if v != w:
                        yield {'record': record, 'field': field, 'reference': value_record(v), 'actual': value_record(w)}


def compare(args):
    a, b = (fingerprints(path) for path in (args.reference, args.actual))
    stored_equal = a['stored'] == b['stored']
    payload_equal = a['decoded'] == b['decoded']
    result = {'format': args.format, 'reference': a, 'actual': b,
              'stored_equal': stored_equal, 'decoded_equal': payload_equal}
    if 'masked_gzip_sha256' in a and 'masked_gzip_sha256' in b:
        result['only_first_gzip_mtime_changed'] = not stored_equal and a['masked_gzip_sha256'] == b['masked_gzip_sha256']
    if args.format == 'bytes':
        equal = payload_equal
    else:
        if args.format == 'json':
            changes = compare_json(read_json(args.reference), read_json(args.actual))
        else:
            changes = compare_csv(args.reference, args.actual)
        result['differences'] = list(changes)
        equal = not result['differences']
    result['equal_under_selected_format'] = equal
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('actual', type=Path)
    parser.add_argument('--format', choices=('bytes', 'csv', 'json'), required=True)
    args = parser.parse_args()
    try:
        result = compare(args)
    except (OSError, EOFError, ValueError, csv.Error, zlib.error, RecursionError, ArithmeticError) as error:
        print(json.dumps({'error':str(error)}, ensure_ascii=False))
        return 2
    print(json.dumps(result, indent=2, ensure_ascii=False, default=str))
    return 0 if result['equal_under_selected_format'] else 1


if __name__ == '__main__':
    sys.exit(main())
