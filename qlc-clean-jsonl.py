#!/usr/bin/env python3
"""Validate a contiguous JSONL archive and preserve its unfinished tail.
The archive is shortened only to its last complete graph. Interior corruption
is rejected. The preserved .interrupted-* side file is never discarded.
"""
import argparse
from qlc_jsonl_store import RawStore
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--raw',required=True)
a=p.parse_args()
s=RawStore(a.raw)
try:print(f'Clean completed archive: {len(s.completed):,} graphs.')
finally:s.close()
