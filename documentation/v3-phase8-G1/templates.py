"""Retain the exact A0 wall dictionaries, replacing mesh-sized lists."""
import re
import sys
from pathlib import Path
src,dst=map(Path,sys.argv[1:])
for field in ('U','p','k','epsilon','nut'):
    data=(src/field).read_bytes()
    pat=rb'nonuniform\s+List<(scalar|vector)>\s+(\d+)\s*\('
    while match:=re.search(pat,data):
        width=3 if match[1]==b'vector' else 1
        end=match.end()+8*width*int(match[2])
        close=re.match(rb'\s*\)',data[end:])
        assert close,field
        data=data[:match.start()]+(b'uniform (0 0 0)' if width==3 else b'uniform 0')+data[end+close.end():]
    (dst/field).write_bytes(data.replace(b'format      binary;',b'format      ascii;').replace(b'binary;',b'ascii;'))
