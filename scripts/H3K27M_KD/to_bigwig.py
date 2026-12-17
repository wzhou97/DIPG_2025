"""Convert sorted bedGraph to bigWig, preserving interval values."""
import sys
from pathlib import Path
import pyBigWig
sizes, source, target = map(Path, sys.argv[1:])
chroms = {k: int(v) for k, v in (line.split() for line in sizes.open())}
partial = str(target) + '.part'
with pyBigWig.open(partial, 'w') as out:
    out.addHeader(sorted(chroms.items()))
    names, starts, ends, values = [], [], [], []
    previous = None
    for line in source.open():
        chrom, start, end, value = line.split()
        start, end, value = int(start), int(end), float(value)
        assert chrom in chroms and 0 <= start < end <= chroms[chrom] and value >= 0
        assert previous is None or (chrom, start) >= previous
        previous = (chrom, end)
        names.append(chrom); starts.append(start); ends.append(end); values.append(value)
        if len(names) == 100000:
            out.addEntries(names, starts, ends=ends, values=values)
            names, starts, ends, values = [], [], [], []
    if names:
        out.addEntries(names, starts, ends=ends, values=values)
Path(partial).replace(target)
