#!/usr/bin/env python3

#####################################################################################################################
# Copyright(C) 2023-2026 IT4Innovations National Supercomputing Center, VSB - Technical University of Ostrava
#
# This program is free software : you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
#####################################################################################################################
"""Generate small synthetic HACC_VTU files (VTK XML UnstructuredGrid, one vertex cell per particle).

Same 800 particles as gen_haccbin.py, with the point arrays of the HACC hydro .vtu output
(vx vy vz mass uu hh mu rho zmet yhe phi id mask + Points):
  <prefix>.vtu        raw appended data, header_type UInt64 (the layout HACC writes)
  <prefix>_zlib.vtu   zlib-compressed appended data, header_type UInt32, one block per array
  <prefix>_zlibmb.vtu zlib with 1000-byte blocks: several blocks per array and a partial last
                      block, so rank slices start and end inside compressed blocks
  <prefix>.pvtu       two pieces <prefix>_p0.vtu / <prefix>_p1.vtu (400 + 400 particles)
All particles have mask 0 (DarkMatter). Usage: gen_haccvtu.py PREFIX
"""

import os
import random
import struct
import sys
import zlib

N = 800
BOX = (64.0, 128.0, 256.0)   # Mpc/h, non-cubic on purpose
SEED = 20260830

ARRAYS = [  # name, struct code, VTK type
    ("vx", "f", "Float32"), ("vy", "f", "Float32"), ("vz", "f", "Float32"),
    ("mass", "f", "Float32"), ("uu", "f", "Float32"), ("hh", "f", "Float32"),
    ("mu", "f", "Float32"), ("rho", "f", "Float32"), ("zmet", "f", "Float32"),
    ("yhe", "f", "Float32"), ("phi", "f", "Float32"), ("id", "q", "Int64"), ("mask", "H", "UInt16"),
]


def particles():
    rng = random.Random(SEED)
    side = max(1, int(round(N ** (1.0 / 3.0))))
    out = []
    for i in range(N):
        ix, iy, iz = i % side, (i // side) % side, i // (side * side)
        x = (ix + 0.5 + rng.uniform(-0.3, 0.3)) / side * BOX[0]
        y = (iy + 0.5 + rng.uniform(-0.3, 0.3)) / side * BOX[1]
        z = (iz + 0.5 + rng.uniform(-0.3, 0.3)) / side * BOX[2]
        vx, vy, vz = rng.uniform(-100, 100), rng.uniform(-100, 100), rng.uniform(-100, 100)
        rec = dict(vx=vx, vy=vy, vz=vz, mass=1.0, uu=100.0 + i * 0.1, hh=2.0, mu=0.6,
                   rho=0.5 + (i % 100) * 0.01, zmet=0.01, yhe=0.24, phi=-1.0, id=i + 1, mask=0)
        out.append(((x, y, z), rec))
    return out


def blocks(parts):
    """(name, type, ncomp, bytes) for every point array, then Points, then the cells."""
    n = len(parts)
    res = []
    for name, code, vtype in ARRAYS:
        res.append((name, vtype, 1, struct.pack("<%d%s" % (n, code), *[p[1][name] for p in parts])))
    pts = [c for p in parts for c in p[0]]
    res.append(("Points", "Float32", 3, struct.pack("<%df" % (3 * n), *pts)))
    res.append(("connectivity", "Int64", 1, struct.pack("<%dq" % n, *range(n))))
    res.append(("offsets", "Int64", 1, struct.pack("<%dq" % n, *range(1, n + 1))))
    res.append(("types", "UInt8", 1, bytes([1]) * n))  # VTK_VERTEX
    return res


def encode(raw, compress, block=0):
    if not compress:
        return struct.pack("<Q", len(raw)) + raw
    # zlib blocks: [nblocks, blocksize, lastblocksize, compsize...] as UInt32
    # (lastblocksize = size of a partial last block, as vtkXMLWriter writes it)
    bs = block if block > 0 else len(raw)
    chunks = [zlib.compress(raw[i:i + bs]) for i in range(0, len(raw), bs)]
    last = len(raw) - (len(chunks) - 1) * bs
    return struct.pack("<%dI" % (3 + len(chunks)), len(chunks), bs, last if last != bs else 0,
                       *[len(c) for c in chunks]) + b"".join(chunks)


def write_vtu(path, parts, compress=False, block=0):
    data = blocks(parts)
    header_type = "UInt32" if compress else "UInt64"
    comp = ' compressor="vtkZLibDataCompressor"' if compress else ""
    offset = 0
    payload = b""
    tags = {}
    for name, vtype, ncomp, raw in data:
        enc = encode(raw, compress, block)
        tags[name] = '<DataArray type="%s" Name="%s"%s format="appended" offset="%d"/>' % (
            vtype, name, ' NumberOfComponents="3"' if ncomp == 3 else "", offset)
        offset += len(enc)
        payload += enc
    point_arrays = "\n        ".join(tags[a[0]] for a in ARRAYS)
    xml = ('<?xml version="1.0"?>\n'
           '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="%s"%s>\n'
           '  <UnstructuredGrid>\n'
           '    <Piece NumberOfPoints="%d" NumberOfCells="%d">\n'
           '      <PointData>\n        %s\n      </PointData>\n'
           '      <CellData>\n      </CellData>\n'
           '      <Points>\n        %s\n      </Points>\n'
           '      <Cells>\n        %s\n        %s\n        %s\n      </Cells>\n'
           '    </Piece>\n'
           '  </UnstructuredGrid>\n'
           '  <AppendedData encoding="raw">\n    _') % (
        header_type, comp, len(parts), len(parts), point_arrays, tags["Points"],
        tags["connectivity"].replace('type="Int64"', 'type="Int64" IdType="1"'),
        tags["offsets"].replace('type="Int64"', 'type="Int64" IdType="1"'), tags["types"])
    with open(path, "wb") as f:
        f.write(xml.encode())
        f.write(payload)
        f.write(b"\n  </AppendedData>\n</VTKFile>\n")


def write_pvtu(path, piece_files):
    arrays = "\n      ".join('<PDataArray type="%s" Name="%s"/>' % (t, n) for n, _, t in ARRAYS)
    pieces = "\n    ".join('<Piece Source="%s"/>' % os.path.basename(p) for p in piece_files)
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n'
                '<VTKFile type="PUnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">\n'
                '  <PUnstructuredGrid GhostLevel="0">\n'
                '    <PPointData>\n      %s\n    </PPointData>\n'
                '    <PPoints>\n      <PDataArray type="Float32" Name="Points" NumberOfComponents="3"/>\n    </PPoints>\n'
                '    %s\n'
                '  </PUnstructuredGrid>\n'
                '</VTKFile>\n' % (arrays, pieces))


def main(prefix):
    parts = particles()
    write_vtu(prefix + ".vtu", parts)
    write_vtu(prefix + "_zlib.vtu", parts, compress=True)
    write_vtu(prefix + "_zlibmb.vtu", parts, compress=True, block=1000)
    half = len(parts) // 2
    p0, p1 = prefix + "_p0.vtu", prefix + "_p1.vtu"
    write_vtu(p0, parts[:half])
    write_vtu(p1, parts[half:])
    write_pvtu(prefix + ".pvtu", [p0, p1])


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: gen_haccvtu.py PREFIX")
    main(sys.argv[1])
