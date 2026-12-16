import shutil
import os
from pathlib import Path
import tempfile

import numpy as np


def write_header(validate=None):
    full_length, r_length = np.loadtxt("StatDisk/data/full_and_radial_length.dat", unpack=1)
    if not (np.isfinite(full_length) and np.isfinite(r_length)):
        raise ValueError("Non-finite BHAC grid dimensions")
    if (full_length <= 0 or r_length <= 0 or full_length != int(full_length)
            or r_length != int(r_length)):
        raise ValueError("BHAC grid dimensions must be positive integers")
    full_length, r_length = int(full_length), int(r_length)
    if full_length % r_length:
        raise ValueError("BHAC input dimensions do not form a rectangular grid")
    theta_length = 2*(full_length//r_length)-1

    source = Path("StatDisk/data/BHAC_out_fortran.dat")
    with open(source, 'rb') as stream:
        full_length = sum(1 for line in stream if line.strip() and not line.lstrip().startswith(b'#'))
    if full_length == 0 or full_length % theta_length:
        raise ValueError("BHAC row count is incompatible with the polar grid")
    r_length = full_length//theta_length
    header = ('r theta rho u1 u2 u3 p b1 b2 b3 s tr1 lfac xi\n'
              + str(full_length) + ' ' + str(r_length) + ' ' + str(theta_length) + '\n'
              + '0.000000\n')
    destination = source.with_name('BHAC_out.dat')
    # Publish only the complete, checked table. A failed check leaves the
    # preceding export intact and never exposes a partial replacement.
    with tempfile.NamedTemporaryFile(dir=source.parent,prefix='.BHAC_out.',suffix='.dat',delete=False) as stream:
        staged = Path(stream.name)
        try:
            stream.write(header.encode('ascii'))
            with source.open('rb') as source_stream:
                shutil.copyfileobj(source_stream,stream,length=1024*1024)
            stream.close()
            report = validate(staged) if validate is not None else None
            shutil.copymode(source,staged)
            os.replace(staged,destination)
            return report
        finally:
            staged.unlink(missing_ok=True)
