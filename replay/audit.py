"""Selected definitions from the parent study, audit.py."""

import hashlib, json
import numpy as np


def contents(path):
    """Hash array payloads without relying on ZIP container metadata."""
    table = {}
    with np.load(path, allow_pickle=False) as z:
        for k in sorted(z.files):
            a = z[k]
            h = hashlib.sha256()
            h.update(str(a.dtype).encode())
            h.update(str(a.shape).encode())
            h.update(np.ascontiguousarray(a).tobytes())
            table[k] = h.hexdigest()
    return hashlib.sha256(json.dumps(table, sort_keys=True).encode()).hexdigest()
