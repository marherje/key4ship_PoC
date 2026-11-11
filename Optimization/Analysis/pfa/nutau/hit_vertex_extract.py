"""The SiTarget strip hits of every SiTarget-vertex event of a job4 output, with the truth
vertex and the tracker's primary vertex, into one small .npz for hit_vertex.py.

    hit_vertex_extract.py <compact> <tracks.edm4hep.root> <out.npz> [MAXEV]

Per event: hits (view, z, u) in DD4hep mm (view 0 measures x, 1 y), the truth vertex (first
generator-status-1 particle, as tracks_eval.py) and the type-1 SiTargetVertices position (NaN
when there is none).
"""
import os
import sys

import numpy as np
from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../../../simulation/geometry"))
from parse_geometry import SNDGeometry  # noqa: E402
from tracks_eval import points  # noqa: E402


def main():
    compact, path, out = sys.argv[1:4]
    maxev = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    c = SNDGeometry(compact).constants
    zlo = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zhi = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2
    hits, truth, trk, evn = [], [], [], []
    for i, f in enumerate(Reader(path).get("events")):
        if i == maxev:
            break
        prim = [p for p in f.get("MCParticles") if p.getGeneratorStatus() == 1]
        if not prim:
            continue
        v = prim[0].getVertex()
        if not zlo <= v.z <= zhi:
            continue
        h = np.array([pt for m in f.get("SiTargetMeasurements") for pt in points(m)], float).reshape(-1, 3)
        tv = [x for x in f.get("SiTargetVertices") if x.getType() == 1] \
            if "SiTargetVertices" in f.getAvailableCollections() else []
        q = tv[0].getPosition() if tv else None
        hits.append(h)
        truth.append([v.x, v.y, v.z])
        trk.append([q.x, q.y, q.z] if q is not None else [np.nan] * 3)
        evn.append(i)
    n = np.array([len(h) for h in hits])
    np.savez_compressed(out, hits=np.concatenate(hits) if hits else np.zeros((0, 3)),
                        offsets=np.concatenate([[0], np.cumsum(n)]), truth=np.array(truth),
                        tracker=np.array(trk), event=np.array(evn), zrange=np.array([zlo, zhi]))
    print(f"{len(hits)} SiTarget-vertex events, {n.sum()} hits -> {out}")


if __name__ == "__main__":
    main()
