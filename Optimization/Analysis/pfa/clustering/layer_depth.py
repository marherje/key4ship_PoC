"""Cumulative X0 and lambda_I along the beam axis (x = y = 0) of a compact, and the
Moliere radius of each absorber crossed. Same TGeo boundary walk as
SNDSamplingWeights.h::scanMeV. Usage: layer_depth.py compact.xml out.json"""
import sys, json, math
import ROOT
ROOT.gSystem.Load("libDDCore")
det = ROOT.dd4hep.Detector.getInstance()
det.fromXML(sys.argv[1])
mgr = det.manager()
z0, z1 = -3000.0, 4000.0          # mm, wide enough for SiTarget..MTC
nudge = 1e-7
z = z0 / 10 + nudge
mgr.InitTrack(0.0, 0.0, z, 0.0, 0.0, 1.0)
pts = [(z0, 0.0, 0.0, "")]
X = L = 0.0
mats = {}
guard = 0
while z < z1 / 10 - 1e-9 and guard < 200000:
    guard += 1
    node = mgr.GetCurrentNode()
    mat = node.GetVolume().GetMaterial() if node and node.GetVolume() else None
    mgr.FindNextBoundary()
    step = min(mgr.GetStep(), z1 / 10 - z)
    if step <= nudge:
        z += nudge; mgr.SetCurrentPoint(0, 0, z); mgr.FindNode(); continue
    if mat:
        X += step / mat.GetRadLen(); L += step / mat.GetIntLen()
        n = mat.GetName()
        if n not in mats:
            Zeff = mat.GetZ()
            ec = 610.0 / (Zeff + 1.24)                    # MeV, PDG approx (solids)
            mats[n] = dict(X0_mm=mat.GetRadLen() * 10, lam_mm=mat.GetIntLen() * 10,
                           Z=Zeff, density=mat.GetDensity(),
                           RM_mm=21.2 * mat.GetRadLen() * 10 / ec)
    mgr.Step(); z += step
    pts.append((z * 10, X, L, mat.GetName() if mat else ""))
    if mgr.IsOutside():
        break
json.dump(dict(z_X0_lam_mat=pts, materials=mats), open(sys.argv[2], "w"))
print(len(pts), "boundaries; total X0 %.1f lambda %.2f" % (X, L))
for n, m in sorted(mats.items(), key=lambda kv: -kv[1]["density"])[:6]:
    print(n, {k: round(v, 2) for k, v in m.items()})
