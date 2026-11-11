# job4_tracking_seq.py with CKF branching in the MTC only (run from gaudi_jobs/genie_pipeline).
import os
_src = os.path.join(os.getcwd(), "job4_tracking_seq.py")
_g = dict(globals(), __file__=_src)
exec(compile(open(_src).read(), _src, "exec"), _g)
_g["seq"].NumMeasCutOffPerDet = [1, 1, int(os.environ.get("MTC_BRANCH", "2"))]
globals().update(_g)
