# job4_tracking_seq.py with ACTSSequentialTracker properties overridden from the environment,
# for tracker variants side by side (launch_sitrk_variants.sh).
#   SEQ_<Property>=<value>   e.g. SEQ_ProjectiveStripTracking=1, SEQ_HitPurgeWindow=0,25,40
#   JOB4_OUTPUT              output file (default tracks_seq.edm4hep.root)
#   JOB4_EVTMAX              events (default all)
# Bools take 0/1, vectors comma-separated values.
import os

__file__ = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "job4_tracking_seq.py")
exec(open(__file__).read())

for _k, _v in os.environ.items():
    if not _k.startswith("SEQ_"):
        continue
    _name = _k[4:]
    # An unset property is not an attribute yet: its type comes from the default.
    _cur = (getattr(seq, _name) if _name in seq.getValuedProperties()
            else seq.getDefaultProperty(_name))
    if isinstance(_cur, bool):
        _val = _v == "1"
    elif isinstance(_cur, (list, tuple)):
        _el = type(_cur[0]) if len(_cur) else float
        _val = [_el(x) for x in _v.split(",")]
    else:
        _val = type(_cur)(_v)
    setattr(seq, _name, _val)
    print(f"[job4_variant] {_name} = {_val!r}")

if "JOB4_OUTPUT" in os.environ:
    iosvc.Output = os.environ["JOB4_OUTPUT"]
if "JOB4_EVTMAX" in os.environ:
    from Gaudi.Configuration import ApplicationMgr as _AM
    _AM().EvtMax = int(os.environ["JOB4_EVTMAX"])
