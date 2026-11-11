# job6_pfa.py with properties set from $SCAN_PROPS (JSON {"Algorithm.Property": value}),
# for parameter scans: k4run cannot take list properties on its command line.
import json
import os
import runpy

from GaudiKernel.Configurable import Configurable

runpy.run_path(os.environ["JOB6"], run_name="__main__")
for key, value in json.loads(os.environ.get("SCAN_PROPS", "{}")).items():
    alg, prop = key.split(".", 1)
    setattr(Configurable.allConfigurables[alg], prop, value)
