"""props for Algorithm=choose (classify, then choose), with the logistic regression of classify_study.py.
Usage: make_choose_props.py <classifier json> <out props json>"""
import json, sys
c = json.load(open(sys.argv[1]))
H = "SNDHadronicClusterer."
clf = {H + "ChooseVariables": c["variables"], H + "ChooseMean": c["mean"], H + "ChooseScale": c["scale"],
       H + "ChooseCoef": c["coef"], H + "ChooseIntercept": c["intercept"]}
hadron = {H + "ChooseHadNuClueAxisRadiusMoliere": 3.0, H + "ChooseHadNuClueAxisCone": 0.3}
robust = {H + "NuClueDepthStepScale": 1}
out = {
    "choose": {**clf, **hadron},
    "choose@robust": {**clf, **hadron, **robust},
    "choose@robust_s10": {**clf, **hadron, **robust, H + "ChooseEMStartX0": 10.0},
    "choose@robust_s3": {**clf, **hadron, **robust, H + "ChooseEMStartX0": 3.0},
}
json.dump(out, open(sys.argv[2], "w"), indent=1)
print(len(out), "configurations ->", sys.argv[2])
