"""Limit of the decay rate for beta -> infinity (see storage_rate.py). At zero temperature only the two ground
states 1, 2 of the sectors matter, and the operator |1><2| decays with the rate
(1/2) e^(-1/2) sum_x (<1|X_x|1> - <2|X_x|2>)^2.   Output: zero_temp.json"""
import json
import numpy as np
from storage_rate import ising, sector, toric

out = {}
for name, model, hs in (("toric", toric(), (0.02, 0.05, 0.1)), ("ising", ising(), (0.2, 0.4, 0.6))):
    for h in hs:
        s = [sector(*model, h, c) for c in ((0, 0), (1, 0))]
        m = np.array([[A[0, 0] for A in X] for _, _, X in s])
        out["%s %g" % (name, h)] = [0.5 * np.exp(-0.5) * float(((m[0] - m[1]) ** 2).sum()), float(s[1][0][0] - s[0][0][0]),
                                    float(min(x[0][1] - x[0][0] for x in s))]
        print(name, h, out["%s %g" % (name, h)], flush=True)
json.dump(out, open("zero_temp.json", "w"), indent=0)
