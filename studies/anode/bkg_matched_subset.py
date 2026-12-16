"""Near-anode study, step 3: the 100 cm production restricted to the events of the 200 cm one.

The 200 cm ellipse production (with_bkg_3hits_v11_newcheat_ellipses200) reprocessed a subset
of the events of the 100 cm one (with_bkg_3hits_v11), with the same reconstruction. Events are
matched by (Event, SignalParticleE); the MCTruthTree and SolarNuAnaTree entries of the matched
events are copied to a new SolarNuAnaMerged.root, the ConfigTree whole.

Usage (repo root, ~/CERN/env active):
    python studies/anode/bkg_matched_subset.py [--ref FILE] [--sub FILE] [--out FILE]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import ROOT
import uproot

DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM")
TREES = ["MCTruthTree", "SolarNuAnaTree"]


def keys(path: Path, tree: str) -> np.ndarray:
    a = uproot.open(path)[f"solarnuana/{tree}"].arrays(["Event", "SignalParticleE"], library="np")
    return np.rec.fromarrays([a["Event"], np.round(a["SignalParticleE"], 4)])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ref", type=Path, default=DATA / "with_bkg_3hits_v11/SolarNuAnaMerged.root")
    parser.add_argument("--sub", type=Path,
                        default=DATA / "with_bkg_3hits_v11_newcheat_ellipses200/SolarNuAnaMerged.root")
    parser.add_argument("--out", type=Path,
                        default=DATA / "anode/bkg_ellipse/inputs/with_bkg_3hits_v11_matched/SolarNuAnaMerged.root")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    wanted = set(keys(args.sub, "MCTruthTree").tolist())
    fin = ROOT.TFile.Open(str(args.ref))
    fout = ROOT.TFile(str(args.out), "RECREATE")
    fout.mkdir("solarnuana").cd()
    fin.Get("solarnuana/ConfigTree").CloneTree(-1, "fast").Write()
    for name in TREES:
        keep = np.flatnonzero([k in wanted for k in keys(args.ref, name).tolist()])
        tin = fin.Get(f"solarnuana/{name}")
        tout = tin.CloneTree(0)
        for i in keep:
            tin.GetEntry(int(i))
            tout.Fill()
        tout.Write()
        print(f"{name}: {len(keep)} / {tin.GetEntries()} entries kept")
    fout.Close()
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
