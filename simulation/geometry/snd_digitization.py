"""Minimal digitization of the SND: the one place its constants live.

1 MIP per sensitive plane is what a 10 GeV muon actually deposits (the Landau most
probable value), not the mean minimum-ionising loss: delta rays escape a thin layer, so
the MPV is ~0.73 of the mean in 300 um of silicon and ~0.88 in the 20 mm scintillator
(phase 1.4). The MTC scintillator lands on 3.53 MeV, which the tracking report had
measured independently as ~3.5 MeV/MIP. job1 (EventOverlay, the digitizer) and job6
(SNDCaloHitBuilder) both read them from here, so the MIP cut means the same in both.

Smearing per technology (SNDDigitization.h): Gaussian noise of 0.1 MIP in silicon,
photoelectron statistics in the MTC (16 p.e./MIP fibres, 20 p.e./MIP tiles), then a
0.5 MIP threshold on every hit. SND_DIGITIZE=0 switches it off (raw Geant4 deposits).
"""
import os

# [MeV] per (detector, view): 0 SiTarget (X, Y), 1 SiPad (2D), 2 MTC (SciFi U, V; scint)
MIP_MEV = {
    "SiTarget": 0.08432,
    "SiPad": 0.19531,
    "MTCSciFi": 0.19757,
    "MTCScint": 3.53253,
}
THRESHOLD_MIP = 0.5
SI_NOISE_MIP = 0.1
SCIFI_PE_PER_MIP = 16.0
SCINT_PE_PER_MIP = 20.0


def enabled():
    return os.environ.get("SND_DIGITIZE", "1") not in ("0", "", "false", "False")


def configure_overlay(overlay):
    """Switch on the digitizer of an EventOverlay (unless SND_DIGITIZE=0)."""
    if not enabled():
        return overlay
    overlay.Digitize = True
    overlay.DigiMIPEnergyMeV = [MIP_MEV[k] for k in ("SiTarget", "SiPad", "MTCSciFi", "MTCScint")]
    overlay.DigiThresholdMIP = THRESHOLD_MIP
    overlay.DigiSiNoiseMIP = SI_NOISE_MIP
    overlay.DigiSciFiPEPerMIP = SCIFI_PE_PER_MIP
    overlay.DigiScintPEPerMIP = SCINT_PE_PER_MIP
    if os.environ.get("SND_DIGI_SEED"):
        overlay.DigiSeed = int(os.environ["SND_DIGI_SEED"])
    return overlay


def mip_override_entries():
    """SNDCaloHitBuilder.MIPEnergyOverride ('det:view:MeV')."""
    m = MIP_MEV
    return [f"0:0:{m['SiTarget']}", f"0:1:{m['SiTarget']}", f"1:2:{m['SiPad']}",
            f"2:0:{m['MTCSciFi']}", f"2:1:{m['MTCSciFi']}", f"2:2:{m['MTCScint']}"]
