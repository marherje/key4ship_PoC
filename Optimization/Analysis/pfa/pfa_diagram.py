import json
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
boxes = [
 # anchor, x, y0, w, h, name_id, name, [(id, line)], accent
 ("in-hits", 30, 52, 340, 56, "hits-name", "Simulated hits", [("hits-l1", "SiTarget, SiPad, MTC SciFi and MTC scintillator")], False),
 ("in-tracks", 390, 52, 340, 56, "trk-name", "ACTSSequentialTracker", [("trk-l1", "GlobalTracks, MTCTracks, SiTargetTracks")], False),
 ("calohits", 30, 140, 340, 72, "cal-name", "SNDCaloHitBuilder", [("cal-l1", "Sampling weight per layer from DD4hep material"), ("cal-l2", "0.5 MIP threshold, EM and MTC global scales")], False),
 ("layerclu", 30, 244, 340, 72, "lay-name", "SNDLayerClusterer (in-house)", [("lay-l1", "One per detector: contiguous channels per layer"), ("lay-l2", "Gap of 0-1 channels, 2 MIP seed")], True),
 ("clue3d", 30, 348, 340, 88, "clue-name", "SNDHadronicClusterer (CLUE3D)", [("clue-l1", "Pairs the views into points per layer"), ("clue-l2", "Density clustering across neighbouring layers"), ("clue-l3", "Opt-in for E_had (PFA_HADRONIC_CLUSTERS)")], False),
 ("muon", 390, 348, 340, 88, "mu-name", "SNDMuonFinder", [("mu-l1", "Corridor along tracks that reach the MTC"), ("mu-l2", "ID: at least 8 MTC layers (6 if it exits)"), ("mu-l3", "p from the curvature, AtFirstHit state")], False),
 ("pfo", 30, 468, 700, 88, "pfo-name", "SNDPFOBuilder", [("pfo-l1", "Subtracts the muon's mean deposit plane by plane along its track"), ("pfo-l2", "E_had = sum of all layer clusters (default) or of the CLUE3D clusters, e/h applied"), ("pfo-l3", "E_nu = E_mu + E_had; vertex from the clusters")], False),
 ("summary", 210, 588, 340, 56, "sum-name", "PFASummaryWriter (job7)", [("sum-l1", "EventPFA RNTuple, read by MOBO pfa_metrics")], False),
]
parts = []
for a, x, y, w, h, nid, name, lines, acc in boxes:
    rect = (f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='8' fill={{accent}} fillOpacity='0.12' stroke={{accent}} strokeWidth='2'/>" if acc
            else f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='8' fill='none' stroke={{edge}} strokeWidth='1.25'/>")
    t = f"<text data-claude-text-id='{nid}' x='{x+16}' y='{y+24}' fontSize='13' fontWeight='600' fill={{ink}}>{name}</text>"
    for i, (lid, line) in enumerate(lines):
        t += f"<text data-claude-text-id='{lid}' x='{x+16}' y='{y+42+16*i}' fontSize='11.5' fill={{quiet}}>{line}</text>"
    parts.append(f"<g data-claude-anchor='{a}'>{rect}{t}</g>")
paths = ["M200 108V138", "M200 212V242", "M200 316V346", "M370 280H520V346", "M600 108V346", "M200 436V466", "M560 436V466", "M30 296H16V512H28", "M380 556V586"]
conn = "<g data-claude-anchor='connectors' fill='none' stroke={edge} strokeWidth='1.25'>" + "".join(f"<path d='{p}' markerEnd='url(#pfa-arrow)'/>" for p in paths) + "</g>"
title = "<text data-claude-text-id='title' x='24' y='30' fontSize='15' fontWeight='600' fill={ink}>E_nu = tracker muon + calorimetric E_had, muon deposit subtracted</text>"
lbl = "<text data-claude-text-id='lbl-tracks' x='608' y='230' fontSize='11.5' fill={quiet}>tracks</text><text data-claude-text-id='lbl-clusters' x='378' y='272' fontSize='11.5' fill={quiet}>layer clusters</text>"
code = ("export default () => { const edge = 'var(--cds-chart-axis)', accent = 'var(--cds-chart-categorical-1)', ink = 'var(--cds-text-primary)', quiet = 'var(--cds-text-secondary)'; "
        "return <svg viewBox='0 0 760 668' role='img' aria-label='E_nu = tracker muon + calorimetric E_had, muon deposit subtracted' fontSize='13'>"
        "<defs><marker id='pfa-arrow' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto-start-reverse'><path d='M0 0L10 5L0 10z' fill={edge}/></marker></defs>"
        + title + conn + lbl + "".join(parts) + "</svg>; };")
import os
out = os.path.join(os.environ.get("SND_PFA_DATA", "/eos/experiment/ship/user/marquezh/snd_pfa"), "docs", "pfa_diagram.code.json")
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write(json.dumps(code))
print(len(code))
