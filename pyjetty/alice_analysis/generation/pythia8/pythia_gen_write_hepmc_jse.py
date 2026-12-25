#!/usr/bin/env python
"""
PYTHIA 8 generation for the JSE fast-simulation response (generator-dependence
systematic), set up to match the Herwig production
(generation/herwig/config/<bin>/LHC_5360_MPI_jse.in):

  * pp at sqrt(s) = 5360 GeV, hard QCD 2->2, MPI on (default Monash tune)
  * exclusive pT-hat bins: PhaseSpace:pTHatMin/pTHatMax
    (Herwig: JetKtCut:MinKT/MaxKT)
  * particles with c*tau0 > 10 mm are stable
    (Herwig: DecayHandler:MaxLifeTime 10*mm, LifeTimeOption Average)

Writes into --output_dir:
  pythia8.hepmc            HepMC2 event record (input to hepmc2antuple_tn.py)
  hard_partons.txt         hard-process partons of every written event, one per line:
                             <event index (0-based, = ev_id after conversion)> <pid> <px> <py> <pz> <e> <ScatStatus>
                           ScatStatus as for Herwig: 0 incoming, 1 intermediate, 2 outgoing.
                           Read by hepmc2antuple_tn.py --pythia-partons -> tree_ParentParton_jse
                           (Pythia has no event log, so this replaces the Herwig log.)
  xsec.json                sigmaGen (mb and nb), sigmaErr, nAccepted, nTried of this run
                           -> extract_pythia_scalefactors.py

Usage:
  python pythia_gen_write_hepmc_jse.py -o <dir> --nev 30000 --seed 1111 \
      --pthat-min 8 --pthat-max 16 [--ecm 5360] [--tau0max 10]
"""

from __future__ import print_function

import argparse
import json
import os

import pythia8
import pythiaext


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-o', '--output_dir', required=True, help='output directory')
    ap.add_argument('--nev', type=int, required=True, help='number of events to write')
    ap.add_argument('--seed', type=int, required=True, help='PYTHIA random seed (1 - 900000000)')
    ap.add_argument('--pthat-min', type=float, required=True, help='PhaseSpace:pTHatMin [GeV]')
    ap.add_argument('--pthat-max', type=float, default=-1., help='PhaseSpace:pTHatMax [GeV] (-1: no upper limit)')
    ap.add_argument('--ecm', type=float, default=5360., help='Beams:eCM [GeV]')
    ap.add_argument('--tau0max', type=float, default=10., help='particles with c*tau0 above this [mm] are stable')
    ap.add_argument('--extra', default='', help='extra comma-separated PYTHIA settings')
    args = ap.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    hepmc_file = os.path.join(args.output_dir, 'pythia8.hepmc')
    parton_file = os.path.join(args.output_dir, 'hard_partons.txt')
    xsec_file = os.path.join(args.output_dir, 'xsec.json')

    settings = [
        'Beams:eCM = {}'.format(args.ecm),
        'HardQCD:all = on',
        'PhaseSpace:pTHatMin = {}'.format(args.pthat_min),
        'PhaseSpace:pTHatMax = {}'.format(args.pthat_max),
        'PartonLevel:MPI = on',
        'ParticleDecays:limitTau0 = on',
        'ParticleDecays:tau0Max = {}'.format(args.tau0max),
        'Random:setSeed = on',
        'Random:seed = {}'.format(args.seed),
        'Next:numberCount = 0',
        'Next:numberShowEvent = 0',
        'Next:numberShowInfo = 0',
        'Next:numberShowProcess = 0',
    ]
    settings += [s.strip() for s in args.extra.split(',') if s.strip()]

    pythia = pythia8.Pythia()
    for s in settings:
        if not pythia.readString(s):
            raise SystemExit('PYTHIA did not accept setting: ' + s)
    if not pythia.init():
        raise SystemExit('PYTHIA initialization failed')
    print('[i] PYTHIA settings:', settings)

    writer = pythiaext.Pythia8HepMC2Wrapper(hepmc_file)
    status_map = {21: 0, 22: 1, 23: 2}    # |status| in the process record -> ScatStatus

    n_written = 0
    n_fail = 0
    with open(parton_file, 'w') as fp:
        fp.write('# ev_index pid px py pz e ScatStatus   (0 incoming, 1 intermediate, 2 outgoing)\n')
        while n_written < args.nev:
            if not pythia.next():
                n_fail += 1
                if n_fail > 1000:
                    raise SystemExit('more than 1000 failed pythia.next() calls')
                continue
            writer.fillEvent(pythia)
            proc = pythia.process
            for i in range(proc.size()):
                p = proc[i]
                st = status_map.get(abs(p.status()))
                if st is None:
                    continue
                fp.write('{} {} {:.6e} {:.6e} {:.6e} {:.6e} {}\n'.format(
                    n_written, p.id(), p.px(), p.py(), p.pz(), p.e(), st))
            n_written += 1
            if n_written % 1000 == 0:
                print('event {}/{}'.format(n_written, args.nev))

    pythia.stat()
    info = pythia.info
    sigma_mb = info.sigmaGen()
    xsec = dict(
        pthat_min=args.pthat_min, pthat_max=args.pthat_max, ecm=args.ecm, seed=args.seed,
        n_written=n_written, n_accepted=int(info.nAccepted()), n_tried=int(info.nTried()),
        sigma_gen_mb=sigma_mb, sigma_err_mb=info.sigmaErr(),
        sigma_gen_nb=sigma_mb * 1.e6, sigma_err_nb=info.sigmaErr() * 1.e6,
    )
    with open(xsec_file, 'w') as f:
        json.dump(xsec, f, indent=2)
    print('[i] wrote', hepmc_file, parton_file, xsec_file)
    print('[i] sigmaGen = {:.4e} nb, N = {}'.format(xsec['sigma_gen_nb'], n_written))


if __name__ == '__main__':
    main()
