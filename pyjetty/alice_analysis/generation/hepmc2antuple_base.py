#!/usr/bin/env python

from __future__ import print_function

import os
import tqdm
import numpy as np

import ROOT
ROOT.gROOT.SetBatch(True)

import select_particles

from pyjetty.alice_analysis.process.base import common_base

################################################################
class HepMC2antupleBase(common_base.CommonBase):

  #---------------------------------------------------------------
  # Constructor
  #---------------------------------------------------------------
  def __init__(self, input = '', output = '', as_data = False, hepmc = 2, nev = 0, gen = 'pythia', no_progress_bar = False, include_parton = False, include_D0 = False, for_jse = False, include_herwig_parton = False, herwig_log_file = None, include_status=False, pythia_partons_file = None, select_charged = False, **kwargs):
    super(HepMC2antupleBase, self).__init__(**kwargs)
    self.input = input
    self.output = output
    self.as_data = as_data
    self.hepmc = hepmc
    self.nev = nev
    self.gen = gen
    self.no_progress_bar = no_progress_bar
    self.include_parton = include_parton
    self.include_D0 = include_D0
    self.for_jse = for_jse
    self.include_herwig_parton = include_herwig_parton
    self.include_status = include_status
    self.herwig_log_file = herwig_log_file
    self.pythia_partons_file = pythia_partons_file
    # charged-only final state for PYTHIA (Herwig is always charged-only in
    # select_particles). Forced on for the JSE fast-sim chain (--pythia-partons),
    # so PYTHIA and Herwig gen trees contain the same particles.
    self.select_charged = select_charged or (pythia_partons_file is not None)

  #---------------------------------------------------------------
  def init(self):

    self.outf = ROOT.TFile(self.output, 'recreate')
    self.outf.cd()
    self.tdf = ROOT.TDirectoryFile('PWGHF_TreeCreator', 'PWGHF_TreeCreator')
    self.tdf.cd()
    if self.as_data:
      self.t_p = ROOT.TNtuple('tree_Particle', 'tree_Particle', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticlePID')
    elif self.include_status:
      self.t_p = ROOT.TNtuple('tree_Particle_gen', 'tree_Particle_gen', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticlePID:Status')
    elif self.include_D0:
      self.t_p = ROOT.TNtuple('tree_Particle_gen', 'tree_Particle_gen', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticlePID:MotherPID')
      self.t_D = ROOT.TNtuple('tree_D0_gen', 'tree_D0_gen', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticleRapidity:ParticlePID:MotherPID')
    else:
      self.t_p = ROOT.TNtuple('tree_Particle_gen', 'tree_Particle_gen', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticlePID')
      if self.include_parton:
        self.t_pp = ROOT.TNtuple('tree_Particle_gen_parton', 'tree_Particle_gen_parton', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticlePID')
    self.t_e = ROOT.TNtuple('tree_event_char', 'tree_event_char', 'run_number:ev_id:z_vtx_reco:is_ev_rej')
    # self.t_D = ROOT.TNtuple('tree_D0_gen', 'tree_D0_gen', 'run_number:ev_id:ParticlePt:ParticleEta:ParticlePhi:ParticleRapidity:ParticlePID:MotherPID')
    if self.for_jse:
      self.t_j = ROOT.TNtuple('tree_Particle_jse', 'tree_Particle_jse', 'run_number:ev_id:ParticlePx:ParticlePy:ParticlePz:ParticleE:ParticlePID')
    if self.include_herwig_parton or self.pythia_partons_file:
      self.t_parentparton = ROOT.TNtuple('tree_ParentParton_jse', 'tree_ParentParton_jse', 'run_number:ev_id:ParticlePx:ParticlePy:ParticlePz:ParticleE:ParticlePID:ScatStatus')

    # run number will be a double - file size in MB
    self.run_number = os.path.getsize(self.input) / 1.e6
    self.ev_id = 0

    # unfortunately pyhepmc_ng does not provide the table
    # pdt = pyhepmc_ng.ParticleDataTable()
    # use ROOT instead
    self.pdg = ROOT.TDatabasePDG()
    self.particles_accepted = set([])
    if self.include_parton:
      self.partons_accepted = set([])
    
    if not self.no_progress_bar:
      if self.nev > 0:
        self.pbar = tqdm.tqdm(range(self.nev))
      else:
        self.pbar = tqdm.tqdm()
  
  #---------------------------------------------------------------
  def accept_particle(self, part, status, end_vertex, pid, pdg, gen, parton=False):

    if gen == 'pythia':
      return select_particles.accept_particle_pythia(part, status, end_vertex, pid, pdg, parton, select_charged=self.select_charged)
    elif gen == 'herwig':
      return select_particles.accept_particle_herwig(part, status, end_vertex, pid, pdg, parton)
    elif gen == 'jewel':
      return select_particles.accept_particle_jewel(part, status, end_vertex, pid, pdg, parton)
    elif gen == 'jewel_charged':
      return select_particles.accept_particle_jewel(part, status, end_vertex, pid, pdg, parton, select_charged=True)
    elif gen == 'jetscape':
      return select_particles.accept_particle_jetscape(part, pdg, parton)
    elif gen == 'martini':
      return select_particles.accept_particle_martini(part, status, end_vertex, pid, pdg, parton)
    elif gen == 'hybrid':
      return select_particles.accept_particle_hybrid(part, status, end_vertex, pid, pdg, parton)
    elif gen == 'sherpa':
      return select_particles.accept_particle_sherpa(part, status, end_vertex, pid, pdg, parton)

    sys.exit('Generator type unknown: {}'.format(gen))

  #---------------------------------------------------------------
  def increment_event(self):

    self.ev_id = self.ev_id + 1
    if not self.no_progress_bar:
      self.pbar.update()
    else:
      if self.ev_id % 100 == 0:
        print('event {}'.format(self.ev_id))

  #---------------------------------------------------------------
  def finish(self):
  
    self.print_particles()
    print("particles printed")
    self.outf.Write()
    print("file written")
    # self.outf.Close()
    # print("file closed")

    # del self.pdg
    # print("close pdf thing")

  
  #---------------------------------------------------------------
  def print_particles(self):
  
    # Print final list of particles that we accepted
    print('particles included: {}'.format(self.particles_accepted))
    reference_particles = ['Omega+', 'Xi-', 'e+', 'Sigma-', 'mu-', 'Omega-', 'antiproton', 'proton', 'mu+', 'Sigma+', 'Sigma-_bar', 'Sigma+_bar', 'K-', 'pi+', 'K+', 'pi-', 'e-', 'Xi-_bar', 'antineutron', 'neutron', 'K_L0', 'gamma']
    
    # Check that we are not missing any particles
    for particle in reference_particles:
      if particle not in self.particles_accepted:
        print('WARNING: Missing particles: {} not found in your accepted particles!'.format(particle))
        
    # Check that we do not have any extra particles
    for particle in self.particles_accepted:
      if particle not in reference_particles:
        print('WARNING: Extra particles: {} was found in your accepted particles!'.format(particle))

 #---------------------------------------------------------------
  # given a particle, check that it is a D0. Then check if the daughers are K+- & pi-+. If yes, return True.
  def isD0toKpidecay(self, part):
    # print("part id", part.pid)
    if np.abs(part.pid) == 421: # this is redundant, but do it anyways
      children = part.children
      # print("children", children)
      if len(children) == 2:
        child1_pid = children[0].pid
        child2_pid = children[1].pid
        ch_pion_pid = 211
        ch_kaon_pid = 321
        if (child1_pid*child2_pid >= 0): #return if charges of daughters are not opposite
          return False
        if (np.abs(child1_pid) == ch_pion_pid and np.abs(child2_pid) == ch_kaon_pid):
          # print("D0->Kpi decay 1!")
          return True
        elif (np.abs(child1_pid) == ch_kaon_pid and np.abs(child2_pid) == ch_pion_pid):
          # print("D0->Kpi decay 2!")
          return True
        else:
          return False
    return False


