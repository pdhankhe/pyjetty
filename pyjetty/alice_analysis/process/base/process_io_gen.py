#!/usr/bin/env python3

"""
  Analysis IO class for jet analysis with track dataframe.
  Each instance of the class handles the IO of a *single* track tree.
  
  Authors: James Mulligan
           Mateusz Ploskon
           Ezra Lesser
"""

from __future__ import print_function

import os   # for creating file on output
import sys

# Data analysis and plotting
import uproot
import pandas
import numpy as np

# Fastjet via python (from external library fjpydev)
import fastjet as fj
import fjext

# Base class
from pyjetty.alice_analysis.process.base import common_base

################################################################
class ProcessIO(common_base.CommonBase):
  
  #---------------------------------------------------------------
  # Constructor
  #---------------------------------------------------------------
  def __init__(self, input_file='', tree_dir='PWGHF_TreeCreator',
               track_tree_name='tree_Particle', event_tree_name='tree_event_char', D0_tree_name='tree_D0_gen',
               output_dir='', is_pp=True, min_cent=0., max_cent=10.,
               use_ev_id_ext=True, use_D0_info=False, is_jetscape=False, is_ENC=False, holes=False,
               event_plane_range=None, skip_event_tree=False, **kwargs):
    super(ProcessIO, self).__init__(**kwargs)
    self.input_file = input_file
    self.output_dir = output_dir
    self.tree_dir = tree_dir
    if len(tree_dir) and tree_dir[-1] != '/':
      self.tree_dir += '/'
    self.track_tree_name = track_tree_name
    self.event_tree_name = event_tree_name
    self.D0_tree_name = D0_tree_name
    self.is_pp = is_pp
    self.use_ev_id_ext = use_ev_id_ext
    self.use_D0_info = use_D0_info
    self.is_jetscape = is_jetscape
    self.is_ENC = is_ENC
    self.holes = holes
    self.event_plane_range = event_plane_range
    self.skip_event_tree = skip_event_tree
    if len(output_dir) and output_dir[-1] != '/':
      self.output_dir += '/'
    self.reset_dataframes()
    
    # Set the combination of fields that give a unique event id
    self.unique_identifier =  ['run_number', 'ev_id']
    if self.use_ev_id_ext:
      self.unique_identifier += ['ev_id_ext']
      
    # Set relevant columns of event tree
    self.event_columns = self.unique_identifier + ['z_vtx_reco', 'is_ev_rej']
    if not self.is_pp:
      self.event_columns += ['centrality']
      self.min_centrality = min_cent
      self.max_centrality = max_cent
    if is_jetscape:
      self.event_columns += ['event_plane_angle']
    
    # Set relevant columns of track tree
    self.track_columns = self.unique_identifier + ['ParticlePt', 'ParticleEta', 'ParticlePhi', 'ParticlePID']
    if is_jetscape:
      self.track_columns += ['status']
    if self.use_D0_info:
      self.track_columns += ['MotherPID']
    # if is_ENC:
    #     self.track_columns += ['ParticleMCIndex']

    # Set relevant columns of D0 tree
    self.D0_columns = self.unique_identifier + ['ParticlePt', 'ParticleEta', 'ParticlePhi', 'ParticleRapidity', 'ParticlePID', 'MotherPID']
    
    #print(self)
    
  #---------------------------------------------------------------
  # Clear dataframes
  #---------------------------------------------------------------
  def reset_dataframes(self):
    self.event_df_orig = None
    self.track_df = None
    self.D0_df = None
  
  #---------------------------------------------------------------
  # Convert ROOT TTree to SeriesGroupBy object of fastjet particles per event.
  # Optionally, define the mass assumption used in the jet reconstruction;
  #             remove a certain random fraction of tracks;
  #             randomly assign proton and kaon mass to some tracks
  #---------------------------------------------------------------
  def load_data(self, m=0.1396, reject_tracks_fraction=0., offset_indices=False,
                group_by_evid=True, random_mass=False, min_pt=0.):
    
    self.reject_tracks_fraction = reject_tracks_fraction
    self.reset_dataframes()

    print('Convert ROOT trees to pandas dataframes...')
    print('    track_tree_name = {}'.format(self.track_tree_name))

    self.track_df = self.load_dataframe()
    
    if self.reject_tracks_fraction > 1e-3:
      n_remove = int(reject_tracks_fraction * len(self.track_df.index))
      print('    Removing {} of {} tracks from {}'.format(
        n_remove, len(self.track_df.index), self.track_tree_name))
      np.random.seed()
      indices_remove = np.random.choice(self.track_df.index, n_remove, replace=False)
      self.track_df.drop(indices_remove, inplace=True)

    if random_mass:
      print('    \033[93mRandomly assigning proton and kaon mass to some tracks.\033[0m') 

    df_fjparticles = self.group_fjparticles(m, offset_indices, group_by_evid, random_mass, min_pt=min_pt)

    return df_fjparticles
  
  #---------------------------------------------------------------
  # Convert ROOT TTree to pandas dataframe
  # Return merged track+event dataframe from a given input file
  # Returned dataframe has one row per jet constituent:
  #     run_number, ev_id, ParticlePt, ParticleEta, ParticlePhi
  #---------------------------------------------------------------
  def load_dataframe(self, start, stop):

    # Load event tree into dataframe
    if not self.skip_event_tree:
      event_tree = None
      event_df = None
      event_tree_name = self.tree_dir + self.event_tree_name
      with uproot.open(self.input_file)[event_tree_name] as event_tree:
        if not event_tree:
          raise ValueError("Tree %s not found in file %s" % (event_tree_name, self.input_file))
        self.event_df_orig = event_tree.arrays(self.event_columns, library="pd")  # was uproot.concatenate(tree, ...): unsupported in uproot >= 5.7
    
      # Check if there are duplicated event ids
      #print(self.event_df_orig)
      #d = self.event_df_orig.duplicated(self.unique_identifier, keep=False)
      #print(self.event_df_orig[d])
      n_duplicates = sum(self.event_df_orig.duplicated(self.unique_identifier))
      if n_duplicates > 0:
        raise ValueError(
          "There appear to be %i duplicate events in the event dataframe" % n_duplicates)
      
      # Apply event selection
      self.event_df_orig.reset_index(drop=True)
      if self.is_pp:
        event_criteria = 'is_ev_rej == 0'
      else:
        event_criteria = 'is_ev_rej == 0 and centrality > @self.min_centrality and centrality < @self.max_centrality'
      if self.event_plane_range:
        event_criteria += ' and event_plane_angle > @self.event_plane_range[0] and event_plane_angle < @self.event_plane_range[1]'
      event_df = self.event_df_orig.query(event_criteria)
      event_df.reset_index(drop=True)

    # Load track tree into dataframe
    track_tree = None
    track_df_orig = None
    track_tree_name = self.tree_dir + self.track_tree_name
    with uproot.open(self.input_file)[track_tree_name] as track_tree:
      if not track_tree:
        raise ValueError("Tree %s not found in file %s" % (track_tree_name, self.input_file))
      track_df_orig = track_tree.arrays(self.track_columns, library="pd")  # was uproot.concatenate(tree, ...)

    # Load D0 tree into datadrame
    D0_tree = None
    D0_df_orig = None
    D0_tree_name = self.tree_dir + self.D0_tree_name
    if self.use_D0_info:
      with uproot.open(self.input_file)[D0_tree_name] as D0_tree:
        if not D0_tree:
          raise ValueError("Tree %s not found in file %s" % (D0_tree_name, self.input_file))
        D0_df_orig = D0_tree.arrays(self.D0_columns, library="pd")  # was uproot.concatenate(tree, ...)
    print("D0 DF ORIG", D0_df_orig)

    
    # Apply hole selection, in case of jetscape
    if self.is_jetscape:
        if self.holes:
            track_criteria = 'status == -1'
        else:
            track_criteria = 'status == 0'
        track_df_orig = track_df_orig.query(track_criteria)
        track_df_orig.reset_index(drop=True)
    
    
    print("start by only looking at events in a given range")
    if stop > start:
      track_df_orig = track_df_orig[(track_df_orig["ev_id"]<stop) & (track_df_orig["ev_id"]>=start)]
      event_df = event_df[(event_df["ev_id"]<stop) & (event_df["ev_id"]>=start)]
      if self.use_D0_info:
        D0_df_orig = D0_df_orig[(D0_df_orig["ev_id"]<stop) & (D0_df_orig["ev_id"]>=start)]

    # Check if there are duplicated tracks
    #print(track_df_orig)
    #d = track_df_orig.duplicated(self.track_columns, keep=False)
    #print(track_df_orig[d])
    print("Checking if there are duplicated tracks")
    n_duplicates = sum(track_df_orig.duplicated(self.track_columns))
    if n_duplicates > 0:
      raise ValueError(
        "There appear to be %i duplicate particles in the track dataframe" % n_duplicates)

    # Merge event info into track tree
    print("Merging event info into track tree")
    if self.skip_event_tree:
      self.track_df = track_df_orig
    else:
      self.track_df = pandas.merge(track_df_orig, event_df, on=self.unique_identifier)
    # merge event info into track tree for D0s
    if self.use_D0_info:
      if self.skip_event_tree:
        self.D0_df = D0_df_orig
      else:
        self.D0_df = pandas.merge(D0_df_orig, event_df, on=self.unique_identifier)

    
    # Check if there are duplicated tracks in the merge dataframe
    print("Checking for duplicated tracks in merged dataframe")
    #print(self.track_df)
    #d = self.track_df.duplicated(self.track_columns, keep=False)
    #print(self.track_df[d])
    n_duplicates = sum(self.track_df.duplicated(self.track_columns))
    if n_duplicates > 0:
      sys.exit('ERROR: There appear to be {} duplicate particles in the merged dataframe'.format(n_duplicates))
    # now check in D0 tree:
    if self.use_D0_info:
      n_duplicates = sum(self.D0_df.duplicated(self.D0_columns))
      if n_duplicates > 0:
        sys.exit('ERROR: There appear to be {} duplicate particles in the merged D0 dataframe'.format(n_duplicates))
    
    print("only looking events in a given range")
    if stop > start:
      self.track_df = self.track_df[(self.track_df["ev_id"]<stop) & (self.track_df["ev_id"]>=start)]
      self.event_df_orig = self.event_df_orig[(self.event_df_orig["ev_id"]<stop) & (self.event_df_orig["ev_id"]>=start)]
      if self.use_D0_info:
        self.D0_df = self.D0_df[(self.D0_df["ev_id"]<stop) & (self.D0_df["ev_id"]>=start)]

    print("returning from load_dataframe()")

    if self.use_D0_info:
      return self.track_df, self.D0_df
    else:
      return self.track_df

  #---------------------------------------------------------------
  # Opposite operation as load_dataframe above. Takes a dataframe
  # with the same formatting and saves to class's output_file.
  # histograms is list of tuples: [ ("title", np.histogram), ... ]
  #---------------------------------------------------------------
  def save_dataframe(self, filename, df, df_true=False, histograms=[], is_jetscape=False, is_ENC=False, using_D0=False): #, df_D0=None):

    print("FINAL NUM IN DF: ", len(df))
    if using_D0:
      print("AND IN DF DO: ", len(self.D0_df))

    # Create output directory if it does not already exist
    if not os.path.exists(self.output_dir):
      os.makedirs(self.output_dir)

    # Open output directory and (re)create rootfile
    with uproot.recreate(self.output_dir + filename) as f:

      branchdict_true = {"run_number": int, "ev_id": int, "ParticlePt": float,
                      "ParticleEta": float, "ParticlePhi": float}
      branchdict = {"run_number": int, "ev_id": int, "ParticlePt": float,
                      "ParticleEta": float, "ParticlePhi": float}

      if is_jetscape:
        branchdict_true["status"] = int
        branchdict["status"] = int

      if is_ENC:
        branchdict_true["ParticlePID"] = int
        branchdict["ParticleMCIndex"] = int
      
      if using_D0:
        branchdict_true["MotherPID"] = int
        branchdict["ParticlePID"] = int
        branchdict["MotherPID"] = int
        branchdict_D0_true = {"run_number": int, "ev_id": int, "ParticlePt": float, "ParticleEta": float, "ParticlePhi": float, 
                      "ParticleRapidity": float, "ParticlePID": float, "MotherPID": float}
        # branchdict_D0 = {"run_number": int, "ev_id": int, "ParticlePt": float, "ParticleEta": float, "ParticlePhi": float, 
        #               "ParticleRapidity": float, "ParticleMCIndex": int, "ParticlePID": float, "MotherPID": float}

      if df_true:
        # Create tree with truth particle info (track_df)
        title = 'tree_Particle_gen'
        print("Length of truth track tree: %i" % len(self.track_df))
        f.mktree(title, branchdict_true, title=title)  # positional: keyword renamed in uproot >= 5.7

        # add mother information if looking at D0
        if using_D0:
          f[title].extend( { "run_number": self.track_df["run_number"],
                               "ev_id": self.track_df["ev_id"],
                               "ParticlePt": self.track_df["ParticlePt"],
                               "ParticleEta": self.track_df["ParticleEta"],
                               "ParticlePhi": self.track_df["ParticlePhi"],
                               "ParticlePID": self.track_df["ParticlePID"],
                               "MotherPID": self.track_df["MotherPID"] } )
        else:
          if is_jetscape:
            f[title].extend( { "run_number": self.track_df["run_number"],
                                "ev_id": self.track_df["ev_id"],
                                "ParticlePt": self.track_df["ParticlePt"],
                                "ParticleEta": self.track_df["ParticleEta"],
                                "ParticlePhi": self.track_df["ParticlePhi"],
                                "status": self.track_df["status"] } )
          elif is_ENC:
            f[title].extend( { "run_number": self.track_df["run_number"],
                                "ev_id": self.track_df["ev_id"],
                                "ParticlePt": self.track_df["ParticlePt"],
                                "ParticleEta": self.track_df["ParticleEta"],
                                "ParticlePhi": self.track_df["ParticlePhi"],
                                "ParticlePID": self.track_df["ParticlePID"] } ) # used charge info
          else:
            f[title].extend( { "run_number": self.track_df["run_number"],
                                "ev_id": self.track_df["ev_id"],
                                "ParticlePt": self.track_df["ParticlePt"],
                                "ParticleEta": self.track_df["ParticleEta"],
                                "ParticlePhi": self.track_df["ParticlePhi"] } )
      
      
      # Create tree with truth D0 info (D0_df)
      if using_D0:
        D0_title = 'tree_D0_gen'
        print("Length of truth D0 tree: %i" % len(self.D0_df))
        f.mktree(D0_title, branchdict_D0_true, title=D0_title)  # positional: keyword renamed in uproot >= 5.7
        f[D0_title].extend( { "run_number": self.D0_df["run_number"],
                              "ev_id": self.D0_df["ev_id"],
                              "ParticlePt": self.D0_df["ParticlePt"],
                              "ParticleEta": self.D0_df["ParticleEta"],
                              "ParticlePhi": self.D0_df["ParticlePhi"],
                              "ParticleRapidity": self.D0_df["ParticleRapidity"],
                              "ParticlePID": self.D0_df["ParticlePID"],
                              "MotherPID": self.D0_df["MotherPID"] } )


      # Create tree with detector-level particle info (df)
      title = 'tree_Particle'
      print("Length of detector-level track tree: %i" % len(df))
      f.mktree(title, branchdict, title=title)  # positional: keyword renamed in uproot >= 5.7
      if using_D0:
        # print("df")
        # print(df.columns)
        # print("----------------------------")
        # print("ev id", df["ev_id"])
        # print("pid", df["ParticlePID"])
        f[title].extend( { "run_number": df["run_number"],
                           "ev_id": df["ev_id"],
                           "ParticlePt": df["ParticlePt"],
                           "ParticleEta": df["ParticleEta"],
                           "ParticlePhi": df["ParticlePhi"],
                           "ParticleMCIndex": df["ParticleMCIndex"],
                           "ParticlePID": df["ParticlePID"],
                           "MotherPID": df["MotherPID"] } )
        # # and now the D0 detector-level tree (df)
        # D0_title = 'tree_D0'
        # print("Length of detector-level D0 tree: %i" % len(df_D0))
        # f.mktree(name=D0_title, branch_types=branchdict_D0, title=D0_title)
        # f[D0_title].extend( { "run_number": df_D0["run_number"],
        #                       "ev_id": df_D0["ev_id"],
        #                       "ParticlePt": df_D0["ParticlePt"],
        #                       "ParticleEta": df_D0["ParticleEta"],
        #                       "ParticlePhi": df_D0["ParticlePhi"],
        #                       "ParticleRapidity": df_D0["ParticleRapidity"],
        #                       "ParticleMCIndex": df_D0["ParticleMCIndex"],
        #                       "ParticlePID": df_D0["ParticlePID"],
        #                       "MotherPID": df_D0["MotherPID"] } )

      else:
        if is_jetscape:
          f[title].extend( { "run_number": df["run_number"],
                            "ev_id": df["ev_id"],
                            "ParticlePt": df["ParticlePt"],
                            "ParticleEta": df["ParticleEta"],
                            "ParticlePhi": df["ParticlePhi"],
                            "status": df["status"] } )
        elif is_ENC:
          f[title].extend( { "run_number": df["run_number"],
                                "ev_id": df["ev_id"],
                                "ParticlePt": df["ParticlePt"],
                                "ParticleEta": df["ParticleEta"],
                                "ParticlePhi": df["ParticlePhi"],
                                "ParticleMCIndex": df["ParticleMCIndex"] } ) # associated MC particle index
        else:
          f[title].extend( { "run_number": df["run_number"],
                            "ev_id": df["ev_id"],
                            "ParticlePt": df["ParticlePt"],
                            "ParticleEta": df["ParticleEta"],
                            "ParticlePhi": df["ParticlePhi"] } )

      # Create tree with event char
      title = self.event_tree_name
      branchdict = {"is_ev_rej": int, "run_number": int, "ev_id": int, "z_vtx_reco": float}
      if is_jetscape:
        branchdict["event_plane_angle"] = float
      f.mktree(title, branchdict, title=title)  # positional: keyword renamed in uproot >= 5.7
      if is_jetscape:
        f[title].extend( {"is_ev_rej": self.event_df_orig["is_ev_rej"], 
                        "run_number": self.event_df_orig["run_number"], 
                        "ev_id": self.event_df_orig["ev_id"],
                        "z_vtx_reco": self.event_df_orig["z_vtx_reco"],
                        "event_plane_angle": self.event_df_orig["event_plane_angle"] } )
      else:
        f[title].extend( {"is_ev_rej": self.event_df_orig["is_ev_rej"], 
                        "run_number": self.event_df_orig["run_number"], 
                        "ev_id": self.event_df_orig["ev_id"],
                        "z_vtx_reco": self.event_df_orig["z_vtx_reco"] } )
        
      # Write hNevents histogram: number of accepted events at detector level
      f["hNevents"] = ( np.array([ 0, df["ev_id"].nunique() ]), np.array([ -0.5, 0.5, 1.5 ]) )

      # Write histograms to file too, if any are passed
      for title, h in histograms:
        f[title] = h

  #---------------------------------------------------------------
  # Transform the track dataframe into a SeriesGroupBy object
  # of fastjet particles per event.
  #---------------------------------------------------------------
  def group_fjparticles(self, m, offset_indices=False, group_by_evid=True, random_mass=False, min_pt=0.):

    if group_by_evid:
      print("Transform the track dataframe into a series object of fastjet particles per event...")

      # (i) Group the track dataframe by event
      #     track_df_grouped is a DataFrameGroupBy object with one track dataframe per event
      track_df_grouped = None
      track_df_grouped = self.track_df.groupby(self.unique_identifier)
    
      # (ii) Transform the DataFrameGroupBy object to a SeriesGroupBy of fastjet particles
      df_fjparticles = None
      df_fjparticles = track_df_grouped.apply(
        self.get_fjparticles, m=m, offset_indices=offset_indices, random_mass=random_mass, min_pt=min_pt)
    
    else:
      print("Transform the track dataframe into a dataframe of fastjet particles per track...")

      # Transform into a DataFrame of fastjet particles
      df = self.track_df
      df_fjparticles = pandas.DataFrame( 
        {"run_number": df["run_number"], "ev_id": df["ev_id"],
         "fj_particle": self.get_fjparticles(self.track_df, m, offset_indices, random_mass, min_pt=min_pt)} )

    return df_fjparticles

  #---------------------------------------------------------------
  # Return fastjet:PseudoJets from a given track dataframe
  #---------------------------------------------------------------
  def get_fjparticles(self, df_tracks, m, offset_indices=False, random_mass=False, min_pt=0.):
    
    # If offset_indices is true, then offset the user_index by a large negative value
    user_index_offset = 0
    if offset_indices:
        user_index_offset = int(-1e6)
        
    # Apply a pt cut
    df_tracks_accepted = df_tracks[df_tracks.ParticlePt > min_pt]

    m_array = np.full((df_tracks_accepted['ParticlePt'].values.size), m)

    # Randomly assign K and p mass for systematic check
    if random_mass:
      rand_val = np.random.random((len(m_array)))
      K_mass = 0.4937     # GeV/c^2
      p_mass = 0.938272   # GeV/c^2
      # (p + pbar) / (pi+ + pi-) ~ 5.5%
      # (K+ + K-) / (pi+ + pi-) ~ 13%
      # But these are numbers with respect to the final _unreplaced_ pions, so there is
      # an additional factor of 1/(1 + 5.5% + 13%) to get things right
      K_factor = 0.13; p_factor = 0.055
      K_prob = K_factor / (1 + K_factor + p_factor)
      p_prob = 1 - p_factor / (1 + K_factor + p_factor)   # 1- just to look at diff random vals
      m_array = np.where(rand_val < K_prob, K_mass, m_array)
      m_array = np.where(rand_val > p_prob, p_mass, m_array)

    # Use swig'd function to create a vector of fastjet::PseudoJets from numpy arrays of pt,eta,phi
    fj_particles = fjext.vectorize_pt_eta_phi_m(
      df_tracks_accepted['ParticlePt'].values, df_tracks_accepted['ParticleEta'].values,
      df_tracks_accepted['ParticlePhi'].values, m_array, user_index_offset)
    return fj_particles
