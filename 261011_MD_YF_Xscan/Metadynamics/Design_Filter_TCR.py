#!/usr/bin/env python3
"""
Author : Rita Ann Roessner <rita.roessner@etu.umontpellier.fr>
Date   : 2025-09-01
Purpose: Python script to automatically setup funnel metadynamics simulation of soluble target:binder complexes of BindCraft designs.
"""

import argparse
from typing import NamedTuple

import sys
import subprocess
import os
import shutil
import json
import pandas as pd
import numpy as np
import itertools

#from colabdesign import mk_afdesign_model, clear_mem
#from colabdesign.shared.utils import copy_dict

import MDAnalysis as mda

from biopandas.pdb import PandasPdb

import warnings
warnings.simplefilter("ignore")

class Args(NamedTuple):
    """ Command-line arguments """
    positional: str
    settings: str


# --------------------------------------------------
def get_args() -> Args:
    """ Get command-line arguments """

    parser = argparse.ArgumentParser(
        description='Python script to automatically setup funnel metadynamics simulation of taget:binder complexes.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('positional',
                        help='Path to CSV file of accepted binders (BindCraft).',
                        type=str,
                        default='./final_design_stats.csv')

    parser.add_argument('-s', 
                        '--settings', 
                        help='Path to the basic settings.json file.',
                        type=str, 
                        default='./settings.json')


    args = parser.parse_args()

    return Args(args.positional, args.settings)
# --------------------------------------------------


# --------------------------------------------------
def get_designs(csv_file) -> dict:
    """ Process design csv (BindCraft output) and return names and sequences. """

    df = pd.read_csv(csv_file)
    df = df.dropna(subset=['Design', 'Sequence'])
    design_dict = dict(zip(df["Design"], df["Sequence"]))

    return design_dict
# --------------------------------------------------


# --------------------------------------------------
def predict_complex(binder_sequence, settings, design_dir):
    """ Use AF multimer and full target template to predict the complex """

    # clear GPU memory for new design
    clear_mem()

    # compile complex prediction model
    af_model = mk_afdesign_model(protocol="binder", 
                                num_recycles=3,
                                data_dir=settings["params"],
                                use_multimer=True
                                )

    af_model.prep_inputs(pdb_filename=settings["target_pdb"], chain=settings["target_chain"], binder_len=len(binder_sequence))

    # predict model
    af_model.predict(seq=binder_sequence, models=[0], num_recycles=3, verbose=False)
    af_model.save_pdb(os.path.join(design_dir, "complex.pdb"))
# --------------------------------------------------


# --------------------------------------------------
def clean_pdb(pdb_file):
    """ Clean unnecessary rosetta information from PDB. """
    # Read the pdb file and filter relevant lines
    with open(pdb_file, 'r') as f_in:
        relevant_lines = [line for line in f_in if line.startswith(('ATOM', 'HETATM', 'MODEL', 'TER', 'END'))]

    # Write the cleaned lines back to the original pdb file
    with open(pdb_file, 'w') as f_out:
        f_out.writelines(relevant_lines)
# --------------------------------------------------


# --------------------------------------------------
def run_command(cmd, cwd, input_data=None):

    if input_data:
        result = subprocess.run(cmd, cwd=cwd, input=input_data, text=True)
    else:
        result = subprocess.run(cmd, cwd=cwd)

    if not result.returncode == 0:
        sys.exit(result.returncode)
# --------------------------------------------------


# --------------------------------------------------
def fix_disulfides(design_dir):
    """ Checks for disulfides that would potentially missed by pdb2gmx. 
    Moves correponding S atoms closer together."""

    u = mda.Universe(f"{design_dir}/init-clean.pdb")

    # every chain, not just the binder: with one chain id per molecule the
    # binder is no longer chain B, and the MHC groove disulfide was never
    # checked by the chain-B version
    sel = u.select_atoms("name SG")
    
    if len(sel) >= 2:

        coords = sel.positions
        pairs = list(itertools.combinations(range(len(coords)), 2))
        dists = [(i, j, np.linalg.norm(coords[i] - coords[j])) for i, j in pairs]
        close_pairs = [(i, j, d) for i, j, d in dists if d < 4.0]
        close_pairs.sort(key=lambda x: x[2])  # sort by distance

        matched = set()
        result = []

        for i, j, _ in close_pairs:
            if i not in matched and j not in matched:
                matched.update([i, j])
                result.append((sel[i].index, sel[j].index))  # Atom indices
        
        # move S atoms between 1.8 and 2.2 A for gmx2pdb to recognize disulfide bridge
        for pair in result:

            s1 = u.select_atoms(f'index {pair[0]}')
            s2 = u.select_atoms(f'index {pair[1]}')
 
            pos1 = s1.positions.copy()
            pos2 = s2.positions.copy()

            vec = pos2 - pos1
            dist = np.linalg.norm(vec)

            min_dist = 1.81
            max_dist = 2.19

            if dist < min_dist or dist > max_dist:
                target_dist = min_dist if dist < min_dist else max_dist
                correction = vec * (1 - target_dist / dist) / 2
                s1.positions += correction
                s2.positions -= correction

            u.atoms.positions[s1.indices] = s1.positions
            u.atoms.positions[s2.indices] = s2.positions

    sel_write = u.select_atoms("all")
    sel_write.write(f"{design_dir}/init-clean-fix.pdb")
# --------------------------------------------------


# --------------------------------------------------
def setup_system(settings, design_dir):
    """ Create simulations system and topology. """
    
    # align protein to reference protein in membrane
    u = mda.Universe(f"{design_dir}/complex.pdb")


    sel = u.select_atoms('all and not name H*')
    sel.write(f'{design_dir}/init-clean.pdb')

    # disulfide fix
    fix_disulfides(design_dir)

    # create protein topology
    shutil.copytree(f'{settings["params"]}/charmm36-jul2022.ff', f'{design_dir}/charmm36-jul2022.ff', dirs_exist_ok=True)

    cmd = [
    "gmx_mpi", "pdb2gmx", "-f", "init-clean-fix.pdb", "-o", "init.gro"
    ]
    prompt = '1\n1\n'
    run_command(cmd, design_dir, prompt)
    
    # create box
    # Explicit 11.0 nm cube rather than -d, so all complexes get an identical
    # volume (they differ by 1-3 residues in TCRB) and therefore identical
    # finite-size and reference-volume terms in the dG.  11.0 nm is where the
    # binder's distance to a periodic image of the pMHC at the wall (2.11 nm)
    # exceeds its distance to the real one (1.94 nm), so periodicity stops
    # being the nearest contact.  -d 1.0 gave 9.80 nm, which is too small.
    cmd = [
    "gmx_mpi", "editconf", "-f", "init.gro", "-o", "box.gro", "-c", "-box", "11.0", "11.0", "11.0"
    ]
    run_command(cmd, design_dir)

    # solvate
    cmd = [
    "gmx_mpi", "solvate", "-cp", "box.gro", "-o", "solvate.gro", "-p", "topol.top"
    ]
    run_command(cmd, design_dir)

    # add ions
    cmd = [
    "gmx_mpi", "grompp",
    "-f", f"{settings['params']}/minimization.mdp", # parameter file
    "-c", "solvate.gro", "-p", "topol.top", # system coordinates and topology
    "-o", "ions.tpr", "-maxwarn", "1" 
    ]
    run_command(cmd, design_dir)
    
    cmd = [
    "gmx_mpi", "genion", "-s", "ions.tpr",  "-p", "topol.top", "-o", "neutral.gro",
    "-pname", "NA", "-nname", "CL", "-neutral", "-conc", "0.15",
    ]
    prompt = 'SOL\n'
    run_command(cmd, design_dir, prompt)

# --------------------------------------------------


# --------------------------------------------------
def minimize(design_dir, settings):
    """ Energy minimize system. """

    # gromacs pre-processor
    cmd = [
    "gmx_mpi", "grompp",
    "-f", f"{settings['params']}/minimization.mdp", # parameter file
    "-c", "neutral.gro", "-p", "topol.top", # system coordinates and topology
    "-o", "minimization.tpr", "-maxwarn", "1" 
    ]
    
    run_command(cmd, design_dir)

    # actual minimization
    cmd = [
    "gmx_mpi", "mdrun", "-deffnm", "minimization"
    ]

    run_command(cmd, design_dir)
# --------------------------------------------------


# --------------------------------------------------
def make_ref_pdbs(design_dir, replica_dir):
    """ Generate reference pdbs for plumed input. """

    u = mda.Universe(f'{design_dir}/minimization.gro')
    sel = u.select_atoms('protein')

    # find indicex of both protein
    resids = sel.atoms.resids

    # last index of first molecule
    last_idx = [i for i in range(1, len(resids)) if resids[i-1] != resids[i] and resids[i-1] != resids[i]-1][0]-1

    target_ca=u.select_atoms(f"protein and index 0-{last_idx} and name CA") 
    atom_numbers = target_ca.indices + 1
    
    # write to pdb while keeping the original atom numbering
    target_ca.write(f'{replica_dir}/tmp.pdb')
  
    ppdb = PandasPdb()
    ppdb.read_pdb(f'{replica_dir}/tmp.pdb')

    ppdb.df['ATOM']['atom_number'] = atom_numbers
    ppdb.to_pdb(path=f'{replica_dir}/ref.pdb', records=None, gz=False, append_newline=True) 
    
    # reference pdb for ligand RMSD
    binder_ca=u.select_atoms(f"protein and not index 0-{last_idx} and name CA") 
    atom_numbers = binder_ca.indices + 1
    
    binder_ca.write(f'{replica_dir}/tmp.pdb')
        
    ppdb = PandasPdb()
    ppdb.read_pdb(f'{replica_dir}/tmp.pdb')

    ppdb.df['ATOM']['atom_number'] = atom_numbers
    ppdb.to_pdb(path=f'{replica_dir}/ligand_ref.pdb', records=None, gz=False, append_newline=True) 

# --------------------------------------------------


# --------------------------------------------------
def get_point_A(target, binder):
    """ Point A is the center of geometry of the traget heavy atoms at the interface with the binder. """
    target_heavy = target.select_atoms("not name H*")
    binder_heavy = binder.select_atoms("not name H*")
    
    # Compute distance matrix
    distances = np.linalg.norm(target_heavy.positions[:, None, :] - binder_heavy.positions[None, :, :], axis=-1)
    
    # Find target atoms within cutoff
    cutoff=4.5
    contact_mask = (distances < cutoff).any(axis=1)
    target_contacts = target_heavy[contact_mask]
    
    # center of geometry
    A = target_contacts.center_of_geometry() 
    
    return A
# --------------------------------------------------


# --------------------------------------------------
def get_anchor_id(target, A):
    """ Anchor point is the index of the Calpha atom clostest to point A"""
    # Select Cα atoms from target
    calphas = target.select_atoms("name CA")

    # Compute distances from point A to each Cα atom
    dists_to_A = np.linalg.norm(calphas.positions - A, axis=1)

    # Find index of closest Cα
    closest_idx = np.argmin(dists_to_A)
    closest_calpha = calphas[closest_idx]

    # Get atom index
    closest_calpha_index = closest_calpha.index
    return closest_calpha_index
# --------------------------------------------------


# --------------------------------------------------
def make_plumed_dat(design_dir, replica_dir):
    """ Generate plumed.dat for funnel simulations. """
    u = mda.Universe(f'{design_dir}/minimization.gro')
    sel = u.select_atoms('protein')

    # find indicex of both protein
    resids = sel.atoms.resids

    # last index of first molecule
    last_idx = [i for i in range(1, len(resids)) if resids[i-1] != resids[i] and resids[i-1] != resids[i]-1][0]-1

    target=u.select_atoms(f"protein and index 0-{last_idx}") 
    binder=u.select_atoms(f"protein and not index 0-{last_idx}") 
    
    # point A (enter of geometry of target interface residues)
    pre_A = get_point_A(target, binder) 
    
    # point B (ceter of geometry of binder)
    pre_B = binder.center_of_geometry() 

    # Variable funnel parameters
    anchor_id = get_anchor_id(target, pre_A)

    # The bound state sits at lp = |A->B| ~1.9 nm here, because B is the binder
    # COM and a Va/Vb pair's COM is far from the interface. zcc=3 (the VHH
    # value) therefore left only 1.0 nm of travel below the wall, at which the
    # TCR is still in contact (0.54 nm closest approach). zcc=4.5 gives 2.5 nm
    # of travel, where the pMHC is 1.94 nm away -- a real unbound state.
    # The wall follows at zcc-0.1 and MAXS at zcc+2, below.
    zcc = 4.5 # height of the funnel
    alpha = 0.5 # width of the funnel
    rcyl = 0.1
    kappa = 35100
    
    # convert points A and B to nm
    A = np.round(pre_A*0.1,2)
    B = np.round(pre_B*0.1,2)

    fo = open(f"{replica_dir}/plumed.dat", 'w')
    fo.write(f"""# Define groups
            
WHOLEMOLECULES ENTITY0={target.indices[0]+1}-{target.indices[-1]+1} ENTITY1={binder.indices[0]+1}-{binder.indices[-1]+1}
prot: COM ATOMS={target.indices[0]+1}-{target.indices[-1]+1}
lig: COM ATOMS={binder.indices[0]+1}-{binder.indices[-1]+1}  

# Define points
fps: FUNNEL_PS LIGAND=lig REFERENCE=ref.pdb ANCHOR={anchor_id} POINTS={A[0]},{A[1]},{A[2]},{B[0]},{B[1]},{B[2]}

# Define distance
d: DISTANCE ATOMS=prot,lig

# Define funnel
FUNNEL ARG=fps.lp,fps.ld ZCC={zcc} ALPHA={alpha} RCYL={rcyl} MINS=-0.05 MAXS={zcc+2} KAPPA={kappa} NBINS=500 NBINZ=500 FILE=BIAS LABEL=funnel

# Apply metadynamics
METAD ...
ARG=d
SIGMA=0.01
HEIGHT=1
PACE=250
BIASFACTOR=10
FILE=HILLS

... METAD

# Reduce sampling in the unbound state (cylinder section) 
UPPER_WALLS ...
ARG=fps.lp 
AT={zcc-0.1}
KAPPA={kappa}
EXP=2 
EPS=1 
OFFSET=0 
LABEL=uwall
... UPPER_WALLS

# restraints to prevent binder unfolding
lig_rmsd: RMSD REFERENCE=ligand_ref.pdb TYPE=OPTIMAL
RESTRAINT ARG=lig_rmsd AT=0.1 KAPPA=1000

rec_rmsd: RMSD REFERENCE=ref.pdb TYPE=OPTIMAL
RESTRAINT ARG=rec_rmsd AT=0.1 KAPPA=1000


# Print for monitoring
PRINT STRIDE=1000 ARG=d,fps.lp,fps.ld,funnel.bias FILE=COLVAR
""" )
    fo.close()

# --------------------------------------------------



# --------------------------------------------------
def make_plumed(design_dir, settings):
    """ Generate plumed input. """
    
    n = settings["simulation_replica"]
    for j in range(n):
        
        replica_dir = f'{design_dir}/{j}'
        os.makedirs(replica_dir, exist_ok=True)

        # create reference pdbs for plumed.dat
        make_ref_pdbs(design_dir, replica_dir)

        # create plumed.dat
        make_plumed_dat(design_dir, replica_dir)
# --------------------------------------------------


# --------------------------------------------------
def main() -> None:
    """ Make a jazz noise here """

    args = get_args()

    # load settings from json files
    with open(args.settings, 'r') as file:
        settings = json.load(file)

    # iterate over designs
    csv_file = args.positional
    design_dict = get_designs(csv_file)

    rows=[]
    for design, binder_sequence in design_dict.items():
        print(f"Processing {design}")
        
        data_array = [design, binder_sequence]

        # make binder directory
        design_dir = design
        os.makedirs(design_dir, exist_ok=True)
        
        # predict target:binder complex
        #predict_complex(binder_sequence, settings, design_dir)

        # setup system
        setup_system(settings, design_dir)

        # minimization
        minimize(design_dir, settings)

        # create plumed input
        make_plumed(design_dir, settings)


# --------------------------------------------------
if __name__ == '__main__':
    main()
