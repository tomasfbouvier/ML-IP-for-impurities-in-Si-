import numpy as np
import random
import subprocess
import ovito
from ovito.io import import_file
from ovito.modifiers import * 
from ovito.pipeline import Pipeline, FileSource
import os

def simulate(direction):
    
    PKA = random.choice([2611, 1452, 671, 3505])

    with open('lammps.stdout', 'w') as f:
        subprocess.run(f"srun lmp_g++_openmpi -partition 10x38 -in shoot_recoil.lammps -var dx {direction[0]} -var dy {direction[1]} -var dz {direction[2]} -var PKA {PKA}", shell=True, stdout=f, stderr=f)

    pipeline = import_file("end.*", multiple_frames = True) 
    pipeline.modifiers.append(IdentifyDiamondModifier())
    pipeline.modifiers.append(ExpressionSelectionModifier(expression = 'StructureType ==1'))
    pipeline.modifiers.append(DeleteSelectedModifier())
    
    for frame in range(pipeline.source.num_frames):
        data = pipeline.compute(frame)
        if len(data.particles.positions[...]>0):
            return os.path.basename(data.attributes['SourceFile']).split('.')[-1]
    return 60

if __name__ == "__main__":
    """
    for theta in np.linspace(5, 45, 9):
        for phi in np.linspace(0, 45, 10):
            direction =np.array( [np.cos(theta/180*np.pi),
                                  np.sin(theta/180*np.pi)*np.cos(phi/180*np.pi),
                                  np.sin(theta/180*np.pi)*np.sin(phi/180*np.pi)])
            
            direction = direction / np.linalg.norm(direction)
           
            tde = simulate(direction)
            
            print("TDE in direction {} is {} eV".format(direction, tde), flush=True)
            subprocess.run("echo {} {} {} >> results_tde_NEP.txt".format(theta, phi, tde), shell=True)
    """
    direction =np.array([-1,-1,-1])
    direction = direction / np.linalg.norm(direction)
       
    tde = simulate(direction)
        
    print("TDE in direction {} is {} eV".format(direction, tde), flush=True)
    
    """ 
    for z in np.linspace(0, 1, 10):
        
        direction = np.array([1,1,z])
        direction = direction / np.linalg.norm(direction)
    
        theta = np.arccos(direction[0])*180/np.pi
        phi = np.arctan(direction[2]/direction[1])*180/np.pi
         
        tde = simulate(direction)
        
        print("TDE in direction {} is {} eV".format(direction, tde), flush=True)
        subprocess.run("echo {} {} {} >> results_tde_NEP.txt".format(theta, phi, tde), shell=True)
    """
    """
    angles = [[45,40]]
    
    for angle in angles: 

        
        direction =np.array( [np.cos(angle[0]/180*np.pi),
                              np.sin(angle[0]/180*np.pi)*np.cos(angle[1]/180*np.pi),
                              np.sin(angle[0]/180*np.pi)*np.sin(angle[1]/180*np.pi)])
        
        direction = direction / np.linalg.norm(direction)
       
        tde = simulate(direction)
        
        print("TDE in direction {} is {} eV".format(direction, tde), flush=True)
        subprocess.run("echo {} {} {} >> results_tde_NEP.txt".format(angle[0], angle[1], tde), shell=True)


    """
    """
    for i in range(1000):
            theta = np.arccos(1-2*np.random.uniform(0, (2-np.sqrt(2))/4))*180/np.pi
            phi = np.random.uniform(0,45) 
            direction =np.array( [np.cos(theta/180*np.pi),
                                  np.sin(theta/180*np.pi)*np.cos(phi/180*np.pi),
                                  np.sin(theta/180*np.pi)*np.sin(phi/180*np.pi)])
             
    
            tde = simulate(direction)
    
            print("TDE in direction {} is {} eV".format(direction, tde), flush=True)
            subprocess.run("echo {} {} {} >> results_tde_NEP.txt".format(theta, phi, tde), shell=True)
    """
    
    subprocess.run("rm -rf log* screen* end*", shell=True)
