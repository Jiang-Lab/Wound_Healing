from cc3d.core.PySteppables import *
from Parameters_WH import *
import numpy as np
from numpy import random as rng
import random
import os
import math
from scipy.interpolate import interp1d
import csv
from itertools import product


grow = 0
diff = 2.5
apop = 0.2


# iteration = {{iteration}}
# parameter_values = {
    # 'grow': list(np.linspace(0, 1.8, 4)),         
    # 'diff': list(np.linspace(2.1, 2.5, 5)),       
    # 'apop': list(np.linspace(0.1, 0.3, 5))
# }

# parameter_combinations = list(product(parameter_values['grow'], parameter_values['diff'], parameter_values['apop']))

# index = iteration % len(parameter_combinations) 
# if 0 <= index < len(parameter_combinations):
    # grow, diff, apop = parameter_combinations[index]


grow = float(os.environ['GROW'])
diff  = float(os.environ['DIFF'])
apop  = float(os.environ['APOP'])
rep = int(os.environ.get('REP', '0'))
iteration = int(os.environ.get('ITERATION', '-1'))

grow_fibro_tgfb_thr         = grow
diff_tgfb_threshold         = diff
myo_apoptosis_threshold     = apop


# === Reusable Functions ===
def tgfb_average(cell, field, get_cell_pixel_list):
    tgfb_sum = sum(
        field[pixel_tracker_data.pixel.x,
        pixel_tracker_data.pixel.y,
        pixel_tracker_data.pixel.z]
        for pixel_tracker_data in get_cell_pixel_list(cell)
    )
    return tgfb_sum / cell.volume if cell.volume > 0 else 0




def tgfb_around(cell, field, get_cell_pixel_list, cell_field):
    tgfb_sum = 0
    count = 0

    for pixel_tracker_data in get_cell_pixel_list(cell):
        x = pixel_tracker_data.pixel.x
        y = pixel_tracker_data.pixel.y
        z = pixel_tracker_data.pixel.z  

        for dx, dy in [(-1,0), (1,0), (0,-1), (0,1)]: 
            nx, ny = x + dx, y + dy

            if 0 <= nx < 350 and 0 <= ny < 255:
                neighbor_cell = cell_field[nx, ny, z]
                tgfb_val = field[nx, ny, z]
                if neighbor_cell is None and tgfb_val > 0:
                    tgfb_sum += tgfb_val
                    count += 1

    if count == 0:
        return 0.0
    return tgfb_sum / count

 


 
class InitializationSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        super().__init__(frequency)

    def start(self):

        for cell in self.cell_list:
            if cell.type == self.TISSUE:
                cell.targetVolume = cell.volume
                cell.lambdaVolume = tissue_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = tissue_lambda_surface                
            elif cell.type == self.FIBROBLAST:
                cell.targetVolume = cell.volume
                cell.lambdaVolume = fibroblast_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = fibroblast_lambda_surface                
            elif cell.type == self.MYOFIBROBLAST:
                cell.targetVolume = myofibroblast_target_volume
                cell.lambdaVolume = myofibroblast_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = myofibroblast_lambda_surface
    
class TGFbDynamicsSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        self.field = CompuCell.getConcentrationField(self.simulator, "TGFb")

        # initialize TGFb_internal storage
        for cell_type in [self.FIBROBLAST, self.TISSUE, self.MYOFIBROBLAST]:
            for cell in self.cell_list_by_type(cell_type):
                cell.dict['TGFb_internal'] = 0              
        
        self.output_dir1 = self.output_dir + f"/wound_data_{grow_fibro_tgfb_thr}_{diff_tgfb_threshold}_{myo_apoptosis_threshold}" 
        os.makedirs(self.output_dir1, exist_ok=True)                
            
        
    def step(self, mcs):
        secretion = self.difference_of_sigmoids(mcs, s_max, k1, t1, k2, t2)

        # Secretion into free space
        for x, y, z in self.everyPixel():
            if 50 <= x < 400 and z == 1:
                self.field[x, y, z] += secretion

        # ECM blocks TGFb
        for cell in self.cell_list_by_type(self.ECM):
            for pixel in self.get_cell_pixel_list(cell):
                for dx in range(-interact_radius, interact_radius + 1):
                    for dy in range(-interact_radius, interact_radius + 1):
                        x = pixel.pixel.x + dx
                        y = pixel.pixel.y + dy
                        for z in range(self.dim.z):
                            if 0 <= x < self.dim.x and 0 <= y < self.dim.y:
                                self.field[x, y, z] = 0

        # Absorption by cells
        for cell_type, rate in [
            (self.FIBROBLAST, max_absorption["FIBROBLAST"]),
            (self.TISSUE, max_absorption["TISSUE"]),
            (self.MYOFIBROBLAST, max_absorption["MYOFIBROBLAST"])
        ]:
            for cell in self.cell_list_by_type(cell_type):
                for pixel in self.get_cell_pixel_list(cell):
                    x, y, z = pixel.pixel.x, pixel.pixel.y, pixel.pixel.z
                    tgfb_val = self.field[x, y, z]

                    absorbed = min(rate, max(tgfb_val, 0))
                    cell.dict['TGFb_internal'] += absorbed
                    self.field[x, y, z] -= absorbed       
        
        total_tgfb = 0
        medium_pixel_count = 0

        for x in range(self.dim.x):
            for y in range(self.dim.y):
                z = 1 
                cell = self.cell_field[x, y, z]
                if cell is None:  # Medium pixel
                    total_tgfb += self.field[x, y, z]
                    medium_pixel_count += 1

        average_tgfb = total_tgfb / medium_pixel_count if medium_pixel_count > 0 else 0

        if mcs %50 ==0:
    
            tgfb_file = os.path.join(self.output_dir1, f"tgfb_concentration_{grow_fibro_tgfb_thr}_{diff_tgfb_threshold}_{myo_apoptosis_threshold}.csv")
            if not os.path.exists(tgfb_file):
                with open(tgfb_file, "w", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(["MCS", "Total_TGFb", "Average_TGFb"])
                
            with open(tgfb_file, "a", newline="") as f:  
                writer = csv.writer(f)
                writer.writerow([mcs, total_tgfb, average_tgfb])
            
            
            
    def difference_of_sigmoids(self, t, s_max, k1, t1, k2, t2):
        # Computes the TGFb secretion rate using the Difference of Two Sigmoids        
        sigmoid_up = 1 / (1 + np.exp(-k1 * (t - t1)))
        sigmoid_down = 1 / (1 + np.exp(-k2 * (t - t2)))
        return s_max * (sigmoid_up - sigmoid_down)
        

class GrowthSteppable(SteppableBasePy):    
    def __init__(self,frequency=1):
        SteppableBasePy.__init__(self, frequency)
        
        self.wound_closed = False
    
    def start(self):        
        self.field = CompuCell.getConcentrationField(self.simulator, "TGFb")         

    def step(self, mcs):
        if not self.wound_closed:
            medium_pixel_count = sum(
                1
                # for x in [self.dim.x - 1]
                for x in range(self.dim.x)
                for y in range(self.dim.y)
                for z in range(self.dim.z)
                if self.cell_field[x, y, z] is None
            )
            if medium_pixel_count == 0:
                self.wound_closed = True

        if self.wound_closed:
            return  # If wound closed, skip the rest, cells no longer grow
         
        for cell in self.cell_list_by_type(self.TISSUE, self.FIBROBLAST, self.MYOFIBROBLAST):
            if cell.type == self.TISSUE:
                if cell.dict.get('respond', False):
                    if not cell.dict.get('started_growing', False):
                        cell.dict['started_growing'] = True
                        
                if cell.dict.get('started_growing', False) or cell.volume < tissue_target_volume:
                    cell.targetVolume += tissue_growth_rate
                        
            elif cell.type == self.FIBROBLAST:
                tgfb_avg = tgfb_around(cell, self.field, self.get_cell_pixel_list, self.cell_field)

                if tgfb_avg > grow_fibro_tgfb_thr or cell.volume < fibroblast_target_volume:
                    cell.targetVolume += fibro_growth_rate

            elif cell.type == self.MYOFIBROBLAST:
                if cell.volume < myofibroblast_target_volume:
                    cell.targetVolume += myofibro_growth_rate  
                


class MitosisSteppable(MitosisSteppableBase):
    def start(self):
        for cell in self.cell_list:
            if cell.type in [self.TISSUE, self.FIBROBLAST, self.MYOFIBROBLAST]:
                self.mitosis_threshold(cell)

    def step(self, mcs):
        cells_to_divide = []
        for cell in self.cell_list_by_type(self.TISSUE, self.FIBROBLAST, self.MYOFIBROBLAST):
            if (
                (cell.type == self.TISSUE and 
                cell.dict.get('started_growing', False) and
                 cell.volume >= cell.dict.get('mitosis_threshold')) or
                (cell.type in [self.FIBROBLAST, self.MYOFIBROBLAST] and
                 cell.volume >= cell.dict.get('mitosis_threshold'))
            ):
                cells_to_divide.append(cell)

        for cell in cells_to_divide:
            self.divide_cell_random_orientation(cell)

    def update_attributes(self):
        self.parent_cell.targetVolume /= 2.0
        self.clone_parent_2_child()
        self.child_cell.type = self.parent_cell.type
        
        # Reset 'started_growing' flag after division
        if self.parent_cell.type == self.TISSUE:
            self.parent_cell.dict['started_growing'] = False
            self.child_cell.dict['started_growing'] = False
            
        for cell in [self.parent_cell, self.child_cell]:
            if cell.type == self.TISSUE:
                cell.lambdaVolume = tissue_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = tissue_lambda_surface
            elif cell.type == self.FIBROBLAST:
                cell.lambdaVolume = fibroblast_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = fibroblast_lambda_surface                
            else:
                cell.lambdaVolume = myofibroblast_lambda_volume
                cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                cell.lambdaSurface = myofibroblast_lambda_surface
            self.mitosis_threshold(cell)
            


    def mitosis_threshold(self, cell):
        
        multiplier = np.random.normal(2.0, 0.2)
        while multiplier <= 1.8:
            multiplier = np.random.normal(2.0, 0.2)
        
        if cell.type == self.TISSUE:
            base_volume = tissue_target_volume
        elif cell.type == self.FIBROBLAST:
            base_volume = fibroblast_target_volume
        else:  
            base_volume = myofibroblast_target_volume

        cell.dict['mitosis_threshold'] = multiplier * base_volume


class ResponsiveCellSelectorSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def step(self, mcs):
        tissue_cells = list(self.cell_list_by_type(self.TISSUE))
        if not tissue_cells:
            return

        max_xcom = max(cell.xCOM for cell in tissue_cells)

        for cell in tissue_cells:
            # Respond if wound front hasn't passed threshold or is near the edge
            cell.dict['respond'] = (
                max_xcom < respond_trigger_distance or
                max_xcom - respond_trigger_distance <= cell.xCOM <= max_xcom
            )          
            
            
class FibroblastDifferentiationSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        self.non_differentiating_ids = set()
        self.differentiated_ids = set()

    def start(self):
        fibroblasts = list(self.cell_list_by_type(self.FIBROBLAST))
        non_diff_count = int(len(fibroblasts) * non_diff_fraction)
        self.non_differentiating_ids = {cell.id for cell in random.sample(fibroblasts, non_diff_count)}
        self.field = CompuCell.getConcentrationField(self.simulator, "TGFb")

    def step(self, mcs):
        current_fibroblast_count = len(self.cell_list_by_type(self.FIBROBLAST))
        current_myofibroblast_count = len(self.cell_list_by_type(self.MYOFIBROBLAST))

        total_cells = current_fibroblast_count + current_myofibroblast_count
        target_count = int(total_cells * target_proportion)
        current_count = current_myofibroblast_count 

        if current_count >= target_count:
            return

        for cell in self.cell_list_by_type(self.FIBROBLAST):
            if current_count >= target_count:
                break
            if cell.id in self.non_differentiating_ids:
                continue

            tgfb_avg = tgfb_around(cell, self.field, self.get_cell_pixel_list, self.cell_field)
            if tgfb_avg >= diff_tgfb_threshold:
                if random.random() < diff_pro:
                    cell.type = self.MYOFIBROBLAST
                    self.differentiated_ids.add(cell.id)
                    current_count += 1
                    cell.targetVolume = myofibroblast_target_volume
                    cell.lambdaVolume = myofibroblast_lambda_volume
                    cell.targetSurface = 3.55 * (cell.targetVolume ** 0.5)
                    cell.lambdaSurface = myofibroblast_lambda_surface                                            
                      
                    
class MyofibroblastSecretionSteppable(SteppableBasePy):

    def __init__(self, frequency):
        SteppableBasePy.__init__(self, frequency)
        
    def start(self):
        self.field = CompuCell.getConcentrationField(self.simulator, "TGFb")

    def step(self, mcs):
        for cell in self.cell_list_by_type(self.MYOFIBROBLAST):
            tgfb_avg = tgfb_around(cell, self.field, self.get_cell_pixel_list, self.cell_field)
            if tgfb_avg > ECM_tgfb_thr:
                if random.random() < ecm_secretion_prob:
                    self.create_fiber(cell)

    def create_fiber(self, cell):
        length = np.random.randint(ecm_fiber_min_length, ecm_fiber_max_length)
        angle = random.uniform(0, 2 * np.pi)

        dx = np.cos(angle)
        dy = np.sin(angle)

        x0 = int(cell.xCOM)
        y0 = int(cell.yCOM)
        z = 0

        for i in range(length):
            x = int(x0 + i * dx)
            y = int(y0 + i * dy)
            if 0 <= x < self.dim.x and 0 <= y < self.dim.y:
                self.cell_field[x, y, z] = self.new_cell(self.ECM)

                


                        
class ApoptosisSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        
    def start(self):
        self.field = CompuCell.getConcentrationField(self.simulator, "TGFb")
        
    def step(self, mcs):
        
        for cell in self.cell_list_by_type(self.MYOFIBROBLAST):            
            tgfb_avg = tgfb_around(cell, self.field, self.get_cell_pixel_list, self.cell_field)                        
            if tgfb_avg <= myo_apoptosis_threshold:
                if random.random() < myo_apoptosis_prob:
                    cell.targetVolume = 0
                    cell.lambdaVolume = 100



class RandomWalkSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        self.wound_closed = False

    def start(self):
        for cell in self.cell_list_by_type(self.FIBROBLAST):
            theta = random.uniform(0, 2 * np.pi)  # Random initial direction
            bias = np.array([np.cos(theta), np.sin(theta), 0])
            cell.dict['bias'] = bias
            cell.lambdaVecX = 0.0
            cell.lambdaVecY = 0.0
            cell.lambdaVecZ = 0.0

    def step(self, mcs):
        if not self.wound_closed:
            medium_pixel_count = sum(
                1
                # for x in [self.dim.x - 1]
                for x in range(self.dim.x)
                for y in range(self.dim.y)
                for z in range(self.dim.z)
                if self.cell_field[x, y, z] is None
            )
            if medium_pixel_count == 0:
                self.wound_closed = True 

        if self.wound_closed:
            for cell in self.cell_list_by_type(self.FIBROBLAST):
                if random.random() < random_walk_prob:
                    new_theta = random.uniform(0, 2 * np.pi)
                    new_bias = np.array([np.cos(new_theta), np.sin(new_theta), 0])
                    cell.dict['bias'] = random_walk_alpha * cell.dict['bias'] + (1 - random_walk_alpha) * new_bias
                    cell.dict['bias'] /= np.linalg.norm(cell.dict['bias'])

                cell.lambdaVecX = random_walk_force * cell.dict['bias'][0]
                cell.lambdaVecY = random_walk_force * cell.dict['bias'][1]
                cell.lambdaVecZ = 0.0

        else:
            # Wound not closed yet, fibroblasts remain stationary
            for cell in self.cell_list_by_type(self.FIBROBLAST):
                cell.lambdaVecX = 0.0
                cell.lambdaVecY = 0.0
                cell.lambdaVecZ = 0.0
            
   
   
# quantitative measurement
class WoundMetricsSteppable(SteppableBasePy):
    def __init__(self, frequency=50):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        """Ensure the 'wound_data' directory exists and create a file for storing wound metrics."""
        
    def step(self, mcs):
        if mcs % 50 ==0:
            """Count the number of different cell types and save the data."""
            medium_pixel_count = 0
            ecm_count = 0
            fibroblast_count = 0
            myofibroblast_count = 0
            tissue_count = 0
            for x in range(self.dim.x):
                for y in range(self.dim.y):
                    for z in range(0, 1): 
                        cell = self.cell_field[x, y, z]           
                        
                        if cell is not None and cell.type == self.ECM:  # ECM pixels
                            ecm_count += 1
            
            # Scan the simulation grid
            for x in range(self.dim.x):
                for y in range(self.dim.y):
                    for z in range(1, 2): 
                        cell = self.cell_field[x, y, z]

                        if cell is None:  # Medium pixels (empty wound)
                            medium_pixel_count += 1



            for cell in self.cell_list:
                if cell.type == self.FIBROBLAST:
                    fibroblast_count += 1
                elif cell.type == self.MYOFIBROBLAST:
                    myofibroblast_count += 1
                elif cell.type == self.TISSUE:
                    tissue_count += 1
            
            
            wound_metrics_path = Path(self.output_dir).joinpath(f"wound_metrics_{grow_fibro_tgfb_thr}_{diff_tgfb_threshold}_{myo_apoptosis_threshold}.csv")
            
            if not wound_metrics_path.exists():
                with open(wound_metrics_path, "w", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(["MCS", "Medium_Pixels", "ECM", "Fibroblasts", "Myofibroblast", "Tissue"])

            # Append current MCS data
            with open(wound_metrics_path, "a", newline="") as f:
                writer = csv.writer(f)
                writer.writerow([mcs, medium_pixel_count, ecm_count, fibroblast_count, myofibroblast_count, tissue_count])

        