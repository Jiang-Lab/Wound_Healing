# === Parameters_WH.py ===

# === Global Simulation Parameters ===
#1 pixel = 4 microns
# 1 MCS = 180 seconds  # wound healing process occurs over ~7 days 
mcs_step_duration           = 180  # seconds
lattice_width               = 4.0    # microns


# === cell volume parameters (pixels) ===
tissue_target_volume        = (20/lattice_width)**2
fibroblast_target_volume    = (24/lattice_width)**2
myofibroblast_target_volume = (40/lattice_width)**2

tissue_lambda_volume        = 10.0
fibroblast_lambda_volume    = 15.0
myofibroblast_lambda_volume = 15.0

tissue_lambda_surface       = 0.15
fibroblast_lambda_surface   = 0.15
myofibroblast_lambda_surface= 0.15

##TGFb Dynamics##
# === secretion dynamics ===
s_max                       = 5.00        # max secretion rate
k1                          = 0.0045       # sigmoid growth steepness
t1                          = 0.00        # time secretion starts increasing
k2                          = 0.001    # sigmoid decay steepness
t2                          = 480         # time secretion starts decreasing


# === tgfb absorption max rates ===
max_absorption = {
    "FIBROBLAST": 10,
    "TISSUE": 10,
    "MYOFIBROBLAST": 10
}

# === tgfb threshold for the ECM secretion ===
ECM_tgfb_thr                = 0


# === ECM interaction area with TGFb ===
interact_radius             = 1


# === proliferation ===
tissue_growth_rate          = tissue_target_volume / 480
fibro_growth_rate           = fibroblast_target_volume / 320
myofibro_growth_rate        = myofibroblast_target_volume/ 800
grow_fibro_tgfb_thr         = {{grow}}


#=== mitosis thresholds ===
tissue_mitosis_threshold    = 2*tissue_target_volume
fibro_mitosis_threshold     = 2*fibroblast_target_volume
myofibro_mitosis_threshold  = 2*myofibroblast_target_volume



# === responsive cell activation ===
respond_trigger_distance    = 50  # max_xcom threshold


# === differentiation dynamics ===
target_proportion           = 0.50
non_diff_fraction           = 0.50
# diff_alpha                  = 3.5
# diff_beta                   = 50.0
diff_tgfb_threshold         = {{diff}}  # used in differentiation
diff_pro                    = 0.5

# === ecm secretion ===
ecm_fiber_min_length        = 25
ecm_fiber_max_length        = 40
ecm_secretion_prob          = 0.005

# === apoptosis ===
myo_apoptosis_threshold     = {{apop}}
myo_apoptosis_prob          = 0.02

# === random walk ===
random_walk_force           = 150
random_walk_prob            = 0.2
random_walk_alpha           = 0.7

























