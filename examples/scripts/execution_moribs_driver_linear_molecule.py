import os, subprocess
import numpy as np

import mypkg
import mypkg.moribs_runner as runner
import mypkg.moribs_runner.support as support

from pkg_utils.utils import whoami
from pkg_utils.env_report import whom

from monomer_linear_rotor.utils import convert_dipole_field_energy_to_cm_inv
from monomer_linear_rotor.molecule_data import MOLECULE_DATA

module_path = mypkg.moribs_runner.__file__
module_path = module_path.replace('__init__.py', '')

def wavenumber_to_kelvin(wavenumber):
	return 1.438776877 * wavenumber

# User needs to modify once
submission_root_dir_name = "linear-rotors"
# /home/tapas/MoRiBS-PIGS/examples/scripts
"""
dir_moribs = '""'
plot_dir_path = '""'
"""

# /home/tapas/academic-project/MoRiBS-PIGS/examples/scripts
dir_moribs = '"academic-project/"'
plot_dir_path = '"academic-project/outputs/"'

#extra_name = '"initial-orientation-theta-180-degree-"'
extra_name = '""'
blank_space = " "

# job_type is two types - "submission" and "analysis"
job_type = "submission"
#job_type = "analysis"
method = "PIMC"

system = "HF"
rotor = "HF"
spin_isomer = int(-1)

parameter_name = "beta"
parameter_value = 0.05

numb_molecule=1
numb_block=5000
numb_pass=200
numb_preskip=0

dipole_moment = MOLECULE_DATA[rotor]["dipole_moment"]
print(f"Dipole moment of {rotor} is {dipole_moment} D")
print(
	f"Rotational constant of {rotor} is "
	f"{MOLECULE_DATA[rotor]['B_const']} cm^-1"
)

if job_type == "submission":
	electric_field_list = np.arange(
		start=100.0,
		stop=101.0,
		step=100.0,
		dtype=float
	)

print(f"electric_field_list is {electric_field_list}")
if (job_type == "analysis"):
	if (parameter_name == "beta"):
		if (parameter_value == 0.2):
			rlist = np.arange(5.0, 10.01, 0.2, dtype=float)
		if (parameter_value == 0.1):
			rlist = np.arange(3.0, 10.01, 0.2, dtype=float)

	if (parameter_name == "tau"):
		rlist = np.arange(3.0, 10.01, 1.0, dtype=float)

# No need to change the below three lines
original_file_name = module_path + "submission_analysis.py"

if job_type == "analysis":
	filename_prefix = (
		f"{submission_root_dir_name}_{job_type}"
		f"_n{numb_molecule}_{parameter_name}{parameter_value}"
		f"kelvin_inv_preskip{numb_preskip}"
	)
	temp_file_name = f"temp_0_{filename_prefix}.py"
	temp_file_name1 = f"temp_1_{filename_prefix}.py"

elif job_type == "submission":
	filename_prefix = (
		f"{job_type}_{method}_{submission_root_dir_name}"
		f"_n{numb_molecule}_{parameter_name}{parameter_value}"
		"kelvin_inv"
	)
	temp_file_name = f"temp0_{filename_prefix}.py"
	temp_file_name1 = f"temp1_{filename_prefix}.py"


for electric_field in electric_field_list:
	support.replace(
		"name_of_output_directory",
		submission_root_dir_name,
		original_file_name,
		temp_file_name)

	support.replace(
		"path_moribs_dir",
		dir_moribs,
		temp_file_name,
		temp_file_name1)
	subprocess.call(["mv", temp_file_name1, temp_file_name])

	support.replace(
		"extra_name",
		extra_name,
		temp_file_name,
		temp_file_name1)
	subprocess.call(["mv", temp_file_name1, temp_file_name])

	support.replace(
		"plot_dir_path",
		plot_dir_path,
		temp_file_name,
		temp_file_name1)
	subprocess.call(["mv", temp_file_name1, temp_file_name])

	potential_strength = wavenumber_to_kelvin(convert_dipole_field_energy_to_cm_inv(dipole_moment, 100))
	print(f"Potential strength = {potential_strength} kelvin")

	#if (numb_molecule == 1):
	#	dipole_moment = potential_strength  # It refer to the field strength and the unit inverse of Kelvin

	electric_field = "{:3.1f}".format(electric_field)

	cmd_run = (
		"python" + blank_space + temp_file_name + blank_space
		+ job_type + blank_space
		+ method + blank_space
		+ system + blank_space
		+ parameter_name + blank_space
		+ str(parameter_value) + blank_space
		+ "--rotor" + blank_space + rotor + blank_space
		+ "--rot_move" + blank_space
		+ "--nmolecule" + blank_space + str(numb_molecule) + blank_space
		+ "--spin_isomer" + blank_space + str(spin_isomer) + blank_space
		#+ "--rpt" + blank_space + str(rcom) + blank_space
		#+ "--dipole_moment" + blank_space + str(dipole_moment) + blank_space
		+ "--gfactor" + blank_space + str(potential_strength) + blank_space
		+ "--electric_field" + blank_space + str(electric_field) + blank_space
		+ "--nblock" + blank_space + str(numb_block) + blank_space
		+ "--npass" + blank_space + str(numb_pass) + blank_space
		+ "--preskip" + blank_space + str(numb_preskip) + blank_space
		#+ "--restart" + blank_space
		#+ "--nblock_restart" + blank_space + str(numb_block) + blank_space
		+ "--get_energy" + blank_space
		+ "--get_op" + blank_space
		#+ "--get_itcf" + blank_space
	)


	print("\n*")
	print(cmd_run)
	os.system(cmd_run)
	subprocess.call(["rm", temp_file_name])
