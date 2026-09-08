import ast
from pathlib import Path
import numpy as np 

# helper function to convert the info from the text files into a list 
def read_input_file(file_name: str) -> object:
	"""Read a raw Python literal from a file next to this script."""
	file_path = Path(__file__).parent / file_name
	return ast.literal_eval(file_path.read_text())

# convert info from the text files into lists and return them as a tuple
def define_model() -> tuple[object, object, object, object, int]:
	connectivity = read_input_file("connectivity_array.txt")
	k_values = read_input_file("element_stiffnesses.txt")
	loads = read_input_file("external_nodal_forces.txt")
	prescribed_displacements = read_input_file("displacement_BCs.txt")
	num_nodes = len(loads)

	return connectivity, k_values, loads, prescribed_displacements, num_nodes

# create element stiffness matrix for single element
def element_stiffness(k: float) -> np.ndarray:
	return k * np.array([[1, -1], [-1, 1]])

# assemble the element stiffness matrices into the global stiffness matrix
def assemble_global_stiffness(num_nodes: int, connectivity, k_values) -> np.ndarray:
	global_stiffness = np.zeros((num_nodes, num_nodes))

	for element_index, element_nodes in enumerate(connectivity):
		element_stiffness_matrix = element_stiffness(k_values[element_index])

		for local_row in range(2):
			for local_column in range(2):
				global_row = element_nodes[local_row]
				global_column = element_nodes[local_column]
				global_stiffness[global_row, global_column] += element_stiffness_matrix[local_row, local_column]

	return global_stiffness

# create the global force vector from the nodal loads
def build_force_vector(num_nodes: int, loads) -> np.ndarray:
	force_vector = np.zeros(num_nodes)
	force_vector[:] = loads

	return force_vector

# solve the global system with prescribed displacements
def solve_system(K, F, prescribed_displacements):
	prescribed_dofs = [
		dof for dof, displacement in enumerate(prescribed_displacements)
		if displacement is not None
	]
	free_dofs = [
		dof for dof, displacement in enumerate(prescribed_displacements)
		if displacement is None
	]

	KFF = K[np.ix_(free_dofs, free_dofs)]
	KFE = K[np.ix_(free_dofs, prescribed_dofs)]
	FF = F[free_dofs]
	uE = np.array([prescribed_displacements[dof] for dof in prescribed_dofs])

	right_hand_side = FF - KFE @ uE
	uF = np.linalg.solve(KFF, right_hand_side)

	displacements = np.zeros(len(F))
	displacements[prescribed_dofs] = uE
	displacements[free_dofs] = uF
	reactions = K @ displacements - F

	return displacements, reactions

# recover the internal force for each spring element
def recover_element_forces(u, connectivity, k_values) -> list:
	element_forces = []

	for element_index, element_nodes in enumerate(connectivity):
		i = element_nodes[0]
		j = element_nodes[1]
		displacement_difference = u[j] - u[i]
		internal_force = k_values[element_index] * displacement_difference
		element_forces.append(float(internal_force))

	return element_forces

def main():
	connectivity, k_values, loads, prescribed_displacements, num_nodes = define_model()
	force_vector = build_force_vector(num_nodes, loads)
	global_stiffness = assemble_global_stiffness(num_nodes, connectivity, k_values)
	displacements, reactions = solve_system(
		global_stiffness,
		force_vector,
		prescribed_displacements,
	)
	internal_forces = recover_element_forces(
		displacements,
		connectivity,
		k_values,
	)

	with open(Path(__file__).parent / "nodal_displacements.txt", "w") as file:
		file.write(str(displacements.tolist()))

	with open(Path(__file__).parent / "reaction_forces.txt", "w") as file:
		file.write(str(reactions.tolist()))

	with open(Path(__file__).parent / "internal_forces.txt", "w") as file:
		file.write(str(internal_forces))


if __name__ == "__main__":
	main()

