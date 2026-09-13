import ast
from pathlib import Path
import numpy as np 

# helper function to convert the info from the text files into a list 
def read_input_list(filename: str) -> object:
	"""Read a raw Python literal from a file next to this script."""
	file_path = Path(__file__).parent / filename
	return ast.literal_eval(file_path.read_text())

def write_output_list(filename, values): 
	if isinstance(values, np.ndarray):
		values = values.tolist()

	file_path = Path(__file__).parent / filename
	with open(file_path, "w") as file:
		file.write(repr(values) + "\n")

def element_geometry(x1: np.ndarray, x2: np.ndarray) -> tuple[float, float, float]:
	difference = x2 - x1
	L = np.linalg.norm(difference)
	if L <= 0:
		raise ValueError("Element length must be positive")

	c = difference[0] / L
	s = difference[1] / L
	return L, c, s

def element_dofs(nodes) -> np.ndarray:
	i, j = nodes
	return np.array([2 * i, 2 * i + 1, 2 * j, 2 * j + 1], dtype=int)

# create element stiffness matrix for single truss element
def element_stiffness(x1: np.ndarray, x2: np.ndarray, k: float) -> np.ndarray:
	L, c, s = element_geometry(x1, x2)
	return k * np.array([
		[c**2, c * s, -c**2, -c * s],
		[c * s, s**2, -c * s, -s**2],
		[-c**2, -c * s, c**2, c * s],
		[-c * s, -s**2, c * s, s**2],
	])

# assemble the element stiffness matrices into the global stiffness matrix
def assemble_global_stiffness(coords, connectivity, element_stiffnesses) -> np.ndarray:
	num_nodes = len(coords)
	global_stiffness = np.zeros((2 * num_nodes, 2 * num_nodes))

	for e, nodes in enumerate(connectivity):
		dofs = element_dofs(nodes)
		x1 = coords[nodes[0]]
		x2 = coords[nodes[1]]
		element_stiffness_matrix = element_stiffness(x1, x2, element_stiffnesses[e])

		for local_row in range(4):
			for local_column in range(4):
				global_row = dofs[local_row]
				global_column = dofs[local_column]
				global_stiffness[global_row, global_column] += element_stiffness_matrix[local_row, local_column]

	return global_stiffness

# solve the global system with prescribed displacements
def solve_system(K, loads, bcs):
	F = np.asarray(loads, dtype=float).flatten()

	constrained_dofs = []
	prescribed_values = []
	for node, node_bcs in enumerate(bcs):
		for direction, displacement in enumerate(node_bcs):
			if displacement is not None:
				constrained_dofs.append(2 * node + direction)
				prescribed_values.append(displacement)

	constrained_dofs = np.array(constrained_dofs, dtype=int)
	prescribed_values = np.array(prescribed_values, dtype=float)
	free_dofs = np.setdiff1d(np.arange(len(F)), constrained_dofs)

	Kff = K[np.ix_(free_dofs, free_dofs)]
	Kfe = K[np.ix_(free_dofs, constrained_dofs)]
	Ff = F[free_dofs]
	d_free = np.linalg.solve(Kff, Ff - Kfe @ prescribed_values)

	d = np.zeros(len(F))
	d[constrained_dofs] = prescribed_values
	d[free_dofs] = d_free

	full_residual = K @ d - F
	reactions = np.zeros(len(F))
	reactions[constrained_dofs] = full_residual[constrained_dofs]

	return d, reactions

# recover the internal axial force for each truss element
def recover_internal_forces(coords, connectivity, element_stiffnesses, d) -> np.ndarray:
	internal_forces = []

	for e, nodes in enumerate(connectivity):
		dofs = element_dofs(nodes)
		element_displacements = d[dofs]
		x1 = coords[nodes[0]]
		x2 = coords[nodes[1]]
		L, c, s = element_geometry(x1, x2)
		axial_extension = np.dot(
			np.array([-c, -s, c, s]),
			element_displacements,
		)
		internal_forces.append(element_stiffnesses[e] * axial_extension)

	return np.array(internal_forces)

def main():
	coords = np.array(read_input_list("nodal coordinates.txt"), dtype=float)
	connectivity = np.array(read_input_list("connectivity array.txt"), dtype=int)
	element_stiffnesses = np.array(read_input_list("element stiffnesses.txt"), dtype=float)
	loads = read_input_list("external nodal forces.txt")
	bcs = read_input_list("displacement BCs.txt")

	global_stiffness = assemble_global_stiffness(coords, connectivity, element_stiffnesses)
	d, reactions = solve_system(global_stiffness, loads, bcs)
	internal_forces = recover_internal_forces(coords, connectivity, element_stiffnesses, d)

	num_nodes = len(coords)
	d = d.reshape((num_nodes, 2))
	reactions = reactions.reshape((num_nodes, 2))

	write_output_list("nodal displacements.txt", d)
	write_output_list("reaction forces.txt", reactions)
	write_output_list("internal forces.txt", internal_forces)


if __name__ == "__main__":
	main()

