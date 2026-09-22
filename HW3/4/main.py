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

def element_geometry(x1: np.ndarray, x2: np.ndarray) -> tuple[float, np.ndarray]:
	difference = np.asarray(x2, dtype=float) - np.asarray(x1, dtype=float)
	L = np.linalg.norm(difference)
	if L <= 0:
		raise ValueError("Element length must be positive")

	n = difference / L
	return L, n

def node_dofs(node, ndim) -> np.ndarray:
	first = node * ndim
	return np.arange(first, first + ndim, dtype=int)

def element_dofs(nodes, ndim) -> np.ndarray:
	i, j = nodes
	return np.concatenate((node_dofs(i, ndim),
						   node_dofs(j, ndim)))

# create element stiffness matrix for single truss element
def element_operator(x1, x2):
	L, n = element_geometry(x1, x2)
	B = np.concatenate((-n, n))
	return L, n, B

def element_stiffness(x1: np.ndarray, x2: np.ndarray, k: float) -> np.ndarray:
	L, n, B = element_operator(x1, x2)
	ke = k * np.outer(B, B)
	return ke

def element_thermal_force(x1, x2, k, alpha, dT):
	L, n, B = element_operator(x1, x2)
	return k * L * alpha * dT * B

# assemble the element stiffness matrices into the global stiffness matrix
def assemble_system(
	coords,
	connectivity,
	element_stiffnesses,
	loads,
	alpha=None,
	dT=None
):
	num_nodes, ndim = coords.shape
	ndof = ndim * num_nodes

	global_stiffness = np.zeros((ndof, ndof))
	F = np.asarray(loads, dtype=float).reshape(-1).copy()

	for e, nodes in enumerate(connectivity):
		dofs = element_dofs(nodes, ndim)

		x1 = coords[nodes[0]]
		x2 = coords[nodes[1]]

		element_stiffness_matrix = element_stiffness(
			x1,
			x2,
			element_stiffnesses[e]
		)

		global_stiffness[np.ix_(dofs, dofs)] += element_stiffness_matrix

		if alpha is not None:
			thermal_force = element_thermal_force(
				x1,
				x2,
				element_stiffnesses[e],
				alpha[e],
				dT[e]
			)

			F[dofs] += thermal_force

	return global_stiffness, F

# solve the global system with prescribed displacements
def solve_system(K, loads, bcs, ndim):
	F = np.asarray(loads, dtype=float).flatten()

	constrained_dofs = []
	prescribed_values = []
	for node, node_bcs in enumerate(bcs):
		if len(node_bcs) != ndim:
			raise ValueError("Each node's BC list must have length ndim")
		for direction, displacement in enumerate(node_bcs):
			if displacement is not None:
				constrained_dofs.append(node * ndim + direction)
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
def recover_internal_forces(
	coords,
	connectivity,
	element_stiffnesses,
	d,
	ndim,
	alpha=None,
	dT=None
) -> np.ndarray:

	internal_forces = []

	for e, nodes in enumerate(connectivity):
		dofs = element_dofs(nodes, ndim)
		element_displacements = d[dofs]

		x1 = coords[nodes[0]]
		x2 = coords[nodes[1]]

		L, n, B = element_operator(x1, x2)

		axial_extension = B @ element_displacements

		thermal_extension = 0.0
		if alpha is not None:
			thermal_extension = L * alpha[e] * dT[e]

		internal_forces.append(
			element_stiffnesses[e] * (
				axial_extension - thermal_extension
			)
		)

	return np.array(internal_forces)

def recover_element_strains(
	coords,
	connectivity,
	d,
	ndim,
	alpha,
	dT,
	element_index
):
	nodes = connectivity[element_index]
	dofs = element_dofs(nodes, ndim)
	element_displacements = d[dofs]

	x1 = coords[nodes[0]]
	x2 = coords[nodes[1]]

	L, n, B = element_operator(x1, x2)

	total_strain = (B @ element_displacements) / L
	thermal_strain = alpha[element_index] * dT[element_index]
	mechanical_strain = total_strain - thermal_strain

	return total_strain, thermal_strain, mechanical_strain

# DELETE THIS BEFORE SUBMISSION: THIS FUNCTION IS JUST FOR DEBUGGING
# DELETE THIS BEFORE SUBMISSION: THIS FUNCTION IS JUST FOR DEBUGGING
def print_files():
	input_files = [
		"nodal coordinates.txt",
		"connectivity array.txt",
		"element stiffnesses.txt",
		"external nodal forces.txt",
		"displacement BCs.txt"
	]

	thermal_files = [
		"thermal expansion coeff.txt",
		"temperature change.txt"
	]

	output_files = [
		"nodal displacements.txt",
		"reaction forces.txt",
		"internal forces.txt"
	]

	print("\nINPUTS:")

	for filename in input_files:
		file_path = Path(__file__).parent / filename
		print(f"{filename}")
		print(file_path.read_text().strip())

	# print thermal inputs only if they exist
	for filename in thermal_files:
		file_path = Path(__file__).parent / filename
		if file_path.exists():
			print(f"{filename}")
			print(file_path.read_text().strip())

	print("\nOUTPUTS:")

	for filename in output_files:
		file_path = Path(__file__).parent / filename
		print(f"{filename}")
		print(file_path.read_text().strip())


def main():
	coords = np.array(read_input_list("nodal coordinates.txt"), dtype=float)
	num_nodes, ndim = coords.shape

	if ndim not in (2, 3):
		raise ValueError("Only 2D and 3D trusses are supported")

	connectivity = np.array(read_input_list("connectivity array.txt"), dtype=int)
	element_stiffnesses = np.array(read_input_list("element stiffnesses.txt"), dtype=float)
	loads = read_input_list("external nodal forces.txt")
	bcs = read_input_list("displacement BCs.txt")

	thermal_alpha_path = Path(__file__).parent / "thermal expansion coeff.txt"
	temperature_change_path = Path(__file__).parent / "temperature change.txt"

	thermal = thermal_alpha_path.exists() or temperature_change_path.exists()

	if thermal:
		if not (thermal_alpha_path.exists() and temperature_change_path.exists()):
			raise ValueError("Both thermal input files are required")

		alpha = np.asarray(
			read_input_list("thermal expansion coeff.txt"),
			dtype=float
		)
		dT = np.asarray(
			read_input_list("temperature change.txt"),
			dtype=float
		)

		if len(alpha) != len(connectivity) or len(dT) != len(connectivity):
			raise ValueError(
				"Thermal input files must contain one value per element"
			)

	else:
		alpha = None
		dT = None

	global_stiffness, F = assemble_system(
		coords,
		connectivity,
		element_stiffnesses,
		loads,
		alpha,
		dT
	)

	d, reactions = solve_system(
		global_stiffness,
		F,
		bcs,
		ndim
	)

	internal_forces = recover_internal_forces(
		coords,
		connectivity,
		element_stiffnesses,
		d,
		ndim,
		alpha,
		dT
	)

	d = d.reshape((num_nodes, ndim))
	reactions = reactions.reshape((num_nodes, ndim))

	write_output_list("nodal displacements.txt", d)
	write_output_list("reaction forces.txt", reactions)
	write_output_list("internal forces.txt", internal_forces)

	print_files()  # DELETE THIS BEFORE SUBMISSION


if __name__ == "__main__":
	main()
