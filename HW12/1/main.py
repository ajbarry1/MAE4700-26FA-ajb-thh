"""Read the seven homework inputs and write displacements, reactions and stresses."""
from ast import literal_eval
from pathlib import Path

from elasticity import solve


def main():
    folder = Path.cwd()
    if not (folder / "nodal_coordinates.txt").exists():
        folder = Path(__file__).resolve().parent

    def read(name):
        return literal_eval((folder / f"{name}.txt").read_text())

    results = solve(read("nodal_coordinates"), read("connectivity_array"),
                    read("element_materials"), read("analysis_type")[0],
                    read("external_nodal_forces"), read("surface_tractions"),
                    read("displacement_BCs"))
    for name, values in zip(("nodal_displacements", "reaction_forces", "element_stresses"), results):
        (folder / f"{name}.txt").write_text(repr(values.tolist()) + "\n")


if __name__ == "__main__":
    main()

