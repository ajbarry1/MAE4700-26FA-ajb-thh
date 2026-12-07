def box_grid_2d(
    x_left,
    x_right,
    y_bottom,
    y_top,
    nodes_per_element,
    num_x,
    num_y,
):
    """Return coordinates, connectivity, and boundary data for a rectangle.

    ``num_x`` and ``num_y`` are the numbers of rectangular subdivisions.
    A Q4 mesh contains ``num_x * num_y`` elements. A T3 mesh contains twice
    that number because each rectangle is divided along its southwest-to-
    northeast diagonal.
    """
    if nodes_per_element not in (3, 4):
        raise ValueError("nodes_per_element must be 3 (T3) or 4 (Q4).")
    if num_x < 1 or num_y < 1:
        raise ValueError("num_x and num_y must both be positive.")
    if x_right <= x_left or y_top <= y_bottom:
        raise ValueError("The upper coordinate limits must exceed the lower limits.")

    x_values = [
        x_left + (x_right - x_left) * i / num_x
        for i in range(num_x + 1)
    ]
    y_values = [
        y_bottom + (y_top - y_bottom) * j / num_y
        for j in range(num_y + 1)
    ]

    nodal_coordinates = [
        [x_values[i], y_values[j]]
        for j in range(num_y + 1)
        for i in range(num_x + 1)
    ]

    connectivity_array = []
    for j in range(num_y):
        for i in range(num_x):
            southwest = j * (num_x + 1) + i
            southeast = southwest + 1
            northwest = (j + 1) * (num_x + 1) + i
            northeast = northwest + 1

            if nodes_per_element == 4:
                connectivity_array.append(
                    [southwest, southeast, northeast, northwest]
                )
            else:
                connectivity_array.append([southwest, southeast, northwest])
                connectivity_array.append([northeast, northwest, southeast])

    boundary_nodes = [
        list(range(num_x + 1)),
        [(j + 1) * (num_x + 1) - 1 for j in range(num_y + 1)],
        [num_y * (num_x + 1) + i for i in range(num_x + 1)],
        [j * (num_x + 1) for j in range(num_y + 1)],
    ]

    if nodes_per_element == 4:
        boundary_elements = [
            list(range(num_x)),
            [(j + 1) * num_x - 1 for j in range(num_y)],
            [(num_y - 1) * num_x + i for i in range(num_x)],
            [j * num_x for j in range(num_y)],
        ]
        surface_indicators = [
            [-2] * num_x,
            [1] * num_y,
            [2] * num_x,
            [-1] * num_y,
        ]
    else:
        boundary_elements = [
            [2 * i for i in range(num_x)],
            [2 * (j + 1) * num_x - 1 for j in range(num_y)],
            [2 * ((num_y - 1) * num_x + i) + 1 for i in range(num_x)],
            [2 * j * num_x for j in range(num_y)],
        ]
        surface_indicators = [
            [-2] * num_x,
            [-1] * num_y,
            [-2] * num_x,
            [-1] * num_y,
        ]

    boundary_data = {
        "nodes": boundary_nodes,
        "elements": boundary_elements,
        "surface_indicators": surface_indicators,
    }
    return nodal_coordinates, connectivity_array, boundary_data


