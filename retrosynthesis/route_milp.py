"""Solve bounded, staged composition routes and replay every returned step."""

from fractions import Fraction

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from route_inventory import quantity, replay_route


def solve_route(initial, stages, slot_counts, reactions, terminal, *, exclusive=(), linear_terminal=()):
    """Minimize reaction slots over caller-approved edges and integer extents.

    A slot can activate one reaction. Amounts are expressed in the caller's
    common inventory unit. Terminal maps an inventory key to an inclusive
    lower and upper quantity, with None for an unbounded upper side.
    Each pair in exclusive consists of two edge sets that cannot co-occur.
    Each linear terminal constraint is (coefficient mapping, low, high).
    It supports coupled quantities such as the total deposited volume.
    """
    if slot_counts.keys() != stages.keys() or any(type(n) is not int or n < 1 for n in slot_counts.values()):
        raise ValueError("Each stage needs a positive integer slot count")
    slots = [stage for stage in stages for _ in range(slot_counts[stage])]
    edges = list(reactions)
    exclusive = [(set(left), set(right)) for left, right in exclusive]
    sizes = [len(set(stages[stage])) for stage in stages]
    if any(len(stages[stage]) != size for stage, size in zip(stages, sizes, strict=True)):
        raise ValueError("Duplicate edge in a stage")
    choices = [(step, name) for step, stage in enumerate(slots) for name in stages[stage]]
    if not choices:
        raise ValueError("At least one candidate reaction is required")
    caps = [reactions[name]["max_extent"] for _, name in choices]
    if any(type(n) is not int or n <= 0 for n in caps):
        raise ValueError("Each reaction needs a finite positive integer extent cap")
    linear_terminal = tuple(({key: Fraction(str(value)) for key, value in weights.items()},
                             Fraction(str(lo)) if lo is not None else None,
                             Fraction(str(hi)) if hi is not None else None)
                            for weights, lo, hi in linear_terminal)
    keys = set(initial) | set(terminal)
    for weights, lo, hi in linear_terminal:
        if not weights or (lo is not None and hi is not None and hi < lo):
            raise ValueError("Invalid linear terminal constraint")
        keys.update(weights)
    for name in edges:
        for side in ("reactants", "products"):
            quantities = reactions[name][side]
            if any(not quantity(value) for value in quantities.values()):
                raise ValueError(f"Nonpositive reaction coefficient in {name}")
            keys.update(quantities)
    keys = sorted(keys)
    stock = {key: quantity(value) for key, value in initial.items()}
    terminal = {key: (quantity(lo), quantity(hi) if hi is not None else None)
                for key, (lo, hi) in terminal.items()}
    if any(hi is not None and hi < lo for lo, hi in terminal.values()):
        raise ValueError("Invalid terminal inventory range")
    count = len(choices)
    step_columns = [[i for i, (step, _) in enumerate(choices) if step == k] for k in range(len(slots))]
    rows, lower, upper = [], [], []

    def constrain(terms, lo=-np.inf, hi=np.inf):
        coefficients = np.zeros(2 * count)
        for j, value in terms:
            coefficients[j] += float(value)
        rows.append(coefficients)
        lower.append(float(lo))
        upper.append(float(hi))

    # x is reaction extent, y is its binary activation.
    for i, cap in enumerate(caps):
        constrain(((i, 1), (i + count, -cap)), hi=0)
        constrain(((i, 1), (i + count, -1)), lo=0)
    for columns in step_columns:
        constrain(((i + count, 1) for i in columns), hi=1)
    for left, right in exclusive:
        for i, (_, name) in enumerate(choices):
            if name in left:
                for j, (_, other) in enumerate(choices):
                    if other in right:
                        constrain(((i + count, 1), (j + count, 1)), hi=1)

    final_inventory = {}
    for key in keys:
        demand = [quantity(reactions[name]["reactants"].get(key, 0)) for _, name in choices]
        net = [quantity(reactions[name]["products"].get(key, 0)) - required
               for (_, name), required in zip(choices, demand, strict=True)]
        previous = []
        amount = stock.get(key, 0)
        for columns in step_columns:
            gross = [(i, -demand[i]) for i in columns if demand[i]]
            if gross:
                constrain(previous + gross, lo=-amount)
            previous.extend((i, net[i]) for i in columns if net[i])
        final_inventory[key] = previous
        if key in terminal:
            lo, hi = terminal[key]
            constrain(previous, lo=lo-amount, hi=np.inf if hi is None else hi-amount)
    for weights, lo, hi in linear_terminal:
        initial_quantity = sum(weight * stock.get(key, 0) for key, weight in weights.items())
        terms = [(index, weight * coefficient) for key, weight in weights.items()
                 for index, coefficient in final_inventory[key]]
        constrain(terms, lo=-np.inf if lo is None else lo-initial_quantity,
                  hi=np.inf if hi is None else hi-initial_quantity)

    answer = milp(np.r_[np.zeros(count), np.ones(count)], integrality=np.ones(2 * count),
                  bounds=Bounds(np.zeros(2 * count), caps + [1] * count),
                  constraints=LinearConstraint(np.stack(rows), lower, upper))
    if answer.status == 2:
        return None
    if not answer.success:
        raise RuntimeError(f"MILP did not establish optimality or infeasibility: {answer.message}")
    extent = np.rint(answer.x[:count]).astype(int)
    if not np.allclose(extent, answer.x[:count], rtol=0, atol=1e-7):
        raise ValueError("Solver returned nonintegral extent")
    if (np.any(extent < 0) or np.any(extent > caps)
            or any(np.count_nonzero(extent[columns]) > 1 for columns in step_columns)):
        raise ValueError("Rounded solution violates slot or extent bounds")
    steps = [(slots[step], name, int(value)) for (step, name), value in zip(choices, extent, strict=True) if value]
    names = {name for _, name, _ in steps}
    if any(names.intersection(left) and names.intersection(right) for left, right in exclusive):
        raise ValueError("MILP violated exclusive reaction representations")
    snapshots = replay_route(initial, stages, reactions, steps)
    for key, (lo, hi) in terminal.items():
        value = snapshots[-1].get(key, 0)
        if value < lo or (hi is not None and value > hi):
            raise ValueError(f"Replayed route violates terminal inventory: {key}")
    for weights, lo, hi in linear_terminal:
        value = sum(weight * snapshots[-1].get(key, 0) for key, weight in weights.items())
        if (lo is not None and value < lo) or (hi is not None and value > hi):
            raise ValueError("Replayed route violates a coupled terminal constraint")
    return steps, snapshots
