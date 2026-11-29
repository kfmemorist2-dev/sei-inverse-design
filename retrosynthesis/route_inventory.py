"""Replay an ordered route using separate gross reactant and product inventories."""

from fractions import Fraction


def quantity(value):
    if isinstance(value, bool):
        raise ValueError("Boolean is not an inventory quantity")
    amount = Fraction(str(value))
    if amount < 0:
        raise ValueError("Inventory quantities must be nonnegative")
    return amount


def replay_route(initial, stages, reactions, steps):
    """Return the inventory after each step, including the initial inventory.

    Use (compartment, species_id) as each inventory key. Reactions and bridge
    events use the same gross-side representation. Inputs are assumed to have
    passed the reaction balance and evidence admission checks.
    """
    inventory = {key: quantity(value) for key, value in initial.items()}
    stage_order = {stage: index for index, stage in enumerate(stages)}
    snapshots = [inventory.copy()]
    previous_stage = -1
    for index, (stage, reaction_id, extent) in enumerate(steps, start=1):
        current_stage = stage_order[stage]
        if current_stage < previous_stage:
            raise ValueError(f"Step {index} goes back to stage {stage}")
        if reaction_id not in stages[stage]:
            raise ValueError(f"Step {index} reaction {reaction_id} is excluded from {stage}")
        reaction = reactions[reaction_id]
        extent = quantity(extent)
        if not extent:
            raise ValueError(f"Step {index} must have positive extent")

        for key, coefficient in reaction["reactants"].items():
            demand = quantity(coefficient) * extent
            if demand > inventory.get(key, 0):
                raise ValueError(f"Step {index} lacks {key} for gross reactant demand {demand}")
            inventory[key] = inventory.get(key, 0) - demand
        for key, coefficient in reaction["products"].items():
            inventory[key] = inventory.get(key, 0) + quantity(coefficient) * extent
        snapshots.append(inventory.copy())
        previous_stage = current_stage
    return snapshots
